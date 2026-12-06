// flatsim T8: evaluation of a Chebyshev3D as one flat sum of terms.
//
// Chebyshev3DCalc stores each output dimension as nested 1D Chebyshev series
// (rows over x, columns over y, coefficients over z) and evaluates them with
// nested Clenshaw recurrences. In the ALICE field maps a piece has about 18
// significant coefficients in 2 rows and 4 to 5 columns, so most of the work
// is the control of the short nested loops, not the arithmetic.
//
// This class evaluates the same polynomial as
//   f(x, y, z) = sum over (i, j) of Tx[i] * Ty[j] * sum over k of a[i][j][k] * Tz[k]
// with the Chebyshev polynomials Tx, Ty, Tz computed once per point by the
// recurrence T[n+1] = 2 t T[n] - T[n-1] and shared by all output dimensions.
// The z coefficients of each (i, j) pair are stored in chunks of 4, the last
// chunk filled with zeros, so that one chunk is one 4-wide double FMA.
// The sum is mathematically equal to the nested Clenshaw form. It uses
// double precision; the rounding differs from the float Clenshaw form at
// the level of the float rounding of the original (relative 3e-7 in |B|).
#ifndef O2_MATHUTILS_CHEBYSHEVTERMS_H
#define O2_MATHUTILS_CHEBYSHEVTERMS_H

#include <algorithm>
#include <cstdint>
#include <vector>

#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

namespace o2::math_utils
{

class ChebyshevTerms
{
 public:
  static constexpr int kMaxDim = 3;
  static constexpr int kMaxOrder = 32; // basis length per axis

  /// Collects the terms of one output dimension from the members of a
  /// Chebyshev3DCalc (same names and meaning). Call once per dimension, in order.
  void addDimension(int nrows, const unsigned short* ncolsAtRow, const unsigned short* colBegin,
                    const unsigned short* bound0, const unsigned short* bound1, const float* coefs)
  {
    if (mNDim == kMaxDim) {
      mUsable = false;
      return;
    }
    for (int r = 0; r < nrows; ++r) {
      for (int c = 0; c < ncolsAtRow[r]; ++c) {
        int id = colBegin[r] + c;
        int n = bound0[id];
        if (n > kMaxOrder || r >= kMaxOrder || c >= kMaxOrder) {
          mUsable = false;
          return;
        }
        if (n > 0) {
          mN[0] = std::max(mN[0], r + 1);
          mN[1] = std::max(mN[1], c + 1);
          mN[2] = std::max(mN[2], n);
        }
        // The z coefficients of one (row, column) pair, in chunks of kChunk; zeros fill the last chunk.
        for (int k0 = 0; k0 < n; k0 += kChunk) {
          Chunk ch{};
          for (int k = k0; k < std::min(n, k0 + kChunk); ++k) {
            ch.a[k - k0] = coefs[bound1[id] + k];
          }
          ch.i = std::uint8_t(r);
          ch.j = std::uint8_t(c);
          ch.k0 = std::uint8_t(k0);
          mChunks.push_back(ch);
        }
      }
    }
    mEnd[mNDim++] = static_cast<int>(mChunks.size());
  }

  bool usable() const { return mUsable; }

  /// All output dimensions. t: arguments mapped to [-1, 1].
  template <typename T>
  void eval(const float* t, T* res) const
  {
    double basis[3][kBasis];
    fillBasis(t, basis);
    int begin = 0;
    for (int d = 0; d < mNDim; ++d) {
      res[d] = static_cast<T>(sum(basis, begin, mEnd[d]));
      begin = mEnd[d];
    }
  }

  /// One output dimension.
  double eval(const float* t, int dim) const
  {
    double basis[3][kBasis];
    fillBasis(t, basis);
    return sum(basis, dim ? mEnd[dim - 1] : 0, mEnd[dim]);
  }

 private:
  static constexpr int kChunk = 4;
  static constexpr int kBasis = kMaxOrder + kChunk; // basis length with room for the last chunk

  struct Chunk {
    float a[kChunk];     // coefficients of z orders k0 .. k0 + kChunk - 1
    std::uint8_t i, j, k0; // order in x, y; first order in z
  };

  void fillBasis(const float* t, double (&basis)[3][kBasis]) const
  {
    for (int a = 0; a < 3; ++a) {
      double x = t[a], x2 = x + x;
      double* b = basis[a];
      b[0] = 1;
      b[1] = x;
      // z: up to a full last chunk; the padded coefficients are 0, the basis values only need to be finite.
      int n = a == 2 ? (mN[2] + kChunk - 1) / kChunk * kChunk : mN[a];
      for (int m = 2; m < n; ++m) {
        b[m] = x2 * b[m - 1] - b[m - 2];
      }
    }
  }

  double sum(const double (&basis)[3][kBasis], int begin, int end) const
  {
    const double* tz = basis[2];
#if defined(__AVX2__) && defined(__FMA__)
    __m256d acc = _mm256_setzero_pd();
    for (int n = begin; n < end; ++n) {
      const Chunk& ch = mChunks[n];
      __m256d a = _mm256_cvtps_pd(_mm_loadu_ps(ch.a));
      __m256d w = _mm256_set1_pd(basis[0][ch.i] * basis[1][ch.j]);
      acc = _mm256_fmadd_pd(w, _mm256_mul_pd(a, _mm256_loadu_pd(tz + ch.k0)), acc);
    }
    __m128d h = _mm_add_pd(_mm256_castpd256_pd128(acc), _mm256_extractf128_pd(acc, 1));
    return _mm_cvtsd_f64(_mm_add_sd(h, _mm_unpackhi_pd(h, h)));
#else
    double s = 0;
    for (int n = begin; n < end; ++n) {
      const Chunk& ch = mChunks[n];
      double w = basis[0][ch.i] * basis[1][ch.j], d = 0;
      for (int k = 0; k < kChunk; ++k) {
        d += ch.a[k] * tz[ch.k0 + k];
      }
      s += w * d;
    }
    return s;
#endif
  }

  std::vector<Chunk> mChunks;
  int mEnd[kMaxDim] = {};
  int mN[3] = {2, 2, 2}; // at least T0 and T1, so that fillBasis needs no length check
  int mNDim = 0;
  bool mUsable = true;
};

} // namespace o2::math_utils

#endif
