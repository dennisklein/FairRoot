// fieldbench: speed and equality of the O2 field map evaluation (T8).
//
// Usage: fieldbench write <file>   evaluate the field at fixed points, write the values
//        fieldbench check <file>   evaluate again, compare with the values in the file
//
// The points are fixed (fixed RNG seed). Most of them lie on straight lines
// from the vertex into the FV0 acceptance (eta 2.2 to 5.1, z 0 to 400 cm), in
// runs of 7 points less than 2 cm apart, as the steps of a track; the rest
// fill a cylinder around the interaction point. The program also
// measures the evaluation time per point, with the same points.

#include <Field/MagneticField.h>
#include <Field/MagneticWrapperChebyshev.h>
#include <MathUtils/Chebyshev3D.h>
#include <MathUtils/Chebyshev3DCalc.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

int main(int argc, char* argv[])
{
  if (argc != 3 || (std::strcmp(argv[1], "write") && std::strcmp(argv[1], "check"))) {
    std::fprintf(stderr, "usage: fieldbench write|check <file>\n");
    return 2;
  }
  auto field = o2::field::MagneticField::createNominalField(5, false);

  constexpr int kPoints = 200000;
  std::mt19937_64 rng(12345);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> xyz(3 * kPoints);
  double eta = 0, phi = 0, z = 0;
  for (int i = 0; i < kPoints; ++i) {
    double* p = &xyz[3 * i];
    if (i % 10 < 7) { // track-like: FV0 acceptance, runs of 7 close points along one line
      if (i % 10 == 0) {
        eta = 2.2 + 2.9 * u(rng);
        phi = 2 * M_PI * u(rng);
        z = 400 * u(rng);
      } else {
        z += 2 * u(rng);
      }
      double r = z / std::sinh(eta);
      p[0] = r * std::cos(phi);
      p[1] = r * std::sin(phi);
      p[2] = z;
    } else { // volume: r < 300 cm, -400 < z < 600 cm
      double r = 300 * std::sqrt(u(rng)), phiv = 2 * M_PI * u(rng);
      p[0] = r * std::cos(phiv);
      p[1] = r * std::sin(phiv);
      p[2] = -400 + 1000 * u(rng);
    }
  }

  // Statistics of the parameterization pieces that the points use (solenoid part).
  if (auto map = field->getMeasuredMap()) {
    long q = 0, coefs = 0, pairs = 0, padded = 0, rows = 0, cols = 0;
    std::vector<int> lenHist(64);
    for (int i = 0; i < kPoints; ++i) {
      const double* p = &xyz[3 * i];
      if (p[2] <= map->getMinZSol()) {
        continue;
      }
      double rpz[3] = {std::hypot(p[0], p[1]), std::atan2(p[1], p[0]), p[2]};
      int id = map->findSolenoidSegment(rpz);
      if (id < 0) {
        continue;
      }
      auto par = map->getParameterSolenoid(id);
      for (int d = 0; d < 3; ++d) {
        auto calc = par->getChebyshevCalc(d);
        ++q;
        coefs += calc->getNumberOfCoefficients();
        rows += calc->getNumberOfRows();
        cols += calc->getNumberOfColumns();
        std::vector<int> len;
        for (int r = 0; r < calc->getNumberOfRows(); ++r) {
          for (int c = 0; c < calc->getNumberOfColumnsAtRow()[r]; ++c) {
            int n = calc->getCoefficientBound2D0()[calc->getColAtRowBg()[r] + c];
            len.push_back(n);
            lenHist[std::min(n, 63)]++;
          }
        }
        pairs += len.size();
        std::sort(len.rbegin(), len.rend());
        for (size_t g = 0; g < len.size(); g += 8) {
          padded += 8L * len[g];
        }
      }
    }
    std::printf("stats: %ld evaluations; per evaluation %.1f coefficients, %.1f rows, %.1f columns, "
                "%.1f (row, column) pairs, %.1f lane slots in groups of 8\n",
                q, double(coefs) / q, double(rows) / q, double(cols) / q, double(pairs) / q, double(padded) / q);
    std::printf("stats: z-sum length histogram:");
    for (int n = 0; n < 64; ++n) {
      if (lenHist[n]) {
        std::printf(" %d:%.1f", n, double(lenHist[n]) / q);
      }
    }
    std::printf("\n");
  }

  std::vector<double> b(3 * kPoints);
  for (int i = 0; i < kPoints; ++i) {
    field->Field(&xyz[3 * i], &b[3 * i]);
  }

  // Timing: the best of 7 passes over all points.
  double best = 1e30;
  double sink = 0;
  for (int pass = 0; pass < 7; ++pass) {
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < kPoints; ++i) {
      double bb[3];
      field->Field(&xyz[3 * i], bb);
      sink += bb[2];
    }
    auto t1 = std::chrono::steady_clock::now();
    best = std::min(best, std::chrono::duration<double, std::nano>(t1 - t0).count() / kPoints);
  }
  std::printf("time: %.1f ns per point (best of 7 passes, %d points, checksum %.6g)\n", best, kPoints, sink);

  if (!std::strcmp(argv[1], "write")) {
    auto f = std::fopen(argv[2], "wb");
    std::fwrite(b.data(), sizeof(double), b.size(), f);
    std::fclose(f);
    std::printf("wrote %s\n", argv[2]);
    return 0;
  }
  std::vector<double> ref(b.size());
  auto f = std::fopen(argv[2], "rb");
  if (!f || std::fread(ref.data(), sizeof(double), ref.size(), f) != ref.size()) {
    std::fprintf(stderr, "cannot read %s\n", argv[2]);
    return 1;
  }
  std::fclose(f);
  // Differences relative to the field strength at the point (in kG), and absolute.
  double maxAbs = 0, maxRel = 0, sumSq = 0;
  long identical = 0;
  for (int i = 0; i < kPoints; ++i) {
    double bmag = std::hypot(ref[3 * i], ref[3 * i + 1], ref[3 * i + 2]);
    double d = std::hypot(b[3 * i] - ref[3 * i], b[3 * i + 1] - ref[3 * i + 1], b[3 * i + 2] - ref[3 * i + 2]);
    identical += (d == 0);
    maxAbs = std::max(maxAbs, d);
    if (bmag > 1e-3) {
      maxRel = std::max(maxRel, d / bmag);
    }
    sumSq += d * d;
  }
  std::printf("check: %ld of %d points bit-identical, max |dB| %.3g kG, rms |dB| %.3g kG, max |dB|/|B| %.3g\n",
              identical, kPoints, maxAbs, std::sqrt(sumSq / kPoints), maxRel);
  return 0;
}
