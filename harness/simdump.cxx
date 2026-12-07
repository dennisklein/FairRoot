// simdump: write the physics observables of a flatsim output file as CSV.
//
// Usage: simdump <o2sim.root | o2sim.flat> <prefix>
// Output:
//   <prefix>.hits.csv     one line per FV0 hit (header only without FV0)
//   <prefix>.emchits.csv  one line per EMCAL hit (only with EMCAL)
//   <prefix>.events.csv   one line per event (sums and counts)
//
// The harness compares these files between a reference and a candidate
// build. It reads the ROOT output through ROOT I/O and the O2 dictionaries,
// so it does not depend on the simulation code it tests. It also reads the
// flat output of T6 (app/FlatFileSink.h); it checks the stream names, the
// type names and the element sizes in the file header.

#include <DataFormatsFV0/Hit.h>
#include <EMCALBase/Geometry.h>
#include <EMCALBase/Hit.h>
#include <SimulationDataFormat/MCTrack.h>
#include <SimulationDataFormat/TrackReference.h>
#include <TFile.h>
#include <TTree.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <vector>

namespace
{

using Hits = std::vector<o2::fv0::Hit>;
using EmcHits = std::vector<o2::emcal::Hit>;
using Tracks = std::vector<o2::MCTrack>;
using Refs = std::vector<o2::TrackReference>;

struct Writer {
  std::FILE* fh = nullptr;
  std::FILE* fc = nullptr;
  std::FILE* fe = nullptr;
  bool emc;
  const o2::emcal::Geometry* geometry = nullptr;

  int positionCell(double x, double y, double z) const
  {
    try {
      const double r = std::hypot(x, y);
      return geometry->GetAbsCellIdFromEtaPhi(std::asinh(z / r), std::atan2(y, x));
    } catch (...) {
      return -1;
    }
  }

  Writer(const std::string& prefix, bool withEmc) : emc(withEmc)
  {
    fh = std::fopen((prefix + ".hits.csv").c_str(), "w");
    fe = std::fopen((prefix + ".events.csv").c_str(), "w");
    // dphi, dr: hit entry point relative to the straight line of its track from the track vertex.
    // The field bends the line (dphi), and the material scatters it (dphi, dr).
    std::fprintf(fh, "event,cell,pdg,x,y,z,xs,ys,zs,t,edep,e,primary,dphi,dr\n");
    if (emc) {
      // EMCAL: one hit per tower and shower parent (the track that entered EMCAL).
      fc = std::fopen((prefix + ".emchits.csv").c_str(), "w");
      // poscell: the tower in the direction of the hit position, from the
      // EMCAL geometry parameters; a check of the tower that the
      // simulation derives from the volume copy numbers.
      std::fprintf(fc, "event,cell,x,y,z,t,edep,e0,primary,poscell\n");
      geometry = o2::emcal::Geometry::GetInstance("EMCAL_COMPLETE12SMV1_DCAL_8SM", "Geant4", "EMCAL");
      std::fprintf(fe, "event,nhits,edep,ntracks,nrefs,emc_nhits,emc_edep\n");
    } else {
      std::fprintf(fe, "event,nhits,edep,ntracks,nrefs\n");
    }
  }
  ~Writer()
  {
    std::fclose(fh);
    std::fclose(fe);
    if (fc) {
      std::fclose(fc);
    }
  }

  static int isPrimary(const Tracks& tracks, int id)
  {
    if (id >= 0 && id < static_cast<int>(tracks.size())) {
      return tracks[id].isPrimary() ? 1 : 0;
    }
    return -1;
  }

  void event(long long ev, const Hits& hits, const EmcHits& emcHits, const Tracks& tracks, const Refs* refs)
  {
    double edep = 0;
    for (auto const& h : hits) {
      edep += h.GetEnergyLoss();
      int primary = -1;
      double dphi = 0, dr = 0;
      auto id = h.GetTrackID();
      if (id >= 0 && id < static_cast<int>(tracks.size())) {
        auto const& t = tracks[id];
        primary = t.isPrimary() ? 1 : 0;
        double pz = t.GetStartVertexMomentumZ();
        if (std::abs(pz) > 1e-9) {
          double s = (h.GetStartZ() - t.GetStartVertexCoordinatesZ()) / pz;
          double lx = t.GetStartVertexCoordinatesX() + s * t.GetStartVertexMomentumX();
          double ly = t.GetStartVertexCoordinatesY() + s * t.GetStartVertexMomentumY();
          dphi = std::remainder(std::atan2(h.GetStartY(), h.GetStartX()) - std::atan2(ly, lx), 2 * M_PI);
          dr = std::hypot(h.GetStartX(), h.GetStartY()) - std::hypot(lx, ly);
        }
      }
      std::fprintf(fh, "%lld,%d,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d,%.9g,%.9g\n", ev,
                   h.GetDetectorID(), h.GetParticlePdg(), h.GetX(), h.GetY(), h.GetZ(),
                   h.GetStartX(), h.GetStartY(), h.GetStartZ(), h.GetTime(),
                   h.GetEnergyLoss(), h.GetE(), primary, dphi, dr);
    }
    if (!emc) {
      std::fprintf(fe, "%lld,%zu,%.9g,%zu,%zu\n", ev, hits.size(), edep, tracks.size(),
                   refs ? refs->size() : 0);
      return;
    }
    double emcEdep = 0;
    for (auto const& h : emcHits) {
      emcEdep += h.GetEnergyLoss();
      std::fprintf(fc, "%lld,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d,%d\n", ev, h.GetDetectorID(),
                   h.GetX(), h.GetY(), h.GetZ(), h.GetTime(), h.GetEnergyLoss(), h.GetInitialEnergy(),
                   isPrimary(tracks, h.GetTrackID()), positionCell(h.GetX(), h.GetY(), h.GetZ()));
    }
    std::fprintf(fe, "%lld,%zu,%.9g,%zu,%zu,%zu,%.9g\n", ev, hits.size(), edep, tracks.size(),
                 refs ? refs->size() : 0, emcHits.size(), emcEdep);
  }
};

// Flat format of app/FlatFileSink.h.
int dumpFlat(std::FILE* in, const char* path, const std::string& prefix)
{
  auto fail = [path](const char* what) {
    std::fprintf(stderr, "%s: %s\n", path, what);
    return 1;
  };
  auto get = [in](void* p, std::size_t n) { return std::fread(p, 1, n, in) == n; };
  auto getString = [&](std::string& s) {
    std::uint16_t n;
    if (!get(&n, sizeof(n))) {
      return false;
    }
    s.resize(n);
    return get(s.data(), n);
  };
  struct Stream {
    std::string name, type;
    std::uint32_t size;
    std::vector<char>* bytes = nullptr; // raw buffer for a bound vector, or nullptr to skip
    std::vector<char> skip;
  };
  Hits hits;
  EmcHits emcHits;
  Tracks tracks;
  Refs refs;
  std::uint32_t nstreams;
  if (!get(&nstreams, sizeof(nstreams))) {
    return fail("truncated header");
  }
  std::vector<Stream> streams(nstreams);
  // Each bound stream reads into a byte buffer first, then into its vector.
  struct Binding {
    std::vector<char> bytes;
    bool have = false;
  } bHits, bEmc, bTracks, bRefs;
  for (auto& s : streams) {
    if (!getString(s.name) || !getString(s.type) || !get(&s.size, sizeof(s.size))) {
      return fail("truncated header");
    }
    auto bind = [&s](auto* v, const char* name, Binding& b) {
      using T = typename std::remove_pointer_t<decltype(v)>::value_type;
      if (s.name != name) {
        return true;
      }
      if (s.type != typeid(std::vector<T>).name() || s.size != sizeof(T)) {
        return false;
      }
      s.bytes = &b.bytes;
      b.have = true;
      return true;
    };
    if (!bind(&hits, "FV0Hit", bHits) || !bind(&emcHits, "EMCHit", bEmc) ||
        !bind(&tracks, "MCTrack", bTracks) || !bind(&refs, "TrackRefs", bRefs)) {
      return fail(("stream " + s.name + " has another type or size than this program").c_str());
    }
  }
  if (!bTracks.have || (!bHits.have && !bEmc.have)) {
    return fail("no MCTrack stream, or neither FV0Hit nor EMCHit");
  }
  auto fill = [](auto& v, const Binding& b) {
    using T = typename std::remove_reference_t<decltype(v)>::value_type;
    v.resize(b.bytes.size() / sizeof(T));
    if (!v.empty()) {
      std::memcpy(static_cast<void*>(v.data()), b.bytes.data(), b.bytes.size());
    }
  };
  Writer out(prefix, bEmc.have);
  for (long long ev = 0;; ++ev) {
    for (std::size_t i = 0; i < streams.size(); ++i) {
      auto& s = streams[i];
      std::uint64_t n;
      if (!get(&n, sizeof(n))) {
        if (i == 0 && std::feof(in)) {
          return 0;
        }
        return fail("truncated event");
      }
      auto& buf = s.bytes ? *s.bytes : s.skip;
      buf.resize(n * s.size);
      if (n && !get(buf.data(), n * s.size)) {
        return fail("truncated event");
      }
    }
    fill(hits, bHits);
    fill(emcHits, bEmc);
    fill(tracks, bTracks);
    fill(refs, bRefs);
    out.event(ev, hits, emcHits, tracks, bRefs.have ? &refs : nullptr);
  }
}

} // namespace

int main(int argc, char* argv[])
{
  if (argc != 3) {
    std::fprintf(stderr, "usage: simdump <o2sim.root | o2sim.flat> <prefix>\n");
    return 2;
  }
  if (auto in = std::fopen(argv[1], "rb")) {
    char magic[8] = {};
    bool flat = std::fread(magic, 1, 8, in) == 8 && std::memcmp(magic, "FLATSIM1", 8) == 0;
    if (flat) {
      int rc = dumpFlat(in, argv[1], argv[2]);
      std::fclose(in);
      return rc;
    }
    std::fclose(in);
  }
  std::unique_ptr<TFile> file(TFile::Open(argv[1]));
  if (!file || file->IsZombie()) {
    std::fprintf(stderr, "cannot open %s\n", argv[1]);
    return 1;
  }
  // o2-sim names the tree "o2sim"; the serial FairRoot sink keeps the FairRoot default "cbmsim".
  auto tree = file->Get<TTree>("o2sim");
  if (!tree) {
    tree = file->Get<TTree>("cbmsim");
  }
  if (!tree) {
    std::fprintf(stderr, "no tree o2sim or cbmsim in %s\n", argv[1]);
    return 1;
  }
  Hits noHits;
  EmcHits noEmcHits;
  Hits* hits = nullptr;
  EmcHits* emcHits = nullptr;
  Tracks* tracks = nullptr;
  Refs* refs = nullptr;
  const bool haveFv0 = tree->GetBranch("FV0Hit") != nullptr;
  const bool haveEmc = tree->GetBranch("EMCHit") != nullptr;
  if (haveFv0) {
    tree->SetBranchAddress("FV0Hit", &hits);
  }
  if (haveEmc) {
    tree->SetBranchAddress("EMCHit", &emcHits);
  }
  tree->SetBranchAddress("MCTrack", &tracks);
  if (tree->GetBranch("TrackRefs")) {
    tree->SetBranchAddress("TrackRefs", &refs);
  }
  Writer out(argv[2], haveEmc);
  for (Long64_t ev = 0; ev < tree->GetEntries(); ++ev) {
    tree->GetEntry(ev);
    out.event(ev, hits ? *hits : noHits, emcHits ? *emcHits : noEmcHits, *tracks, refs);
  }
  return 0;
}
