// fv0dump: write the physics observables of an fv0sim output file as CSV.
//
// Usage: fv0dump <o2sim.root | o2sim.flat> <prefix>
// Output:
//   <prefix>.hits.csv    one line per FV0 hit
//   <prefix>.events.csv  one line per event (sums and counts)
//
// The harness compares these files between a reference and a candidate
// build. It reads the ROOT output through ROOT I/O and the O2 dictionaries,
// so it does not depend on the simulation code it tests. It also reads the
// flat output of T6 (app/FlatFileSink.h); it checks the stream names, the
// type names and the element sizes in the file header.

#include <DataFormatsFV0/Hit.h>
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
using Tracks = std::vector<o2::MCTrack>;
using Refs = std::vector<o2::TrackReference>;

struct Writer {
  std::FILE* fh;
  std::FILE* fe;

  explicit Writer(const std::string& prefix)
  {
    fh = std::fopen((prefix + ".hits.csv").c_str(), "w");
    fe = std::fopen((prefix + ".events.csv").c_str(), "w");
    // dphi, dr: hit entry point relative to the straight line of its track from the track vertex.
    // The field bends the line (dphi), and the material scatters it (dphi, dr).
    std::fprintf(fh, "event,cell,pdg,x,y,z,xs,ys,zs,t,edep,e,primary,dphi,dr\n");
    std::fprintf(fe, "event,nhits,edep,ntracks,nrefs\n");
  }
  ~Writer()
  {
    std::fclose(fh);
    std::fclose(fe);
  }

  void event(long long ev, const Hits& hits, const Tracks& tracks, const Refs* refs)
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
    std::fprintf(fe, "%lld,%zu,%.9g,%zu,%zu\n", ev, hits.size(), edep, tracks.size(),
                 refs ? refs->size() : 0);
  }
};

// Flat format of app/FlatFileSink.h.
int dumpFlat(std::FILE* in, const char* path, Writer& out)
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
    void* dst = nullptr; // vector to read into, or nullptr to skip
    std::vector<char> skip;
  };
  Hits hits;
  Tracks tracks;
  Refs refs;
  std::uint32_t nstreams;
  if (!get(&nstreams, sizeof(nstreams))) {
    return fail("truncated header");
  }
  std::vector<Stream> streams(nstreams);
  bool haveHits = false, haveTracks = false, haveRefs = false;
  for (auto& s : streams) {
    if (!getString(s.name) || !getString(s.type) || !get(&s.size, sizeof(s.size))) {
      return fail("truncated header");
    }
    auto bind = [&s](auto& v, const char* name, bool& have) {
      using T = typename std::remove_reference_t<decltype(v)>::value_type;
      if (s.name != name) {
        return true;
      }
      if (s.type != typeid(std::vector<T>).name() || s.size != sizeof(T)) {
        return false;
      }
      s.dst = &v;
      have = true;
      return true;
    };
    if (!bind(hits, "FV0Hit", haveHits) || !bind(tracks, "MCTrack", haveTracks) ||
        !bind(refs, "TrackRefs", haveRefs)) {
      return fail(("stream " + s.name + " has another type or size than this program").c_str());
    }
  }
  if (!haveHits || !haveTracks) {
    return fail("no FV0Hit or MCTrack stream");
  }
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
      void* data;
      if (s.dst == &hits) {
        hits.resize(n);
        data = hits.data();
      } else if (s.dst == &tracks) {
        tracks.resize(n);
        data = tracks.data();
      } else if (s.dst == &refs) {
        refs.resize(n);
        data = refs.data();
      } else {
        s.skip.resize(n * s.size);
        data = s.skip.data();
      }
      if (n && !get(data, n * s.size)) {
        return fail("truncated event");
      }
    }
    out.event(ev, hits, tracks, haveRefs ? &refs : nullptr);
  }
}

} // namespace

int main(int argc, char* argv[])
{
  if (argc != 3) {
    std::fprintf(stderr, "usage: fv0dump <o2sim.root | o2sim.flat> <prefix>\n");
    return 2;
  }
  if (auto in = std::fopen(argv[1], "rb")) {
    char magic[8] = {};
    bool flat = std::fread(magic, 1, 8, in) == 8 && std::memcmp(magic, "FLATSIM1", 8) == 0;
    if (flat) {
      Writer out(argv[2]);
      int rc = dumpFlat(in, argv[1], out);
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
  Hits* hits = nullptr;
  Tracks* tracks = nullptr;
  Refs* refs = nullptr;
  tree->SetBranchAddress("FV0Hit", &hits);
  tree->SetBranchAddress("MCTrack", &tracks);
  if (tree->GetBranch("TrackRefs")) {
    tree->SetBranchAddress("TrackRefs", &refs);
  }
  Writer out(argv[2]);
  for (Long64_t ev = 0; ev < tree->GetEntries(); ++ev) {
    tree->GetEntry(ev);
    out.event(ev, *hits, *tracks, refs);
  }
  return 0;
}
