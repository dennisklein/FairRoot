// T6: flat output of the simulation, without ROOT I/O.
//
// FairRootManager hands every persistent output object to the sink with
// RegisterAny(): its name, its type and the address of the pointer to it.
// The ROOT sink makes a TTree branch from it, which needs a ROOT dictionary
// for the type. This sink writes each registered std::vector of a trivially
// copyable type as raw bytes instead. Types it does not know are skipped.
//
// File layout (all integers little endian, as the host):
//   "FLATSIM1"
//   u32 number of streams
//   per stream: u16 name length, name, u16 type length, type name, u32 element size
//   per event, per stream in the same order: u64 element count, count * size bytes
#ifndef FLATSIM_FLATFILESINK_H
#define FLATSIM_FLATFILESINK_H

#include <DataFormatsFV0/Hit.h>
#include <EMCALBase/Hit.h>
#include <FairSink.h>
#include <SimulationDataFormat/MCTrack.h>
#include <SimulationDataFormat/TrackReference.h>
#include <fairlogger/Logger.h>

#include <cstdint>
#include <cstdio>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <vector>

namespace flatsim
{

// Types whose objects are only their bytes: no pointers, no virtual table,
// nothing to do on copy or destruction. The compiler can prove this only for
// trivially copyable types.
template <typename T>
constexpr bool kFlatBytes = std::is_trivially_copyable_v<T>;

// o2::fv0::Hit is not trivially copyable only because its 3D points and
// vectors (ROOT GenVector, Cartesian3D) have a hand-written member-wise copy
// constructor and assignment. Its data are plain numbers, so a byte copy is
// equal. This is an assertion by review, not by the compiler.
template <>
constexpr bool kFlatBytes<o2::fv0::Hit> =
  std::is_trivially_destructible_v<o2::fv0::Hit> && !std::is_polymorphic_v<o2::fv0::Hit>;

// o2::emcal::Hit: the same case (position and momentum are GenVector types).
template <>
constexpr bool kFlatBytes<o2::emcal::Hit> =
  std::is_trivially_destructible_v<o2::emcal::Hit> && !std::is_polymorphic_v<o2::emcal::Hit>;

class FlatFileSink : public FairSink
{
 public:
  explicit FlatFileSink(std::string path) : mPath(std::move(path)) {}
  ~FlatFileSink() override { Close(); }

  Bool_t InitSink() override
  {
    mFile = std::fopen(mPath.c_str(), "wb");
    if (!mFile) {
      LOG(fatal) << "FlatFileSink: cannot open " << mPath;
      return kFALSE;
    }
    return kTRUE;
  }
  void Close() override
  {
    if (mFile) {
      std::fclose(mFile);
      mFile = nullptr;
    }
  }
  void Reset() override {}
  Sink_Type GetSinkType() override { return kONLINESINK; } // no ROOT file behind it
  TString GetFileName() override { return mPath.c_str(); }
  void SetOutTree(TTree*) override {}

  void RegisterImpl(const char*, const char*, void*) override {} // TFolder objects: not written
  void RegisterAny(const char* name, const std::type_info& oi, const std::type_info& pi, void* obj) override
  {
    Stream s{name, pi.name(), 0, nullptr};
    if (!bind<o2::fv0::Hit>(s, pi, obj) && !bind<o2::emcal::Hit>(s, pi, obj) && !bind<o2::MCTrack>(s, pi, obj) &&
        !bind<o2::TrackReference>(s, pi, obj)) {
      LOG(warn) << "FlatFileSink: no flat layout for " << name << ", not written";
      return;
    }
    mStreams.push_back(s);
  }

  void Fill() override
  {
    if (!mHeaderDone) {
      writeHeader();
    }
    for (auto& s : mStreams) {
      std::uint64_t n = 0;
      const void* data = s.view(s.ptraddr, n);
      put(n);
      if (n) {
        std::fwrite(data, s.size, n, mFile);
      }
    }
  }

  Int_t Write(const char* = nullptr, Int_t = 0, Int_t = 0) override
  {
    if (mFile) {
      std::fflush(mFile);
    }
    return 0;
  }
  void WriteFolder() override {}
  bool CreatePersistentBranchesAny() override { return true; }
  void WriteObject(TObject*, const char*, Int_t = 0) override {}
  void WriteGeometry() override {}
  FairSink* CloneSink() override { return nullptr; } // serial runs only

 private:
  struct Stream {
    std::string name;
    std::string type;
    std::uint32_t size;
    void* ptraddr; // address of the pointer to the std::vector
    const void* (*view)(void*, std::uint64_t&);
  };

  template <typename T>
  static bool bind(Stream& s, const std::type_info& pi, void* obj)
  {
    static_assert(kFlatBytes<T>, "flat output needs elements that are only their bytes");
    if (pi != typeid(std::vector<T>)) {
      return false;
    }
    s.size = sizeof(T);
    s.ptraddr = obj;
    s.view = [](void* p, std::uint64_t& n) -> const void* {
      auto v = *static_cast<std::vector<T>**>(p);
      n = v ? v->size() : 0;
      return v ? static_cast<const void*>(v->data()) : nullptr;
    };
    return true;
  }

  template <typename T>
  void put(T v)
  {
    std::fwrite(&v, sizeof(v), 1, mFile);
  }
  void putString(const std::string& str)
  {
    put(static_cast<std::uint16_t>(str.size()));
    std::fwrite(str.data(), 1, str.size(), mFile);
  }
  void writeHeader()
  {
    std::fwrite("FLATSIM1", 1, 8, mFile);
    put(static_cast<std::uint32_t>(mStreams.size()));
    for (auto& s : mStreams) {
      putString(s.name);
      putString(s.type);
      put(s.size);
    }
    mHeaderDone = true;
  }

  std::string mPath;
  std::FILE* mFile = nullptr;
  std::vector<Stream> mStreams;
  bool mHeaderDone = false;
};

} // namespace flatsim

#endif
