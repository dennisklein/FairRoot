// T7a: native Geant4 user actions for flatsim.
//
// geant4_vmc builds the Geant4 configuration at start-up (geometry, physics
// list, cuts, field parameters). Before the first event, install() replaces
// its per-event parts with the classes in this file:
//
//   TG4SteppingAction, TG4SensitiveDetector  -> SteppingAction
//   TG4TrackingAction, TG4TrackManager       -> TrackingAction
//   TG4SpecialStackingAction                 -> StackingAction
//   TG4PrimaryGeneratorAction                -> PrimaryGeneratorAction
//   TG4EventAction                           -> EventAction
//   TG4CachedMagneticField                   -> CachedField
//   O2MCApplication, FairMCApplication hooks -> Engine
//
// FV0 and EMCAL get their steps through Detector::processStep with a
// StepView, which answers the TVirtualMC queries directly from the G4Step. Each function
// copies the arithmetic of the geant4_vmc function that it replaces, in the
// same order, so that the random number sequence and the hits stay
// bit-identical.
//
// The run-level flow (FairRunSim::Run, TG4RunManager::ProcessRun, BeamOn,
// FinishRun) does not change.

#pragma once

#include <DetectorsBase/Detector.h>
#include <DetectorsBase/Stack.h>
#include <EMCALSimulation/Detector.h>
#include <EMCALSimulation/DetectorStep.h>
#include <FV0Simulation/Detector.h>
#include <FV0Simulation/DetectorStep.h>
#include <Field/MagneticField.h>
#include <SimConfig/GlobalProcessCutSimParam.h>
#include <SimConfig/SimConfig.h>
#include <SimConfig/SimParams.h>
#include <SimulationDataFormat/MCEventHeader.h>

#include <FairPrimaryGenerator.h>
#include <FairRootManager.h>
#include <FairRunSim.h>
#include <FairVolume.h>
#include <FairSink.h>
#include <fairlogger/Logger.h>

#include <TLorentzVector.h>
#include <TParticle.h>
#include <TRefArray.h>
#include <TVector3.h>
#include <TVirtualMC.h>

#include <TG4CachedMagneticField.h>
#include <TG4GeometryServices.h>
#include <TG4ParticlesManager.h>
#include <TG4PhysicsManager.h>
#include <TG4SDServices.h>
#include <TG4SpecialStackingAction.h>
#include <TG4StackPopper.h>
#include <TG4StepManager.h>
#include <TG4SteppingAction.h>
#include <TG4TrackInformation.h>
#include <TG4TrackManager.h>
#include <TG4TrackingAction.h>

#include <G4ChordFinder.hh>
#include <G4EmParameters.hh>
#include <G4EquationOfMotion.hh>
#include <G4Event.hh>
#include <G4EventManager.hh>
#include <G4FieldManager.hh>
#include <G4Gamma.hh>
#include <G4HadronicParameters.hh>
#include <G4IonTable.hh>
#include <G4LogicalBorderSurface.hh>
#include <G4LogicalSkinSurface.hh>
#include <G4LogicalVolume.hh>
#include <G4LogicalVolumeStore.hh>
#include <G4MagneticField.hh>
#include <G4Neutron.hh>
#include <G4ParticleTable.hh>
#include <G4PrimaryParticle.hh>
#include <G4PrimaryVertex.hh>
#include <G4RunManager.hh>
#include <G4StackManager.hh>
#include <G4Step.hh>
#include <G4SteppingManager.hh>
#include <G4SystemOfUnits.hh>
#include <G4Track.hh>
#include <G4TrackingManager.hh>
#include <G4TransportationManager.hh>
#include <G4UserEventAction.hh>
#include <G4UserStackingAction.hh>
#include <G4UserSteppingAction.hh>
#include <G4UserTrackingAction.hh>
#include <G4VIntegrationDriver.hh>
#include <G4VPhysicalVolume.hh>
#include <G4VProcess.hh>
#include <G4VTouchable.hh>
#include <G4VUserPrimaryGeneratorAction.hh>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace flatsim::native
{

// The values of TG4G3Units, with the same expressions.
inline const double kLength = CLHEP::cm;
inline const double kTime = CLHEP::s;
inline const double kEnergy = CLHEP::GeV;
inline const double kCharge = CLHEP::eplus;
inline const double kField = CLHEP::kilogauss;
inline const double kInverseLength = 1. / CLHEP::cm;
inline const double kInverseTime = 1. / CLHEP::s;
inline const double kInverseEnergy = 1. / CLHEP::GeV;

enum class StepMode { kVertex,
                      kNormal,
                      kBoundary };

inline TG4TrackInformation* trackInfo(const G4Track* track)
{
  return static_cast<TG4TrackInformation*>(track->GetUserInformation());
}

// The TVirtualMC queries of the FV0 and EMCAL Detector::processStep and of
// the O2 stepping, answered from the G4Step as TG4StepManager does.
struct StepView {
  StepMode mode;
  const G4Step* step; // nullptr for kVertex
  G4Track* track;
  o2::data::Stack* stack;
  int pdg; // TG4ParticlesManager::GetPDGEncoding of the track particle

  o2::data::Stack* GetStack() const { return stack; }

  bool IsNewTrack() const { return mode == StepMode::kVertex; }
  bool IsTrackEntering() const { return mode != StepMode::kNormal; }
  bool IsTrackExiting() const
  {
    return mode == StepMode::kNormal && step->GetPostStepPoint()->GetStepStatus() == fGeomBoundary;
  }
  bool IsTrackInside() const { return mode == StepMode::kNormal && !IsTrackExiting(); }
  bool IsTrackOut() const
  {
    if (mode == StepMode::kVertex) {
      return false;
    }
    return step->GetPostStepPoint()->GetStepStatus() == fWorldBoundary;
  }
  bool IsTrackStop() const
  {
    const G4TrackStatus status = track->GetTrackStatus();
    return status == fStopAndKill || status == fKillTrackAndSecondaries || status == fSuspend ||
           status == fPostponeToNextEvent;
  }
  bool IsTrackAlive() const
  {
    const G4TrackStatus status = track->GetTrackStatus();
    return status == fAlive || status == fStopButAlive;
  }

  double TrackCharge() const { return track->GetDynamicParticle()->GetDefinition()->GetPDGCharge() / kCharge; }
  int TrackPid() const
  {
    if (pdg == 50000050) {
      auto info = trackInfo(track);
      if (info && info->GetPDGEncoding()) {
        return info->GetPDGEncoding();
      }
    }
    return pdg;
  }

  // Energy deposit: only in normal steps. The optical photon detection case of
  // TG4StepManager::Edep needs an optical surface; install() checks that the
  // geometry has none.
  double Edep() const
  {
    if (mode == StepMode::kNormal) {
      return step->GetTotalEnergyDeposit() * kInverseEnergy;
    }
    return 0;
  }

  void TrackPosition(TLorentzVector& position) const
  {
    G4ThreeVector positionVector = track->GetPosition();
    positionVector *= 1. / (kLength);
    G4double time = track->GetGlobalTime();
    time /= kTime;
    position.SetX(positionVector.x());
    position.SetY(positionVector.y());
    position.SetZ(positionVector.z());
    position.SetT(time);
  }
  void TrackPosition(double& x, double& y, double& z) const
  {
    G4ThreeVector positionVector = track->GetPosition();
    positionVector *= 1. / (kLength);
    x = positionVector.x();
    y = positionVector.y();
    z = positionVector.z();
  }
  void TrackPosition(float& x, float& y, float& z) const
  {
    double dx, dy, dz;
    TrackPosition(dx, dy, dz);
    x = static_cast<float>(dx);
    y = static_cast<float>(dy);
    z = static_cast<float>(dz);
  }
  void TrackMomentum(TLorentzVector& momentum) const
  {
    G4ThreeVector momentumVector = track->GetMomentum();
    momentumVector *= 1. / (kEnergy);
    G4double energy = track->GetDynamicParticle()->GetTotalEnergy();
    energy /= kEnergy;
    momentum.SetPx(momentumVector.x());
    momentum.SetPy(momentumVector.y());
    momentum.SetPz(momentumVector.z());
    momentum.SetE(energy);
  }
  void TrackMomentum(double& px, double& py, double& pz, double& etot) const
  {
    G4ThreeVector momentumVector = track->GetMomentum();
    momentumVector *= 1. / (kEnergy);
    px = momentumVector.x();
    py = momentumVector.y();
    pz = momentumVector.z();
    etot = track->GetDynamicParticle()->GetTotalEnergy();
    etot /= kEnergy;
  }
  void TrackMomentum(float& px, float& py, float& pz, float& etot) const
  {
    double dpx, dpy, dpz, detot;
    TrackMomentum(dpx, dpy, dpz, detot);
    px = static_cast<float>(dpx);
    py = static_cast<float>(dpy);
    pz = static_cast<float>(dpz);
    etot = static_cast<float>(detot);
  }
  double TrackLength() const { return track->GetTrackLength() * kInverseLength; }
  double TrackStep() const
  {
    if (mode == StepMode::kNormal) {
      return step->GetStepLength() * kInverseLength;
    }
    return 0;
  }
  double Etot() const { return track->GetDynamicParticle()->GetTotalEnergy() * kInverseEnergy; }
  double TrackTime() const { return track->GetGlobalTime() * kInverseTime; }

  const G4VTouchable* touchable() const
  {
    return mode == StepMode::kBoundary ? track->GetNextTouchable() : track->GetTouchable();
  }
  G4VPhysicalVolume* volume() const
  {
    return mode == StepMode::kBoundary ? track->GetNextVolume() : track->GetVolume();
  }

  // VMC volume ID of a logical volume (TG4SDServices::GetVolumeID).
  static int volumeId(G4LogicalVolume* lv) { return TG4SDServices::Instance()->GetVolumeID(lv); }

  // Volume ID and copy number of the current volume and of the off-th mother,
  // as TG4StepManager::CurrentVolID and CurrentVolOffID with user geometry
  // "RootToGeant4": copy number offset 0, division offset 1, and the TGeo
  // assembly levels that VGM collapsed into one placement.
  static constexpr int kCopyNoOffset = 0;
  static constexpr int kDivisionCopyNoOffset = 1;

  int CurrentVolID(int& copyNo) const
  {
    G4VPhysicalVolume* pv = volume();
    copyNo = pv->GetCopyNo() + kCopyNoOffset;
    if (pv->IsParameterised() || pv->IsReplicated()) {
      copyNo = touchable()->GetReplicaNumber(0) + kCopyNoOffset + kDivisionCopyNoOffset;
    }
    return volumeId(pv->GetLogicalVolume());
  }

  int CurrentVolOffID(int off, int& copyNo) const
  {
    if (off == 0) {
      return CurrentVolID(copyNo);
    }
    const G4VTouchable* t = touchable();
    // TG4StepManager::GetOffLevel
    G4int remaining = off;
    G4bool crossedAssembly = false;
    auto services = TG4GeometryServices::Instance();
    for (G4int level = 0; level <= t->GetHistoryDepth(); ++level) {
      G4VPhysicalVolume* pv = t->GetVolume(level);
      if (pv == nullptr) {
        break;
      }
      const TG4AssemblyLevels& levels = services->GetAssemblyLevels(pv);
      const G4int nofLevels = levels.fNames.empty() ? 1 : G4int(levels.fNames.size());
      if (remaining < nofLevels) {
        if (nofLevels == 1 && !crossedAssembly) {
          break;
        }
        const G4int component = levels.fNames.empty() ? -1 : nofLevels - 1 - remaining;
        const G4int encoded = (component >= 0 && component < G4int(levels.fCopyNos.size())) ? levels.fCopyNos[component] : -1;
        copyNo = (encoded >= 0 ? encoded : pv->GetCopyNo()) + kCopyNoOffset;
        return volumeId(pv->GetLogicalVolume());
      }
      crossedAssembly = crossedAssembly || nofLevels > 1;
      remaining -= nofLevels;
    }
    // TG4StepManager::GetCurrentOffPhysicalVolume
    if (t->GetHistoryDepth() < off) {
      copyNo = 0;
      return 0;
    }
    G4VPhysicalVolume* mother = t->GetVolume(off);
    if (mother) {
      copyNo = mother->GetCopyNo() + kCopyNoOffset;
      if (mother->IsParameterised() || mother->IsReplicated()) {
        // TG4StepManager: the copy is the replica number of the touchable.
        copyNo = t->GetReplicaNumber(off) + kCopyNoOffset + kDivisionCopyNoOffset;
      }
      return volumeId(mother->GetLogicalVolume());
    }
    copyNo = 0;
    return 0;
  }
};

// The state that O2MCApplicationBase, FairMCApplication, TG4TrackManager and
// TG4TrackingAction keep per run, and the hooks they call.
class Engine
{
 public:
  o2::data::Stack* stack = nullptr;
  // The readout detectors, in the order of FairRunSim::AddModule.
  o2::emcal::Detector* emc = nullptr;
  o2::fv0::Detector* fv0 = nullptr;
  o2::dataformats::MCEventHeader* header = nullptr;
  FairPrimaryGenerator* generator = nullptr;
  FairSink* sink = nullptr;
  TRefArray detectors;

  // O2MCApplicationBase::Stepping parameters
  double tofmax = 0;
  bool stepFiltering = false;
  const o2::conf::SimCutParams* cuts = nullptr;
  bool filterOutNoHitEvents = false;

  // per event
  int stepCounter = 0;
  double longestTrackTime = 0;
  bool saveCurrentEvent = true;
  std::vector<int> primaryParticleIds;

  // The detector of each sensitive logical volume, by G4LogicalVolume::GetInstanceID()
  enum Owner : char { kNone = 0,
                      kEMC,
                      kFV0 };
  std::vector<char> sensitive;

  Owner ownerOf(const G4VPhysicalVolume* pv) const
  {
    const int id = pv->GetLogicalVolume()->GetInstanceID();
    return id >= 0 && id < int(sensitive.size()) ? Owner(sensitive[id]) : kNone;
  }

  // Calls f for each readout detector, in the order of FairRunSim::AddModule.
  template <typename F>
  void forEach(F&& f)
  {
    if (emc) {
      f(*emc);
    }
    if (fv0) {
      f(*fv0);
    }
  }

  int pdgOf(const G4ParticleDefinition* particle)
  {
    auto it = mPdg.find(particle);
    if (it != mPdg.end()) {
      return it->second;
    }
    const int pdg = TG4ParticlesManager::Instance()->GetPDGEncoding(const_cast<G4ParticleDefinition*>(particle));
    mPdg.emplace(particle, pdg);
    return pdg;
  }

  TMCProcess mcProcessOf(const G4VProcess* process)
  {
    auto it = mProcess.find(process);
    if (it != mProcess.end()) {
      return it->second;
    }
    const TMCProcess mc = TG4PhysicsManager::Instance()->GetMCProcess(process);
    mProcess.emplace(process, mc);
    return mc;
  }

  // O2MCApplicationBase::Stepping, then FairMCApplication::Stepping with EMCAL
  // and FV0 as the active detectors.
  void stepping(const StepView& v)
  {
    stepCounter++;

    const auto tof = v.TrackTime();
    if (tof > tofmax) {
      v.track->SetTrackStatus(fStopAndKill);
      return;
    }
    longestTrackTime = std::max((double)longestTrackTime, tof);

    if (stepFiltering) {
      float x, y, z;
      v.TrackPosition(x, y, z);
      auto outOfR = [x, y, this](float z) {
        if (std::abs(z) > cuts->tunnelZ) {
          if ((x * x + y * y) > cuts->maxRTrackingZDC * cuts->maxRTrackingZDC) {
            return true;
          }
        }
        return false;
      };
      if (z > cuts->ZmaxA ||
          -z > cuts->ZmaxC ||
          outOfR(z)) {
        v.track->SetTrackStatus(fStopAndKill);
        return;
      }
    }

    switch (ownerOf(v.volume())) {
      case kEMC:
        emc->processStep(v, StepView::volumeId(v.volume()->GetLogicalVolume()));
        break;
      case kFV0:
        fv0->processStep(v);
        break;
      case kNone:
        break;
    }
  }

  // O2MCApplicationBase::BeginEvent
  void beginEvent()
  {
    forEach([](auto& d) { d.BeginEvent(); });
    stack->setMCEventStats(&header->getMCEventStats());
    stepCounter = 0;
    longestTrackTime = 0;
  }

  // O2MCApplicationBase::FinishEvent and FairMCApplication::FinishEvent
  void finishEvent()
  {
    LOG(info) << "This event/chunk did " << stepCounter << " steps";
    LOG(info) << "Longest track time is " << longestTrackTime;
    header->getMCEventStats().setNSteps(stepCounter);
    header->setDetId2HitBitLUT(o2::base::Detector::getDetId2HitBitIndex());
    stack->updateEventStats();
    if (filterOutNoHitEvents && header->getMCEventStats().getNHits() == 0) {
      LOG(info) << "Discarding current event due to no hits";
      saveCurrentEvent = false;
    }

    stack->FillTrackArray();
    stack->UpdateTrackIndex(&detectors);
    forEach([](auto& d) { d.FinishEvent(); });
    if (saveCurrentEvent) {
      sink->Fill();
    } else {
      saveCurrentEvent = true;
    }
    forEach([](auto& d) { d.EndOfEvent(); });
    stack->Reset();
  }

  void beginPrimary()
  {
    forEach([](auto& d) { d.BeginPrimary(); });
  }
  void preTrack()
  {
    forEach([](auto& d) { d.PreTrack(); });
  }
  void postTrack()
  {
    forEach([](auto& d) { d.PostTrack(); });
  }
  void finishPrimary()
  {
    forEach([](auto& d) { d.FinishPrimary(); });
    stack->FinishPrimary();
  }

 private:
  std::unordered_map<const G4ParticleDefinition*, int> mPdg;
  std::unordered_map<const G4VProcess*, TMCProcess> mProcess;
};

// TG4TrackingAction with TG4TrackManager, for track save control
// kSaveInPreTrack and no MC manager stack.
class TrackingAction : public G4UserTrackingAction
{
 public:
  explicit TrackingAction(Engine& e) : mEngine(e) {}

  int currentPdg = 0;

  void prepareNewEvent()
  {
    mCurrentTrackID = 0;
  }

  void finishPrimaryTrack()
  {
    if (mPrimaryTrackID > 0) {
      if (mDoFinishPrimary) {
        mEngine.finishPrimary();
        mDoFinishPrimary = false;
      }
    }
    mPrimaryTrackID = 0;
  }

  void PreUserTrackingAction(const G4Track* track) override
  {
    if (track->GetTrackID() == mCurrentTrackID) {
      return;
    }
    mCurrentTrackID = track->GetTrackID();
    currentPdg = mEngine.pdgOf(track->GetDefinition());

    const bool isFirstStep = (track->GetCurrentStepNumber() == 0);
    if (track->GetParentID() == 0 && isFirstStep) {
      finishPrimaryTrack();
    }

    // TG4TrackManager::SetTrackInformation
    TG4TrackInformation* info = trackInfo(track);
    if (!info) {
      info = new TG4TrackInformation();
      fpTrackingManager->SetUserTrackInformation(info);
    }
    if (info->GetTrackParticleID() < 0) {
      int trackIndex;
      if (track->GetParentID() == 0) {
        trackIndex = mEngine.primaryParticleIds[track->GetTrackID() - 1];
      } else {
        trackIndex = mEngine.stack->GetNtrack();
      }
      info->SetTrackParticleID(trackIndex);
    }

    if (isFirstStep) {
      bool save = false;
      if (track->GetParentID() == 0) {
        mPrimaryTrackID = track->GetTrackID();
        mEngine.stack->SetCurrentTrack(info->GetTrackParticleID());
        mEngine.beginPrimary();
        mDoFinishPrimary = true;
      } else {
        save = !info->IsUserTrack();
      }
      if (save) {
        trackToStack(track, info);
      }
    }

    mEngine.stack->SetCurrentTrack(info->GetTrackParticleID());

    if (isFirstStep) {
      mEngine.preTrack();
      if (track->GetTrackStatus() != fStopAndKill) {
        // TG4TrackingAction::UserProcessHits: the vertex call
        auto g4track = const_cast<G4Track*>(track);
        if (g4track->GetVolume()) {
          mEngine.stepping(StepView{StepMode::kVertex, nullptr, g4track, mEngine.stack, currentPdg});
        }
      }
    }
  }

  void PostUserTrackingAction(const G4Track* track) override
  {
    // TG4TrackManager::SetParentToTrackInformation
    const G4TrackVector* secondaries = fpTrackingManager->GetSteppingManager()->GetSecondary();
    if (secondaries) {
      for (G4int i = 0; i < G4int(secondaries->size()); i++) {
        G4Track* secondary = (*secondaries)[i];
        const G4int parentParticleID = trackInfo(track)->GetTrackParticleID();
        TG4TrackInformation* secInfo = trackInfo(secondary);
        if (!secInfo) {
          secInfo = new TG4TrackInformation(-1);
        }
        secInfo->SetParentParticleID(parentParticleID);
        secondary->SetUserInformation(secInfo);
      }
    }
    // TG4TrackManager::SetBackPDGLifetime
    TG4TrackInformation* info = trackInfo(track);
    if (info->GetPDGLifetime() > 0.0) {
      track->GetDynamicParticle()->GetDefinition()->SetPDGLifeTime(info->GetPDGLifetime());
    }
    if (track->GetTrackStatus() != fSuspend && !info->IsInterrupt()) {
      mEngine.postTrack();
    }
  }

 private:
  // TG4TrackManager::TrackToStack
  void trackToStack(const G4Track* track, TG4TrackInformation* info)
  {
    const G4int motherIndex = track->GetParentID() == 0 ? -1 : info->GetParentParticleID();
    const G4int pdg = currentPdg;
    G4ThreeVector momentum = track->GetMomentum();
    momentum *= 1. / (kEnergy);
    const G4double e = track->GetTotalEnergy() * kInverseEnergy;
    G4ThreeVector position = track->GetPosition();
    position *= 1. / (kLength);
    const G4double t = track->GetGlobalTime() * kInverseTime;
    const G4ThreeVector polarization = track->GetPolarization();
    TMCProcess mcProcess;
    const G4VProcess* creator = track->GetCreatorProcess();
    if (!creator) {
      mcProcess = kPPrimary;
    } else {
      mcProcess = mEngine.mcProcessOf(creator);
      if (mcProcess == kPEnergyLoss) {
        mcProcess = kPDeltaRay;
      }
    }
    int ntr;
    mEngine.stack->PushTrack(0, motherIndex, pdg, momentum.x(), momentum.y(), momentum.z(), e,
                             position.x(), position.y(), position.z(), t,
                             polarization.x(), polarization.y(), polarization.z(),
                             mcProcess, ntr, track->GetWeight(), 0);
    info->SetTrackParticleID(ntr);
  }

  Engine& mEngine;
  G4int mCurrentTrackID = 0;
  G4int mPrimaryTrackID = 0;
  bool mDoFinishPrimary = false;
};

// TG4SteppingAction with the sensitive detector calls of
// TG4SensitiveDetector folded in. Geant4 calls the sensitive detector of
// the pre-step volume just before the user stepping action, so the normal
// step call comes first here.
class SteppingAction : public G4UserSteppingAction
{
 public:
  SteppingAction(Engine& e, TrackingAction& tracking, int maxNofSteps, int loopVerboseLevel)
    : mEngine(e), mTracking(tracking), mMaxNofSteps(maxNofSteps), mLoopVerboseLevel(loopVerboseLevel)
  {
    mGammaGeneral = G4EmParameters::Instance()->GeneralProcessActive();
    mNeutronGeneral = G4HadronicParameters::Instance()->EnableNeutronGeneralProcess();
  }

  void UserSteppingAction(const G4Step* step) override
  {
    G4Track* track = step->GetTrack();

    // TG4SensitiveDetector::ProcessHits, for every volume
    if (step->GetControlFlag() != AvoidHitInvocation && step->GetPreStepPoint()->GetPhysicalVolume() != nullptr) {
      mEngine.stepping(StepView{StepMode::kNormal, step, track, mEngine.stack, mTracking.currentPdg});
    }

    processTrackIfGeneralProcess(step);
    processTrackIfLooping(step);
    // ProcessTrackIfOutOfRegion: TrackingRmax and TrackingZmax are DBL_MAX.

    // TG4SteppingAction::ProcessTrackOnBoundary
    if (step->GetPostStepPoint()->GetStepStatus() == fGeomBoundary) {
      if (track->GetNextVolume() != nullptr && track->GetTrackStatus() == fAlive) {
        mEngine.stepping(StepView{StepMode::kBoundary, step, track, mEngine.stack, mTracking.currentPdg});
      }
    }
  }

 private:
  static constexpr int kMaxNofLoopSteps = 5;

  void processTrackIfGeneralProcess(const G4Step* step)
  {
    if ((!mGammaGeneral) && (!mNeutronGeneral)) {
      return;
    }
    auto particle = step->GetTrack()->GetParticleDefinition();
    auto nofSecondaries = step->GetNumberOfSecondariesInCurrentStep();
    if (((particle == G4Gamma::GammaDefinition() && mGammaGeneral) ||
         (particle == G4Neutron::NeutronDefinition() && mNeutronGeneral)) &&
        nofSecondaries > 0) {
      const G4VProcess* limiterProcess = step->GetPostStepPoint()->GetProcessDefinedStep();
      auto secondaries = step->GetSecondary();
      auto nofAllSecondaries = secondaries->size();
      for (auto it = nofAllSecondaries - nofSecondaries; it < nofAllSecondaries; ++it) {
        auto secTrack = (*secondaries)[it];
        if (secTrack->GetCreatorProcess() != limiterProcess) {
          secTrack->SetCreatorProcess(limiterProcess);
        }
      }
    }
  }

  void processTrackIfLooping(const G4Step* step)
  {
    G4Track* track = step->GetTrack();
    G4int stepNumber = track->GetCurrentStepNumber();
    if (mLoopStepCounter) {
      if (stepNumber == 1) {
        fpSteppingManager->SetVerboseLevel(mStandardVerboseLevel);
        mLoopStepCounter = 0;
      } else {
        mLoopStepCounter++;
        if (mLoopStepCounter == kMaxNofLoopSteps) {
          track->SetTrackStatus(fStopAndKill);
          fpSteppingManager->SetVerboseLevel(mStandardVerboseLevel);
          mLoopStepCounter = 0;
        }
      }
    } else if (stepNumber > mMaxNofSteps) {
      if (mLoopVerboseLevel > 0) {
        G4cout << "*** Particle reached max step number (" << mMaxNofSteps << "). ***" << G4endl;
      }
      if (mStandardVerboseLevel < 0) {
        mStandardVerboseLevel = fpSteppingManager->GetverboseLevel();
      }
      fpSteppingManager->SetVerboseLevel(mLoopVerboseLevel);
      mLoopStepCounter++;
    }
  }

  Engine& mEngine;
  TrackingAction& mTracking;
  G4int mMaxNofSteps;
  G4int mStandardVerboseLevel = -1;
  G4int mLoopVerboseLevel;
  G4int mLoopStepCounter = 0;
  bool mGammaGeneral = false;
  bool mNeutronGeneral = false;
};

// TG4SpecialStackingAction
class StackingAction : public G4UserStackingAction
{
 public:
  StackingAction(bool waitPrimary, bool skipNeutrino) : mWaitPrimary(waitPrimary), mSkipNeutrino(skipNeutrino) {}

  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* track) override
  {
    if (mWaitPrimary && mStage == 0) {
      return fPostpone;
    }
    if (mSkipNeutrino) {
      const G4int pdg = track->GetDefinition()->GetPDGEncoding();
      if (pdg == 12 || pdg == -12 || pdg == 14 || pdg == -14 || pdg == 16 || pdg == -16) {
        return fKill;
      }
    }
    return fUrgent;
  }

  void NewStage() override
  {
    mStage++;
    if (mWaitPrimary && stackManager->GetNUrgentTrack() == 0 && stackManager->GetNPostponedTrack() != 0) {
      stackManager->TransferOneStackedTrack(fPostpone, fUrgent);
    }
  }

  void PrepareNewEvent() override { mStage = 0; }

 private:
  bool mWaitPrimary;
  bool mSkipNeutrino;
  int mStage = 0;
};

// TG4PrimaryGeneratorAction without the MC manager stack
class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
 public:
  explicit PrimaryGeneratorAction(Engine& e) : mEngine(e) {}

  void GeneratePrimaries(G4Event* event) override
  {
    mEngine.beginEvent();
    mEngine.primaryParticleIds.clear();
    if (!mEngine.generator->GenerateEvent(mEngine.stack)) {
      LOG(fatal) << "flatsim native: the primary generator failed";
    }
    transformPrimaries(event);
  }

 private:
  void transformPrimaries(G4Event* event)
  {
    auto table = G4ParticleTable::GetParticleTable();
    const G4int nofParticles = mEngine.stack->GetNtrack();
    G4PrimaryVertex* previousVertex = nullptr;
    for (G4int i = 0; i < nofParticles; i++) {
      TParticle* particle = mEngine.stack->PopPrimaryForTracking(i);
      if (!particle) {
        continue;
      }
      mEngine.primaryParticleIds.push_back(i);
      // TG4ParticlesManager::GetParticleDefinition, for particles with a PDG code
      G4ParticleDefinition* definition = nullptr;
      if (particle->GetPdgCode() != 0) {
        definition = table->FindParticle(particle->GetPdgCode());
      }
      if (!definition) {
        definition = TG4ParticlesManager::Instance()->GetParticleDefinition(particle, false);
      }
      if (!definition) {
        LOG(fatal) << "flatsim native: no Geant4 particle for PDG " << particle->GetPdgCode();
      }
      G4ThreeVector position(particle->Vx() * kLength, particle->Vy() * kLength, particle->Vz() * kLength);
      G4double time = particle->T() * kTime;
      G4ThreeVector momentum(particle->Px() * kEnergy, particle->Py() * kEnergy, particle->Pz() * kEnergy);
      G4double energy = particle->Energy() * kEnergy;
      G4double charge = definition->GetPDGCharge();
      if (G4IonTable::IsIon(definition) && definition->GetParticleName() != "proton") {
        LOG(fatal) << "flatsim native: ion primaries are not supported";
      }
      G4double weight = particle->GetWeight();
      TVector3 polarization;
      particle->GetPolarisation(polarization);
      G4ThreeVector g4Polarization(polarization.X(), polarization.Y(), polarization.Z());

      // TG4PrimaryGeneratorAction::AddParticleToVertex
      auto primary = new G4PrimaryParticle(definition, momentum.x(), momentum.y(), momentum.z(), energy);
      primary->SetCharge(charge);
      primary->SetWeight(weight);
      primary->SetPolarization(g4Polarization);
      auto vertex = previousVertex;
      if (previousVertex == nullptr || previousVertex->GetPosition() != position || time != previousVertex->GetT0()) {
        vertex = new G4PrimaryVertex(position, time);
        event->AddPrimaryVertex(vertex);
      }
      vertex->SetPrimary(primary);
      previousVertex = vertex;
    }
  }

  Engine& mEngine;
};

// TG4EventAction
class EventAction : public G4UserEventAction
{
 public:
  EventAction(Engine& e, TrackingAction& tracking) : mEngine(e), mTracking(tracking) {}

  void BeginOfEventAction(const G4Event*) override
  {
    mTracking.prepareNewEvent();
    if (mEngine.stack->GetNtrack() == 0) {
      LOG(fatal) << "flatsim native: events without primaries on the stack are not supported";
    }
  }

  void EndOfEventAction(const G4Event*) override
  {
    mTracking.finishPrimaryTrack();
    mEngine.finishEvent();
  }

 private:
  Engine& mEngine;
  TrackingAction& mTracking;
};

// TG4CachedMagneticField on the O2 field map, without the TVirtualMagField
// call. The cache starts at the origin with a zero field, as there.
class CachedField : public G4MagneticField
{
 public:
  CachedField(o2::field::MagneticField* field, double constDistance)
    : mField(field), mConstDistanceSquare(constDistance * constDistance) {}

  void GetFieldValue(const G4double point[3], G4double* bfield) const override
  {
    G4ThreeVector newLocation(point[0], point[1], point[2]);
    G4double distSq = (newLocation - mLastLocation).mag2();
    if (distSq < mConstDistanceSquare) {
      bfield[0] = mLastValue.x();
      bfield[1] = mLastValue.y();
      bfield[2] = mLastValue.z();
      return;
    }
    const G4double g3point[3] = {point[0] * kInverseLength, point[1] * kInverseLength, point[2] * kInverseLength};
    evaluate(mField, g3point, bfield);
    for (G4int i = 0; i < 3; i++) {
      bfield[i] = bfield[i] * kField;
    }
    mLastLocation = newLocation;
    mLastValue = G4ThreeVector(bfield[0], bfield[1], bfield[2]);
  }

 private:
  // Out of line, so that the compiler cannot fuse the unit conversions
  // around the call with the field map arithmetic (FMA contraction would
  // change the last bit of the field and so the trajectories).
  [[gnu::noinline]] static void evaluate(o2::field::MagneticField* field, const G4double* point, G4double* b)
  {
    field->o2::field::MagneticField::Field(point, b);
  }

  o2::field::MagneticField* mField;
  G4double mConstDistanceSquare;
  mutable G4ThreeVector mLastLocation;
  mutable G4ThreeVector mLastValue;
};

// Replace the field objects that geant4_vmc made from the O2 field. Returns
// the number of field managers changed.
inline int installField(o2::field::MagneticField* o2field, double constDistance)
{
  std::unordered_map<const G4Field*, G4MagneticField*> replaced;
  std::unordered_set<G4FieldManager*> managers;
  managers.insert(G4TransportationManager::GetTransportationManager()->GetFieldManager());
  for (auto lv : *G4LogicalVolumeStore::GetInstance()) {
    if (lv->GetFieldManager()) {
      managers.insert(lv->GetFieldManager());
    }
  }
  int changed = 0;
  for (auto fm : managers) {
    auto old = fm->GetDetectorField();
    if (!old) {
      continue;
    }
    auto tg4field = dynamic_cast<const TG4CachedMagneticField*>(old);
    if (!tg4field) {
      throw std::runtime_error("flatsim native: field manager with a field that is not TG4CachedMagneticField");
    }
    // The replacement starts with an empty cache; the counts show that the
    // old field had none either (no calls before the first event).
    tg4field->PrintStatistics();
    auto& field = replaced[old];
    if (!field) {
      field = new CachedField(o2field, constDistance);
    }
    auto equation = fm->GetChordFinder()->GetIntegrationDriver()->GetEquationOfMotion();
    if (equation->GetFieldObj() != old) {
      throw std::runtime_error("flatsim native: equation of motion with another field object");
    }
    equation->SetFieldObj(field);
    fm->SetDetectorField(field);
    ++changed;
  }
  return changed;
}

// Debug aid: wraps a stepping action and writes every step in full
// precision to the file named by FLATSIM_TRACE, so that two runs can be
// compared step by step.
class TraceStepping : public G4UserSteppingAction
{
 public:
  TraceStepping(G4UserSteppingAction* inner, const char* path) : mInner(inner), mOut(std::fopen(path, "w")) {}
  void SetSteppingManagerPointer(G4SteppingManager* m) override
  {
    G4UserSteppingAction::SetSteppingManagerPointer(m);
    mInner->SetSteppingManagerPointer(m);
  }
  void UserSteppingAction(const G4Step* step) override
  {
    mInner->UserSteppingAction(step);
    auto t = step->GetTrack();
    auto p = step->GetPostStepPoint();
    auto proc = p->GetProcessDefinedStep();
    auto nv = t->GetNextVolume();
    auto ev = G4EventManager::GetEventManager()->GetConstCurrentEvent();
    std::fprintf(mOut, "%d %d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d %s %s %d\n",
                 ev ? ev->GetEventID() : -1, t->GetTrackID(), t->GetCurrentStepNumber(),
                 p->GetPosition().x(), p->GetPosition().y(), p->GetPosition().z(),
                 p->GetMomentum().x(), p->GetMomentum().y(), p->GetMomentum().z(),
                 step->GetTotalEnergyDeposit(), step->GetStepLength(), int(p->GetStepStatus()),
                 proc ? proc->GetProcessName().c_str() : "-", nv ? nv->GetName().c_str() : "-", int(t->GetTrackStatus()));
  }

 private:
  G4UserSteppingAction* mInner;
  std::FILE* mOut;
};

struct Installation {
  Engine engine;
  TrackingAction* tracking = nullptr;
};

// Call after FairRunSim::Init and before FairRunSim::Run.
inline Installation* install(FairRunSim* run, o2::emcal::Detector* emc, o2::fv0::Detector* fv0,
                             FairPrimaryGenerator* generator)
{
  auto inst = new Installation();
  // FLATSIM_NATIVE_OFF: keep the geant4_vmc actions (with FLATSIM_TRACE, traced).
  if (std::getenv("FLATSIM_NATIVE_OFF")) {
    if (auto path = std::getenv("FLATSIM_TRACE")) {
      auto rm = G4RunManager::GetRunManager();
      rm->SetUserAction(new TraceStepping(const_cast<G4UserSteppingAction*>(rm->GetUserSteppingAction()), path));
    }
    return inst;
  }
  auto& e = inst->engine;
  e.stack = static_cast<o2::data::Stack*>(TVirtualMC::GetMC()->GetStack());
  e.emc = emc;
  e.fv0 = fv0;
  e.header = static_cast<o2::dataformats::MCEventHeader*>(run->GetMCEventHeader());
  e.generator = generator;
  e.sink = FairRootManager::Instance()->GetSink();
  e.forEach([&](auto& d) { e.detectors.Add(&d); });
  e.tofmax = o2::GlobalProcessCutSimParam::Instance().TOFMAX;
  e.cuts = &o2::conf::SimCutParams::Instance();
  e.stepFiltering = e.cuts->stepFiltering;
  e.filterOutNoHitEvents = o2::conf::SimConfig::Instance().isFilterOutNoHitEvents();

  // The features that this file does not copy must be off.
  auto fail = [](const char* what) { throw std::runtime_error(std::string("flatsim native: not supported: ") + what); };
  if (!e.stack || !e.header || !e.generator || !e.sink || (!emc && !fv0)) {
    fail("missing stack, header, generator, sink or detector");
  }
  if (G4LogicalBorderSurface::GetNumberOfBorderSurfaces() || G4LogicalSkinSurface::GetNumberOfSkinSurfaces()) {
    fail("optical surfaces (light detection in TG4StepManager::Edep)");
  }
  if (TVirtualMC::GetMC()->GetManagerStack()) {
    fail("MC manager stack");
  }
  if (e.cuts->trackSeed || !e.cuts->stepFilteringMacro.empty() || e.cuts->stepTrackRefHook) {
    fail("SimCutParams trackSeed, stepFilteringMacro or stepTrackRefHook");
  }
  auto tg4stepping = TG4SteppingAction::Instance();
  if (tg4stepping->GetIsPairCut() || tg4stepping->GetCollectTracks()) {
    fail("pair cut or track collection");
  }
  auto tg4tracks = TG4TrackManager::Instance();
  if (tg4tracks->GetTrackSaveControl() != kSaveInPreTrack || tg4tracks->GetSaveDynamicCharge()) {
    fail("track save control other than kSaveInPreTrack, or dynamic charge");
  }
  if (TG4StackPopper::Instance() || TG4StepManager::Instance()->GetLimitsModifiedOnFly()) {
    fail("stack popper or special controls");
  }
  auto rm = G4RunManager::GetRunManager();
  auto tg4stacking = dynamic_cast<const TG4SpecialStackingAction*>(rm->GetUserStackingAction());
  if (!tg4stacking) {
    fail("stacking action other than TG4SpecialStackingAction");
  }

  // Sensitive volumes and their detectors, by name, as FairModule registers
  // them. FairMCApplication::Stepping finds them by the VMC volume ID, which
  // geant4_vmc derives from the name.
  std::unordered_map<std::string, Engine::Owner> owners;
  for (auto obj : *FairModule::svList) {
    auto fv = static_cast<FairVolume*>(obj);
    const FairDetector* d = fv->GetDetector();
    if (d && d == emc) {
      owners[fv->GetName()] = Engine::kEMC;
    } else if (d && d == fv0) {
      owners[fv->GetName()] = Engine::kFV0;
    } else {
      fail((std::string("sensitive volume of another detector: ") + fv->GetName()).c_str());
    }
  }
  int nsens[3] = {0, 0, 0};
  for (auto lv : *G4LogicalVolumeStore::GetInstance()) {
    const int id = lv->GetInstanceID();
    if (id >= int(e.sensitive.size())) {
      e.sensitive.resize(id + 1, Engine::kNone);
    }
    // TG4SDServices maps volume IDs by the user volume name, without the
    // suffix of the reflected copies that the conversion to Geant4 creates.
    auto it = owners.find(TG4GeometryServices::Instance()->UserVolumeName(lv).data());
    if (it != owners.end()) {
      e.sensitive[id] = it->second;
      ++nsens[it->second];
    }
    if (!lv->GetSensitiveDetector()) {
      LOG(info) << "flatsim native: logical volume without sensitive detector: " << lv->GetName();
    }
    // Geant4 calls no sensitive detector; SteppingAction does the work.
    lv->SetSensitiveDetector(nullptr);
  }

  auto o2field = dynamic_cast<o2::field::MagneticField*>(run->GetField());
  if (!o2field) {
    fail("field other than o2::field::MagneticField");
  }
  const int nfield = std::getenv("FLATSIM_NATIVE_TG4FIELD") ? 0 : installField(o2field, 1. * CLHEP::mm);

  inst->tracking = new TrackingAction(e);
  rm->SetUserAction(new PrimaryGeneratorAction(e));
  rm->SetUserAction(new EventAction(e, *inst->tracking));
  rm->SetUserAction(inst->tracking);
  G4UserSteppingAction* stepping = new SteppingAction(e, *inst->tracking, tg4stepping->GetMaxNofSteps(), tg4stepping->GetLoopVerboseLevel());
  if (auto path = std::getenv("FLATSIM_TRACE")) {
    stepping = new TraceStepping(stepping, path);
  }
  rm->SetUserAction(stepping);
  rm->SetUserAction(new StackingAction(tg4stacking->GetWaitPrimary(), tg4stacking->GetSkipNeutrino()));

  LOG(info) << "flatsim native: Geant4 user actions installed; sensitive logical volumes: " << nsens[Engine::kEMC]
            << " EMC, " << nsens[Engine::kFV0] << " FV0; "
            << nfield << " field managers";
  return inst;
}

} // namespace flatsim::native
