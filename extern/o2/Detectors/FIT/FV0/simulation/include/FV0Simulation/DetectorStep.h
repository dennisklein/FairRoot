// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file DetectorStep.h
/// \brief FV0 step processing, as a template on the step source (flatsim T7).
///
/// Detector::ProcessHits calls it with the TVirtualMC instance. The native
/// Geant4 stepping of flatsim calls it with a step view that answers the same
/// queries directly from the G4Step, without virtual calls.

#ifndef ALICEO2_FV0_DETECTORSTEP_H_
#define ALICEO2_FV0_DETECTORSTEP_H_

#include "FV0Simulation/Detector.h"
#include "DetectorsBase/Stack.h"
#include "SimulationDataFormat/TrackReference.h"
#include <TLorentzVector.h>

namespace o2::fv0
{

template <typename MC>
bool Detector::processStep(const MC& mc)
{
  if (mc.IsTrackEntering() && !mc.IsNewTrack() && mc.TrackCharge() != 0) { // one reference per charged particle, first entry from outside
    auto o2stack = static_cast<o2::data::Stack*>(mc.GetStack());
    if (o2stack->GetCurrentTrackNumber() != mTrackRefLastTrackID) {
      mTrackRefLastTrackID = o2stack->GetCurrentTrackNumber();
      o2stack->addTrackReference(o2::TrackReference(mc, GetDetId()));
    }
  }
  // Track only charged particles and photons
  bool isPhotonTrack = false;
  Int_t particlePdg = mc.TrackPid();
  if (particlePdg == 22) { // If particle is standard PDG photon
    isPhotonTrack = true;
  }
  if (!(isPhotonTrack || mc.TrackCharge())) {
    return false;
  }

  // Check track status to define when hit is started and when it is stopped
  bool startHit = false, stopHit = false;
  if ((mc.IsTrackEntering()) || (mc.IsTrackInside() && !mTrackData.mHitStarted)) {
    startHit = true;
  } else if ((mc.IsTrackExiting() || mc.IsTrackOut() || mc.IsTrackStop())) {
    stopHit = true;
  }

  // Increment energy loss at all steps except entrance
  if (!startHit) {
    mTrackData.mEnergyLoss += mc.Edep();
  }

  // Track is entering or created in the volume
  // Start registering new hit, defined as the combination of all the steps from a given particle
  if (startHit) {
    mTrackData.mHitStarted = true;
    mTrackData.mEnergyLoss = 0.;
    mc.TrackMomentum(mTrackData.mMomentumStart);
    mc.TrackPosition(mTrackData.mPositionStart);
  }

  // Track is exiting or stopped within the volume, finalize recording of this hit and save it
  if (stopHit) {
    TLorentzVector positionStop;
    mc.TrackPosition(positionStop);
    Int_t trackID = static_cast<o2::data::Stack*>(mc.GetStack())->GetCurrentTrackNumber();

    // Get unique ID of the detector cell (sensitive volume)
    Int_t cellId = Geometry::cellId(mc);

    math_utils::Point3D<float> posStart(mTrackData.mPositionStart.X(), mTrackData.mPositionStart.Y(), mTrackData.mPositionStart.Z());
    math_utils::Point3D<float> posStop(positionStop.X(), positionStop.Y(), positionStop.Z());
    math_utils::Vector3D<float> momStart(mTrackData.mMomentumStart.Px(), mTrackData.mMomentumStart.Py(), mTrackData.mMomentumStart.Pz());
    addHit(trackID, cellId, posStart, posStop, momStart,
           mTrackData.mMomentumStart.E(), positionStop.T(),
           mTrackData.mEnergyLoss, particlePdg);
  } else {
    return false; // do noting more
  }

  return true;
}

} // namespace o2::fv0

#endif
