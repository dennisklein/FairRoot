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
/// \brief EMCAL step processing, as a template on the step source (flatsim T7).
///
/// Detector::ProcessHits calls it with the TVirtualMC instance and the VMC
/// volume ID of the FairVolume. The native Geant4 stepping of flatsim calls
/// it with a step view that answers the same queries directly from the
/// G4Step, without virtual calls. The debug messages that print the volume
/// path and the volume names are not in the template.

#ifndef ALICEO2_EMCAL_DETECTORSTEP_H_
#define ALICEO2_EMCAL_DETECTORSTEP_H_

#include "EMCALSimulation/Detector.h"
#include "EMCALBase/Geometry.h"
#include "DetectorsBase/Stack.h"
#include "SimulationDataFormat/TrackReference.h"
#include <fairlogger/Logger.h>
#include <cfloat>

namespace o2::emcal
{

template <typename MC>
bool Detector::processStep(const MC& mc, int volumeId)
{
  int track = mc.GetStack()->GetCurrentTrackNumber(),
      directparent = mc.GetStack()->GetCurrentParentTrackNumber();
  if (track != mCurrentTrack) {
    LOG(debug4) << "Doing new track " << track << " current (" << mCurrentTrack << "), direct parent (" << directparent << ")" << std::endl;
    // new current track - check parentage
    auto hasSuperParent = mSuperParentsIndices.find(directparent);
    if (hasSuperParent != mSuperParentsIndices.end()) {
      // same superparent as direct parent
      mCurrentParentID = hasSuperParent->second;
      mSuperParentsIndices[track] = hasSuperParent->second;
      auto superparent = mSuperParents.find(mCurrentParentID);
      if (superparent != mSuperParents.end()) {
        mCurrentSuperparent = &(superparent->second);
      } else {
        LOG(error) << "Attention: No superparent object found (parent " << mCurrentParentID << ")";
        mCurrentSuperparent = nullptr;
      }
      LOG(debug4) << "Found superparent " << mCurrentParentID << std::endl;
    } else {
      // start of new chain
      // for new incoming tracks the super parent index is equal to the track ID (for recursion)
      mSuperParentsIndices[track] = track;
      mCurrentSuperparent = AddSuperparent(track, mc.TrackPid(), mc.Etot());
      mCurrentParentID = track;
    }
    mCurrentTrack = track;
  }
  if (volumeId == mVolumeIDScintillator) {
    // TODO Implement handling of parents and primary particle
    Double_t eloss = mc.Edep();
    if (eloss < DBL_EPSILON) {
      return false; // only process hits which actually deposit some energy in the EMCAL
    }
    Geometry* geom = GetGeometry();
    // Obtain detector ID
    // This is not equal to the volume ID of the fair volume
    // EMCAL geometry implementation in VMC works with a copy of the volume and placing it n-times into the mother volume
    // via translation / rotation, so the copy index is the index of a tower / module / supermodule node within a mother
    // volume Additional care needs to be taken for the supermodule index: The copy is connected to a certain supermodule
    // type, which differs for various parts of the detector
    Int_t copyEta, copyPhi, copyMod, copySmod;
    mc.CurrentVolID(copyEta);       // Tower in module - x-direction
    mc.CurrentVolOffID(1, copyPhi); // Tower in module - y-direction
    mc.CurrentVolOffID(3, copyMod); // Module in supermodule
    auto smvolID = mc.CurrentVolOffID(
      4, copySmod); // Supermodule in EMCAL - attention, with respect to a given supermodule type (offsets needed)
    int offset(0);
    auto typeFromVolID = mSMVolumeID.find(smvolID);
    if (typeFromVolID == mSMVolumeID.end()) {
      LOG(error) << "No supermodule with volume ID " << smvolID << " found";
      return false;
    }
    auto supermoduletype = typeFromVolID->second;
    switch (supermoduletype) {
      case EMCAL_STANDARD:
        break;
      case EMCAL_THIRD:
        offset = 10;
        break;
      case DCAL_STANDARD:
        offset = 12;
        break;
      case DCAL_EXT:
        offset = 18;
        break;
      default:
        break;
    }

    LOG(debug3) << "Supermodule copy " << copySmod << ", module copy " << copyMod << ", y-dir " << copyPhi << ", x-dir "
                << copyEta << ", supermodule ID " << copySmod + offset - 1;

    // porting from aliroot: circumvention of the index problem. GetAbsCellID cannot be used
    // Int_t detID = geom->GetAbsCellId(offset + copySmod - 1, copyMod - 1, copyPhi - 1, copyEta - 1);
    //
    // Swap A side in Phi and C side in Eta due to wrong indexing.
    //
    Int_t smNumber = offset + copySmod - 1, smTypeID = 1;
    auto [iphi, ieta] = geom->GetCellPhiEtaIndexInSModule(smNumber, copyMod - 1, copyPhi - 1, copyEta - 1);
    // iphi = std::get<0>(posetaphi);
    // ieta = std::get<1>(posetaphi);
    if (smNumber % 2 == 0) {
      if (supermoduletype == DCAL_STANDARD) {
        smTypeID = 3; // DCal supermodule. previous design/idea
      } else {
        smTypeID = 2;
      }
      ieta = ((geom->GetCentersOfCellsEtaDir()).size() * 2 / smTypeID - 1) - ieta; // 47/31-ieta, revert the ordering on A side in order to keep convention.
    } else {
      if (supermoduletype == EMCAL_HALF) {
        smTypeID = 2; // half supermodule. previous design/idea
      }
      if (supermoduletype == EMCAL_THIRD) {
        smTypeID = 3; // one third (installed in 2012) supermodule
      }
      if (supermoduletype == DCAL_EXT) {
        smTypeID = 3; // one third (installed in 2012) supermodule
      }
      iphi = ((geom->GetCentersOfCellsPhiDir()).size() / smTypeID - 1) - iphi; // 23/7-iphi, revert the ordering on C side in order to keep convention.
    }

    // Once we know the indexes, calculate the absolute ID
    Int_t detID = geom->GetAbsCellIdFromCellIndexes(smNumber, iphi, ieta);

    // In case of new parent track create new track reference
    auto o2stack = static_cast<o2::data::Stack*>(mc.GetStack());
    if (!mCurrentSuperparent->mHasTrackReference) {
      float x, y, z, px, py, pz, e;
      mc.TrackPosition(x, y, z);
      mc.TrackMomentum(px, py, pz, e);
      o2::TrackReference trackref(x, y, z, px, py, pz, mc.TrackLength(), mc.TrackTime(), mCurrentParentID, GetDetId());
      o2stack->addTrackReference(trackref);
      mCurrentSuperparent->mHasTrackReference = true;
    }

    Double_t lightyield(eloss);
    if (mc.TrackCharge()) {
      lightyield = CalculateLightYield(eloss, mc.TrackStep(), mc.TrackCharge());
    }
    lightyield *= geom->GetSampling();

    auto currenthit = FindHit(detID, mCurrentParentID);
    if (!currenthit) {
      // Condition for new hit:
      // - Processing different partent track (parent track must be produced outside EMCAL)
      // - Inside different cell
      // - First track of the event
      Float_t posX, posY, posZ, momX, momY, momZ, energy;
      mc.TrackPosition(posX, posY, posZ);
      mc.TrackMomentum(momX, momY, momZ, energy);
      Double_t time = mc.TrackTime() * 1e9; // time in ns
      LOG(debug3) << "Adding new hit for parent " << mCurrentParentID << " and cell " << detID << std::endl;

      /// check handling of primary particles
      AddHit(mCurrentParentID, mCurrentPrimaryID, mCurrentSuperparent->mEnergy, detID, math_utils::Point3D<float>(posX, posY, posZ),
             math_utils::Vector3D<float>(momX, momY, momZ), time, lightyield);
      o2stack->addHit(GetDetId());
    } else {
      LOG(debug3) << "Adding energy to the current hit" << std::endl;
      currenthit->SetEnergyLoss(currenthit->GetEnergyLoss() + lightyield);
      o2stack->modifiesHit(GetDetId());
    }
  }

  return true;
}

} // namespace o2::emcal

#endif
