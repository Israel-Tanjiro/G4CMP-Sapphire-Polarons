/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/src/G4CMPPolaronTrapping.cc
/// \brief Electron-polaron trapping (subclass of G4CMPDriftTrappingProcess).
//
// 20261204  I. Hernandez -- New process.

#include "G4CMPPolaronTrapping.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPPolaronRecombination.hh"
#include "G4CMPUtils.hh"
#include "G4ProcessTable.hh"
#include "G4Track.hh"
#include "G4VParticleChange.hh"
#include <cfloat>


G4CMPPolaronTrapping::G4CMPPolaronTrapping(const G4String& name)
  : G4CMPDriftTrappingProcess(name), recomb(nullptr), recombLooked(false),
    nTrapped(0) {;}

G4bool G4CMPPolaronTrapping::IsApplicable(const G4ParticleDefinition& aPD) {
  return G4CMP::IsElectronPolaron(&aPD);
}

G4double G4CMPPolaronTrapping::GetMeanFreePath(const G4Track&, G4double,
					       G4ForceCondition* cond) {
  *cond = NotForced;
  return G4CMPConfigManager::GetPolaronTrappingMFP();
}

G4double G4CMPPolaronTrapping::
PostStepGetPhysicalInteractionLength(const G4Track& track,
				     G4double previousStepSize,
				     G4ForceCondition* condition) {
  if (G4CMPConfigManager::GetPolaronTrappingMFP() >= DBL_MAX) {
    *condition = NotForced;
    return DBL_MAX;			// Off: no random number drawn
  }
  return G4CMPDriftTrappingProcess::
    PostStepGetPhysicalInteractionLength(track, previousStepSize, condition);
}

G4VParticleChange*
G4CMPPolaronTrapping::PostStepDoIt(const G4Track& aTrack, const G4Step& aStep) {
  if (!recombLooked) {
    recomb = dynamic_cast<G4CMPPolaronRecombination*>(
      G4ProcessTable::GetProcessTable()->FindProcess("G4CMPPolaronRecombination",
						     aTrack.GetDefinition()));
    recombLooked = true;
  }
  if (recomb) recomb->FillKillInfo(aTrack);	// Before the registry changes

  const G4double Ekin = aTrack.GetKineticEnergy();
  G4CMPDriftTrappingProcess::PostStepDoIt(aTrack, aStep);	// Upstream action
  aParticleChange.ProposeNonIonizingEnergyDeposit(Ekin);
  aParticleChange.ProposeEnergy(0.);
  nTrapped++;
  return &aParticleChange;
}
