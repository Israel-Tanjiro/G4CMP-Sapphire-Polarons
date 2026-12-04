/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/src/G4CMPPolaronImpurityScattering.cc
/// \brief Elastic neutral-impurity scattering of electron polarons
///        (constant mean free path, isotropic redraw at fixed |p|).
//
// 20261204  I. Hernandez -- New process.

#include "G4CMPPolaronImpurityScattering.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPUtils.hh"
#include "G4RandomDirection.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VParticleChange.hh"
#include <cfloat>


G4CMPPolaronImpurityScattering::
G4CMPPolaronImpurityScattering(const G4String& name)
  : G4CMPVDriftProcess(name, fPolaronImpurityScattering), nScatters(0) {;}

G4bool G4CMPPolaronImpurityScattering::
IsApplicable(const G4ParticleDefinition& aPD) {
  return G4CMP::IsElectronPolaron(&aPD);
}

G4double G4CMPPolaronImpurityScattering::
GetMeanFreePath(const G4Track&, G4double, G4ForceCondition* cond) {
  *cond = NotForced;
  return G4CMPConfigManager::GetPolaronImpurityMFP();
}

G4double G4CMPPolaronImpurityScattering::
PostStepGetPhysicalInteractionLength(const G4Track& track,
				     G4double previousStepSize,
				     G4ForceCondition* condition) {
  if (G4CMPConfigManager::GetPolaronImpurityMFP() >= DBL_MAX) {
    *condition = NotForced;
    return DBL_MAX;			// Off: no random number drawn
  }
  return G4CMPVDriftProcess::PostStepGetPhysicalInteractionLength(track,
						previousStepSize, condition);
}

G4VParticleChange* G4CMPPolaronImpurityScattering::
PostStepDoIt(const G4Track& aTrack, const G4Step& aStep) {
  aParticleChange.Initialize(aTrack);

  // Not at a volume boundary; nothing at zero momentum
  if (aStep.GetPostStepPoint()->GetStepStatus() == fGeomBoundary ||
      aTrack.GetKineticEnergy() <= 0.) {
    ClearNumberOfInteractionLengthLeft();
    return &aParticleChange;
  }

  // Isotropic band: same |p|, same kinetic energy, new direction
  aParticleChange.ProposeMomentumDirection(G4RandomDirection());
  nScatters++;

  if (verboseLevel > 1) {
    G4cout << GetProcessName() << ": e-polaron scattered at "
	   << aTrack.GetPosition()/um << " um, Ekin "
	   << aTrack.GetKineticEnergy()/eV << " eV" << G4endl;
  }

  ClearNumberOfInteractionLengthLeft();
  return &aParticleChange;
}
