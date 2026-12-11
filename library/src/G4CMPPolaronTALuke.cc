/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/src/G4CMPPolaronTALuke.cc
/// \brief TA Luke emission by electron polarons (isotropic branch).
//
// 20261210  I. Hernandez -- New process.

#include "G4CMPPolaronTALuke.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPSecondaryUtils.hh"
#include "G4CMPUtils.hh"
#include "G4LatticePhysical.hh"
#include "G4PhononPolarization.hh"
#include "G4PhysicalConstants.hh"
#include "G4RandomDirection.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VParticleChange.hh"
#include "Randomize.hh"
#include <cfloat>
#include <cmath>


G4CMPPolaronTALuke::G4CMPPolaronTALuke(const G4String& name)
  : G4CMPVDriftProcess(name, fPolaronTALuke), nEmit(0) {;}

G4bool G4CMPPolaronTALuke::IsApplicable(const G4ParticleDefinition& aPD) {
  return G4CMP::IsElectronPolaron(&aPD);
}

G4bool G4CMPPolaronTALuke::Active() const {
  return (G4CMPConfigManager::PolaronTALuke() && theLattice &&
	  theLattice->GetElectronPolaronTAScatter() > 0. &&
	  theLattice->GetTransverseSoundSpeed() > 0.);
}

G4double G4CMPPolaronTALuke::SoundWaveNumber() const {
  const G4double vT = theLattice->GetTransverseSoundSpeed();
  const G4double gammaT = 1./std::sqrt(1.-vT*vT/c_squared);
  return gammaT * vT * GetElectronPolaronMass() / hbar_Planck;
}

G4double G4CMPPolaronTALuke::ThresholdEnergy() const {
  if (!theLattice) return 0.;
  const G4double x = theLattice->GetTransverseSoundSpeed();
  const G4double b2 = x*x/c_squared, sq = std::sqrt(1.-b2);
  return b2/(sq*(1.+sq)) * GetElectronPolaronMass() * c_squared;	// gamma - 1 without cancellation
}

G4double G4CMPPolaronTALuke::TARate(G4double kmag) const {
  if (!theLattice) return 0.;
  const G4double l0 = theLattice->GetElectronPolaronTAScatter();
  const G4double vT = theLattice->GetTransverseSoundSpeed();
  if (l0 <= 0. || vT <= 0.) return 0.;
  const G4double M = kmag / SoundWaveNumber();
  return (M > 1.) ? vT*(M-1.)*(M-1.)*(M-1.)/(3.*l0*M) : 0.;
}

G4double G4CMPPolaronTALuke::
GetMeanFreePath(const G4Track& track, G4double, G4ForceCondition* cond) {
  *cond = NotForced;
  const G4double kmag = GetLocalWaveVector(track).mag();
  const G4double rate = TARate(kmag);
  if (rate <= 0.) return DBL_MAX;
  return (hbar_Planck*kmag/GetElectronPolaronMass()) / rate;	// v / Gamma
}

G4double G4CMPPolaronTALuke::
PostStepGetPhysicalInteractionLength(const G4Track& track,
				     G4double previousStepSize,
				     G4ForceCondition* condition) {
  if (!G4CMPConfigManager::PolaronTALuke()) {	// Off: no random number
    *condition = NotForced;
    return DBL_MAX;
  }
  if (!Active()) {
    *condition = NotForced;
    return DBL_MAX;
  }
  return G4CMPVDriftProcess::PostStepGetPhysicalInteractionLength(track,
						previousStepSize, condition);
}

G4VParticleChange* G4CMPPolaronTALuke::PostStepDoIt(const G4Track& aTrack,
						    const G4Step& aStep) {
  InitializeParticleChange(GetValleyIndex(aTrack), aTrack);
  const G4StepPoint* post = aStep.GetPostStepPoint();

  if (post->GetStepStatus() == fGeomBoundary || !Active()) {
    ClearNumberOfInteractionLengthLeft();
    return &aParticleChange;
  }

  const G4ThreeVector ktrk = GetLocalWaveVector(aTrack);
  const G4double kmag = ktrk.mag();
  const G4double kT = SoundWaveNumber();
  if (kmag <= kT) {				// Fell below threshold
    ClearNumberOfInteractionLengthLeft();
    return &aParticleChange;
  }
  const G4ThreeVector kdir = ktrk.unit();
  const G4double Etrk = GetKineticEnergy(aTrack);
  const G4double vT = theLattice->GetTransverseSoundSpeed();

  // Phonon angle and wave number as G4CMPLukeScattering (polaron branch)
  G4double theta = 0., q = 0.;
  G4bool good = false;
  for (G4int i=0; i<1000 && !good; i++) {
    theta = MakePhononTheta(kmag, kT);
    q = 2.*(kmag*std::cos(theta) - kT);
    good = (theta <= std::acos(kT/kmag) && theta <= halfpi && q > 0.);
  }
  if (!good) {
    ClearNumberOfInteractionLengthLeft();
    return &aParticleChange;
  }
  const G4double phi = G4UniformRand()*twopi;
  G4ThreeVector qvec = q*kdir;
  qvec.rotate(kdir.orthogonal(), theta);
  qvec.rotate(kdir, phi);

  const G4double Ephonon = hbar_Planck * vT * q;
  const G4double Erecoil = Etrk - Ephonon;
  G4ThreeVector precoil = (ktrk - qvec) * hbarc;

  // Transverse phonon, fast or slow with equal probability
  const G4int pol = (G4UniformRand() < 0.5 ? G4PhononPolarization::TransFast
		     : G4PhononPolarization::TransSlow);
  const G4double weight =
    G4CMP::ChoosePhononWeight(G4CMPConfigManager::GetLukeSampling());
  G4Track* phonon = 0;
  if (weight > 0.) {
    phonon = G4CMP::CreatePhonon(aTrack, pol, GetGlobalDirection(qvec),
				 Ephonon, aTrack.GetGlobalTime(),
				 aTrack.GetPosition());
  }
  if (phonon) {
    phonon->SetWeight(aTrack.GetWeight() * weight);
    aParticleChange.SetSecondaryWeightByProcess(true);
    aParticleChange.SetNumberOfSecondaries(1);
    aParticleChange.AddSecondary(phonon);
  } else {
    aParticleChange.ProposeNonIonizingEnergyDeposit(Ephonon);
  }

  RotateToGlobalDirection(precoil);
  FillParticleChange(GetValleyIndex(aTrack), Erecoil, precoil);
  nEmit++;

  if (verboseLevel > 1) {
    G4cout << GetProcessName() << ": E " << Etrk/eV << " -> " << Erecoil/eV
	   << " eV, phonon " << Ephonon/eV << " eV (pol " << pol << ")"
	   << G4endl;
  }

  ClearNumberOfInteractionLengthLeft();
  return &aParticleChange;
}
