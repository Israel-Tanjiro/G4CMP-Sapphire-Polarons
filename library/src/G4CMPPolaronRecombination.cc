/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/src/G4CMPPolaronRecombination.cc
/// \brief Capture of electron polarons by trapped holes, and the
///        bound-pair time limit.
//
// 20261202  I. Hernandez -- New process (recombination at trapped holes).
// 20261204  I. Hernandez -- Bound cascade (E_rel + U_pair < 0, tidal guard).

#include "G4CMPPolaronRecombination.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPCoulombField.hh"
#include "G4CMPEnergyPartition.hh"
#include "G4CMPProcessSubType.hh"
#include "G4CMPTrappedChargeRegistry.hh"
#include "G4CMPUtils.hh"
#include "G4ExceptionSeverity.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4ParticleDefinition.hh"
#include "G4PhysicalConstants.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UniformElectricField.hh"
#include "G4VProcess.hh"
#include "G4VTouchable.hh"
#include <cfloat>
#include <cmath>

namespace {
  // Capture when rho <= r_cap (1 + tol): steps approach the surface
  // geometrically along c (factor sqrt(eps_perp/eps_par) per step)
  const G4double CaptureTolerance = 1e-6;
}


G4CMPPolaronRecombination::G4CMPPolaronRecombination(const G4String& name)
  : G4CMPVDriftProcess(name, fPolaronRecombination),
    field(new G4CMPCoulombField(new G4UniformElectricField(G4ThreeVector()))),
    fieldVolume(nullptr), partitioner(new G4CMPEnergyPartition),
    trackDrift(0.), lastEU(0.), haveLastEU(false), lastRelease(0.),
    lastU(0.), lastStepNo(-1), lastOutcome(kNone), pendingBound(-1) {
  partitioner->UseDownsampling(false);		// Apply preset scaling factors
}

G4CMPPolaronRecombination::~G4CMPPolaronRecombination() {
  delete partitioner;
  delete field;
}

G4bool
G4CMPPolaronRecombination::IsApplicable(const G4ParticleDefinition& aPD) {
  return G4CMP::IsElectronPolaron(&aPD);
}

G4double G4CMPPolaronRecombination::GetMeanFreePath(const G4Track&, G4double,
						    G4ForceCondition* cond) {
  *cond = NotForced;
  return DBL_MAX;
}


// Per-track bookkeeping

void G4CMPPolaronRecombination::StartTracking(G4Track* track) {
  G4CMPVDriftProcess::StartTracking(track);
  trackDrift = 0.;
  haveLastEU = false;
  lastStepNo = -1;
  lastOutcome = kNone;
  pendingBound = -1;
}

void G4CMPPolaronRecombination::EndTracking() {
  counts.nTracks++;
  counts.sumDrift += trackDrift;
  counts.maxTrackDrift = std::max(counts.maxTrackDrift, trackDrift);

  if (verboseLevel > 0) {
    G4cout << GetProcessName() << ": track energy drift " << trackDrift/eV
	   << " eV" << G4endl;
  }
  G4CMPVDriftProcess::EndTracking();
}


// Potential helper: same cutoff, rho and potential as the force

void G4CMPPolaronRecombination::ConfigureField(const G4Track& track) const {
  const G4VPhysicalVolume* vol = track.GetVolume();
  if (vol == fieldVolume) return;

  const G4LatticePhysical* lat =
    G4LatticeManager::GetLatticeManager()->GetLattice(vol);
  const G4VTouchable* touch = track.GetTouchable();
  field->SetTransforms(G4AffineTransform(touch->GetRotation(),
					 touch->GetTranslation()));
  field->SetTrappedCharges(lat, vol, false);	// Helper only, never a force
  fieldVolume = vol;
}

G4double G4CMPPolaronRecombination::
PolaronPotentialEnergy(const G4ThreeVector& gpos, const G4VPhysicalVolume* vol,
		       const G4AffineTransform& localToGlobal) const {
  const G4LatticePhysical* lat =
    G4LatticeManager::GetLatticeManager()->GetLattice(vol);
  field->SetTransforms(localToGlobal);
  field->SetTrappedCharges(lat, vol, false);
  fieldVolume = vol;
  return -eplus * field->GetTrappedChargePotential(gpos);
}


// Nearest active positive charge in the same crystal, within the cutoff

G4int G4CMPPolaronRecombination::NearestHole(const G4ThreeVector& gpos,
					     const G4VPhysicalVolume* vol,
					     G4double& rho,
					     G4double& rmin) const {
  rho = rmin = DBL_MAX;
  const G4CMPTrappedChargeRegistry* reg = G4CMPTrappedChargeRegistry::Instance();
  if (reg->Size() == 0) return -1;

  nearBuf.clear();
  reg->FindNear(gpos, field->SearchRadius(), nearBuf, vol);

  G4int best = -1;
  for (size_t i: nearBuf) {
    const G4CMPTrappedCharge& q = reg->Get(i);
    if (q.charge <= 0.) continue;
    const G4double ri = field->Rho(gpos - q.position);
    if (ri < rho) { rho = ri; rmin = (gpos - q.position).mag(); best = i; }
  }
  return best;
}


// Energy drift on transport-only steps

void G4CMPPolaronRecombination::UpdateDrift(const G4Track& track) {
  const G4int stepNo = track.GetCurrentStepNumber();
  if (stepNo == lastStepNo) return;		// Already done for this step
  lastStepNo = stepNo;

  ConfigureField(track);
  const G4double EU = track.GetKineticEnergy()
    - eplus*field->GetTrappedChargePotential(track.GetPosition());

  // Steps defined by these processes change no kinetic energy directly
  G4bool transportOnly = false;
  const G4Step* step = track.GetStep();
  if (step && stepNo > 0) {
    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    const G4String pname = p ? p->GetProcessName() : "";
    transportOnly = (pname == "Transportation" ||
		     pname == "CoupledTransportation" ||
		     pname == "StepLimiter" || pname == "G4CMPTimeStepper" ||
		     pname == "G4CMPPolaronImpurityScattering" ||
		     pname == "G4CMPPolaronTrapping" ||
		     pname == GetProcessName());
  }

  if (haveLastEU && transportOnly) trackDrift += std::fabs(EU - lastEU);
  lastEU = EU;
  haveLastEU = true;
}


// Step limit: no random numbers

G4double G4CMPPolaronRecombination::
PostStepGetPhysicalInteractionLength(const G4Track& track, G4double,
				     G4ForceCondition* condition) {
  *condition = NotForced;
  pendingBound = -1;

  const G4LatticePhysical* lat =
    G4LatticeManager::GetLatticeManager()->GetLattice(track.GetVolume());
  if (!lat || !G4CMP::IsElectronPolaron(track)) return DBL_MAX;

  UpdateDrift(track);

  if (track.GetLocalTime() >= G4CMPConfigManager::GetPolaronMaxTime())
    return 0.;					// Bound-pair time limit

  const G4CMPTrappedChargeRegistry* reg = G4CMPTrappedChargeRegistry::Instance();
  if (reg->NumberActive() == 0) return DBL_MAX;

  ConfigureField(track);
  const G4ThreeVector& pos = track.GetPosition();
  const G4double rCap = field->GetCaptureRadius();

  // Nearest charge of either sign (0.1 rho rule) and nearest hole
  nearBuf.clear();
  reg->FindNear(pos, field->SearchRadius(), nearBuf, track.GetVolume());
  if (nearBuf.empty()) return DBL_MAX;

  G4double rAny = DBL_MAX, rhoHole = DBL_MAX, toCapture = DBL_MAX;
  G4int iHole = -1;
  for (size_t i: nearBuf) {
    const G4CMPTrappedCharge& q = reg->Get(i);
    const G4ThreeVector dr = pos - q.position;
    const G4double rho = field->Rho(dr);
    if (rho >= field->GetCutoff()) continue;
    rAny = std::min(rAny, dr.mag());
    if (q.charge > 0. && rho < rhoHole) {
      rhoHole = rho;
      iHole = i;
      toCapture = field->DistanceToCapture(dr);
    }
  }
  if (rAny >= DBL_MAX) return DBL_MAX;

  // On the capture surface (to 1e-6): capture now
  if (rCap > 0. && rhoHole <= rCap*(1.+CaptureTolerance)) return 0.;

  // Bound to the nearest hole (and not disturbed by the others): recombine
  if (iHole >= 0 && G4CMPConfigManager::PolaronBoundCascade() &&
      IsBoundPair(track.GetKineticEnergy(), pos, iHole)) {
    pendingBound = iHole;
    return 0.;
  }

  // Near charges at most 0.1 of the distance; do not step past the r_cap
  // surface by more than 0.01 r_cap (floor against grazing approaches)
  G4double limit = 0.1*rAny;

  // Energy accuracy: at most 1% change of E_kin per step, floor 1e-4 of the
  // distance to the nearest charge.  Keeps Geant4's path-length integration
  // off long steps through turning points (p -> 0), where it is singular.
  const G4double F = eplus*field->GetTrappedChargeField(pos).mag();
  if (F > 0.) {
    const G4double dsE = 0.01*track.GetKineticEnergy()/F;
    limit = std::min(limit, std::max(dsE, 1e-4*rAny));
  }

  if (rCap > 0. && toCapture < DBL_MAX)
    limit = std::min(limit, std::max(toCapture, 0.01*rCap));
  return limit;
}


// Capture, bound pair, or nothing (geometric step limit only)

G4VParticleChange*
G4CMPPolaronRecombination::PostStepDoIt(const G4Track& aTrack, const G4Step&) {
  aParticleChange.Initialize(aTrack);
  UpdateDrift(aTrack);

  if (aTrack.GetLocalTime() >= G4CMPConfigManager::GetPolaronMaxTime()) {
    BoundPair(aTrack);
    return &aParticleChange;
  }

  if (pendingBound >= 0) {			// Bound test from the step limit
    const G4int ihole = pendingBound;
    pendingBound = -1;
    Capture(aTrack, ihole, kBoundCascade);
    return &aParticleChange;
  }

  ConfigureField(aTrack);
  const G4double rCap = field->GetCaptureRadius();
  G4double rho = DBL_MAX, r = DBL_MAX;
  const G4int ihole = NearestHole(aTrack.GetPosition(), aTrack.GetVolume(),
				  rho, r);
  if (ihole >= 0 && rCap > 0. && rho <= rCap*(1.+CaptureTolerance))
    Capture(aTrack, ihole);

  return &aParticleChange;
}

// Bound test: E_rel + U_pair < 0 with the hole static (E_rel = E_kin), and
// the field of all other registry charges below 0.1 of the pair's own field

G4bool G4CMPPolaronRecombination::IsBoundPair(G4double Ekin,
					      const G4ThreeVector& gpos,
					      size_t holeIndex) const {
  const G4CMPTrappedCharge& h =
    G4CMPTrappedChargeRegistry::Instance()->Get(holeIndex);
  const G4ThreeVector dr = gpos - h.position;
  const G4double Upair = -eplus*field->ChargePotential(h.charge, dr);
  if (Ekin + Upair >= 0.) return false;

  const G4ThreeVector Epair = field->ChargeField(h.charge, dr);
  const G4ThreeVector Eothers = field->GetTrappedChargeField(gpos) - Epair;
  return Eothers.mag() < 0.1*Epair.mag();
}

void G4CMPPolaronRecombination::Capture(const G4Track& aTrack, G4int index,
					Outcome outcome) {
  const G4double Ekin = aTrack.GetKineticEnergy();
  const G4double Egap = theLattice->GetBandGapEnergy();
  const G4double Est = theLattice->GetHoleSelfTrapEnergy();
  ConfigureField(aTrack);
  const G4double U = -eplus*field->GetTrappedChargePotential(aTrack.GetPosition());
  const G4double Erel = Egap - Est + U + Ekin;

  lastU = U;
  lastRelease = Erel;
  lastOutcome = outcome;
  if (outcome == kBoundCascade) counts.nBoundCascade++;
  else counts.nCaptured++;
  counts.sumRelease += Erel;

  if (verboseLevel > 1) {
    G4cout << GetProcessName()
	   << (outcome == kBoundCascade ? ": bound cascade" : ": capture")
	   << ", Egap " << Egap/eV << " - E_ST "
	   << Est/eV << " + U " << U/eV << " + Ekin " << Ekin/eV << " = "
	   << Erel/eV << " eV" << G4endl;
  }

  if (Erel < 0.) {
    G4Exception("G4CMPPolaronRecombination::Capture", "Recomb001",
		JustWarning, "Negative recombination energy; deposited as 0.");
  }

  FillKillInfo(aTrack);			// Before the hole is removed
  G4CMPTrappedChargeRegistry::Instance()->Deactivate(index);

  std::vector<G4Track*> phonons;
  if (Erel > 0.) {
    *(G4CMPProcessUtils*)partitioner = *(G4CMPProcessUtils*)this;
    partitioner->SetVerboseLevel(verboseLevel);
    partitioner->UseVolume(aTrack.GetVolume());
    partitioner->ComputePhononSampling(Erel);
    partitioner->DoPartition(0., Erel);
    partitioner->GetSecondaries(phonons, aParticleChange.GetWeight());
    if (phonons.empty()) aParticleChange.ProposeNonIonizingEnergyDeposit(Erel);
  }

  // Geant4 10.7: declare all secondaries before adding them
  aParticleChange.SetNumberOfSecondaries(phonons.size());
  aParticleChange.SetSecondaryWeightByProcess(true);
  for (G4Track* ph: phonons) aParticleChange.AddSecondary(ph);

  aParticleChange.ProposeEnergy(0.);
  aParticleChange.ProposeTrackStatus(fStopAndKill);
}

void G4CMPPolaronRecombination::BoundPair(const G4Track& aTrack) {
  const G4double Ekin = aTrack.GetKineticEnergy();
  counts.nTimeLimit++;
  lastOutcome = kTimeLimit;

  FillKillInfo(aTrack);			// Before the registry changes

  if (verboseLevel > 0) {
    G4cout << GetProcessName() << ": e-polaron older than "
	   << G4CMPConfigManager::GetPolaronMaxTime()/ns << " ns at "
	   << aTrack.GetPosition()/um << " um; bound pair, Ekin "
	   << Ekin/eV << " eV deposited" << G4endl;
  }

  G4CMPTrappedChargeRegistry::Instance()->Add(aTrack);	// Trapped -e
  aParticleChange.ProposeNonIonizingEnergyDeposit(Ekin);
  aParticleChange.ProposeEnergy(0.);
  aParticleChange.ProposeTrackStatus(fStopAndKill);
}


// State of an e-polaron at its end (diagnostics; no random numbers)

void G4CMPPolaronRecombination::FillKillInfo(const G4Track& track) {
  const G4VTouchable* touch = track.GetTouchable();
  FillKillInfo(track.GetPosition(), track.GetMomentum(),
	       track.GetKineticEnergy(), track.GetVolume(),
	       G4AffineTransform(touch->GetRotation(), touch->GetTranslation()));
}

void G4CMPPolaronRecombination::
FillKillInfo(const G4ThreeVector& gpos, const G4ThreeVector& p,
	     G4double Ekin, const G4VPhysicalVolume* vol,
	     const G4AffineTransform& localToGlobal) {
  lastKill = KillInfo();
  lastKill.Ekin = Ekin;
  lastKill.position = gpos;
  if (!vol) return;

  lastKill.Uall = PolaronPotentialEnergy(gpos, vol, localToGlobal);

  G4double rho = DBL_MAX, r = DBL_MAX;
  const G4int ih = NearestHole(gpos, vol, rho, r);
  const G4CMPTrappedChargeRegistry* reg = G4CMPTrappedChargeRegistry::Instance();
  if (ih >= 0 && rho < DBL_MAX) {
    const G4CMPTrappedCharge& h = reg->Get(ih);
    const G4ThreeVector dr = gpos - h.position;
    lastKill.Upair = -eplus*field->ChargePotential(h.charge, dr);
    lastKill.rNear = r;
    lastKill.rhoNear = rho;
    const G4ThreeVector Epair = field->ChargeField(h.charge, dr);
    const G4ThreeVector Eoth = field->GetTrappedChargeField(gpos) - Epair;
    lastKill.tidal = (Epair.mag() > 0. ? Eoth.mag()/Epair.mag() : -1.);
  }

  // Centroid of the live positive charges in this crystal
  G4ThreeVector c;
  for (const G4CMPTrappedCharge& q: reg->Charges()) {
    if (!q.active || q.charge <= 0. || (q.volume && q.volume != vol)) continue;
    c += q.position;
    lastKill.nPos++;
  }
  if (lastKill.nPos > 0) {
    c /= lastKill.nPos;
    lastKill.cloudCentre = c;
    lastKill.rCloud = (gpos - c).mag();
    // p is in energy units (p c): L/hbar = |dr x p c| / (hbar c)
    lastKill.Lcloud = ((gpos - c).cross(p)).mag()/(hbar_Planck*c_light);
  }
}
