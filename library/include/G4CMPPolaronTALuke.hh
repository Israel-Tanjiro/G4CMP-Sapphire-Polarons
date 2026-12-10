/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/include/G4CMPPolaronTALuke.hh
/// \brief Luke emission of transverse-acoustic (TA) phonons by electron
///        polarons: isotropic branch with an effective TA deformation
///        potential.  Off by default.
///
/// The LA branch is G4CMPLukeScattering (scalar Xi = acDeform_e).  An
/// anisotropic electron deformation potential couples to TA phonons; this
/// process models that with one effective isotropic constant Xi_TA (lattice
/// key acDeformTA_e) and the lattice transverse sound speed v_T (vtrans),
/// which is also the speed used to propagate the emitted phonon.
///
///   threshold  E_T = (gamma_T - 1) m* c^2 ~ 1/2 m* v_T^2
///   rate       Gamma = v_T (M - 1)^3 / (3 l0_TA M),  M = k / k_T > 1,
///              k_T = gamma_T m* v_T / hbar,
///              l0_TA = pi hbar^4 rho / (2 m*^3 Xi_TA^2)   (lattice l0_epTA)
///
/// the same functional form as G4CMP's LA Luke rate (ChargeCarrierTimeStep),
/// with v_T and l0_TA.  Kinematics as G4CMPLukeScattering for polarons:
/// phonon angle from MakePhononTheta(k, k_T), q = 2 (k cos theta - k_T),
/// E_phonon = hbar v_T q, recoil k' = k - q, E' = E - E_phonon.  The phonon
/// is created with a transverse polarization, fast or slow with equal
/// probability.
///
/// Active only if /g4cmp/polaronTALuke is true ($G4CMP_POLARON_TA_LUKE) and
/// the lattice has acDeformTA_e; otherwise the step limit returns DBL_MAX
/// without drawing a random number (runs identical to runs without it).
/// The mean free path is recomputed each step from the current momentum;
/// no threshold step limiting (as the LA branch has) is applied.
//
// 20261210  I. Hernandez -- New process.

#ifndef G4CMPPolaronTALuke_hh
#define G4CMPPolaronTALuke_hh 1

#include "G4CMPVDriftProcess.hh"

class G4CMPPolaronTALuke : public G4CMPVDriftProcess {
public:
  G4CMPPolaronTALuke(const G4String& name="G4CMPPolaronTALuke");
  virtual ~G4CMPPolaronTALuke() {;}

  virtual G4bool IsApplicable(const G4ParticleDefinition& aPD);

  virtual G4double
  PostStepGetPhysicalInteractionLength(const G4Track& track,
				       G4double previousStepSize,
				       G4ForceCondition* condition);

  virtual G4VParticleChange* PostStepDoIt(const G4Track& aTrack,
					  const G4Step& aStep);

  // Rate (1/time) for a polaron of wave number k in the current lattice;
  // 0 below threshold or without Xi_TA (public for tests)
  G4double TARate(G4double kmag) const;
  G4double ThresholdEnergy() const;		// (gamma_T - 1) m* c^2

  G4long GetNumberOfEmissions() const { return nEmit; }
  void ResetCounters() { nEmit = 0; }

protected:
  G4double GetMeanFreePath(const G4Track&, G4double, G4ForceCondition*);

private:
  G4bool Active() const;
  G4double SoundWaveNumber() const;		// k_T = gamma_T m* v_T / hbar
  G4long nEmit;
};

#endif	/* G4CMPPolaronTALuke_hh */
