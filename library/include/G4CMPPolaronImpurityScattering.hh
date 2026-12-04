/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/include/G4CMPPolaronImpurityScattering.hh
/// \brief Elastic scattering of electron polarons on neutral impurities,
///        with a constant mean free path.
///
/// Electron polarons only.  Rate = v / lambda_imp with v = |p|/m_pol (m_pol =
/// lattice polaronMass_e, the mass the polaron is tracked with), which is a
/// constant mean free path lambda_imp in path length: Geant4 samples the
/// distance to the next scattering from exp(-s/lambda_imp).  lambda_imp from
/// G4CMPConfigManager::GetPolaronImpurityMFP() (environment
/// G4CMP_POLARON_IMPURITY_MFP in um; examples/sapphire:
/// /sapphire/polaronImpurityMFP); default DBL_MAX = no scattering.  At an interaction the direction is redrawn
/// isotropically at fixed |p|: the electron-polaron band is isotropic (one
/// scalar polaron mass), so the kinetic energy is unchanged exactly.
///
/// With lambda_imp = DBL_MAX the process returns DBL_MAX from its step limit
/// without drawing a random number, so runs without impurities are
/// identical to runs without this process.
///
/// The energy dependence of real neutral-impurity scattering (Erginsoy,
/// Sclar) is not modelled; lambda_imp is a free parameter bounded by
/// mobility data (docs/DECISIONS.md, 2026-12-04).
//
// 20261204  I. Hernandez -- New process.

#ifndef G4CMPPolaronImpurityScattering_hh
#define G4CMPPolaronImpurityScattering_hh 1

#include "G4CMPVDriftProcess.hh"

class G4CMPPolaronImpurityScattering : public G4CMPVDriftProcess {
public:
  G4CMPPolaronImpurityScattering(const G4String& name="G4CMPPolaronImpurityScattering");
  virtual ~G4CMPPolaronImpurityScattering() {;}

  virtual G4bool IsApplicable(const G4ParticleDefinition& aPD);

  // No random number is drawn when the mean free path is DBL_MAX
  virtual G4double
  PostStepGetPhysicalInteractionLength(const G4Track& track,
				       G4double previousStepSize,
				       G4ForceCondition* condition);

  virtual G4VParticleChange* PostStepDoIt(const G4Track& aTrack,
					  const G4Step& aStep);

  // Number of scatterings on this thread (for tests and run summaries)
  G4long GetNumberOfScatters() const { return nScatters; }
  void ResetCounters() { nScatters = 0; }

protected:
  G4double GetMeanFreePath(const G4Track&, G4double, G4ForceCondition*);

private:
  G4long nScatters;
};

#endif	/* G4CMPPolaronImpurityScattering_hh */
