/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/include/G4CMPPolaronTrapping.hh
/// \brief Trapping of electron polarons at impurities: thin subclass of
///        G4CMPDriftTrappingProcess (upstream logic unchanged).
///
/// The upstream process takes its mean free path from the bare-carrier
/// settings (eTrappingMFP, hTrappingMFP), which return DBL_MAX for polarons.
/// This subclass applies to electron polarons only and uses
/// G4CMPConfigManager::GetPolaronTrappingMFP() (environment
/// G4CMP_POLARON_TRAPPING_MFP in um; default DBL_MAX = off).
///
/// At a trap the upstream action runs (the polaron stops and is added to
/// G4CMPTrappedChargeRegistry as a trapped -e, so it acts on later
/// polarons and counts for Shockley-Ramo).  In addition the kinetic energy
/// is deposited locally (NIEL), as at the bound-pair time limit; upstream
/// drops it (no trap depth modelled).  Before that the end state is filled
/// in G4CMPPolaronRecombination::FillKillInfo, if that process is attached.
///
/// Off (DBL_MAX): the step limit returns DBL_MAX without drawing a random
/// number, so runs without trapping are identical to runs without this
/// process.
//
// 20261204  I. Hernandez -- New process.

#ifndef G4CMPPolaronTrapping_hh
#define G4CMPPolaronTrapping_hh 1

#include "G4CMPDriftTrappingProcess.hh"

class G4CMPPolaronRecombination;

class G4CMPPolaronTrapping : public G4CMPDriftTrappingProcess {
public:
  G4CMPPolaronTrapping(const G4String& name="G4CMPPolaronTrapping");
  virtual ~G4CMPPolaronTrapping() {;}

  virtual G4bool IsApplicable(const G4ParticleDefinition& aPD);

  virtual G4double
  PostStepGetPhysicalInteractionLength(const G4Track& track,
				       G4double previousStepSize,
				       G4ForceCondition* condition);

  virtual G4VParticleChange* PostStepDoIt(const G4Track&, const G4Step&);

  G4long GetNumberTrapped() const { return nTrapped; }
  void ResetCounters() { nTrapped = 0; }

protected:
  virtual G4double GetMeanFreePath(const G4Track&, G4double, G4ForceCondition*);

private:
  G4CMPPolaronRecombination* recomb;	// For FillKillInfo (may be null)
  G4bool recombLooked;
  G4long nTrapped;
};

#endif	/* G4CMPPolaronTrapping_hh */
