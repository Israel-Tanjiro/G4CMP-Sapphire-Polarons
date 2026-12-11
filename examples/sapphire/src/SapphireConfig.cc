/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file sapphire/src/SapphireConfig.cc
//
// 20261203  I. Hernandez -- New
// 20261210  I. Hernandez -- /sapphire/lattice (Al2O3 DFT baseline, Al2O3_Heinz)
// 20261204  I. Hernandez -- /sapphire/polaronImpurityMFP, polaronTrappingMFP
//		(G4CMPConfigManager; <= 0 or not given: off)

#include "SapphireConfig.hh"
#include "G4CMPConfigManager.hh"
#include <cfloat>
#include "G4UIcmdWith3Vector.hh"
#include "G4UIcmdWithABool.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIdirectory.hh"

SapphireConfig* SapphireConfig::Instance() {
  static SapphireConfig theConfig;
  return &theConfig;
}

namespace {
  G4UIcmdWithADoubleAndUnit* dcmd(G4UImessenger* m, const char* path,
				  const char* guide, const char* unit,
				  const char* cat) {
    auto* c = new G4UIcmdWithADoubleAndUnit(path, m);
    c->SetGuidance(guide);
    c->SetParameterName("value", false);
    c->SetUnitCategory(cat);
    c->SetDefaultUnit(unit);
    return c;
  }
  G4UIcmdWithAString* scmd(G4UImessenger* m, const char* path,
			   const char* guide, const char* cand=nullptr) {
    auto* c = new G4UIcmdWithAString(path, m);
    c->SetGuidance(guide);
    c->SetParameterName("value", false);
    if (cand) c->SetCandidates(cand);
    return c;
  }
  G4UIcmdWithABool* bcmd(G4UImessenger* m, const char* path,
			 const char* guide) {
    auto* c = new G4UIcmdWithABool(path, m);
    c->SetGuidance(guide);
    c->SetParameterName("value", true);
    c->SetDefaultValue(true);
    return c;
  }
}

SapphireConfig::SapphireConfig() {
  dir = new G4UIdirectory("/sapphire/");
  dir->SetGuidance("Sapphire slab: field, gun, output");

  thickCmd = dcmd(this, "/sapphire/thickness", "Slab thickness (z), before /run/initialize", "mm", "Length");
  widthCmd = dcmd(this, "/sapphire/width", "Slab lateral size (x, y), before /run/initialize", "mm", "Length");
  tempCmd  = dcmd(this, "/sapphire/temperature", "Crystal temperature, before /run/initialize", "kelvin", "Temperature");
  hitECmd  = dcmd(this, "/sapphire/hitEnergy", "Ionizing energy per hit (gunMode hit)", "keV", "Energy");
  hitSCmd  = dcmd(this, "/sapphire/hitSigma", "Gaussian spread (x, y, z) of the e-h cloud of a hit (0: point)", "um", "Length");
  maxTCmd  = dcmd(this, "/sapphire/maxTime", "Kill charge carriers after this global time", "ns", "Time");
  impCmd   = dcmd(this, "/sapphire/polaronImpurityMFP", "e-polaron elastic impurity mean free path (G4CMPPolaronImpurityScattering); <= 0: none (default)", "um", "Length");
  trapCmd  = dcmd(this, "/sapphire/polaronTrappingMFP", "e-polaron trapping length (G4CMPPolaronTrapping); <= 0: none (default)", "um", "Length");

  cAxisCmd = scmd(this, "/sapphire/cAxis", "c axis along z (normal to electrodes) or along x (in plane), before /run/initialize", "normal inplane");
  latCmd   = scmd(this, "/sapphire/lattice", "Lattice parameter set: Al2O3 (DFT baseline), Al2O3_Heinz (Heinz et al. systematic) or Al2O3_DFT_m030 (diagnostic: DFT with m* = 0.300), before /run/initialize", "Al2O3 Al2O3_Heinz Al2O3_DFT_m030");
  gunModeCmd = scmd(this, "/sapphire/gunMode", "particle: /gun/particle etc.; hit: e-h pairs + phonons from /sapphire/hitEnergy at /gun/position", "particle hit");
  prefixCmd = scmd(this, "/sapphire/output/prefix", "Output files <prefix>_steps.csv, _tracks.csv, _events.csv (opened at the next run)");
  tagCmd = scmd(this, "/sapphire/output/tag", "Label written in every row (e.g. the configuration)");

  wallCmd  = bcmd(this, "/sapphire/wallAbsorb", "Side walls absorb charges (else reflect), before /run/initialize");
  isoCmd   = bcmd(this, "/sapphire/isotropic", "Random direction for each gun particle");
  phononCmd= bcmd(this, "/sapphire/trackPhonons", "Track phonons (slow); false: count their energy and kill them");
  stepsCmd = bcmd(this, "/sapphire/output/steps", "Write the per-step trajectory file");

  fieldCmd = new G4UIcmdWith3Vector("/sapphire/fieldVcm", this);
  fieldCmd->SetGuidance("Uniform electric field (Ex Ey Ez) in V/cm, global axes; may change between runs");
  fieldCmd->SetParameterName("Ex", "Ey", "Ez", false);

  strideCmd = new G4UIcmdWithAnInteger("/sapphire/output/stepStride", this);
  strideCmd->SetGuidance("Keep every N-th transport step (interactions and track ends always kept)");
  strideCmd->SetParameterName("N", false);
  strideCmd->SetRange("N>0");
}

SapphireConfig::~SapphireConfig() {
  delete thickCmd; delete widthCmd; delete tempCmd; delete hitECmd; delete hitSCmd;
  delete maxTCmd; delete impCmd; delete trapCmd; delete cAxisCmd; delete latCmd; delete gunModeCmd; delete prefixCmd;
  delete tagCmd; delete wallCmd; delete isoCmd; delete phononCmd;
  delete stepsCmd; delete fieldCmd; delete strideCmd; delete dir;
}

void SapphireConfig::SetNewValue(G4UIcommand* cmd, G4String value) {
  if (cmd == thickCmd) thickness = thickCmd->GetNewDoubleValue(value);
  if (cmd == widthCmd) width = widthCmd->GetNewDoubleValue(value);
  if (cmd == tempCmd) temperature = tempCmd->GetNewDoubleValue(value);
  if (cmd == hitECmd) hitEnergy = hitECmd->GetNewDoubleValue(value);
  if (cmd == hitSCmd) hitSigma = hitSCmd->GetNewDoubleValue(value);
  if (cmd == maxTCmd) maxTime = maxTCmd->GetNewDoubleValue(value);
  if (cmd == impCmd) {
    const G4double mfp = impCmd->GetNewDoubleValue(value);
    G4CMPConfigManager::SetPolaronImpurityMFP(mfp > 0. ? mfp : DBL_MAX);
  }
  if (cmd == trapCmd) {
    const G4double mfp = trapCmd->GetNewDoubleValue(value);
    G4CMPConfigManager::SetPolaronTrappingMFP(mfp > 0. ? mfp : DBL_MAX);
  }
  if (cmd == cAxisCmd) cAxis = value;
  if (cmd == latCmd) lattice = value;
  if (cmd == gunModeCmd) gunMode = value;
  if (cmd == prefixCmd) prefix = value;
  if (cmd == tagCmd) tag = value;
  if (cmd == wallCmd) wallAbsorb = wallCmd->GetNewBoolValue(value);
  if (cmd == isoCmd) isotropic = isoCmd->GetNewBoolValue(value);
  if (cmd == phononCmd) trackPhonons = phononCmd->GetNewBoolValue(value);
  if (cmd == stepsCmd) writeSteps = stepsCmd->GetNewBoolValue(value);
  if (cmd == fieldCmd) fieldVcm = fieldCmd->GetNew3VectorValue(value);
  if (cmd == strideCmd) stepStride = strideCmd->GetNewIntValue(value);
}
