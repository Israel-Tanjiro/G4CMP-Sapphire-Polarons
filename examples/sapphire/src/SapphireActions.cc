/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file sapphire/src/SapphireActions.cc
/// \brief Recording of charge carriers and polarons.
///
/// Recorded particles: G4CMPDriftElectron, G4CMPDriftHole,
/// G4CMPDriftElectronPolaron, G4CMPDriftHolePolaron.  Phonons are not
/// recorded as tracks; the phonon energy each carrier emits is summed by
/// creator process (Luke, LO, other).  Unless /sapphire/trackPhonons is
/// true, phonons are killed when created (their energy is already counted).
///
/// Fates (last step): toPolaron, selfTrapped, trapped (impurity trap, e.g.
/// G4CMPPolaronTrapping), recombined_direct (capture within r_cap; also bare
/// e-h recombination), bound_cascade (bound to a hole, E_kin + U_pair < 0
/// with the tidal guard: recombines at once), cloud_bound (e-polaron reached
/// /g4cmp/polaronMaxTime with E_kin + U < 0, U over the live trapped
/// charges: bound to the hole cloud; G4CMPPolaronRecombination stops it and
/// registers it as a trapped -e), time_limit_other (reached polaronMaxTime
/// unbound, or /sapphire/maxTime), top, bottom, wall (absorbed at that
/// surface), or "stopped:<process>".  Names before 20261204: recombined,
/// boundPair, timeLimit.  The three
/// G4CMPPolaronRecombination ends are told apart by its GetLastOutcome().
///
/// Kills file (<prefix>_kills.csv): one row per e-polaron end (every fate),
/// with its state before the registry changes or E_kin is deposited
/// (G4CMPPolaronRecombination::FillKillInfo): E_kin, U over the live trapped
/// charges (anisotropic, cutoff-shifted), the nearest hole's U_pair, |r|,
/// rho and tidal ratio |E_others|/|E_pair|, the distance to the centroid of
/// the live positive charges and the angular momentum about it (hbar).
/// Tracks file: E1_eV of a track that ends with zero energy (absorbed,
/// recombined, trapped, time limit) is its kinetic energy at the start of
/// the last step (was 0 before 20261204).
///
/// Every file starts with '#' provenance lines (commit from $G4CMP_COMMIT,
/// Geant4 version, seed, configuration) and one column line with units.
/// A new /sapphire/output/prefix opens new files; runs with the same prefix
/// append, so loops (e.g. over the field) go to one file, told apart by
/// /sapphire/output/tag and the field columns.
//
// 20261203  I. Hernandez -- New
// 20261204  I. Hernandez -- Fate boundPair; CPU time per event (events CSV).
// 20261204  I. Hernandez -- Steps CSV: step length and, for e-polarons,
//		E_kin + U (U from G4CMPPolaronRecombination, trapped charges).
// 20261204  I. Hernandez -- Fates bound_cascade (bound test) and boundPair
//		(time limit) from G4CMPPolaronRecombination::GetLastOutcome().
// 20261204  I. Hernandez -- Fate boundPair renamed cloud_bound; kills CSV;
//		header line with the G4CMP polaron settings (impurity MFP);
//		impurity scatterings per track (nImp) and per event.
// 20261204  I. Hernandez -- Fates recombined_direct, cloud_bound (E_kin+U<0)
//		and time_limit_other; kills CSV for every e-polaron end with
//		U, cloud distance and angular momentum; E1 of killed tracks =
//		kinetic energy at the start of the last step; trapping MFP in
//		the header.
// 20261210  I. Hernandez -- TA Luke phonons per track (nTA, ETA_eV, last
//		columns); lattice and polaronTALuke in the header.

#include "SapphireActions.hh"
#include "SapphireConfig.hh"
#include "SapphireGun.hh"
#include "G4AffineTransform.hh"
#include "G4CMPConfigManager.hh"
#include <cfloat>
#include "G4CMPPolaronRecombination.hh"
#include "G4ProcessTable.hh"
#include "G4VTouchable.hh"
#include "G4CMPUtils.hh"
#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4Run.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4Version.hh"
#include "Randomize.hh"
#include <cstdlib>
#include <ctime>

void SapphireActionInitialization::Build() const {
  SetUserAction(new SapphireGun);
  SetUserAction(new SapphireRunAction);
  SetUserAction(new SapphireEventAction);
  SetUserAction(new SapphireTrackingAction);
  SetUserAction(new SapphireSteppingAction);
  SetUserAction(new SapphireStackingAction);
}

namespace {
  G4bool isCarrier(const G4Track* t) {
    const G4String& n = t->GetDefinition()->GetParticleName();
    return (n == "G4CMPDriftElectron" || n == "G4CMPDriftHole" ||
	    n == "G4CMPDriftElectronPolaron" || n == "G4CMPDriftHolePolaron");
  }

  G4String procName(const G4StepPoint* p) {
    const G4VProcess* pr = p->GetProcessDefinedStep();
    return pr ? pr->GetProcessName() : G4String("none");
  }

  // Step limits, not interactions (G4CMPPolaronRecombination limits steps
  // near trapped charges; its capture step ends the track and is kept)
  G4bool isTransport(const G4String& p) {
    return (p == "Transportation" || p == "G4CMPTimeStepper" ||
	    p == "CoupledTransportation" || p == "none" ||
	    p == "G4CMPPolaronRecombination" || p == "StepLimiter");
  }

  std::string geant4Version() {
    const int v = G4VERSION_NUMBER;
    return std::to_string(v/100) + "." + std::to_string((v/10)%10) + "."
      + std::to_string(v%10);
  }

  void header(std::ofstream& out, const G4String& what, const G4String& cols) {
    const SapphireConfig* c = SapphireConfig::Instance();
    const char* commit = std::getenv("G4CMP_COMMIT");
    out << "# sapphire " << what << "\n"
	<< "# commit " << (commit ? commit : "unknown") << "\n"
	<< "# geant4 " << geant4Version() << "\n"
	<< "# seed " << CLHEP::HepRandom::getTheSeed() << "\n"
	<< "# config thickness_mm " << c->thickness/mm << " width_mm "
	<< c->width/mm << " cAxis " << c->cAxis << " T_K "
	<< c->temperature/kelvin << " wallAbsorb " << c->wallAbsorb
	<< " trackPhonons " << c->trackPhonons << " maxTime_ns "
	<< c->maxTime/ns << "\n"
	<< "# g4cmp polaronImpurityMFP_um "
	<< (G4CMPConfigManager::GetPolaronImpurityMFP() < DBL_MAX ?
	    G4CMPConfigManager::GetPolaronImpurityMFP()/um : -1.)
	<< " polaronTrappingMFP_um "
	<< (G4CMPConfigManager::GetPolaronTrappingMFP() < DBL_MAX ?
	    G4CMPConfigManager::GetPolaronTrappingMFP()/um : -1.)
	<< " polaronMaxTime_ns " << G4CMPConfigManager::GetPolaronMaxTime()/ns
	<< " coulombCutoff_um " << (G4CMPConfigManager::GetCoulombCutoff() > 0. ?
				    G4CMPConfigManager::GetCoulombCutoff()/um : -1.)
	<< " boundCascade " << G4CMPConfigManager::PolaronBoundCascade()
	<< " polaronTALuke " << G4CMPConfigManager::PolaronTALuke()
	<< " lattice " << c->lattice << "\n"
	<< cols << "\n";
    out.precision(10);
  }
}

SapphireRecorder* SapphireRecorder::Instance() {
  static SapphireRecorder theRecorder;
  return &theRecorder;
}

SapphireRecorder::~SapphireRecorder() {
  steps.close(); tracks.close(); events.close(); kills.close();
}

void SapphireRecorder::Open() {
  const SapphireConfig* c = SapphireConfig::Instance();
  if (c->prefix == openPrefix) return;		// Same files: append
  steps.close(); tracks.close(); events.close(); kills.close();
  openPrefix = c->prefix;

  if (c->writeSteps) {
    steps.open(openPrefix + "_steps.csv");
    header(steps, "steps: one row per recorded step (post-step point; step 0"
	   " = start point)",
	   "tag,event,track,parent,particle,step,process,x_um,y_um,z_um,t_ns,"
	   "Ekin_eV,edep_eV,weight,len_nm,Etot_ueV");
  }
  tracks.open(openPrefix + "_tracks.csv");
  header(tracks, "tracks: one row per charge carrier or polaron",
	 "tag,event,track,parent,particle,charge_e,weight,x0_um,y0_um,z0_um,"
	 "t0_ns,E0_eV,x1_um,y1_um,z1_um,t1_ns,E1_eV,path_um,nsteps,nLuke,"
	 "ELuke_eV,nLO,ELO_eV,Ephonon_other_eV,Edep_eV,last_process,fate,"
	 "Ex_Vcm,Ey_Vcm,Ez_Vcm,nImp,nTA,ETA_eV");
  kills.open(openPrefix + "_kills.csv");
  header(kills, "kills: one row per e-polaron end (state before the registry"
	 " changes or E_kin is deposited; r_near_um -1 = no hole in range;"
	 " r_cloud_um -1 = no live positive charge)",
	 "tag,event,track,fate,t_ns,x_um,y_um,z_um,Ekin_ueV,Uall_ueV,Etot_ueV,"
	 "Upair_ueV,r_near_um,rho_near_um,tidal,r_cloud_um,L_hbar,n_pos,nImp");
  events.open(openPrefix + "_events.csv");
  header(events, "events: one row per event (charges in units of e, weighted)",
	 "tag,event,gunMode,Ehit_eV,n_e,n_h,Eprompt_phonon_eV,Q_top_e,"
	 "Q_bottom_e,Q_wall_e,n_e_polaron,n_h_polaron,n_trapped_e,"
	 "n_trapped_h,n_recombined_direct,Ex_Vcm,Ey_Vcm,Ez_Vcm,n_cloud_bound,"
	 "cpu_s,n_bound_cascade,n_imp_scatter,n_time_limit_other");
  G4cout << "SapphireRecorder: writing " << openPrefix << "_{"
	 << (c->writeSteps ? "steps," : "") << "tracks,events,kills}.csv" << G4endl;
}

void SapphireRecorder::BeginRun() { Open(); runFates.clear(); }

void SapphireRecorder::EndRun() {
  steps.flush(); tracks.flush(); events.flush(); kills.flush();
  G4cout << "SapphireRecorder: run summary (tag "
	 << SapphireConfig::Instance()->tag << ")" << G4endl;
  for (auto& p: runFates) {
    G4cout << "  " << p.first << ":";
    for (auto& f: p.second) G4cout << " " << f.first << " " << f.second;
    G4cout << G4endl;
  }
}

void SapphireRecorder::BeginEvent(G4int evt) {
  evtID = evt;
  live.clear();
  nE = nH = nEpol = nHpol = nTrapE = nTrapH = nRecomb = nBound = nCascade = nImp = nTLother = 0;
  cpu0 = std::clock();
  qTop = qBot = qWall = evPromptPh = 0.;
}

void SapphireRecorder::EndEvent() {
  const SapphireConfig* c = SapphireConfig::Instance();
  const G4ThreeVector& E = c->fieldVcm;
  events << c->tag << "," << evtID << "," << c->gunMode << ","
	 << (c->gunMode == "hit" ? c->hitEnergy/eV : 0.) << "," << nE << ","
	 << nH << "," << evPromptPh/eV << "," << qTop << "," << qBot << ","
	 << qWall << "," << nEpol << "," << nHpol << "," << nTrapE << ","
	 << nTrapH << "," << nRecomb << "," << E.x() << "," << E.y() << ","
	 << E.z() << "," << nBound << ","
	 << (std::clock() - cpu0)/CLOCKS_PER_SEC << "," << nCascade << ","
	 << nImp << "," << nTLother << "\n";
}

void SapphireRecorder::TrackStart(const G4Track* trk) {
  if (!isCarrier(trk)) return;
  const G4int id = trk->GetTrackID();
  if (live.count(id)) return;			// Resumed after suspension
  SapphireTrackRec& r = live[id];
  r.particle = trk->GetDefinition()->GetParticleName();
  r.parent = trk->GetParentID();
  r.charge = trk->GetDefinition()->GetPDGCharge()/eplus;
  r.weight = trk->GetWeight();
  r.r0 = r.r1 = trk->GetPosition();
  r.t0 = r.t1 = trk->GetGlobalTime();
  r.E0 = r.E1 = trk->GetKineticEnergy();

  if (r.particle == "G4CMPDriftElectron") nE++;
  if (r.particle == "G4CMPDriftHole") nH++;
  if (r.particle == "G4CMPDriftElectronPolaron") nEpol++;
  if (r.particle == "G4CMPDriftHolePolaron") nHpol++;

  if (steps.is_open()) {
    const SapphireConfig* c = SapphireConfig::Instance();
    steps << c->tag << "," << evtID << "," << id << "," << r.parent << ","
	  << r.particle << ",0,start," << r.r0.x()/um << "," << r.r0.y()/um
	  << "," << r.r0.z()/um << "," << r.t0/ns << "," << r.E0/eV << ",0,"
	  << r.weight << "\n";
  }
}

void SapphireRecorder::Step(const G4Step* step) {
  G4Track* trk = step->GetTrack();
  if (!isCarrier(trk)) return;
  auto it = live.find(trk->GetTrackID());
  if (it == live.end()) return;
  SapphireTrackRec& r = it->second;
  const SapphireConfig* c = SapphireConfig::Instance();

  const G4StepPoint* post = step->GetPostStepPoint();
  const G4String pn = procName(post);
  r.nsteps++;
  r.path += step->GetStepLength();
  r.edep += step->GetTotalEnergyDeposit() + step->GetNonIonizingEnergyDeposit();
  r.r1 = post->GetPosition();
  r.t1 = post->GetGlobalTime();
  r.E1 = post->GetKineticEnergy();
  r.lastProc = pn;
  r.tLocal = trk->GetLocalTime();
  if (pn == "G4CMPPolaronImpurityScattering") r.nImp++;
  if (pn == "G4CMPPolaronRecombination" && trk->GetTrackStatus() != fAlive) {
    const G4CMPPolaronRecombination* rec = Recombination(trk->GetDefinition());
    r.recOutcome = rec ? rec->GetLastOutcome() : 0;
  }
  // Phonons emitted in this step, by creator process (energy x relative weight)
  const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
  if (secs) for (const G4Track* sec: *secs) {
    if (!G4CMP::IsPhonon(sec)) continue;
    const G4double e = sec->GetKineticEnergy()*sec->GetWeight()/r.weight;
    const G4VProcess* cp = sec->GetCreatorProcess();
    const G4String cn = cp ? cp->GetProcessName() : G4String("none");
    if (cn == "G4CMPLukeScattering") { r.eLuke += e; r.nLuke++; }
    else if (cn == "G4CMPLOPhononEmission") { r.eLO += e; r.nLO++; }
    else if (cn == "G4CMPPolaronTALuke") { r.eTA += e; r.nTA++; }
    else r.ePhOther += e;
  }

  // Time limit
  if (r.t1 > c->maxTime && trk->GetTrackStatus() == fAlive) {
    trk->SetTrackStatus(fStopAndKill);
    r.timeLimited = true;
  }

  // Track ends in this step: energy at the start of the step if it ends at
  // zero; for e-polarons the end state (kills CSV)
  const G4bool ends = (trk->GetTrackStatus() != fAlive &&
		       trk->GetTrackStatus() != fSuspend);
  if (ends) {
    const G4StepPoint* pre = step->GetPreStepPoint();
    if (r.E1 <= 0.) r.E1 = pre->GetKineticEnergy();
    G4CMPPolaronRecombination* rec = Recombination(trk->GetDefinition());
    if (rec && r.particle == "G4CMPDriftElectronPolaron") {
      if (pn == "G4CMPPolaronRecombination" || pn == "G4CMPPolaronTrapping") {
	r.kill = rec->GetLastKill();		// Taken before the change
      } else {				// Surface, /sapphire/maxTime, other
	const G4VTouchable* touch = pre->GetTouchable();
	const G4AffineTransform l2g(touch->GetRotation(),
				    touch->GetTranslation());
	const G4double Ek = (post->GetKineticEnergy() > 0. ?
			     post->GetKineticEnergy() : pre->GetKineticEnergy());
	const G4ThreeVector p = (post->GetMomentum().mag() > 0. ?
				 post->GetMomentum() : pre->GetMomentum());
	rec->FillKillInfo(post->GetPosition(), p, Ek, pre->GetPhysicalVolume(),
			  l2g);
	r.kill = rec->GetLastKill();
      }
      r.haveKill = true;
    }
  }

  if (steps.is_open()) {
    if (!isTransport(pn) || ends || r.nsteps % c->stepStride == 0) {
      steps << c->tag << "," << evtID << "," << trk->GetTrackID() << ","
	    << r.parent << "," << r.particle << "," << r.nsteps << "," << pn
	    << "," << r.r1.x()/um << "," << r.r1.y()/um << "," << r.r1.z()/um
	    << "," << r.t1/ns << "," << r.E1/eV << ","
	    << (step->GetTotalEnergyDeposit()
		+ step->GetNonIonizingEnergyDeposit())/eV
	    << "," << r.weight << "," << step->GetStepLength()/nm << ","
	    << PolaronTotalEnergy(step)/(1e-6*eV) << "\n";
    }
  }
}

G4CMPPolaronRecombination*
SapphireRecorder::Recombination(const G4ParticleDefinition* pd) {
  static G4CMPPolaronRecombination* rec = nullptr;
  if (!rec) rec = dynamic_cast<G4CMPPolaronRecombination*>(
    G4ProcessTable::GetProcessTable()->FindProcess("G4CMPPolaronRecombination",
						   pd));
  return rec;
}

// E_kin + U for an electron polaron at the post-step point (0 otherwise);
// U = potential energy in the field of the trapped charges, cutoff-shifted,
// as G4CMPPolaronRecombination uses it

G4double SapphireRecorder::PolaronTotalEnergy(const G4Step* step) const {
  const G4Track* trk = step->GetTrack();
  if (trk->GetDefinition()->GetParticleName() != "G4CMPDriftElectronPolaron")
    return 0.;
  G4CMPPolaronRecombination* rec = Recombination(trk->GetDefinition());
  const G4StepPoint* post = step->GetPostStepPoint();
  const G4VPhysicalVolume* vol = post->GetPhysicalVolume();
  if (!rec || !vol) return 0.;
  const G4VTouchable* touch = post->GetTouchable();
  const G4AffineTransform l2g(touch->GetRotation(), touch->GetTranslation());
  return post->GetKineticEnergy()
    + rec->PolaronPotentialEnergy(post->GetPosition(), vol, l2g);
}

G4String SapphireRecorder::Fate(const SapphireTrackRec& r) const {
  const G4String& p = r.lastProc;
  if (r.timeLimited) return "time_limit_other";
  if (p == "G4CMPBareToPolaron") return "toPolaron";
  if (p == "G4CMPHolePolaronRest") return "selfTrapped";
  if (p == "G4CMPPolaronRecombination") {
    if (r.recOutcome == G4CMPPolaronRecombination::kBoundCascade)
      return "bound_cascade";
    if (r.recOutcome == G4CMPPolaronRecombination::kTimeLimit ||
	r.tLocal >= G4CMPConfigManager::GetPolaronMaxTime()*(1.-1e-9))
      return (r.haveKill && r.kill.Ekin + r.kill.Uall < 0.) ? "cloud_bound"
	: "time_limit_other";
  }
  if (p.find("Recomb") != std::string::npos) return "recombined_direct";
  if (p.find("Trap") != std::string::npos) return "trapped";
  const SapphireConfig* c = SapphireConfig::Instance();
  const G4double tol = 1.*nm;
  if (std::fabs(r.r1.z() - c->thickness/2) < tol) return "top";
  if (std::fabs(r.r1.z() + c->thickness/2) < tol) return "bottom";
  if (std::fabs(std::fabs(r.r1.x()) - c->width/2) < tol ||
      std::fabs(std::fabs(r.r1.y()) - c->width/2) < tol) return "wall";
  return "stopped:" + p;
}

void SapphireRecorder::TrackEnd(const G4Track* trk) {
  if (!isCarrier(trk) || trk->GetTrackStatus() == fSuspend) return;
  auto it = live.find(trk->GetTrackID());
  if (it == live.end()) return;
  const SapphireTrackRec& r = it->second;
  const SapphireConfig* c = SapphireConfig::Instance();
  const G4String fate = Fate(r);
  const G4double q = r.charge*r.weight;

  if (fate == "top") qTop += q;
  if (fate == "bottom") qBot += q;
  if (fate == "wall") qWall += q;
  if (fate == "trapped" || fate == "selfTrapped") {
    if (r.charge < 0) nTrapE++; else nTrapH++;
  }
  if (fate == "recombined_direct") nRecomb++;
  if (fate == "time_limit_other") nTLother++;
  if (fate == "cloud_bound") nBound++;
  nImp += r.nImp;
  if (fate == "bound_cascade") nCascade++;
  runFates[r.particle][fate]++;

  const G4ThreeVector& E = c->fieldVcm;
  tracks << c->tag << "," << evtID << "," << trk->GetTrackID() << ","
	 << r.parent << "," << r.particle << "," << r.charge << "," << r.weight
	 << "," << r.r0.x()/um << "," << r.r0.y()/um << "," << r.r0.z()/um
	 << "," << r.t0/ns << "," << r.E0/eV << "," << r.r1.x()/um << ","
	 << r.r1.y()/um << "," << r.r1.z()/um << "," << r.t1/ns << ","
	 << r.E1/eV << "," << r.path/um << "," << r.nsteps << "," << r.nLuke
	 << "," << r.eLuke/eV << "," << r.nLO << "," << r.eLO/eV << ","
	 << r.ePhOther/eV << "," << r.edep/eV << "," << r.lastProc << ","
	 << fate << "," << E.x() << "," << E.y() << "," << E.z() << ","
	 << r.nImp << "," << r.nTA << "," << r.eTA/eV << "\n";

  if (r.haveKill) {
    const G4CMPPolaronRecombination::KillInfo& k = r.kill;
    const G4double ueV = 1e-6*eV;
    kills << c->tag << "," << evtID << "," << trk->GetTrackID() << "," << fate
	  << "," << r.t1/ns << "," << k.position.x()/um << ","
	  << k.position.y()/um << "," << k.position.z()/um << ","
	  << k.Ekin/ueV << "," << k.Uall/ueV << "," << (k.Ekin + k.Uall)/ueV
	  << "," << k.Upair/ueV << "," << (k.rNear >= 0. ? k.rNear/um : -1.)
	  << "," << (k.rhoNear >= 0. ? k.rhoNear/um : -1.) << "," << k.tidal
	  << "," << (k.rCloud >= 0. ? k.rCloud/um : -1.) << "," << k.Lcloud
	  << "," << k.nPos << "," << r.nImp << "\n";
  }
  live.erase(it);
}

// Thin forwarding actions

void SapphireRunAction::BeginOfRunAction(const G4Run*) {
  SapphireRecorder::Instance()->BeginRun();
}
void SapphireRunAction::EndOfRunAction(const G4Run*) {
  SapphireRecorder::Instance()->EndRun();
}
void SapphireEventAction::BeginOfEventAction(const G4Event* e) {
  SapphireRecorder::Instance()->BeginEvent(e->GetEventID());
}
void SapphireEventAction::EndOfEventAction(const G4Event*) {
  SapphireRecorder::Instance()->EndEvent();
}
void SapphireTrackingAction::PreUserTrackingAction(const G4Track* t) {
  SapphireRecorder::Instance()->TrackStart(t);
}
void SapphireTrackingAction::PostUserTrackingAction(const G4Track* t) {
  SapphireRecorder::Instance()->TrackEnd(t);
}
void SapphireSteppingAction::UserSteppingAction(const G4Step* aStep) {
  SapphireRecorder::Instance()->Step(aStep);
}

G4ClassificationOfNewTrack
SapphireStackingAction::ClassifyNewTrack(const G4Track* trk) {
  G4ClassificationOfNewTrack cls = G4CMPStackingAction::ClassifyNewTrack(trk);
  if (G4CMP::IsPhonon(trk) && !SapphireConfig::Instance()->trackPhonons) {
    if (trk->GetParentID() == 0)		// Prompt phonons of a hit
      SapphireRecorder::Instance()->PromptPhonon(trk->GetKineticEnergy()
						 * trk->GetWeight());
    return fKill;
  }
  return cls;
}
