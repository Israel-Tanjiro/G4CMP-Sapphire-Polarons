# Log
One entry per working session or overnight run: date, who, what changed, tests, results, open questions.

## 2026-12-01 - audit and step 0 (with Claude)
- Audited the three source trees and the install prefix (see PLAN.md, "Where things stand").
- Found that the V3 processes are never registered; V1 PolaronFormation + Ge intervalley is what runs.
- Created docs/ (PLAN, DECISIONS, LOG); archived the "Polaron Downconversion" notes folder in docs/history/notes with an index.
- Saved G4CMP_Electron_Sapphire uncommitted work on branch es-polaron-plumbing (that repo).
- Latest upstream tag: g4cmp-V10-07-01. This repo is based on V10-01-01.
- docs/ is not committed yet; commit it on the new clean branch.

## 2026-12-01 (evening) - Step 1.1-1.3: clean branch, Geant4 11 build, hole mass tensor (with Claude)
- Built Geant4 11.3.2 from source (MT, no Qt/OpenGL/GDML) in the cloud workspace; data: ENSDFSTATE3.0 only (conda-forge package). G4 11 needs it whenever G4GenericIon exists (G4CMPPhysics defines it): without it, abort PART70000.
- Upstream g4cmp-V10-07-01 builds clean (0 warnings). Examples: g4cmpPhonon single.mac (100 events, 366 hits), g4cmpCharge fast.mac (400 hits) and single.mac run without exceptions. g4cmpIonize not run (needs G4EMLOW etc.).
- Upstream unit-test baseline (pristine tag): testHVtransform exit 53 (expects |HV(v)| = |v|, false for anisotropic tensors), testCrystalGroup 0, latticeVecs 0; testFanoFactor/testTemperature/testSolidUtils exit 1 = usage message.
- Branch polaron-v10-07 (from g4cmp-V10-07-01):
  - 8bc1a715 docs/ (97 files; .DS_Store dropped) + build/ in .gitignore.
  - aac1d46b hole mass tensor: hmass_tensor keyword, hole maps in G4LatticeLogical/Physical, tests/testHoleMassTensor.
- Reviewed V1 hole code before porting; found the c_light factor missing in MapPtoV_hole/MapV_holeToP, mixed momentum conventions, double rotation in G4LatticePhysical (see DECISIONS). Re-implemented instead of porting.
- Tests: testHoleMassTensor 1062 checks, 0 failures (isotropic limit, equality with electron maps for the same tensor, round trips, v = dE/(hbar dk), NR limit, reader/Dump, physical rotations). First run exposed the ueV cancellation in sqrt(b+mc2^2)-mc2; fixed for holes.
- Regression vs pristine tag: phonon_hits.csv and charge_hits.txt (fast.mac, single.mac; 200 e- + 200 h+) bit-identical; testHVtransform still 53, latticeVecs output identical.
- Note: the Ge values in V3's CrystalMaps/Al2O3/config.txt (epsilon 16.2, intervalley, EDELWEISS) are uncommitted working-tree edits on v3-full-polaron-scattering; the committed V3 file and upstream's Al2O3 config have no charge section. Left untouched.
- Not done: sapphire config.txt charge section (needs the epsilon and tensor-axis decisions, see DECISIONS Open); native macOS build (Geant4 11 install appears to exist at ~/Geant_11_for_tutorials_install, unverified).
- Next: piece 2, polaron plumbing from es-polaron-plumbing (ee572328).

## 2026-12-01 (late) - hole-mass axis, epsilon (Israel + Claude)
- Settled: light hole mass along c; config line must be `hmass_tensor 6.3 6.3 0.36` (V3 working-tree line has it backwards). Recorded as a bug in DECISIONS.
- Decided: D = 0 in code; scalar epsilon 10.26; epsilon_perp/epsilon_par for the Onsager code.
- Verified: GetPermittivity() read only in G4CMPInterValleyRate.cc; sqrt(9.2725*11.3486) = 10.258; Onsager radius 81.4 / 90.1 um at 20 mK.
- New open items: invalid `rhombohedral 4.778 Ang 120 deg` lattice line; Krupka citation (MTT 47, 752 vs MST 10, 387).
- No code changes.

## 2026-12-01 (late) - sapphire charge section (with Claude)
- CrystalMaps/Al2O3/config.txt: added pairEnergy 27.0 eV, fanoFactor 0.382 (confirmed by Israel), hmass_tensor 6.3 6.3 0.36, epsilon 10.26, with comments on the frame (z = c) and what is still missing.
- Fixed: SetHoleMass/SetHoleMassTensor used exception code Lattice010, already upstream's "no L0" code; now Lattice020.
- Checks: Al2O3 loads with no exceptions; m_cond = 0.9692 m_e; Dump() vs pristine upstream differs only in pairEnergy, fanoFactor, hmass(_tensor), epsilon (phonon parameters identical). testHoleMassTensor 0 failures; phonon and charge example outputs still bit-identical to upstream.

## 2026-12-01 (night) - piece 2: polaron plumbing (with Claude)
- Recorded: Froehlich alpha decision (per-mode alpha_s, quote 1.2-1.4, delete "3-5"), reference pointers for bandgap/emass/acDeform, one writer per repository (d60f963a).
- Ported from es-polaron-plumbing ee572328, plumbing only, rewritten against V10-07-01 (upstream changed G4CMPSurfaceProperty and the boundary process since V10-01-01): polaron particle classes; IsElectronPolaron/IsHolePolaron/IsPolaron (G4CMPUtils, G4CMPProcessUtils); wave vector, kinetic energy, recoil for polarons; DriftTrackInfo for polarons; stacking action lattice/track info; VDriftProcess and TrackLimiter applicability; BoundaryUtils bounce limit and polaron surface table; DriftBoundaryProcess absorption keys, absorption, specular reflection; G4CMPPhysics registration.
- Not ported: lattice files, Luke, VDriftProcess::FillParticleChange (hole tensor wiring; also dropped the fallback so polarons got no energy update), DoReflectionHole rewrite, EnergyPartition Edep guard, LoadDataForTrack warning change, examples, python scripts, Ge config.
- Bugs found in ee572328: stacking hook dead (ClassifyNewTrack and SetChargeCarrierMass both exit early for non-IsChargeCarrier); track limiter never attached (IsApplicable false, G4ProcessManager refuses); SurfaceProperty constructor silently rebinds 10-argument calls; hole polarons given transport; G4CMPSecondaryProduction attached to polarons (root cause of the Partition001 exceptions).
- Tests: tests/testPolaronPlumbing 30 checks, 0 failures; testHoleMassTensor 0 failures; build 0 warnings (-Wall -Wextra -Wshadow). Regression vs pristine tag: phonon and charge (fast.mac, single.mac) example outputs bit-identical; testHVtransform 53 (baseline); latticeVecs identical.
- Integration (charge example, 0 V, macros in docs/validation/): e-polarons 1 meV, chargeBounces 100: 0 exceptions, KE constant over ~100 specular/diffuse reflections, absorbed at the limit; chargeBounces 0 (upstream default): absorbed at first surface. h-polaron at rest: stays at origin; h-polaron with 1 meV: escapes, killed by the limiter (by design, see DECISIONS).
- Next: piece 3, six-mode Froehlich LO rate (needs the alpha_s source check and the matching m*).

## 2026-12-01 (late night) - alpha_s and electron parameters (Israel + Claude)
- Recorded alpha_s from Heinz et al. PRL 90, 247401 (Table I x sqrt(0.25)), cos^2/sin^2 weighting, alpha_eff 1.21; electron m* 0.25 m0, acDeform_e 19 eV (Heinz, fit to mobility).
- Checked: sums 1.165 (E||c), 1.236 (E perp c), 2.401 (all); (1/3)(1.165) + (2/3)(1.236) = 1.212. V3 table found in docs/history/notes/OPTICAL_MODES_UPDATE.md: 59.7 meV mode 0.5203 vs 0.068 (7.65x); other modes also off (63.3 meV 37x too weak, 109/112 meV ~3x too weak).
- config.txt not changed: emass would flag a charge lattice, which then needs bandgap and l0_h (see Open).

## 2026-12-01 (late night) - polaron mass, band gap, hole self-trapping; Al2O3 charge lattice (Israel + Claude)
- Recorded: e-polaron mass 0.300 m0 (sweep 0.29-0.32); band gap 9.1 eV (French 1990); holes self-trap at creation; acDeform_h placeholder.
- CrystalMaps/Al2O3/config.txt: added bandgap 9.1 eV, emass 0.25 0.25 0.25, acDeform_e 19 eV, acDeform_h 19 eV (placeholder). Loads with one Gamma valley, l0_e 7.06 um, l0_h 0.12 um; only warning Lattice012 (no valley lines, expected). First attempt with `valley 0 0 0 deg` gave 2 valleys (reader adds anti-valleys) and an IV warning; removed.
- G4CMPDriftElectronPolaron mass now documented (0.300 m_e, Heinz et al.); hole polaron 3.6 m_e documented as unused placeholder. No behaviour change.
- Tests: testHoleMassTensor, testPolaronPlumbing 0 failures; phonon and charge examples bit-identical.

## 2026-12-01 (late night) - piece 3: six-mode Froehlich rate (with Claude)
- Push: SSH to GitHub blocked from the session; Israel to run `git push -u origin polaron-v10-07` on the Mac (GitHub not linked to Claude).
- Found: V3/Python rate Gamma = pi alpha w F(u) has a spurious pi (derivation and numerical check in DECISIONS).
- Added: G4LatticeLogical LO modes (AddLOMode, getters, Dump), reader keyword `loMode`, G4LatticePhysical forwarders; G4CMPLOPhononRate (ModeRate, TotalRate = thinning bound, DirectionAveragedRate, ModeWeight, Threshold = next LO energy above E, as in G4CMPInterValleyRate); six sapphire modes in Al2O3/config.txt.
- Tests: tests/testLOPhononRate 0 failures (F(u) identities and asymptotics; golden-rule quadrature vs alpha w F(u) at u = 1.1, 2, 5, rel. diff 4e-5, 3e-6, 8e-5; Bose factor; six modes, alpha_eff 1.2123, thresholds 48 / 59.7 / none above 112 meV; Dump; weights; Rate(G4Track)). Other tests 0 failures; examples bit-identical; Al2O3 loads.
- Sapphire rates at 20 mK (unit weights / direction-averaged): 0.06 eV 1.9 / 1.3 per ps; 0.1 eV 24 / 11; 0.2 eV 467 / 237; 0.5 eV 501 / 255; 1 eV 450 / 229; 3 eV 343 / 175 per ps, i.e. LO emission times ~2-4 fs above 0.2 eV.
- Next: piece 4, BareToPolaron (e -> large polaron; h self-traps at creation, energy to local phonons; test: zero hole drift steps).

## 2026-12-02 (night) - piece 4: BareToPolaron (Israel + Claude)
- Recorded Israel's decisions: e- converts below 48 meV; hole self-traps at creation, energy to phonons (switch), holeSelfTrap 0.77 eV (citation needed); momentum kept, E' = p^2/2m_p, rest deposited locally.
- Added: G4CMPBareToPolaron (bare e-/h+, polar lattices only, RNG-free step length); G4CMPHolePolaronRest (at-rest, h-polaron); /g4cmp/holeEnergyToPhonons + $G4CMP_HOLE_TO_PHONONS; lattice holeSelfTrap; subtypes 322, 323; Al2O3 config holeSelfTrap 0.77 eV.
- Found: Geant4 deletes zero-energy secondaries without an at-rest process, so the h-polaron created at rest vanished (first run of the new test: 0 h-polaron steps). Fixed with G4CMPHolePolaronRest.
- tests/testBareToPolaron (full Geant4 run, 10 mm sapphire cube, 20 mK): A holes 9 eV + phonons: 1 zero-length conversion step, 1 h-polaron at the same point with one at-rest step, 281 phonons per hole carrying 9.77 eV (rel. error ~2e-12); B switch off: local deposit 9.77 eV; C e- 30 meV: converts at step 1, E' = 25.0 meV (= m*/m_p x E), direction kept; D e- 9 eV: no conversion at >= 48 meV, none missed below. 0 failures.
- Regression: all four new tests 0 failures; testHVtransform 53 (baseline); phonon and charge examples bit-identical to g4cmp-V10-07-01. Build 0 warnings.
- Next: piece 5, LO emission process (G4CMPLOPhononRate + thinning with cos^2/sin^2), so 9 eV electrons cascade by LO emission instead of the acoustic (Luke) path; plus configurable e-polaron mass and TimeStepper fix.

## 2026-12-02 overnight (night/2026-12-02, Claude; tasks from docs/NEXT.md)
- Branch night/2026-12-02 off polaron-v10-07 (791c6adb). No push, no deletes, other branches untouched.
- Task 2 done (4452a64b): lattice keyword polaronMass_e; G4CMPBareToPolaron uses it for E' and sets the polaron's dynamic mass (particle mass only as fallback); Al2O3 0.300. testBareToPolaron: dynamic mass = lattice value; mass source check (unset -> particle, 0.31 -> 0.31).
- Task 1 done: G4CMPLOPhononEmission (subtype 324) on bare electrons; /g4cmp/loEnergyToPhonons ($G4CMP_LO_TO_PHONONS); BareToPolaron threshold tolerance 1e-6 relative.
- tests/testLOPhononEmission (full run, 10 mm sapphire cube, 20 mK, Luke and time stepper inactivated): every emission Delta E = one LO energy (1e-9 rel.), p' on the band, direction changes; rejected attempts unchanged; local deposit / phonon secondaries = hbar w; all electrons convert below 48 meV. 0 failures. 2000 electrons in 6.7 s.
- Thinning acceptance 0.506 (Geant4) / 0.509 (Python) at the 9 eV cascade; matches the direction-averaged/unit-weight rate ratio (229/450 = 0.51 at 1 eV).
- Independent Python Monte Carlo (docs/validation/lo_cascade_compare.py, written from DECISIONS, 20000 e-) vs Geant4 (2000 e-), docs/validation/lo_cascade_compare_2026-12-02.txt: emissions per mode 0.44/1.69/1.75/0.20/23.4/55.2 (48/59.7/63.3/78.1/109/112 meV), total 82.64 vs 82.67; time to < 48 meV mean 1.07 vs 1.13 ps, median 0.573 vs 0.568 ps, p90 1.25 vs 1.32, p99 9.2 vs 9.6 ps; energy at conversion 22.8 vs 23.1 meV. Max |z| = 2.11 (48 meV mode count). AGREE.
- Bugs found and fixed during validation:
  1. Rejected attempts change Ekin by ~1e-12 relative (Geant4 bookkeeping; same in upstream Luke); test classifies with a relative tolerance.
  2. Threshold coincidence (111.3 - 63.3 = 48.0 meV): electrons stuck at threshold (rate -> 0) for up to 7.9 ns, ending at 2e-10 eV; first fix (1e-9 tolerance) too tight because rounding accumulates to ~5e-9 over ~80 emissions; 1e-6 (48 neV) fixes it (max time 7880 -> 78 ps).
  3. Upstream electron MapPtoEkin cancellation visible at E' < 3 meV (~4e-9 on p^2); test tolerance energy-dependent.
- Regression: all five new tests 0 failures; testHVtransform 53 (baseline); latticeVecs identical; phonon and charge examples bit-identical to g4cmp-V10-07-01; build 0 warnings.
- Physics result (sapphire, 20 mK, LO only): a 9 eV electron emits ~83 LO phonons (two thirds in the 112 meV E perp c mode) and becomes a polaron at ~23 meV after ~0.6 ps (median); the tail (p99 ~9 ps) comes from electrons just above 48 meV where the emission rate vanishes. With Luke active, acoustic emission will shorten that tail.
- Not done (per NEXT.md): polaron acoustic scattering and the TimeStepper fix (need Israel's decision).
- To merge: review on the Mac (`git log polaron-v10-07..night/2026-12-02`), then fast-forward polaron-v10-07.

## 2026-12-02 (morning) - Mac build on Geant4 10.7.4 (Israel + Claude)
- night/2026-12-02 fast-forwarded into polaron-v10-07 and pushed by Israel (92ff6454). Work tree on the Mac: ~/Documents/G4CMP_polaron (git worktree).
- Mac build against ~/Geant_11_for_tutorials_install failed to link: ld: framework 'AGL' not found (AGL removed from current macOS SDKs). Switched to ~/Desktop/geant4Ins (10.7.4), as the V3 build used. Under zsh, geant4.sh and g4cmp_env.sh only self-locate when sourced from their own directory; without that, CMake still picked up Geant 11 from the shell and the tests could not find Al2O3/config.txt.
- On 10.7.4: testHoleMassTensor and testPolaronPlumbing 0 failures; testLOPhononRate aborted: unit 'meV' not in the Units Table (10.7 lacks it).
- Fix: loMode energies in eV in config.txt; G4LatticeLogical::Dump() writes loMode in eV; testLOPhononRate checks the new Dump string; validation macros use 0.001 eV. Cloud (11.3.2): all five tests 0 failures. Mac (10.7.4) rerun pending.- Mac rerun: TRACK101 "Secondary buffer is full. The track is deleted!" Geant4 10.7 sizes the secondary buffer with SetNumberOfSecondaries() and drops anything beyond it; Geant4 11 grows it. ConvertHole added the hole polaron after partitioner->GetSecondaries(&aParticleChange) had sized the buffer for the phonons only, so on 10.7 the trapped hole was deleted. Fix: phonons into a local vector, SetNumberOfSecondaries(nPhonons+1); ConvertElectron declares its one secondary. LOPhononEmission was already correct (phonons only). Cloud (11.3.2): five tests 0 failures. Mac rerun pending.- Mac (10.7.4) rerun after both fixes: all five tests 0 failures; only the expected Lattice012 warning. Branch builds and passes on 10.7.4 (Mac) and 11.3.2 (cloud).
- Decisions recorded (DECISIONS.md): polaron acoustic scattering (Xi 19 eV, m* 0.30, l0 4.1 um, sub-sonic ballistic); trapped-hole registry feeding Coulomb field, recombination at a* = 1.8 nm and Shockley-Ramo; Krupka 1999 citation (journal confirmed, numbers to check); threshold tolerance 1e-6 confirmed. Numbers re-derived: l0 4.09 um, thresholds 107 / 31.1 ueV, a* 1.81 nm.

## 2026-12-02 (late morning) - piece 5b: e-polaron Luke scattering (Claude, Israel's decisions)
- Lattice: l0_ep (G4LatticeLogical/Physical, reader key, Dump). Al2O3: l0_e 7.047 um, l0_ep 4.078 um (= l0_e (0.25/0.30)^3), Esound = 107.0 ueV.
- G4CMPLukeEmissionRate, G4CMPLukeScattering: e-polaron branch (k = p/hbar, polaron mass, l0_ep, P = hbar k). G4CMPTimeStepper: e-polaron mass, l0_ep, charge sign (was treated as a hole). G4CMPProcessUtils::GetElectronPolaronMass(). G4CMPPhysics: e-polaron gets TimeStepper + Luke.
- Found: polaron energy recomputed each step with sqrt(p^2+m^2)-m; 8e-8 relative change on a 1 nm step at 80 ueV. Fixed for polarons in G4CMPVDriftProcess::FillParticleChange (stable form); field energy balance improved from 3.3e-6 to 2.7e-8.
- Test bookkeeping: G4CMP deposits NIEL, which Geant4 keeps out of GetTotalEnergyDeposit(); energy balances must sum total + NIEL.
- tests/testPolaronLuke (new): l0_ep vs formula and ratio; 80 ueV polaron ballistic, no Luke, energy constant; 2 meV polaron: mean distance to first emission 6.26 +- 0.31 um vs lambda = v/Gamma = 6.23 um (400 events), energy conserved per emission (8e-17), no emission below 107 ueV, deposits + phonons = E0; 1 V/m field: deposits + phonons = E0 + qE.dr to 2.7e-8 with q = -e. ~3 emissions per 2 meV polaron; energy at the surface 2-159 ueV (mean 74).
- Regression (11.3.2): all six polaron tests 0 failures; testHVtransform 53 (baseline); phonon and charge examples bit-identical to g4cmp-V10-07-01.
- Cloud Geant4 10.7.4 build started (GCC 13 needs -include cstdint for 10.7's CLHEP).- Mac (10.7.4): all six polaron tests 0 failures (Israel).
- Decision: LA-only polaron emission. Upstream Luke created phonons with DOS-chosen polarization; e-polaron Luke phonons now LA (test 3e). New numbers (RNG sequence changed): first-emission distance 6.37 +- 0.31 um vs 6.23 um; field balance 1.1e-7. Ge/Si examples bit-identical.
- Mac (10.7.4) after the LA change: Israel to rerun.

## 2026-12-02 (midday) - trapped-charge registry (Claude, Israel's decisions)
- Decision recorded: Coulomb field from all trapped charges with sign, R_cut default 3 r_c(T) (81 um at 20 mK) with a 10 um floor, convergence test at 1, 3, 10 r_c and ~5 um; image charges later.
- New G4CMPTrappedChargeRegistry (see DECISIONS.md); hooks in G4CMPHolePolaronRest and G4CMPDriftTrappingProcess.
- Found: G4CMPVDriftProcess minimum-step guard (G4CMP_MIN_STEP, off by default) used the hole l0 for e-polarons (121 nm instead of 4.08 um); fixed.
- tests/testTrappedChargeRegistry (new): FindNear = brute force in 1800 comparisons (2000 charges, radii 0.5 um - 2 mm, cells 1 um - 1 mm, volume filter); deactivation; cell-size rebuild; full run: one +e entry per hole event at the h-polaron rest point and time, empty at each event start; bare electrons with a 1 nm trapping length registered with -e at the trap point (10/10 events).
- Regression (11.3.2): seven polaron tests 0 failures; testHVtransform 53; Ge/Si examples bit-identical.

## 2026-12-02 (afternoon) - Coulomb field on e-polarons (Claude, Israel's decisions)
- Decision: transport in the trapped-charge field through G4CMP's field machinery (option a), per-track switch so only e-polarons feel it.
- New G4CMPCoulombField; G4CMPFieldManager wraps the user field in it (constructor) and switches the term per track (ConfigureForTrack). Lattice: epsilon_perp, epsilon_par, captureRadius (Al2O3: 9.2725, 11.3486, 1.8 nm); config: coulombCutoff (auto 3 r_c(T), 10 um floor; 244.3 um at 20 mK).
- Design fix during implementation: the cutoff is on rho = sqrt(eps r.eps^-1.r) (an equipotential), not |r|, so the truncated field is conservative.
- Found: G4CMPFieldManager's constructor wraps the field itself, so the first version (wrapper only in ConfigureForTrack) never applied the trapped-charge term; caught by the sampled fly-by test (r_min = b exactly).
- tests/testCoulombField (new): field along c and in-plane vs analytic to 2e-13 with a rotated solid; E = -grad V to 9e-9; cutoff equipotential and continuous; auto cutoff and floor; capture clamp; filters; disabled = wrapped field. Full run, 80 ueV e-polaron past a trapped charge in the basal plane (0.1 um steps): r_min 19.4473550 um vs Kepler 19.4473521 (+e) and 20.5499029 vs 20.5498956 (-e); KE + U constant to 9e-8 ueV (+e) and 1e-5 ueV (-e).
- Cloud Geant4 10.7.4 build completed (GCC 13: -include cstdint for both Geant4 and G4CMP). All eight polaron tests 0 failures on 10.7.4 and 11.3.2; testHVtransform 53; Ge/Si examples bit-identical.
- Mac (10.7.4): all eight polaron tests 0 failures (Israel).

## 2026-12-02 (late afternoon) - recombination at trapped holes (Claude, Israel's decisions)
- Decisions recorded: release -U(capture) from all registry charges; capture rule and step limits; bound-pair time limit 1 ms (cascade capture as the physical mechanism, effective rate later if needed).
- New G4CMPPolaronRecombination (subtype 325) on e-polarons; config polaronMaxTime; G4CMPCoulombField: Rho(), DistanceToCapture(), true field down to r_cap/2.
- Found and fixed during testing: (1) capture bound used the c-axis extent (1.89 nm) in-plane (1.71 nm), polaron entered the held-field region: +80 ueV per capture; (2) grazing approach: Zeno steps (3.7 M steps); (3) Geant4 path-length integration through a turning point (p -> 0): 1.6 ueV, fixed with a 1% energy step limit. Test bug found: PreUserTrackingAction runs again when a track resumes after Luke secondaries (registered the hole twice).
- tests/testPolaronRecombination (new): C1 head-on capture, release = Egap - E_ST + KE0 + U0 to 1e-3 ueV of 8.33 eV, U(capture) -82.4 meV, drift 4e-9 ueV; C2 Luke on, 20/20 captured, Luke + release = E0 per event; C3 repulsive (b = 0.3 um) no capture, deposit = KE0 + U0 to 6e-5 ueV; C4 circular orbit at 10 um (7 ueV), time limit 200 ns -> one bound pair, -e registered, radius constant to 5e-11.
- All nine polaron tests 0 failures on Geant4 10.7.4 and 11.3.2; testHVtransform 53; Ge/Si examples bit-identical.
- Mac (10.7.4): all nine polaron tests 0 failures (Israel), f883f00c.

## 2026-12-03 (night run, started 2026-12-02 16:10) - thesis verification figures
- Branch night/2026-12-03 off polaron-v10-07 (f883f00c). docs/NEXT.md replaced by Israel's task list (verification figures H1-H2, P1-P4, S1-S3). Rules: only these tasks, no physics changes, disagreements logged and the task stopped, no push.

- What ran: tests/verifyPolaron (modes H1, H2, P, S1, S2, S3; seeds 1001-1006) on Geant4 11.3.2 and 10.7.4, code at 0c2db021 (no physics changes on this branch), via docs/verification/run_all.sh; Python LO-cascade MC (docs/verification/lo_cascade_python.py, seed 20261202, 20000 e-); figure scripts make_<ID>.py from the CSVs only. Both Geant4 versions give identical numbers with the same seeds.
- Where: data docs/verification/data/<ID>.csv (11.3.2) and <ID>_g4-10.7.4.csv; figures docs/verification/figures/<ID>.png/.pdf (11.3.2) and figures/g4-10.7.4/ (VERIFY_SUFFIX=_g4-10.7.4); run logs docs/verification/logs/. CSV headers carry ID, commit, Geant4 version, seed and units.
- H1 hole velocity vs momentum direction: PASS. Max |theta_v - ref| = 1.25e-12 deg (tan theta_v = (m_par/m_perp) tan theta_p, p read as crystal momentum P_Q). First transport step follows the map direction (by construction). Finding, not a failure: transport speed / map speed = 0.61-2.55; bare-hole transport takes the direction from the map but uses an isotropic E(p) and no ProposeMass, so the speed does not follow the tensor.
- H2 anisotropic drift: DISAGREES, task stopped, no figure (make_H2.py prints the numbers and exits 1). Drift within 1.2 deg of E at all field angles vs reference 41.7 deg off E at 45 deg; v(E||c)/v(E perp c) = 0.993-1.004 vs reference 17.5; |v| 12.7-14.2 km/s. Same cause as the H1 speed finding: bare-hole transport in a field does not use the mass tensor. Not fixed (rule: no physics). Needs a decision.
- P1 LO cascade vs Python MC: median time to conversion 0.570 vs 0.568 ps; histogram chi2/ndf = 17.2/23; KS D = 0.0284, p = 0.105. Tail with 2000 e-: P(t > 20 ps) z = -4.73 (1 event); 20000-e- cross-check run: p99 9.654 vs 9.592 ps, tail z within 1.8, KS p = 0.07; the 2000-e- tail was a fluctuation (the figure uses the 2000-e- run).
- P2 LO phonons per mode: chi2/ndf = 2.4/6, max |z| = 0.91; total 82.67 vs 82.67 per e-; acceptance 0.5075 vs 0.5091.
- P3 conversion: energy at conversion 23.70 vs 23.12 meV (z = +1.75), histogram chi2/ndf = 25.6/24; E'/((m/m*)E) - 1 within -1.7e-8 .. +5.75e-8; holes: 281 phonons each, 9.770 eV, max |dE| 1.9e-11 eV, one hole polaron at rest per event.
- P4 energy conservation: e- (out - E0)/E0 = +2.5e-11 mean (max 3.1e-11), attributed to the upstream electron E(p) sqrt(p^2+m^2)-m cancellation (the polaron stable form does not cover bare electrons); h+ -1.9e-12. Unverified: the attribution is by magnitude, not traced step by step.
- S1 LO emission rate: grid vs analytic max relative 1.9e-13; MC chi2/ndf = 9.0/12, max |z| = 1.43 (1/<t1> vs unit-weight total; acceptance x rate vs direction-averaged rate).
- S2 polaron Luke emission: threshold 106.98 ueV; no emissions at 50 and 100 ueV; mean free path 150 ueV - 10 meV vs v/Gamma chi2/ndf = 3.3/6, max |z| = 1.25 (4000 per energy). An earlier 400-per-energy run had z = -2.67 at 10 meV; statistical (gone at 4000).
- S3 Coulomb: fly-by r_min 19.4473550 / 20.5499029 um vs Kepler 19.4473521 / 20.5498956 (+e / -e), |r - r_conic| <= 1.2e-5 nm, |KE + U - E0| <= 2.2e-12 ueV; capture 20/20, 2.5 Luke emissions per event, |out - E0| <= 2.3e-8 ueV (E0 = 8.329599 eV, U0 = -701.258 ueV); orbit at 10 um: max |r - r0| = 4.6e-7 nm over 200 ns, bound pair registered.
- Harness fixes during the night (scripts/test code only): genfromtxt skip_header; CSV precision 15; S1 columns named by mode energy; exact hbar and CLHEP eps0 in the Python references; S3 U0 computed in onTrackStart; capture start made bound; capture trajectory thinned (250 MB -> 6 MB).
- Notes: em0003 warning (G4LEDATA missing, from G4StepLimiterPhysics) is harmless here. A `rm -rf figures/*` was blocked by the safety check and not retried; figures were overwritten instead. tests/verifyHoleTensor.cc (first H1 harness, superseded by verifyPolaron H1) left untracked, not deleted. PNGs and logs are matched by .gitignore and were added with -f.
- Not in this round (per NEXT.md): R_cut convergence, Shockley-Ramo.

## 2026-12-02 (evening) - bare holes with the mass tensor (Claude, Israel's decisions)
- Branch hole-tensor-field off night/2026-12-03 (has the verification harness). Decisions recorded: tensor transport for bare holes (equation of motion, energy, effective mass, band speed, creation/stacking), Herring-Vogt hole Luke, /g4cmp/holeSelfTrapping switch (default true).
- Code: G4CMPEqEMField::EvaluateHoleRhs (dp/dt = m_h M^-1 qE); G4CMPVDriftProcess::FillParticleChange (band energy, m_eff, ProposeVelocity); G4CMPStackingAction, G4CMP::CreateChargeCarrier (m_eff, UseGivenVelocity); G4CMPProcessUtils (Ekin, velocity); G4CMPLukeScattering and G4CMPLukeEmissionRate (HV frame); G4CMPTimeStepper (field step limit for tensor holes); G4CMPConfigManager/Messenger, G4CMPBareToPolaron (switch). All gated on HasHoleMassTensor(), so isotropic hmass is the upstream path.
- Found: (1) after the tensor energy, upstream hole Luke would no longer conserve energy (scalar recoil) - hence HV Luke; (2) Geant4 moved holes at p/m_eff outside a field (H1 speed ratio 0.61-2.55) - band speed now given to Geant4; (3) upstream TimeStepper field limit is a time used as a length, never limits; tensor holes turning through small |v| gave up to 1 meV per-step errors - own limit 0.01 v^2/|a|.
- tests/testHoleTensorTransport (new): switch on/off; ballistic below the 345.6 ueV HV threshold, speed = |MapPtoV_hole| to 2e-16, energy constant; field acceleration from 10 ueV: r(t) = v0 t + 1/2 M^-1 eE t^2 to 1.5e-7 of 4.8 mm, Ekin = E0 + eE.dr to 1.1e-7, drift 41.73 deg from E; Luke: mean first path / (v/Gamma_HV) = 0.996 +- 0.05, energy per emission 9e-16, deposits + phonons = E0 (+ Egap/2 at absorption, upstream) to 1.8e-9 ueV; field + Luke balance 8.9e-10 relative. 0 failures on 11.3.2 and 10.7.4 (106 s; the step limit costs ~5x on field runs).
- Verification rerun (11.3.2, scratch copy, committed data unchanged): H1 run speed / map speed = 1.0000 (was 0.61-2.55), direction 1.25e-12 deg. H2: drift angle at 45 deg 41.58-41.84 vs 41.73, |angle error| <= 2.8 deg (perp_c, statistical, n = 200); speed ratio 4.36-4.49 vs the 17.5 in make_H2.py, which assumes ohmic mobility; Luke-saturated drift gives sqrt(17.5) = 4.18 x weak field factor; in the HV frame v_HV || E_HV within 1.5 deg and |v_HV| is one function of |E_HV| (e.g. 12769 vs 12830 m/s at 1.18 vs 1.19 V/cm). H2 stays without a figure until Israel decides the reference. P1-P4, S1-S3 identical to the night run except holes: P3 max |dE| 1.9e-11 -> 1.1e-14 eV, P4 h+ residual -1.9e-12 -> +1.2e-15 (band energy is cancellation-free).
- Regression: all ten polaron/hole tests 0 failures on 11.3.2 and 10.7.4; testHVtransform 53 (baseline); Ge/Si charge (fast.mac, single.mac) and phonon examples bit-identical to g4cmp-V10-07-01.
- H2 reference changed (Israel OK, DECISIONS.md): direction vs M^-1 E and collapse in the HV frame. Data and figures regenerated for all modes at 8a208ad1 on 11.3.2 and 10.7.4 (identical numbers; Python MC P_python.csv unchanged). H2: (a) signed deviation from M^-1 E and out-of-plane component chi2/ndf = 16.3/18, max |z| = 2.63; (b) HV collapse chi2/ndf = 3.8/6, max |z| = 1.50, max angle(v_HV, E_HV) 1.5 deg; speed ratio 4.36-4.49 (printed only). H1 run/map speed 1.0000. P1, P2, S1-S3 as the night run; P3 holes max |dE| 1.1e-14 eV, P4 h+ +1.2e-15.

## 2026-12-03 (early morning) - Mac validation, sapphire example (Claude)
- Mac: hole-tensor-field b8fd1ad8 fetched (worktree ../Hole_Mass_tensor_G4CMP-holetensor, since docs/ is untracked on v3-full-polaron-scattering), built with 10.7.4: first run 8 + 1 failures because DYLD_LIBRARY_PATH pointed to /Users/quantum/Documents/G4CMP_polaron_install/lib (old libG4cmp, different G4CMPConfigManager layout: the holeSelfTrapping and loEnergyToPhonons switches wrote to the wrong members). With DYLD_LIBRARY_PATH = the build's library/: all ten tests 0 failures. Earlier Mac results may have used that install too (unverified). polaron-v10-07 fast-forwarded to b8fd1ad8 on the Mac (worktree /Users/quantum/Documents/G4CMP_polaron). Not pushed.
- Branch sapphire-example off hole-tensor-field. 55c5bb27: tensor-hole field step limit 0.1 rad (was 0.01; see DECISIONS). testHoleTensorTransport 0 failures on 11.3.2 and 10.7.4 (balance 9e-8, 27 s). H2 regenerated at 55c5bb27 on both versions (identical): (a) chi2/ndf 17.8/18, max |z| 2.34; (b) 9.9/6, max |z| 2.29; ratio 4.38-4.46.
- examples/sapphire (g4cmpSapphire): see README.md there. Built and run on 11.3.2 and 10.7.4 (macros use eV: 10.7 has no meV). Results (11.3.2, 0.5 mm slab, 20 mK):
  - trajectories.mac (38 s): e- 1 eV -> polaron in 0.35 ps (34 LO phonons), polaron to the electrode opposite to E (100 V/cm: 6.8 ns, 625 Luke phonons); holes self-trap at creation (default); bare holes go with E; E perp c: 820 ns to the side wall, wide spread along c. Same fates on 10.7.4.
  - vdrift.mac (24 min): e- polaron 16.8, 19.6, 23.6, 29.0, 36.5, 44.6, 57.1 km/s at 1, 3, 10, 30, 100, 300, 1000 V/cm, isotropic (v_par/v_perp 0.98-1.005); bare holes along c 20.7-42.3 km/s, perpendicular 4.86-8.21 km/s, ratio 4.25 -> 5.15. Polaron drift faster than v_L: flagged in DECISIONS Open.
  - hit.mac (1 keV, 1 um cloud, 100 V/cm, 20 events, 9.5 min): 37.3 pairs/event (27 eV/pair), bare e- lifetime median 0.50 ps, all holes self-trapped, 745/746 e-polarons at the bottom electrode (one recombined), arrival median 6.9 ns, lateral spread median 27 um. A 10 keV point deposit ran > 5 min per event (polarons orbiting 125 holes on one site) - hence the cloud and 1 keV default.
- Note: the vdrift/hit/traj CSVs from the 11.3.2 runs carry commit b8fd1ad8 in their header, but ran with the 0.1 rad limit before it was committed as 55c5bb27; the 10.7.4 trajectories carry 55c5bb27. Example outputs are not committed (regenerated by the macros).
- spot.mac / plot_spot.py (Israel: Ge-valley-type picture): bare holes 1 meV, isotropic directions, point source, c along x (in plane), 100 V/cm along z, 300 each. Without Luke: ellipse elongated along c; outline 83.7 x 20.0 um (ratio sqrt(6.3/0.36) = 4.18) from a direct calculation (dP/dt = qE, P = M v); simulation std x 11.75 / y 6.67 um vs direct 11.19 / 6.81 um, mean arrival 1.336 vs 1.338 ns, KS distance x 0.031, y 0.094 (n = 300, p ~ 0.01 for y: borderline, more events needed to tell). With Luke: std x 22.8, y 5.2 um (ratio 4.4), arrival 41 ns. With c along the field the spot is a circle; electron polarons are isotropic (circle).

## 2026-12-04 - night run: R_cut convergence (Israel's Mac; Claude wrote this report)
- NEXT.md approved 2026-12-03 16:52 (revised: 1 us bound limit, sources 1 and 3 keV, 0 V/cm). Branch night/2026-12-04: 45a11d78 NEXT.md, 1d3454e8 example prep (fate boundPair, CPU per event), c0e1ce9f scripts (rcut_run.sh, rcut_aggregate.py, make_Rcut.py).
- Cloud timing probes (11.3.2): 10 keV at 1 ms > 15 min/event, at 1 us ~38 min; 1 keV ~80-110 s; 3 keV (source B) > 10 min/event -> B dropped (NEXT.md stop rule). The cloud runs (5 points, 2 cores) were stopped and the scan moved to Israel's Mac (Israel: large simulations on his Mac from now on).
- Mac (Geant4 10.7.4, c0e1ce9f, 10 cores, xargs -P 2), docs/verification: for rc in 20000 300 100 30 10 5; do echo "A $rc"; echo "C $rc"; done | xargs -P 2 -n 2 sh -c './rcut_run.sh $0 40 $1'. N = 40 events per point, seeds 101 (A), 103 (C). Wall per point: A 144-738 s (3.6-17.9 s/event), C 145-363 s. All points finished except A 100 um (hang, below). Then rcut_aggregate.py A C; make_Rcut.py.
- Table (fractions of electron polarons, binomial or event-to-event error, whichever larger; ~1450-1500 pairs per point):
  A (1 keV, centre):   R_cut 5/10/30/300/all: recombined 0.100/0.209/0.288/0.370/0.377; top 0.415/0.358/0.350/0.300/0.296; bottom 0.447/0.394/0.324/0.260/0.260; walls 0.038/0.039/0.032/0.036/0.022; bound at 1 us 0/0/0.005/0.035/0.046; time limit 0; mean |dr_e| 920/798/731/660/591 um.
  C (1 keV, 5 um below top): R_cut 5/10/30/100/300/all: recombined 0.092/0.177/0.196/0.196/0.200/0.215; top 0.621/0.568/0.624/0.643/0.635/0.613; bottom 0.266/0.243/0.166/0.145/0.150/0.159; walls 0.020/0.012/0.014/0.014/0.015/0.010; bound 0/0/0/0.001/0/0.003; mean |dr_e| 461/380/309/297/303/278 um.
- Verdict: converged by the NEXT.md criterion (300 um vs all pairs: A max |z| 1.95 (walls), C 1.97 (bound)), marginally. Proposal in DECISIONS.md: R_cut >= 300 um. Physics: the long-range attraction of the hole cloud matters strongly up to ~Onsager scale (A recombined 10 % at 5 um -> 37 % at 300 um); near the surface (C) it saturates by ~30 um because the electrode takes most polarons. Figure: figures/Rcut.png.
- A 100 um: event 4 hung > 12 h (stepping in the trapped-charge field, sample in data/rcut/A_100um_hang_sample.txt); stopped, point skipped. See DECISIONS.md Open (proposed bound-energy criterion).
- Files: data/rcut/ (macros, logs, tracks and events CSVs of every point, per-charge final positions for Shockley-Ramo), data/Rcut_A.csv, Rcut_C.csv, logs/rcut_runs_mac.out.
