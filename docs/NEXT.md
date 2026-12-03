NEXT - overnight R_cut convergence test (approved by Israel 2026-12-03 16:52)

(The previous NEXT.md, the verification-figure task list of the 2026-12-03 night run, is in git history: commit 33099279.)

Branch: night/2026-12-04 from polaron-v10-07 (97c4f0c4). No pushes, no deletions. Edits only in examples/sapphire/, docs/verification/ and docs/LOG.md. Physics code (library/) is NOT changed.

Question
Does the result depend on R_cut (/g4cmp/coulombCutoff), the registry distance beyond which trapped-charge Coulomb forces on electron polarons are dropped? Scales: capture e^2/(4 pi eps0 eps E_kin) ~ 1.3 um; Onsager radius ~ 80 um at 20 mK. Expectation: converged only for R_cut >~ a few x Onsager radius.

Prep (examples/sapphire only)
- Fate boundPair: a polaron that ends at the polaron time limit (/g4cmp/polaronMaxTime) in G4CMPPolaronRecombination (today it is labelled "recombined").
- CPU seconds per event in <prefix>_events.csv.
- Source C position: 5 um below the top electrode (no qubit pad in the example).
- docs/verification/rcut_run.sh, rcut_aggregate.py, make_Rcut.py.

Runs
- R_cut = 5, 10, 30, 100, 300 um and 20 mm (= all pairs in the 10 x 10 x 0.5 mm slab).
- Sources, Gaussian cloud sigma 1 um, field 0 V/cm, seeds 1..N:
  A) 1 keV at the centre; B) 3 keV at the centre; C) 1 keV 5 um below the top electrode.
- /g4cmp/polaronMaxTime 1 us (bound pair at 1 us), /sapphire/maxTime 1.1 us; capture radius 1.8 nm from the lattice file.
  (1 ms bound limit and 10/100 keV sources were in the first draft; timing probes, 2026-12-03: 10 keV > 15 min/event at 1 ms, ~38 min at 1 us; 1 keV ~80 s at 1 us. See LOG.)
- Time one event of each source at R_cut = all pairs first; choose N so the whole set fits in 2 cores x 7 h, two jobs in parallel; log N and timings. N >= 20 per point; drop source B if it does not fit.

Outputs
- docs/verification/data/Rcut_<A|B|C>.csv, one row per (event, R_cut): n_pairs, recombined fraction, fractions at top / bottom / walls, bound fraction at 1 us, time-limit fraction, mean |r_final - r_0| for electrons and holes, CPU s/event.
- Per-charge final positions kept (example tracks CSVs) for Shockley-Ramo later.

Figure
make_Rcut.py -> figures/Rcut.png (+pdf): each observable vs R_cut (log x), one curve per source, binomial errors, CPU time on a second axis, fonts >= 16 pt.

Pass / stop
- Converged: the last two R_cut points agree within 2 sigma for every observable and source. Then propose (only) in DECISIONS.md the smallest R_cut within 2 sigma of all pairs.
- Stop early and log if one event takes > 10 min, or if bound + time-limit fraction > 20 % (then bound orbits, not R_cut, are the next issue).

Morning report (docs/LOG.md)
Commands, git hash, N, timings, the figure, the table, a one-line verdict.
