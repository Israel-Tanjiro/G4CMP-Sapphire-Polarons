# Sapphire (α-Al2O3) parameters in the code

Status legend: **measured** (experiment), **fitted** (fit of a model to data),
**estimated** (our estimate or a rule of thumb), **DFT** (first-principles
calculation), **user** (a run parameter with no single physical value),
**placeholder** (a value that no process reads, or one held until it is
cited). Where a status is "as given by Israel, not checked", the citation
has not been opened by Claude.

Location: `CrystalMaps/Al2O3/config.txt` (lattice), `G4CMPConfigManager`
(`/g4cmp/...`), `examples/sapphire` (`/sapphire/...`). Written 2026-12-04 at
branch polaron-impurity-trapping.

## Lattice and phonons (config.txt)

| Parameter | Value | Unit | Source | Status |
|---|---|---|---|---|
| Lattice (rhombohedral) | 4.778, 120° | Å, deg | config.txt comment: Wachtman et al.? (no citation in file) | measured; citation to add |
| Stiffness C11, C12, C13, C14, C33, C44, C66 | 495.0, 161.0, 111.1, -22.7, 499.9, 147.7, 166.7 | GPa | doi:10.1103/PhysRevB.29.2190 | measured |
| Anharmonic (dyn) β, γ, λ, μ | -27.02, -152.8, 139.8, 166.24 | GPa | "Simulating phonon propagation in new materials" (Israel, in preparation) | estimated |
| Isotope scattering B (scat) | 0.025e-42 | s³ | doi:10.1016/S0921-4526(02)00581-1 | measured |
| Anharmonic decay A (decay) | 12.7e-55 | s⁴ | in preparation (as above) | estimated |
| decayTT | 0.67 | – | not cited | estimated |
| LDOS, STDOS, FTDOS | 0.137, 0.511, 0.351 | – | not cited in file | estimated (computed from the elastic constants; to confirm) |
| Debye frequency | 8.41 | THz | not cited | measured? to cite |
| Longitudinal / transverse sound speed | 11200, 6040 | m/s | PhysRevB.29.2190 | measured |

## Charges (config.txt)

| Parameter | Value | Unit | Source | Status |
|---|---|---|---|---|
| Band gap (direct, Γ) | 9.1 | eV | French, J. Am. Ceram. Soc. 73, 477 (1990), 8.8 eV at 300 K extrapolated to 0 K | measured + extrapolated |
| Pair energy | 27.0 | eV | not cited in file | estimated |
| Fano factor | 0.382 | – | not cited in file | estimated |
| Electron band mass (isotropic) | 0.25 | m₀ | Heinz et al., PRL 90, 247401 | fitted |
| Electron acoustic deformation potential Ξ | 19 | eV | Heinz et al. (fit to mobility) | fitted |
| Hole acoustic deformation potential | 19 | eV | = electron value; no process reads it | placeholder |
| Hole mass tensor m⊥, m⊥, m∥(c) | 6.3, 6.3, 0.36 | m₀ | band-structure value used since 2026-12-02 (source to add here) | DFT? to cite |
| ε (scalar = √(ε⊥ε∥)) | 10.26 | – | Krupka et al., IEEE Trans. MTT 47, 752 (1999), 4.2 K | measured (table values still to check) |
| ε⊥, ε∥ | 9.2725, 11.3486 | – | Krupka et al. (as above) | measured (to check) |
| Capture radius a* = ε a₀ m₀/m* | 1.8 | nm | hydrogenic estimate | estimated |
| Electron polaron mass | 0.300 (range 0.29–0.32) | m₀ | 0.25(1+α_eff/6), Heinz et al. | fitted/estimated |
| Hole self-trapping energy E_ST | 0.38 (low variant 0.13; 0.77 uncited before 2026-12-04) | eV | Dicks & Shluger 2017, see below | DFT |
| LO modes (energy, α_s, polarization) | 109.0/1.025 ∥, 63.3/0.140 ∥, 112.0/1.145 ⊥, 78.1/0.006 ⊥, 59.7/0.068 ⊥, 48.0/0.017 ⊥ | meV, – | Heinz et al., PRL 90, 247401, Table I, α scaled by √0.25 | fitted (from IR data) |

### Hole self-trapping energy E_ST (literature range)

Since the commit after the λ scan (2026-12-04) the code uses 0.38 eV
(Dicks & Shluger); before, 0.77 eV (no citation). E_ST sets only the energy
released when a hole self-traps and the recombination release
E_gap − E_ST + U + E_kin; it does not change charge positions. The change
intentionally breaks bit-identity of the pure-crystal results (energy
partition and random-number sequence). Low variant: 0.13 eV.

| Value | Method | Reference | Status |
|---|---|---|---|
| 0.13 eV | HSE06 hybrid DFT | Varley et al. (as given by Israel; likely PRB 85, 081109 (2012)) | DFT; not checked |
| 0.38 eV | tuned hybrid DFT, hole on one O ion in α-Al2O3 | Dicks & Shluger, JPCM 29, 314005 (2017), doi:10.1088/1361-648X/aa7767 | DFT; abstract checked |
| – | ab initio polaron equations: highly anisotropic **large** hole polaron in rhombohedral Al2O3 | Zhang et al., PRB 113, 184119 (2026), doi:10.1103/hy7z-2fwl | DFT; abstract checked |

The Zhang et al. result questions the self-trapping-at-creation picture
(`/g4cmp/holeSelfTrapping true`, the default): a large polaron would move.
The mobile-hole variant (`holeSelfTrapping false`, bare holes with the mass
tensor) is the existing alternative.

## Run parameters (G4CMPConfigManager and examples/sapphire)

| Parameter | Default | Unit | Source / bound | Status |
|---|---|---|---|---|
| Temperature (`/sapphire/temperature`) | 20 | mK | qubit operating point | user |
| Coulomb cutoff (`/g4cmp/coulombCutoff`) | -1 → 3 r_c(T) (code); all pairs decided for single hits | µm | R_cut test 2026-12-04: minimum ≥ 4 r_c(T) (~330 µm at 20 mK) for multi-hit runs | user (decision recorded; code default not yet changed) |
| Bound-pair time limit (`/g4cmp/polaronMaxTime`) | 1 ms (code), 1 µs in the scans | – | numerical | user |
| Bound cascade (`/g4cmp/polaronBoundCascade`) | true | – | DECISIONS 2026-12-04 | model switch |
| Impurity mean free path λ_imp (`/sapphire/polaronImpurityMFP`, `$G4CMP_POLARON_IMPURITY_MFP`) | off (∞); finite recommended | µm | user parameter, unconstrained except λ_imp ≳ 0.1 µm (low-T mobility > 10⁴ cm²/Vs, Shan/Heinz; estimate). Dominant unknown transport parameter, to be constrained by the charge-jump comparison (see note below) | user |
| Polaron trapping length (`/sapphire/polaronTrappingMFP`, `$G4CMP_POLARON_TRAPPING_MFP`) | off (∞) | µm | user parameter, unconstrained | user |
| Bare e⁻/h⁺ trapping, trap ionization (`/g4cmp/eTrappingMFP`, ...) | off (∞) | mm | upstream; not applied to polarons | user |
| Carrier time limit (`/sapphire/maxTime`) | 1 | µs | numerical | user |

### Note: λ_imp and the pure crystal

The λ_imp scan (2026-12-04, source A, 1 keV, 0 V/cm, converged time
limits) gives a recombined fraction of 0.376 (∞), 0.398 (1 mm), 0.402
(100 µm), 0.532 (10 µm) and an electron displacement of 606 to 195 µm. In
the pure crystal (λ_imp = ∞) about 1.7 % of electron polarons stay bound to
the hole cloud for good (`cloud_bound`): an artefact of the idealization
(angular momentum conserved, LA-only Luke emission; TA emission is Open).
Realistic runs should use a finite λ_imp. Time limits: 10 µs for
λ_imp ≥ 100 µm and the pure crystal, 100 µs for λ_imp ≲ 10 µm
(t_max ≥ a few × L²/D, D = v λ_imp/3); see `examples/sapphire/macros/production.mac`.

## Derived in the code (not set directly)

| Quantity | Value | Note |
|---|---|---|
| Onsager radius r_c = e²/(4πε₀ ε̄ kT) | ≈ 83 µm at 20 mK | ε̄ ≈ 10.1–10.3 |
| Polaron acoustic scattering length l0_ep | from Ξ, ρ, m_pol | testPolaronLuke check 1 |
| Polaron Luke threshold ½ m_pol v_s² | 107 µeV | |
| Electron-polaron drift speeds | 17–57 km/s (1–1000 V/cm) | supersonic; open in DECISIONS |
