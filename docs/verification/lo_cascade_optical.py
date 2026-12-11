#!/usr/bin/env python3
"""Item 4 of the DFT update (DECISIONS 2026-12-10): does non-polar optical
deformation-potential scattering change the LO cascade?

Independent Python Monte Carlo of the bare-electron cascade from 9 eV to the
polaron threshold (E < 48 meV), DFT parameter set (CrystalMaps/Al2O3):
  - isotropic relativistic band, m = 0.393 m_e
  - six Froehlich LO modes, alpha_s = Heinz Table I x sqrt(0.393) (as config),
    Gamma_s = alpha_s w_s F(E/hbar w_s), F(u) = (2/sqrt u) acosh(sqrt u),
    T = 20 mK (no absorption); final state as docs/validation/
    lo_cascade_compare.py (|q| log-uniform, cos^2/sin^2 thinning, c = z)
  - optional non-polar optical emission, one 51 meV mode, D0 = 2.93 eV/A:
      W(E) = D0^2 m^(3/2) sqrt(E - hbar w) / (sqrt2 pi hbar^3 rho w)
    (single isotropic band, N = 0), isotropic final direction.

Runs N electrons without and with the optical channel (same seed) and
compares the energy at conversion (mean, median, std, histogram), the time to
conversion and the LO phonon counts.  Criterion (Israel): if the mean
conversion energy shifts by < 5 %, document and leave the channel out;
otherwise implement it as a separate class, off by default.

Usage: python3 lo_cascade_optical.py [N] [OUT_PREFIX]
"""
import sys
import numpy as np

HBAR_EVS = 6.582119569e-16
HBAR = 1.054571817e-34
E_CH = 1.602176634e-19
ME = 9.1093837015e-31
MEC2 = 510998.95
M_BAND = 0.393
MC2 = M_BAND * MEC2
RHO = 3980.0                        # kg/m^3 (config comment value)
SCALE = np.sqrt(0.3932 / 0.25)      # alpha_s scaling used in the config
MODES = [(0.0480, 0.017, False), (0.0597, 0.068, False), (0.0633, 0.140, True),
         (0.0781, 0.006, False), (0.1090, 1.025, True), (0.1120, 1.145, False)]
HW = np.array([m[0] for m in MODES])
ALPHA = np.array([m[1] for m in MODES]) * SCALE
PAR = np.array([m[2] for m in MODES])
OMEGA = HW / HBAR_EVS
E_STOP = 0.048 * (1.0 + 1e-6)
HW_OP = 0.051
W_OP = HW_OP / HBAR_EVS
D0 = 2.93e10 * E_CH                 # J/m
C_OP = D0**2 * (M_BAND * ME)**1.5 / (np.sqrt(2) * np.pi * HBAR**3 * RHO * W_OP)


def F(u):
    out = np.zeros_like(u)
    ok = u > 1.0
    su = np.sqrt(u[ok])
    out[ok] = 2.0 * np.arccosh(su) / su
    return out


def p_of_E(E):
    return np.sqrt(E * E + 2.0 * E * MC2)


def rotate_about(v, axis, angle):
    axis = axis / np.linalg.norm(axis)
    return (v * np.cos(angle) + np.cross(axis, v) * np.sin(angle)
            + axis * np.dot(axis, v) * (1.0 - np.cos(angle)))


def orthogonal(v):
    x, y, z = abs(v[0]), abs(v[1]), abs(v[2])
    if x < y:
        return np.array([0.0, v[2], -v[1]]) if x < z else np.array([v[1], -v[0], 0.0])
    return np.array([-v[2], 0.0, v[0]]) if y < z else np.array([v[1], -v[0], 0.0])


def rate_op(E):                     # 1/s, E in eV
    return C_OP * np.sqrt((E - HW_OP) * E_CH) if E > HW_OP else 0.0


def cascade(rng, optical, E0=9.0, d0=(0.3, 0.4, 0.866)):
    E = E0
    d = np.array(d0, float); d /= np.linalg.norm(d)
    p = p_of_E(E) * d
    t = 0.0
    counts = np.zeros(6, int)
    nop = 0
    while E >= E_STOP:
        rates = ALPHA * OMEGA * F(E / HW)
        rop = rate_op(E) if optical else 0.0
        total = rates.sum() + rop
        t += rng.exponential(1.0 / total)
        if rng.random() < rop / total:          # non-polar optical emission
            Ef = E - HW_OP
            u = 2 * rng.random() - 1; ph = 2 * np.pi * rng.random()
            s = np.sqrt(1 - u * u)
            p = p_of_E(Ef) * np.array([s * np.cos(ph), s * np.sin(ph), u])
            E = Ef
            nop += 1
            continue
        s = rng.choice(6, p=rates / rates.sum())
        Ef = E - HW[s]
        pin, pout = np.linalg.norm(p), p_of_E(Ef)
        qmin, qmax = pin - pout, pin + pout
        q = qmin * (qmax / qmin) ** rng.random()
        cosT = np.clip((pin**2 + pout**2 - q**2) / (2 * pin * pout), -1, 1)
        phi = 2 * np.pi * rng.random()
        pdir = p / pin
        pf = rotate_about(pdir, orthogonal(pdir), np.arccos(cosT))
        pf = rotate_about(pf, pdir, phi) * pout
        qv = p - pf
        c2 = qv[2] ** 2 / qv.dot(qv)
        w = c2 if PAR[s] else 1.0 - c2
        if rng.random() >= w:
            continue
        counts[s] += 1
        p, E = pf, Ef
    return counts, nop, t, E


def run(n, optical, seed=20261210):
    rng = np.random.default_rng(seed)
    res = [cascade(rng, optical) for _ in range(n)]
    C = np.array([r[0] for r in res]); NOP = np.array([r[1] for r in res])
    T = np.array([r[2] for r in res]) * 1e12; E = np.array([r[3] for r in res]) * 1e3
    return C, NOP, T, E


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    prefix = sys.argv[2] if len(sys.argv) > 2 else None
    a = run(n, False)
    b = run(n, True)
    print(f"N = {n} electrons per variant, 9 eV, DFT set (m = {M_BAND}, alpha_eff "
          f"{(ALPHA[PAR].sum()/3 + 2*ALPHA[~PAR].sum()/3):.3f}), D0 = 2.93 eV/A at 51 meV")

    def line(name, x, y):
        sx, sy = x.std(ddof=1) / np.sqrt(len(x)), y.std(ddof=1) / np.sqrt(len(y))
        rel = (y.mean() - x.mean()) / x.mean() if x.mean() != 0 else np.nan
        print(f"  {name:28s} {x.mean():9.4f}+-{sx:.4f}  {y.mean():9.4f}+-{sy:.4f}  "
              f"shift {100*rel:+6.2f} %  z {(y.mean()-x.mean())/np.hypot(sx, sy):+6.2f}")
    print(f"  {'quantity':28s} {'LO only':>16s}  {'LO + optical':>16s}")
    line("E at conversion [meV]", a[3], b[3])
    line("time to conversion [ps]", a[2], b[2])
    labels = ["48", "59.7", "63.3", "78.1", "109", "112"]
    for i, lab in enumerate(labels):
        line(f"LO emissions, {lab} meV", a[0][:, i].astype(float), b[0][:, i].astype(float))
    line("LO emissions, total", a[0].sum(1).astype(float), b[0].sum(1).astype(float))
    print(f"  optical emissions per electron: {b[1].mean():.3f} (fraction of all "
          f"emissions {b[1].sum() / (b[1].sum() + b[0].sum()):.4f})")
    for q in (10, 50, 90):
        print(f"  E_conv p{q}: {np.percentile(a[3], q):.3f} vs {np.percentile(b[3], q):.3f} meV")
    print(f"  E_conv std: {a[3].std(ddof=1):.3f} vs {b[3].std(ddof=1):.3f} meV")
    edges = np.linspace(0, 48, 25)
    ha, _ = np.histogram(a[3], edges); hb, _ = np.histogram(b[3], edges)
    m = (ha + hb) > 0
    chi2 = np.sum((ha[m] - hb[m])**2 / (ha[m] + hb[m]))
    print(f"  E_conv histogram (24 bins, 0-48 meV): chi2/ndf = {chi2:.1f}/{m.sum()}")
    shift = abs(b[3].mean() - a[3].mean()) / a[3].mean()
    print(f"  mean conversion-energy shift {100*shift:.2f} % -> "
          f"{'< 5 %: document, leave out' if shift < 0.05 else '>= 5 %: implement (off by default)'}")
    if prefix:
        for tag, r in (("lo_only", a), ("lo_optical", b)):
            with open(f"{prefix}_{tag}.csv", "w") as f:
                f.write("event,n48,n59.7,n63.3,n78.1,n109,n112,n_optical,t_conv_ps,E_conv_meV\n")
                for i in range(n):
                    f.write(f"{i}," + ",".join(str(x) for x in r[0][i]) +
                            f",{r[1][i]},{r[2][i]:.8g},{r[3][i]:.8g}\n")


if __name__ == "__main__":
    main()
