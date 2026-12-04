#!/usr/bin/env python3
"""R_cut convergence of the trapped-charge Coulomb field (docs/NEXT.md,
night 2026-12-04).

Data: data/Rcut_<SOURCE>.csv from rcut_aggregate.py (examples/sapphire,
0.5 mm slab, 20 mK, 0 V/cm, holes self-trapped at creation, electron
polarons in the Coulomb field of trapped charges within R_cut; bound pair at
1 us).  Sources: A = 1 keV at the centre, C = 1 keV 5 um below the top
electrode (B = 3 keV dropped: > 10 min per event).  R_cut = 20 mm is "all
pairs" (larger than the slab).

Per R_cut and source: electron-polaron fate fractions pooled over events,
p = sum(n)/sum(n_pairs), with binomial errors sqrt(p(1-p)/sum(n_pairs)) as
NEXT.md specifies; charges of one event are correlated, so the event-to-
event standard error is printed beside it (the larger one is used in the
test).  Mean |dr| per event: mean +- standard error over events.  CPU s per
event on a second axis.
Same seed for every R_cut of a source: only the first event starts
identically (the random sequence diverges once R_cut changes the tracking),
so the R_cut points are effectively independent samples.
Test between two R_cut points, fractions: two-proportion z with the pooled
fraction, sigma_i = max(sqrt(p_pool(1-p_pool)/pairs_i), event-to-event
standard error_i) (a fraction of 0 in one sample then gets a finite error).
Convergence (NEXT.md): the last two R_cut points (300 um and all pairs)
agree within 2 sigma for every observable and source.  Then the smallest
R_cut within 2 sigma of all pairs for every observable and source is
printed as a proposal (DECISIONS.md, proposal only).
"""
import numpy as np
import matplotlib.pyplot as plt
import vstyle as vs

SOURCES = {"A": ("1 keV, centre", vs.BLUE, "o"),
           "C": ("1 keV, 5 $\\mu$m below top", vs.VERMIL, "s")}
FRAC = [("n_recombined", "recombined"), ("n_top", "top electrode"),
        ("n_bottom", "bottom electrode"), ("n_wall", "side walls"),
        ("n_boundPair", "bound at 1 $\\mu$s")]
ALL = 20000.0

data, res = {}, {}
for s in list(SOURCES):
    try:
        d, meta = vs.read(f"Rcut_{s}.csv")
    except OSError:
        print(f"source {s}: no data"); SOURCES.pop(s); continue
    data[s] = np.atleast_1d(d)
    print(f"Rcut_{s} ({vs.provenance(meta)})")

for s, d in data.items():
    for rc in sorted(set(d["Rcut_um"])):
        e = d[d["Rcut_um"] == rc]
        npair = e["n_pairs"].sum()
        r = {"N": len(e), "pairs": npair, "cpu": (e["cpu_s"].mean(),
             e["cpu_s"].std(ddof=1) / np.sqrt(len(e)) if len(e) > 1 else 0.)}
        for col, _ in FRAC + [("n_timeLimit", "")]:
            p = e[col].sum() / npair
            sb = np.sqrt(max(p * (1 - p), 1e-12) / npair)
            fe = e[col] / e["n_pairs"]
            se = fe.std(ddof=1) / np.sqrt(len(e)) if len(e) > 1 else sb
            r[col] = (p, sb, se)
        for col in ("dr_e_um", "dr_h_um"):
            x = e[col][np.isfinite(e[col])]
            r[col] = (x.mean(), x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else 0.)
        res[(s, rc)] = r

print(f"\n{'src':3s} {'R_cut um':>9s} {'N':>4s} {'pairs':>6s} " +
      " ".join(f"{lab[:10]:>17s}" for _, lab in FRAC) +
      f" {'timeLim':>8s} {'dr_e um':>12s} {'cpu s/ev':>10s}")
for (s, rc), r in sorted(res.items()):
    print(f"{s:3s} {rc:9g} {r['N']:4d} {r['pairs']:6d} " +
          " ".join(f"{r[c][0]:.3f}+-{max(r[c][1], r[c][2]):.3f}"
                   .rjust(17) for c, _ in FRAC) +
          f" {r['n_timeLimit'][0]:8.3f} {r['dr_e_um'][0]:7.1f}+-{r['dr_e_um'][1]:4.1f}"
          f" {r['cpu'][0]:10.1f}")
    bt = r["n_boundPair"][0] + r["n_timeLimit"][0]
    if bt > 0.20:
        print(f"    STOP criterion: bound + time-limit fraction {bt:.3f} > 0.20")


def sig(r, c):
    return max(r[c][1], r[c][2]) if c.startswith("n_") else r[c][1]


def agree(a, b, cols):
    z = {}
    for c in cols:
        if c.startswith("n_"):
            pp = (a[c][0] * a["pairs"] + b[c][0] * b["pairs"]) / (a["pairs"] + b["pairs"])
            sa = max(np.sqrt(pp * (1 - pp) / a["pairs"]), a[c][2])
            sb = max(np.sqrt(pp * (1 - pp) / b["pairs"]), b[c][2])
        else:
            sa, sb = sig(a, c), sig(b, c)
        den = np.hypot(sa, sb)
        z[c] = abs(a[c][0] - b[c][0]) / den if den > 0 else 0.
    return max(z.values()), z


cols = [c for c, _ in FRAC] + ["n_timeLimit", "dr_e_um"]
conv, smallest = True, {}
for s in data:
    rcs = sorted(rc for (ss, rc) in res if ss == s)
    if len(rcs) < 2 or rcs[-1] != ALL:
        print(f"{s}: not enough R_cut points for the test ({rcs})"); conv = False; continue
    zmax, z = agree(res[(s, rcs[-2])], res[(s, rcs[-1])], cols)
    worst = max(z, key=z.get)
    print(f"{s}: last two points ({rcs[-2]:g} um vs all pairs): max |z| = {zmax:.2f} ({worst})")
    conv &= zmax <= 2.0
    ok = [rc for rc in rcs if agree(res[(s, rc)], res[(s, ALL)], cols)[0] <= 2.0]
    # smallest R_cut such that it and every larger one agree with all pairs
    good = [rc for rc in rcs if all(x in ok for x in rcs if x >= rc)]
    smallest[s] = min(good)
print(f"Converged (NEXT.md criterion): {conv}")
if conv and smallest:
    print(f"Proposal: R_cut = {max(smallest.values()):g} um (smallest within 2 sigma of all"
          f" pairs, all observables, sources {', '.join(smallest)})")

# Figure: 2 x 3 panels
fig, axs = plt.subplots(2, 3, figsize=(17, 10), gridspec_kw={"hspace": 0.35, "wspace": 0.32})
panels = FRAC + [("dr_e_um", r"mean $|\Delta r|$ e$^-$ ($\mu$m)")]
for ax, (col, lab) in zip(axs.flat, panels):
    for s, (slab, colr, mk) in SOURCES.items():
        rcs = sorted(rc for (ss, rc) in res if ss == s)
        y = np.array([res[(s, rc)][col][0] for rc in rcs])
        e = np.array([sig(res[(s, rc)], col) for rc in rcs])
        ax.errorbar(rcs, y, yerr=e, fmt=mk + "-", ms=8, lw=1.2, color=colr,
                    label=f"{s}: {slab}")
    ax.set_xscale("log")
    ax.set_xlabel(r"$R_{cut}$ ($\mu$m)")
    ax.set_ylabel(lab if col.startswith("dr") else f"fraction: {lab}")
    ax.axvline(80, color="0.6", ls=":", lw=1.2)
    ax.axvline(1.3, color="0.6", ls="--", lw=1.2)
    if col == "dr_e_um":
        cx = ax.twinx()
        cx.spines["right"].set_visible(True)
        for s, (slab, colr, mk) in SOURCES.items():
            rcs = sorted(rc for (ss, rc) in res if ss == s)
            cx.plot(rcs, [res[(s, rc)]["cpu"][0] for rc in rcs], mk + ":",
                    color=colr, mfc="white", ms=7, lw=1)
        cx.set_ylabel("CPU per event (s), open")
axs[0, 0].legend(loc="best", fontsize=13)
axs[0, 0].text(0.02, 0.02, "dotted: Onsager 80 $\\mu$m\ndashed: capture 1.3 $\\mu$m",
               transform=axs[0, 0].transAxes, fontsize=13, color="0.4")
fig.suptitle(r"$R_{cut}$ convergence: 0.5 mm slab, 20 mK, 0 V/cm; "
             r"all pairs plotted at 20 mm", y=0.96, fontsize=16)
vs.save(fig, "Rcut")
