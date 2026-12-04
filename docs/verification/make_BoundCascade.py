#!/usr/bin/env python3
"""Hang fix Step 2 (DECISIONS 2026-12-04): bound cascade vs the R_cut test.

Before: data/Rcut_<S>.csv, R_cut = all pairs (night 2026-12-04, commit
98b45fca; no bound test; bound pairs end at the 1 us time limit).
After:  data/bcascade_<S>.csv, same sources, seeds, N and all pairs, with
/g4cmp/polaronBoundCascade on (rcut_run.sh with RCUT_DIR=bcascade, then
RCUT_DIR=bcascade rcut_aggregate.py).  Sources A (1 keV, centre) and C (1 keV,
5 um below the top electrode).

Pass (DECISIONS): total recombined (direct + bound_cascade) agrees with the
before value within errors (|z| <= 2, two-proportion test with pooled
fraction, sigma = max(binomial, event-to-event)); time-limit (boundPair)
fraction ~ 0 after; no hangs (every run finished: checked by the aggregator).
Figure: fractions before/after per fate and source, CPU per event.
"""
import numpy as np
import matplotlib.pyplot as plt
import vstyle as vs

ALL = 20000.0
FATES = [("recombined", "direct capture"), ("bound_cascade", "bound cascade"),
         ("TOTAL", "recombined total"), ("boundPair", "time limit (1 $\\mu$s)"),
         ("top", "top electrode"), ("bottom", "bottom electrode"), ("wall", "walls")]


def load(name):
    d, meta = vs.read(name)
    d = np.atleast_1d(d)
    d = d[d["Rcut_um"] == ALL]
    cols = d.dtype.names
    def frac(col):
        n = (d["n_recombined"] + (d["n_bound_cascade"] if "n_bound_cascade" in cols else 0)
             if col == "TOTAL" else (d[f"n_{col}"] if f"n_{col}" in cols else 0 * d["n_pairs"]))
        pairs = d["n_pairs"].sum()
        p = n.sum() / pairs
        fe = n / d["n_pairs"]
        se = fe.std(ddof=1) / np.sqrt(len(d))
        return p, max(np.sqrt(max(p * (1 - p), 1e-12) / pairs), se), pairs, se
    res = {c: frac(c) for c, _ in FATES}
    res["cpu"] = (d["cpu_s"].mean(), d["cpu_s"].std(ddof=1) / np.sqrt(len(d)))
    res["N"] = len(d)
    return res, meta


def z2(a, b):
    pa, _, na, sa = a
    pb, _, nb, sb = b
    pp = (pa * na + pb * nb) / (na + nb)
    s1 = max(np.sqrt(pp * (1 - pp) / na), sa)
    s2 = max(np.sqrt(pp * (1 - pp) / nb), sb)
    den = np.hypot(s1, s2)
    return (pb - pa) / den if den > 0 else 0.


out, ok = {}, True
for s in ("A", "C"):
    try:
        before, mb = load(f"Rcut_{s}.csv")
        after, ma = load(f"bcascade_{s}.csv")
    except OSError as e:
        print(f"{s}: missing data ({e})"); ok = False; continue
    out[s] = (before, after)
    print(f"\nsource {s}: before {vs.provenance(mb)}; after {vs.provenance(ma)}; "
          f"N {before['N']} / {after['N']}")
    for c, lab in FATES:
        z = z2(before[c], after[c])
        print(f"  {lab:24s} before {before[c][0]:.4f}+-{before[c][1]:.4f}  after "
              f"{after[c][0]:.4f}+-{after[c][1]:.4f}  z {z:+.2f}")
    zt = z2(before["TOTAL"], after["TOTAL"])
    # Bound pairs that sat at the 1 us limit before are expected to cascade
    # after, so the before total plus the bound fraction is printed too
    # (information; the pass criterion is the DECISIONS one above).
    pb = (before["TOTAL"][0] + before["boundPair"][0], np.hypot(before["TOTAL"][1],
          before["boundPair"][1]), before["TOTAL"][2], np.hypot(before["TOTAL"][3],
          before["boundPair"][3]))
    print(f"  info: before recombined + bound at 1 us {pb[0]:.4f}+-{pb[1]:.4f} vs after "
          f"total {after['TOTAL'][0]:.4f}  z {z2(pb, after['TOTAL']):+.2f}")
    tl = after["boundPair"][0]
    print(f"  CPU per event: before {before['cpu'][0]:.1f}, after {after['cpu'][0]:.1f} s")
    passed = abs(zt) <= 2 and tl < 0.005
    print(f"  PASS total recombined |z| {abs(zt):.2f} <= 2 and time-limit fraction "
          f"{tl:.4f} ~ 0: {passed}")
    ok &= passed
print(f"\nStep 2 overall: {'PASS' if ok else 'FAIL'}")

if out:
    fig, axs = plt.subplots(1, 2, figsize=(16, 6.5), gridspec_kw={"width_ratios": (3, 1), "wspace": 0.25})
    ax = axs[0]
    x = np.arange(len(FATES))
    for j, (s, (b, a)) in enumerate(out.items()):
        off = (j - 0.5) * 0.36
        col = (vs.BLUE, vs.VERMIL)[j]
        ax.errorbar(x + off - 0.08, [b[c][0] for c, _ in FATES], yerr=[b[c][1] for c, _ in FATES],
                    fmt="o", ms=8, color=col, mfc="white", label=f"{s}: before (time limit)")
        ax.errorbar(x + off + 0.08, [a[c][0] for c, _ in FATES], yerr=[a[c][1] for c, _ in FATES],
                    fmt="s", ms=8, color=col, label=f"{s}: after (bound cascade)")
    ax.set_xticks(x)
    ax.set_xticklabels([l for _, l in FATES], rotation=25, ha="right")
    ax.set_ylabel("fraction of electron polarons")
    ax.legend(loc="upper left", bbox_to_anchor=(0.12, 1.0), fontsize=16)
    ax.set_title("Electron-polaron fates, all pairs, 0 V/cm", loc="left", fontsize=16)
    cx = axs[1]
    for j, (s, (b, a)) in enumerate(out.items()):
        col = (vs.BLUE, vs.VERMIL)[j]
        cx.errorbar([0 + 0.1 * j, 1 + 0.1 * j], [b["cpu"][0], a["cpu"][0]],
                    yerr=[b["cpu"][1], a["cpu"][1]], fmt="o-", ms=8, color=col, label=s)
    cx.set_xticks([0, 1]); cx.set_xticklabels(["before", "after"])
    cx.set_ylabel("CPU per event (s)")
    cx.legend(fontsize=16)
    vs.save(fig, "BoundCascade")
