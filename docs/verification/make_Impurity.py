#!/usr/bin/env python3
"""Task 4: electron-polaron fates vs the impurity mean free path lambda_imp.

Reads data/imp_A.csv (imp_aggregate.py) and the kills files
data/imp/A_lam*um_kills.csv.  Source A (1 keV, centre, seed 101, N = 40),
all pairs, 1 us bound limit, trapping off.

Prints per lambda: fraction of each fate (binomial or event-to-event error,
whichever larger), total recombination (direct + bound_cascade), time-limit
fraction (cloud_bound + time_limit_other), mean |dr| and path of the
electrons, impurity scatterings per polaron, CPU per event; for cloud_bound
kills the median E_kin, E_kin + U, distance to the cloud centre and angular
momentum about it.  Pass (Israel, Task 4): time-limit fraction ~ 0 and total
recombination stable vs lambda = inf (|z| <= 2).  Check: lambda = inf must
reproduce the bound-cascade Step 2 run (b64e7741) count for count.
Figure figures/Impurity_A.png/.pdf: fates vs lambda (log x; inf at right).
"""
import numpy as np
import matplotlib.pyplot as plt
import os
import vstyle as vs

SUB = os.environ.get("IMP_DIR", "imp")

d, meta = vs.read(f"{SUB}_A.csv")
d = np.atleast_1d(d)
lams = sorted(set(d["lambda_um"]), key=lambda x: np.inf if x < 0 else x)
FATES = [("recombined_direct", "direct capture"), ("bound_cascade", "bound cascade"),
         ("cloud_bound", "cloud bound (time limit)"), ("time_limit_other", "time limit, other"),
         ("trapped", "trapped"), ("top", "top electrode"), ("bottom", "bottom electrode"),
         ("wall", "walls"), ("other", "other")]


def frac(sel, n):
    pairs = sel["n_pairs"].sum()
    p = n.sum() / pairs
    fe = n / sel["n_pairs"]
    se = fe.std(ddof=1) / np.sqrt(len(sel)) if len(sel) > 1 else 0.
    return p, max(np.sqrt(max(p * (1 - p), 1e-12) / pairs), se), pairs, se


def z(a, b):
    pp = (a[0] * a[2] + b[0] * b[2]) / (a[2] + b[2])
    s1 = max(np.sqrt(pp * (1 - pp) / a[2]), a[3])
    s2 = max(np.sqrt(pp * (1 - pp) / b[2]), b[3])
    return (b[0] - a[0]) / np.hypot(s1, s2) if np.hypot(s1, s2) > 0 else 0.


def label(l):
    return "inf" if l < 0 else f"{l:g}"


print(f"source A ({SUB}): {vs.provenance(meta)}; {meta.get('g4cmp', '')}")
res = {}
for l in lams:
    s = d[d["lambda_um"] == l]
    r = {c: frac(s, s[f"n_{c}"]) for c, _ in FATES}
    r["total"] = frac(s, s["n_recombined_direct"] + s["n_bound_cascade"])
    r["tl"] = frac(s, s["n_cloud_bound"] + s["n_time_limit_other"])
    r["dr"] = (np.nanmean(s["dr_e_um"]), np.nanstd(s["dr_e_um"], ddof=1) / np.sqrt(len(s)))
    r["path"] = (np.nanmean(s["path_e_um"]), np.nanstd(s["path_e_um"], ddof=1) / np.sqrt(len(s)))
    r["imp"] = s["n_imp"].sum() / s["n_pairs"].sum()
    r["cpu"] = (s["cpu_s"].mean(), s["cpu_s"].std(ddof=1) / np.sqrt(len(s)))
    r["N"], r["pairs"] = len(s), int(s["n_pairs"].sum())
    r["counts"] = {c: int(s[f"n_{c}"].sum()) for c, _ in FATES}
    res[l] = r

ref = res.get(-1.0)
ok = True
for l in lams:
    r = res[l]
    print(f"\nlambda {label(l)} um: N {r['N']}, pairs {r['pairs']}, counts {r['counts']}")
    for c, lab in FATES:
        print(f"  {lab:26s} {r[c][0]:.4f} +- {r[c][1]:.4f}")
    zt = z(ref["total"], r["total"]) if ref else 0.
    print(f"  total recombination        {r['total'][0]:.4f} +- {r['total'][1]:.4f}"
          f"  z vs inf {zt:+.2f}")
    print(f"  time-limit fraction        {r['tl'][0]:.4f} +- {r['tl'][1]:.4f}")
    print(f"  electron |dr| {r['dr'][0]:.1f} +- {r['dr'][1]:.1f} um, path "
          f"{r['path'][0]:.1f} +- {r['path'][1]:.1f} um, impurity scatterings per "
          f"polaron {r['imp']:.1f}, CPU {r['cpu'][0]:.2f} +- {r['cpu'][1]:.2f} s/event")
    try:
        k, _ = vs.read(f"{SUB}/A_lam{label(l)}um_kills.csv")
        k = np.atleast_1d(k)
        for fate in ("cloud_bound", "bound_cascade", "top", "bottom"):
            kk = k[k["fate"] == fate]
            if len(kk):
                print(f"  kills {fate:14s} n {len(kk):4d}: median Ekin {np.median(kk['Ekin_ueV']):.3g} ueV,"
                      f" Etot {np.median(kk['Etot_ueV']):.3g} ueV, r_cloud "
                      f"{np.median(kk['r_cloud_um']):.3g} um, L {np.median(kk['L_hbar']):.3g} hbar")
    except OSError:
        print("  (no kills file)")
    if l > 0:
        passed = r["tl"][0] < 0.005 and abs(zt) <= 2
        print(f"  PASS (time limit < 0.005 and |z| <= 2): {passed}")

if ref and SUB == "imp":
    step2 = {"recombined_direct": 7, "bound_cascade": 528, "top": 422, "bottom": 399,
             "wall": 30}
    same = all(ref["counts"][c] == n for c, n in step2.items()) and ref["pairs"] == 1450 \
        and ref["counts"]["cloud_bound"] + ref["counts"]["time_limit_other"] == 64
    print(f"\nlambda = inf reproduces Step 2 (b64e7741) count for count: {same}")

# Figure
fig, axs = plt.subplots(1, 2, figsize=(16, 6.5), gridspec_kw={"width_ratios": (2.2, 1),
                                                            "wspace": 0.28})
fin = [l for l in lams if l > 0]
xinf = (max(fin) * 10) if fin else 1e4
X = [xinf if l < 0 else l for l in lams]
ax = axs[0]
cols = plt.rcParams["axes.prop_cycle"].by_key()["color"]
mk = "osD^vP<>X"
for j, (c, lab) in enumerate(FATES):
    y = [res[l][c][0] for l in lams]
    if max(y) == 0:
        continue
    ax.errorbar(X, y, yerr=[res[l][c][1] for l in lams], fmt=mk[j] + "-", ms=8,
                color=cols[j % len(cols)], label=lab)
ax.errorbar(X, [res[l]["total"][0] for l in lams], yerr=[res[l]["total"][1] for l in lams],
            fmt="k*--", ms=12, label="recombined total")
ax.set_xscale("log")
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_xticks(fin + [xinf])
ax.set_xticklabels([f"{l:g}" for l in fin] + ["$\\infty$"])
ax.set_xlabel("impurity mean free path $\\lambda_{imp}$ ($\\mu$m)", fontsize=18)
ax.set_ylabel("fraction of electron polarons", fontsize=18)
ax.tick_params(labelsize=16)
ax.legend(fontsize=16, ncol=2, loc="upper left", bbox_to_anchor=(0, 1.0))
ax.set_ylim(0, 0.75)
ax.set_title("Source A, 1 keV, all pairs, 0 V/cm", loc="left", fontsize=17)
bx = axs[1]
bx.errorbar(X, [res[l]["dr"][0] for l in lams], yerr=[res[l]["dr"][1] for l in lams],
            fmt="o-", ms=8, label="net displacement")
bx.errorbar(X, [res[l]["path"][0] for l in lams], yerr=[res[l]["path"][1] for l in lams],
            fmt="s-", ms=8, label="path length")
bx.set_xscale("log"); bx.set_yscale("log")
bx.xaxis.set_minor_formatter(plt.NullFormatter())
bx.set_xticks(fin + [xinf])
bx.set_xticklabels([f"{l:g}" for l in fin] + ["$\\infty$"])
bx.set_xlabel("$\\lambda_{imp}$ ($\\mu$m)", fontsize=18)
bx.set_ylabel("electron distance ($\\mu$m)", fontsize=18)
bx.tick_params(labelsize=16)
bx.legend(fontsize=16)
vs.save(fig, "Impurity_A" if SUB == "imp" else f"Impurity_A_{SUB}")
