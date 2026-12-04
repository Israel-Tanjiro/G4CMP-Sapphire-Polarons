#!/usr/bin/env python3
"""Compare electron-polaron fates between two aggregated scans, per lambda.

Usage: python3 compare_fates.py BEFORE.csv AFTER.csv [label_before label_after]
  e.g. imp_A.csv imp10us_A.csv "1 us" "10 us"        (convergence in time)
       imp_A.csv imp_est038_A.csv "0.77 eV" "0.38 eV" (E_ST does not change fates)

Files are imp_aggregate.py outputs in data/.  For every lambda present in
both, prints each fate fraction, total recombination and the time-limit
fraction (cloud_bound + time_limit_other) with the two-proportion z (pooled
fraction; sigma = max(binomial, event-to-event)), and flags |z| > 2.
The two runs are statistically independent samples (different random
sequences), so only the fractions are compared, not events.
"""
import sys
import numpy as np
import vstyle as vs

FATES = ["recombined_direct", "bound_cascade", "cloud_bound", "time_limit_other",
         "trapped", "top", "bottom", "wall", "other"]


def frac(s, n):
    pairs = s["n_pairs"].sum()
    p = n.sum() / pairs
    se = (n / s["n_pairs"]).std(ddof=1) / np.sqrt(len(s)) if len(s) > 1 else 0.
    return p, pairs, se


def z(a, b):
    pp = (a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1])
    s1 = max(np.sqrt(pp * (1 - pp) / a[1]), a[2])
    s2 = max(np.sqrt(pp * (1 - pp) / b[1]), b[2])
    d = np.hypot(s1, s2)
    return (b[0] - a[0]) / d if d > 0 else 0.


fa, fb = sys.argv[1], sys.argv[2]
la, lb = (sys.argv[3], sys.argv[4]) if len(sys.argv) > 4 else ("before", "after")
A, ma = vs.read(fa)
B, mb = vs.read(fb)
A, B = np.atleast_1d(A), np.atleast_1d(B)
print(f"{la}: {fa}, {vs.provenance(ma)}; {ma.get('g4cmp', '')}")
print(f"{lb}: {fb}, {vs.provenance(mb)}; {mb.get('g4cmp', '')}")
nflag = 0
for lam in sorted(set(A["lambda_um"]) & set(B["lambda_um"]), key=lambda x: np.inf if x < 0 else x):
    a, b = A[A["lambda_um"] == lam], B[B["lambda_um"] == lam]
    print(f"\nlambda {'inf' if lam < 0 else f'{lam:g}'} um: N {len(a)} / {len(b)}, pairs "
          f"{a['n_pairs'].sum()} / {b['n_pairs'].sum()}")
    rows = [(f, a[f"n_{f}"], b[f"n_{f}"]) for f in FATES]
    rows.append(("TOTAL recombined", a["n_recombined_direct"] + a["n_bound_cascade"],
                 b["n_recombined_direct"] + b["n_bound_cascade"]))
    rows.append(("TIME LIMIT (cloud+other)", a["n_cloud_bound"] + a["n_time_limit_other"],
                 b["n_cloud_bound"] + b["n_time_limit_other"]))
    for name, na, nb in rows:
        pa, pb = frac(a, na), frac(b, nb)
        zz = z(pa, pb)
        flag = "  <-- |z| > 2" if abs(zz) > 2 else ""
        nflag += bool(flag)
        print(f"  {name:26s} {la} {pa[0]:.4f}  {lb} {pb[0]:.4f}  z {zz:+.2f}{flag}")
    print(f"  CPU per event {a['cpu_s'].mean():.2f} / {b['cpu_s'].mean():.2f} s; electron |dr| "
          f"{np.nanmean(a['dr_e_um']):.0f} / {np.nanmean(b['dr_e_um']):.0f} um")
print(f"\nflags (|z| > 2): {nflag}")
