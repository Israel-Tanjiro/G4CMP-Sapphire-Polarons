#!/usr/bin/env python3
"""Aggregate the impurity-scattering scan (imp_run.sh) per event and lambda.

Usage: python3 imp_aggregate.py A [C ...]      (IMP_DIR=imp by default)

Reads data/<IMP_DIR>/<S>_lam<L>um_{events,tracks}.csv (runs whose .log has
no "run summary" are skipped) and writes data/<IMP_DIR>_<S>.csv, one row per
(event, lambda); lambda_um = -1 for "inf" (no impurity scattering).
Columns: n_pairs (bare electrons created); electron-polaron fates (counts)
recombined_direct, bound_cascade, cloud_bound, trapped, top, bottom, wall,
time_limit_other, other; dr_e_um mean |r_end - r_start| of the electron
(from the bare electron's start); path_e_um mean polaron path length;
n_imp impurity scatterings; cpu_s.  Fate names before 20261204 are mapped
(recombined -> recombined_direct, boundPair -> cloud_bound, timeLimit ->
time_limit_other).
"""
import os
import re
import sys
import numpy as np
import vstyle as vs

FATES = ("recombined_direct", "bound_cascade", "cloud_bound", "trapped", "top",
         "bottom", "wall", "time_limit_other", "other")
OLD = {"recombined": "recombined_direct", "boundPair": "cloud_bound",
       "timeLimit": "time_limit_other"}

sub = os.environ.get("IMP_DIR", "imp")
for src in sys.argv[1:]:
    rows, meta0 = [], None
    for fe in sorted(vs.DATA.glob(f"{sub}/{src}_lam*um_events.csv")):
        m = re.search(rf"{src}_lam([0-9.]+|inf)um_events", fe.name)
        lam = -1.0 if m.group(1) == "inf" else float(m.group(1))
        log = fe.with_name(fe.name.replace("_events.csv", ".log"))
        if not log.exists() or "run summary" not in log.read_text():
            print(f"skip {fe.name}: run not finished")
            continue
        ev, meta = vs.read(f"{sub}/{fe.name}")
        tr, _ = vs.read(f"{sub}/{fe.name.replace('_events', '_tracks')}")
        meta0 = meta0 or meta
        ev, tr = np.atleast_1d(ev), np.atleast_1d(tr)
        for e in ev:
            t = tr[tr["event"] == e["event"]]
            start = {int(k): (x, y, z) for k, x, y, z in
                     zip(t["track"], t["x0_um"], t["y0_um"], t["z0_um"])}
            cnt = {f: 0 for f in FATES}
            dre, path, nimp = [], [], 0
            for r in t:
                if r["particle"] != "G4CMPDriftElectronPolaron":
                    continue
                f = OLD.get(r["fate"], r["fate"])
                cnt[f if f in cnt else "other"] += 1
                p0 = start.get(int(r["parent"]), (r["x0_um"], r["y0_um"], r["z0_um"]))
                dre.append(np.sqrt((r["x1_um"] - p0[0])**2 + (r["y1_um"] - p0[1])**2
                                   + (r["z1_um"] - p0[2])**2))
                path.append(r["path_um"])
                if "nImp" in t.dtype.names:
                    nimp += int(r["nImp"])
            rows.append((int(e["event"]), lam, int(e["n_e"]), *[cnt[f] for f in FATES],
                         np.mean(dre) if dre else np.nan,
                         np.mean(path) if path else np.nan, nimp, float(e["cpu_s"])))
    rows.sort(key=lambda r: (r[1], r[0]))
    out = vs.DATA / f"{sub}_{src}.csv"
    g4line = re.sub(r"polaronImpurityMFP_um \S+", "polaronImpurityMFP_um per-row(lambda_um)",
                    str(meta0.get("g4cmp")))
    with open(out, "w") as f:
        f.write(f"# {sub}_{src}: impurity-scattering scan, source {src}; one row per"
                f" (event, lambda); lambda_um -1 = none; counts are electron-polaron fates\n")
        f.write(f"# commit {meta0.get('commit')}\n# geant4 {meta0.get('geant4')}\n"
                f"# seed {meta0.get('seed')}\n# config {meta0.get('config')}\n"
                f"# g4cmp {g4line}\n")
        f.write("event,lambda_um,n_pairs," + ",".join(f"n_{x}" for x in FATES)
                + ",dr_e_um,path_e_um,n_imp,cpu_s\n")
        for r in rows:
            f.write(",".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in r) + "\n")
    print(f"wrote {out} ({len(rows)} rows, lambda {sorted(set(r[1] for r in rows))} um)")
