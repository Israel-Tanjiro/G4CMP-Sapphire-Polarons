#!/usr/bin/env python3
"""Aggregate the R_cut runs (rcut_run.sh) into data/Rcut_<SOURCE>.csv.

Usage: python3 rcut_aggregate.py A [C ...]
       RCUT_DIR=bcascade python3 rcut_aggregate.py A C   (other run folder;
       writes data/<RCUT_DIR>_<SOURCE>.csv instead of data/Rcut_<SOURCE>.csv)
Reads data/rcut/<SOURCE>_<RCUT>um_{tracks,events}.csv (examples/sapphire)
and writes one row per (event, R_cut):
  n_pairs            electrons created (= holes) in the event
  n_recombined, n_top, n_bottom, n_wall, n_boundPair, n_timeLimit
                     electron-polaron fates (counts); fractions = n / n_pairs
  dr_e_um            mean |r_end(e-polaron) - r_start(parent e-)| in the event
  dr_h_um            mean |r_end(h-polaron) - r_start(parent h+)| in the event
  cpu_s              CPU seconds of the event
Fates: see examples/sapphire/src/SapphireActions.cc (boundPair = e-polaron
reached /g4cmp/polaronMaxTime, 1 us here; timeLimit = /sapphire/maxTime).
"""
import os
import sys
import re
import numpy as np
import vstyle as vs

FATES = ("recombined", "top", "bottom", "wall", "boundPair", "timeLimit",
         "bound_cascade")

for src in sys.argv[1:]:
    sub = os.environ.get("RCUT_DIR", "rcut")
    files = sorted(vs.DATA.glob(f"{sub}/{src}_*um_events.csv"))
    rows, meta0 = [], None
    for fe in files:
        rc = float(re.search(rf"{src}_([0-9.]+)um_events", fe.name).group(1))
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
            dre, drh = [], []
            for r in t:
                if r["particle"] == "G4CMPDriftElectronPolaron":
                    if r["fate"] in cnt:
                        cnt[r["fate"]] += 1
                    p0 = start.get(int(r["parent"]), (r["x0_um"], r["y0_um"], r["z0_um"]))
                    dre.append(np.hypot(np.hypot(r["x1_um"] - p0[0], r["y1_um"] - p0[1]),
                                        r["z1_um"] - p0[2]))
                elif r["particle"] == "G4CMPDriftHolePolaron":
                    p0 = start.get(int(r["parent"]), (r["x0_um"], r["y0_um"], r["z0_um"]))
                    drh.append(np.hypot(np.hypot(r["x1_um"] - p0[0], r["y1_um"] - p0[1]),
                                        r["z1_um"] - p0[2]))
            rows.append((int(e["event"]), rc, int(e["n_e"]),
                         *[cnt[f] for f in FATES],
                         np.mean(dre) if dre else np.nan,
                         np.mean(drh) if drh else np.nan, float(e["cpu_s"])))
    rows.sort(key=lambda r: (r[1], r[0]))
    out = vs.DATA / (f"Rcut_{src}.csv" if sub == "rcut" else f"{sub}_{src}.csv")
    with open(out, "w") as f:
        f.write(f"# Rcut_{src}: R_cut convergence, source {src} (docs/NEXT.md, night 2026-12-04);"
                f" one row per (event, R_cut); counts are electron-polaron fates\n")
        f.write(f"# commit {meta0.get('commit')}\n# geant4 {meta0.get('geant4')}\n"
                f"# seed {meta0.get('seed')}\n# config {meta0.get('config')}\n")
        f.write("event,Rcut_um,n_pairs," + ",".join(f"n_{x}" for x in FATES)
                + ",dr_e_um,dr_h_um,cpu_s\n")
        for r in rows:
            f.write(",".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in r) + "\n")
    print(f"wrote {out} ({len(rows)} rows, R_cut {sorted(set(r[1] for r in rows))} um)")
