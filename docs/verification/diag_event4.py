#!/usr/bin/env python3
"""Step 0 of the hang fix: is the stalled polaron of event 4 bound?

Reads data/rcut/diag_event4_steps.csv (and _tracks.csv) from diag_event4.mac,
possibly cut off by the wall-clock limit (an incomplete last line is
dropped).  For event 4 it finds the electron polaron with the most recorded
steps (the stalled one) and prints, for its last recorded steps:
E_kin + U (U: potential energy in the field of the trapped charges, as
G4CMPPolaronRecombination computes it, cutoff-shifted at R_cut = 100 um),
E_kin, step length, global time, and the distance to the nearest
self-trapped hole of the event (tracks file; holes flushed before the hang).
Verdict (DECISIONS 2026-12-04, Step 0): E_kin + U < 0 on every one of the
last recorded steps -> bound orbit (go to Step 1); otherwise -> step-size
problem near the hole (stop and report).
"""
import io
import numpy as np
from pathlib import Path

D = Path(__file__).resolve().parent / "data" / "rcut"


def read(path):
    lines = path.read_text().splitlines()
    body = [l for l in lines if not l.startswith("#")]
    ncol = body[0].count(",")
    body = [body[0]] + [l for l in body[1:] if l.count(",") == ncol]
    return np.genfromtxt(io.StringIO("\n".join(body)), delimiter=",", names=True,
                         dtype=None, encoding="utf-8", deletechars="")


s = read(D / "diag_event4_steps.csv")
ev = s[(s["event"] == 4) & (s["particle"] == "G4CMPDriftElectronPolaron")]
if len(ev) == 0:
    raise SystemExit("no electron-polaron steps of event 4 recorded (did it reach event 4?)")
tracks, counts = np.unique(ev["track"], return_counts=True)
trk = tracks[np.argmax(counts)]
q = ev[ev["track"] == trk]
print(f"event 4: {len(tracks)} electron polarons recorded; stalled candidate track {trk} "
      f"with {len(q)} recorded rows (every 1000th transport step + interactions)")

holes = np.empty((0, 3))
try:
    t = read(D / "diag_event4_tracks.csv")
    h = t[(t["event"] == 4) & (t["particle"] == "G4CMPDriftHolePolaron")]
    holes = np.stack([h["x1_um"], h["y1_um"], h["z1_um"]], axis=1)
except (OSError, ValueError, IndexError):
    pass
pos = np.stack([q["x_um"], q["y_um"], q["z_um"]], axis=1)
dnear = (np.min(np.linalg.norm(pos[:, None, :] - holes[None, :, :], axis=2), axis=1)
         if len(holes) else np.full(len(q), np.nan))
print(f"self-trapped holes of event 4 in the tracks file: {len(holes)}")

last = slice(max(0, len(q) - 2000), len(q))
E, K, L, T = q["Etot_ueV"][last], q["Ekin_eV"][last] * 1e6, q["len_nm"][last], q["t_ns"][last]
print(f"last {len(E)} rows: t {T[0]:.6g} -> {T[-1]:.6g} ns (advance {T[-1]-T[0]:.3g} ns)")
print(f"  E_kin + U: min {E.min():.4g}, max {E.max():.4g}, last {E[-1]:.4g} ueV")
print(f"  E_kin:     min {K.min():.4g}, max {K.max():.4g} ueV")
print(f"  step len:  min {L.min():.3g}, median {np.median(L):.3g} nm")
print(f"  nearest hole: min {np.nanmin(dnear[last]):.4g}, max {np.nanmax(dnear[last]):.4g} um")
procs, pc = np.unique(q["process"][last], return_counts=True)
print("  processes: " + ", ".join(f"{p} {c}" for p, c in zip(procs, pc)))
print("first rows of the track (start of the orbit):")
for r in q[:5]:
    print(f"  step {r['step']:>9d} t {r['t_ns']:.6g} ns Etot {r['Etot_ueV']:.4g} ueV "
          f"Ekin {r['Ekin_eV']*1e6:.4g} ueV {r['process']}")
bound = np.all(E < 0)
print("VERDICT: " + ("E_kin + U < 0 on all of the last rows -> bound orbit: Step 1"
                     if bound else
                     "E_kin + U >= 0 somewhere in the last rows -> not (only) a bound "
                     "orbit: step-size problem near the hole; stop and report"))
