"""Expected position precision without systematic range errors: GPS only, NavIC+GPS with estimated ISB,
NavIC+GPS with the ISB fixed (known), from the satellite geometry of the 4.3-h live run.

For each epoch (every 60 s) the weighted least-squares covariance (H^T W H)^-1 is formed with the receiver's
weights W = diag(sin^2 el) (equal code noise scale for both systems, 5-deg mask), for the states
  GPS only:          E, N, U, clock
  estimated ISB:     E, N, U, clock, ISB        (NavIC rows have a 1 in the ISB column)
  fixed ISB:         E, N, U, clock             (NavIC rows as GPS rows; ISB known)
and the weighted horizontal and vertical dilution factors sqrt(C_EE + C_NN), sqrt(C_UU) are averaged.
Their ratios give the improvement in RMS error that adding the two NavIC satellites should bring if the
ranges had only white noise of equal size; Table 5 compares this with what was observed.

usage: python3 analysis/geometry_isb.py [run directory, default results/live_long_20261216_0040]
"""
import csv, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

R = Path(__file__).resolve().parents[1] / "results"
run = Path(sys.argv[1]) if len(sys.argv) > 1 else R / "live_long_20261216_0040"
MASK = 5.0

ep = defaultdict(list)
for r in csv.DictReader(open(run / "residuals.csv")):
    t = float(r["t_s"])
    if abs(t / 60 - round(t / 60)) > 1e-6:
        continue
    el = float(r["el_deg"])
    if el < MASK:
        continue
    ep[t].append((r["sys"], np.radians(el), np.radians(float(r["az_deg"]))))


def row(el, az):
    return [-np.cos(el) * np.sin(az), -np.cos(el) * np.cos(az), -np.sin(el)]


def dop(rows, w):
    H = np.array(rows); W = np.diag(w)
    C = np.linalg.inv(H.T @ W @ H)
    return np.sqrt(C[0, 0] + C[1, 1]), np.sqrt(C[2, 2])


out = defaultdict(list)
for t, sats in sorted(ep.items()):
    g = [s for s in sats if s[0] == "G"]; n = [s for s in sats if s[0] == "I"]
    if len(g) < 4 or len(n) < 2:
        continue
    wg = [np.sin(e) ** 2 for _, e, _ in g]; wn = [np.sin(e) ** 2 for _, e, _ in n]
    out["gps"].append(dop([row(e, a) + [1] for _, e, a in g], wg))
    out["est"].append(dop([row(e, a) + [1, 0] for _, e, a in g] + [row(e, a) + [1, 1] for _, e, a in n], wg + wn))
    out["fix"].append(dop([row(e, a) + [1] for _, e, a in g + n], wg + wn))
    out["ngps"].append((len(g), 0))

print(f"{run.name}: {len(out['gps'])} epochs (every 60 s), GPS satellites {np.mean([x[0] for x in out['ngps']]):.1f} on average, NavIC 2")
gh, gv = np.array(out["gps"]).T
for k, lab in (("gps", "GPS only"), ("est", "NavIC+GPS, estimated ISB"), ("fix", "NavIC+GPS, fixed ISB")):
    h, v = np.array(out[k]).T
    print(f"  {lab:28s} weighted HDOP {h.mean():.3f}  VDOP {v.mean():.3f}   H ratio to GPS {np.mean(h / gh):.3f}  V ratio {np.mean(v / gv):.3f}")
