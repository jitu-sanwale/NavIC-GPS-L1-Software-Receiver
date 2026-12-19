"""Compare the solutions of one l1_rx run against the surveyed reference (errors in the CSVs).

usage: python3 tools/compare_solutions.py results/<run> [--from 200]
Files: pvt_raw.csv (LS raw code), pvt.csv (LS smoothed GPS+NavIC), pvt_gps.csv (LS smoothed GPS only),
pvt_vt.csv (vector tracking, GPS+NavIC). Prints a markdown table.
"""
import csv, sys
from pathlib import Path
import numpy as np

run = Path(sys.argv[1])
t0 = float(sys.argv[sys.argv.index("--from") + 1]) if "--from" in sys.argv else 200.0
rows = []
for f, name in (("pvt_raw", "LS raw code, GPS+NavIC"), ("pvt", "LS smoothed, GPS+NavIC"),
                ("pvt_gps", "LS smoothed, GPS only"), ("pvt_vt", "Vector tracking, GPS+NavIC")):
    p = run / f"{f}.csv"
    if not p.exists():
        continue
    r = [x for x in csv.DictReader(open(p)) if None not in x.values() and float(x["t_s"]) > t0]
    if len(r) < 10:
        rows.append(f"| {name} | {len(r)} | - | - | - | - | - |"); continue
    e = np.array([[float(x["err_e_m"]), float(x["err_n_m"]), float(x["err_u_m"])] for x in r])
    t = np.array([float(x["t_s"]) for x in r])
    h = np.hypot(e[:, 0], e[:, 1])
    cont = np.diff(t) < 0.15
    step = np.linalg.norm(np.diff(e, axis=0), axis=1)[cont]
    rows.append(f"| {name} | {len(r)} | {e.mean(0)[0]:+.2f} / {e.mean(0)[1]:+.2f} / {e.mean(0)[2]:+.2f} | "
                f"{e.std(0)[0]:.2f} / {e.std(0)[1]:.2f} / {e.std(0)[2]:.2f} | "
                f"{np.sqrt((h**2).mean()):.2f} / {np.sqrt((e[:, 2]**2).mean()):.2f} | "
                f"{np.percentile(h, 95):.2f} / {np.percentile(np.abs(e[:, 2]), 95):.2f} | {np.percentile(step, 95):.3f} |")
print(f"Run {run.name}, t > {t0:.0f} s\n")
print("| Solution | Fixes | Mean E/N/U (m) | Std E/N/U (m) | RMS H / V (m) | 95% H / V (m) | Step 95% (m) |")
print("|---|---|---|---|---|---|---|")
print("\n".join(rows))
