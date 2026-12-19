"""Compare l1_rx and Pocket SDR pseudoranges from the same IF recording.

usage: python3 tools/compare_pocketsdr.py results/<l1_rx run (--no-vt)> results/<pocket_trk run> [--from S]

Each receiver's pseudoranges are moved to true GPS time with its own clock bias (l1_rx: clk_bias_m of
pvt.csv, interpolated; Pocket SDR: dtr of the $POS record of the same epoch). l1_rx's 1-Hz obs.csv is
then interpolated linearly to Pocket SDR's epochs, per satellite and signal. The difference
d = P_pocket - P_l1rx is the inter-receiver bias per satellite plus noise; the median over GPS C/A
satellites in each epoch is removed (residual clock and common delays). If both receivers see the
same NavIC range offsets, the NavIC values of d are near zero.
"""
import csv, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

C = 299792458.0
ours, pock = Path(sys.argv[1]), Path(sys.argv[2])
t0 = float(sys.argv[sys.argv.index("--from") + 1]) if "--from" in sys.argv else 60.0

# ---- l1_rx: clock bias vs receiver TOW, and per-satellite pseudoranges
clk_t, clk_b = [], []
for r in csv.DictReader(open(ours / "pvt.csv")):
    if None in r.values():
        continue
    clk_t.append(float(r["tow_s"])); clk_b.append(float(r["clk_bias_m"]))
clk_t, clk_b = np.array(clk_t), np.array(clk_b)
mine = defaultdict(list)            # (sat, kind) -> [(true tow, P - clk)]
for r in csv.DictReader(open(ours / "obs.csv")):
    if None in r.values() or float(r["t_s"]) < t0:
        continue
    tow = float(r["rx_tow"])
    if tow < clk_t[0] or tow > clk_t[-1]:
        continue
    b = np.interp(tow, clk_t, clk_b)
    kind = "C" if r["sig"] == "C" else ("I" if r["sys"] == "I" else "L")
    mine[(f"{r['sys']}{int(r['prn']):02d}", kind)].append((tow - b / C, float(r["pr_m"]) - b))
mine = {k: np.array(sorted(v)) for k, v in mine.items()}

# ---- Pocket SDR: $POS clock per epoch, $OBS pseudoranges
dtr = {}
obs = []
for line in open(pock / "trk.log"):
    f = line.strip().split(",")
    if f[0] == "$POS":
        dtr[f[1]] = float(f[16])
    elif f[0] == "$OBS":
        obs.append(f)


def gps_tow(y, mo, d, h, mi, s):
    days = (np.datetime64(f"{int(y):04d}-{int(mo):02d}-{int(d):02d}") - np.datetime64("1980-01-06")).astype(int)
    return (days % 7) * 86400 + int(h) * 3600 + int(mi) * 60 + float(s)


diff = defaultdict(list)            # (sat, kind) -> [(tow, d)]
for f in obs:
    if f[1] not in dtr:
        continue
    sat, code, P = f[8], f[9], float(f[11])
    kind = "C" if sat[0] == "G" and code == "1C" else ("I" if sat[0] == "I" else None)
    if kind is None:
        continue
    tow = gps_tow(*f[2:8]) - dtr[f[1]]
    m = mine.get((sat, kind))
    if m is None or tow < m[0, 0] or tow > m[-1, 0]:
        continue
    k = np.searchsorted(m[:, 0], tow)
    if k == 0 or m[k, 0] - m[k - 1, 0] > 1.5:
        continue
    pm = np.interp(tow, m[k - 1:k + 1, 0], m[k - 1:k + 1, 1])
    diff[(sat, kind, code)].append((round(tow, 1), P - C * dtr[f[1]] - pm))

# remove the per-epoch median of the GPS C/A differences
by_t = defaultdict(list)
for (sat, kind, code), v in diff.items():
    if kind == "C":
        for t, d in v:
            by_t[t].append(d)
med = {t: np.median(v) for t, v in by_t.items() if len(v) >= 4}
print(f"l1_rx {ours.name} vs Pocket SDR {pock.name}, epochs from {t0:.0f} s; "
      f"{len(med)} common epochs with >= 4 GPS C/A satellites\n")
print("| Satellite | Pocket SDR signal | Epochs | Mean P_pocket - P_l1rx (m) | Std (m) |")
print("|---|---|---|---|---|")
for key in sorted(diff, key=lambda k: (k[1] != "I", k[0], k[2])):
    v = np.array([d - med[t] for t, d in diff[key] if t in med])
    if len(v) < 5:
        continue
    print(f"| {key[0]} | {key[2]} | {len(v)} | {v.mean():+.4f} | {v.std():.4f} |")
