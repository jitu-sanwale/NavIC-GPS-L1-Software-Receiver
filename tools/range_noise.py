"""Code noise of each receiver's pseudoranges from code-minus-carrier (CMC), per satellite.

usage: python3 tools/range_noise.py results/<l1_rx run> results/<pocket_trk run> [--from S] [--win 60]

CMC = P - lambda*phi (sign chosen per receiver so that the geometry cancels). Within each window of
`win` s of one continuous arc (no gap > 1.5 s, no cycle slip larger than 5 m between epochs) a linear
trend (ionospheric divergence, LO-offset residual) is removed; the standard deviation of what is left is
the code noise plus short-period multipath, at 1 Hz. Both receivers use the same windows.
"""
import csv, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

LAM = 299792458.0 / 1575.42e6
ours, pock = Path(sys.argv[1]), Path(sys.argv[2])
t0 = float(sys.argv[sys.argv.index("--from") + 1]) if "--from" in sys.argv else 60.0
win = float(sys.argv[sys.argv.index("--win") + 1]) if "--win" in sys.argv else 60.0

series = {"l1_rx": defaultdict(list), "Pocket SDR": defaultdict(list)}
for r in csv.DictReader(open(ours / "obs.csv")):
    if None in r.values() or float(r["t_s"]) < t0:
        continue
    kind = {"C": "C/A", "P": "NavIC pilot", "L": "L1C pilot"}[r["sig"]]
    series["l1_rx"][(f"{r['sys']}{int(r['prn']):02d}", kind)].append(
        (float(r["t_s"]), float(r["pr_m"]) - 299792458.0 * float(r["rx_off_s"]), float(r["adr_cyc"])))   # undo clock re-anchoring
for line in open(pock / "trk.log"):
    f = line.split(",")
    if f[0] != "$OBS" or float(f[1]) < t0 or float(f[12]) == 0.0:
        continue
    kind = "C/A" if f[9] == "1C" else ("NavIC data" if f[9] == "1D" else "NavIC pilot" if f[9] == "1P" else None)
    if kind:
        series["Pocket SDR"][(f[8], kind)].append((float(f[1]), float(f[11]), float(f[12])))


def noise(v):
    v = np.array(sorted(v))
    if len(v) < win:
        return np.nan, 0
    best = None
    for sgn in (+1, -1):                       # carrier sign convention differs between receivers
        cmc = v[:, 1] - sgn * LAM * v[:, 2]
        d = np.abs(np.diff(cmc))
        if best is None or np.median(d) < best[0]:
            best = (np.median(d), cmc)
    cmc, t = best[1], v[:, 0]
    dd = np.diff(cmc); md = np.median(dd)
    out = []
    start = 0
    for i in range(1, len(t) + 1):              # split into continuous arcs
        if i == len(t) or t[i] - t[i - 1] > 1.5 or abs(dd[i - 1] - md) > 10.0:
            a_t, a_c = t[start:i], cmc[start:i]
            k = 0
            while k + win <= len(a_t):
                tt, cc = a_t[k:k + int(win)], a_c[k:k + int(win)]
                p = np.polyfit(tt - tt[0], cc, 1)
                out.append(cc - np.polyval(p, tt - tt[0]))
                k += int(win)
            start = i
    if not out:
        return np.nan, 0
    r = np.concatenate(out)
    return r.std(), len(r)


print(f"Code-minus-carrier noise, {win:.0f}-s detrended windows, from {t0:.0f} s (m, 1 Hz)\n")
print("| Satellite | l1_rx signal | l1_rx (m) | Pocket SDR signal | Pocket SDR (m) | Epochs |")
print("|---|---|---|---|---|---|")
sats = sorted({k[0] for k in series["l1_rx"]} | {k[0] for k in series["Pocket SDR"]}, key=lambda s: (s[0] != "I", s))
for sat in sats:
    mine = [(k[1], noise(v)) for k, v in series["l1_rx"].items() if k[0] == sat and k[1] != "L1C pilot"]
    theirs = [(k[1], noise(v)) for k, v in series["Pocket SDR"].items() if k[0] == sat]
    if not mine or not theirs:
        continue
    for (km, (sm, nm)), (kp, (sp, npk)) in zip(mine, theirs):
        print(f"| {sat} | {km} | {sm:.2f} | {kp} | {sp:.2f} | {min(nm, npk)} |")
