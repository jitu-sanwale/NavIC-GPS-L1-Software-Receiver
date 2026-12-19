"""Summarize l1_falselock trials: false-lock rate (|f - f_ref| > 25 Hz after 3 s) per pull-in mode,
with 95 % Wilson score intervals, overall and per system.

usage: python3 tools/falselock_summary.py results/falselock/<trials>.csv
"""
import csv, math, sys

rows = [r for r in csv.DictReader(open(sys.argv[1])) if r["found"] == "1"]
nf = sum(1 for r in csv.DictReader(open(sys.argv[1])) if r["found"] != "1")


def wilson(k, n, z=1.96):
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def fl(v):
    return v == "nan" or abs(float(v)) > 25.0      # lost or locked off


modes = [("A", "10-ms FLL only"), ("B", "half-block pull-in, no monitor"), ("C", "receiver (half-block + monitor)")]
print(f"{len(rows)} channel starts with a detection ({nf} searches without one)")
acq_off = sum(1 for r in rows if abs(float(r["acq_err"])) > 25.0)
print(f"acquisition Doppler more than 25 Hz from the reference: {acq_off} ({100 * acq_off / len(rows):.1f} %)\n")
print("| Pull-in | Group | Starts | False locks | Rate | 95 % interval |")
print("|---|---|---|---|---|---|")
for m, name in modes:
    for grp, sel in (("all", lambda r: True), ("NavIC", lambda r: r["sys"] == "I"), ("GPS L1C", lambda r: r["sys"] == "G")):
        g = [r for r in rows if sel(r)]
        k = sum(fl(r["ferr_" + m]) for r in g)
        lo, hi = wilson(k, len(g))
        print(f"| {name} | {grp} | {len(g)} | {k} | {100 * k / len(g):.1f} % | {100 * lo:.1f}-{100 * hi:.1f} % |")
lost = {m: sum(r["ferr_" + m] == "nan" for r in rows) for m, _ in modes}
print(f"\nchannels lost within 3 s: {lost}")
fixes = sum(int(r["fixes_C"]) > 0 for r in rows)
print(f"mode C starts in which the running monitor applied a 50-Hz correction: {fixes}")
