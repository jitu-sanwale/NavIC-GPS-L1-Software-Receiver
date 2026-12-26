"""Significance of the RMS position-error differences of Table 5 (NavIC+GPS variants against GPS only).

The solutions are paired on common epochs (1 Hz, from the 10-Hz files), and the uncertainty of
RMS_H(A) - RMS_H(ref) is estimated by a moving-block bootstrap that resamples the same time blocks for
both solutions, for blocks of 5-30 min. The errors are correlated over many minutes (carrier smoothing,
multipath, the slow NavIC range offsets), so the epochs are far from independent. Also given: the
autocorrelation time of the per-epoch difference of squared horizontal errors, and how often A beat
the reference in 15-min blocks.

The bootstrap describes the variability within one run. A run-to-run change of the NavIC offsets
(Section 5) is not included: it is what the comparison between runs shows.
"""
import csv, sys
from pathlib import Path
import numpy as np

R = Path(__file__).resolve().parents[1] / "results"          # repository results/
rng = np.random.default_rng(7)
CASES = [  # run, file A, file ref, t0, t1, label
    ("live_long_20261216_0040", "pvt.csv", "pvt_gps.csv", 0, 1e9, "4.3 h raw, NavIC+GPS"),
    ("live_long_smooth_20261216_1704", "pvt_isb_bcast.csv", "pvt_gps.csv", 496, 7217, "2 h smoothed, broadcast ISB"),
    ("live_long_smooth_20261216_1704", "pvt_isb_est.csv", "pvt_gps.csv", 496, 7217, "2 h smoothed, estimated ISB"),
    ("replay_1800s_novt_20261217_1834", "pvt_isb_bcast.csv", "pvt_gps.csv", 200, 1e9, "30 min smoothed, broadcast ISB"),
    ("replay_1800s_novt_20261217_1834", "pvt_isb_est.csv", "pvt_gps.csv", 200, 1e9, "30 min smoothed, estimated ISB"),
]


def load(p, t0, t1, combined=False):
    d = {}
    for x in csv.DictReader(open(p)):
        t = float(x["t_s"])
        if combined and x.get("n_navic", "1") == "0": continue   # GPS-only start-up rows of the combined file
        if t0 <= t <= t1 and abs(t - round(t)) < 0.05:          # 1 Hz
            d[int(round(t))] = (float(x["err_e_m"]), float(x["err_n_m"]), float(x["err_u_m"]))
    return d


def tau_int(x):
    x = x - x.mean(); n = len(x); f = np.fft.rfft(x, 2 * n); r = np.fft.irfft(f * np.conj(f))[:n]; r /= r[0]
    tau, m = 1.0, 1
    while m + 1 < n // 4:
        p = r[m] + r[m + 1]
        if p <= 0: break
        tau += 2 * p; m += 2
    return tau


def rmsh(e): return np.sqrt(np.mean(e[..., 0] ** 2 + e[..., 1] ** 2, axis=-1))
def rmsv(e): return np.sqrt(np.mean(e[..., 2] ** 2, axis=-1))


for run, fa, fr, t0, t1, lab in CASES:
    a, b = load(R / run / fa, t0, t1, combined=True), load(R / run / fr, t0, t1)
    ts = sorted(set(a) & set(b)); A = np.array([a[t] for t in ts]); B = np.array([b[t] for t in ts]); n = len(ts)
    dH, dV = rmsh(A) - rmsh(B), rmsv(A) - rmsv(B)
    q = (A[:, 0] ** 2 + A[:, 1] ** 2) - (B[:, 0] ** 2 + B[:, 1] ** 2)
    print(f"\n{lab}  ({run}, {n} common 1-Hz epochs, {n / 3600:.2f} h)")
    print(f"  RMS H {rmsh(A):.2f} vs {rmsh(B):.2f}: diff {dH:+.2f} m;  RMS V {rmsv(A):.2f} vs {rmsv(B):.2f}: diff {dV:+.2f} m")
    print(f"  autocorrelation time of the squared-error difference: {tau_int(q):.0f} s -> n_eff {n / tau_int(q):.1f}")
    for L in (300, 600, 1200, 1800):
        if n < 3 * L: continue
        nb = int(np.ceil(n / L)); B_ = 4000
        st = rng.integers(0, n - L + 1, (B_, nb)); idx = (st[:, :, None] + np.arange(L)).reshape(B_, -1)[:, :n]
        bh = rmsh(A[idx]) - rmsh(B[idx]); bv = rmsv(A[idx]) - rmsv(B[idx])
        lo, hi = np.percentile(bh, [2.5, 97.5])
        print(f"  block {L // 60:2d} min: s.e. H {bh.std(ddof=1):.2f} m (95 % {lo:+.2f} .. {hi:+.2f}), s.e. V {bv.std(ddof=1):.2f} m")
    k = np.arange(n) // 900
    wins = [rmsh(A[k == j]) < rmsh(B[k == j]) for j in range(k.max() + 1) if (k == j).sum() >= 450]
    dj = [rmsh(A[k == j]) - rmsh(B[k == j]) for j in range(k.max() + 1) if (k == j).sum() >= 450]
    print(f"  15-min blocks: A better in {sum(wins)} of {len(wins)}; block differences mean {np.mean(dj):+.2f}, sd {np.std(dj, ddof=1):.2f} m")
