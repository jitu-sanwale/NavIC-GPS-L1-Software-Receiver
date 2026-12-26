"""Correlator-spacing test: NavIC PRN 10 - PRN 12 range difference d_t against the surveyed position for
early-late spacings of +-1/8 and +-1/4 chip (l1_rx --el 1 / --el 2), same recording, paired on common seconds.

usage: python3 spacing_compare.py <per-second csv, el 1> <per-second csv, el 2>
(the csv files are written by tools/navic_diff_fixedpos.py --out; first antenna position, --move 0,0,0)

A satellite-specific signal deformation, or short-delay multipath, would make d_t depend on the spacing;
a delay of the signal as a whole (group delay) would not. The paired difference cancels the noise and the
multipath common to both replays; its standard error uses the autocorrelation of the 1-s differences.
"""
import csv, sys
import numpy as np


def load(p):
    rows = list(csv.DictReader(open(p)))
    tk = next(k for k in rows[0] if k.startswith("t"))
    dk = next(k for k in rows[0] if "fix" in k or k in ("d_t", "dt", "d_t_m", "dt_m"))
    return {round(float(r[tk])): float(r[dk]) for r in rows}, tk, dk


def tau_int(x):
    x = x - x.mean(); n = len(x); f = np.fft.rfft(x, 2 * n); r = np.fft.irfft(f * np.conj(f))[:n]; r /= r[0]
    tau, m = 1.0, 1
    while m + 1 < n // 4:
        p = r[m] + r[m + 1]
        if p <= 0: break
        tau += 2 * p; m += 2
    return tau


a, ka, da = load(sys.argv[1]); b, _, _ = load(sys.argv[2])
ts = sorted(set(a) & set(b)); A = np.array([a[t] for t in ts]); B = np.array([b[t] for t in ts])
d = B - A; n = len(d); tau = tau_int(d)
print(f"columns used: time '{ka}', d_t '{da}'")
print(f"common seconds {n}; el 1/8: mean {A.mean():+.2f} sd {A.std(ddof=1):.2f}; el 1/4: mean {B.mean():+.2f} sd {B.std(ddof=1):.2f}")
print(f"paired (1/4 - 1/8): mean {d.mean():+.3f} m, sd {d.std(ddof=1):.2f} m, tau {tau:.0f} s, n_eff {n / tau:.0f}, "
      f"s.e. {d.std(ddof=1) / np.sqrt(n / tau):.3f} m")
k = (np.array(ts) - ts[0]) // 300
bm = [d[k == j].mean() for j in range(k.max() + 1) if (k == j).sum() >= 150]
print("5-min block means of the paired difference:", " ".join(f"{x:+.2f}" for x in bm))
print(f"correlation of the two d_t series: {np.corrcoef(A, B)[0, 1]:.3f}")
