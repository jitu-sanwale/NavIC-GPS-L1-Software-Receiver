"""Uncertainty of the mean L1-L5 inter-satellite difference allowing for serial correlation.
Usage: python3 l1l5_uncertainty.py <l1l5_paired.csv> [more runs...]"""
import sys, numpy as np
rng = np.random.default_rng(1)

def blocks(t, x, L):
    k = ((t - t[0]) // L).astype(int)
    n = np.bincount(k); s = np.bincount(k, x)
    ok = n >= 0.5 * L
    return s[ok] / n[ok]

def acf(x, kmax):
    x = x - x.mean(); v = np.dot(x, x) / len(x)
    return np.array([np.dot(x[:len(x)-k], x[k:]) / len(x) / v for k in range(kmax + 1)])

def neff(x):
    n = len(x); r = acf(x, n // 4)
    # initial positive sequence (Geyer): sum pairs while positive
    tau = 1.0; m = 1
    while m + 1 < len(r):
        p = r[m] + r[m + 1]
        if p <= 0: break
        tau += 2 * p; m += 2
    return n / tau, r, m

def mbb(x, b, B=20000):
    n = len(x); nb = int(np.ceil(n / b)); starts = rng.integers(0, n - b + 1, (B, nb))
    idx = (starts[:, :, None] + np.arange(b)).reshape(B, -1)[:, :n]
    return x[idx].mean(1).std(ddof=1)

for f in sys.argv[1:]:
    d = np.genfromtxt(f, delimiter=',', names=True)
    t, x = d['tow_s'], d['L1_minus_L5_m']
    b5 = blocks(t, x, 300); h1 = blocks(t, x, 3600)
    ne, r, m = neff(b5)
    print(f"\n{f}\n  paired s {len(x)}, 5-min blocks {len(b5)}, 1-h blocks {len(h1)}")
    print(f"  mean {x.mean():+.2f} m (5-min-block mean {b5.mean():+.2f}); sd 5-min {b5.std(ddof=1):.2f}, sd 1-h {h1.std(ddof=1) if len(h1)>1 else float('nan'):.2f}")
    print("  ACF of 5-min means, lags 1..12:", " ".join(f"{v:+.2f}" for v in r[1:13]))
    print(f"  lag-1 r {r[1]:+.2f}; integrated tau {len(b5)/ne:.1f} blocks (summed to lag {m}); n_eff {ne:.1f}")
    print(f"  SE naive 5-min {b5.std(ddof=1)/np.sqrt(len(b5)):.2f}; SE n_eff {b5.std(ddof=1)/np.sqrt(ne):.2f}; SE 1-h iid {h1.std(ddof=1)/np.sqrt(len(h1)) if len(h1)>1 else float('nan'):.2f}")
    if len(b5) >= 40:
        print("  moving-block bootstrap SE (5-min series):", ", ".join(f"block {L*5} min {mbb(b5, L):.2f}" for L in (6, 12, 24, 36)))
    if len(h1) >= 6:
        rh = acf(h1, 3); print("  ACF of 1-h means lags 1..3:", " ".join(f"{v:+.2f}" for v in rh[1:]))
