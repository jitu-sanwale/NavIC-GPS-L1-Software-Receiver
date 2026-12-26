"""Supplementary figure: serial correlation of the simultaneous L1-L5 NavIC differences (run from anywhere).

  fig_l1l5_acf.pdf  (a) autocorrelation of the 5-min means of L1 minus L5 for the four simultaneous runs;
                    (b) 5-min and 1-h means of the 12.8-h run with the mean and its standard error.

Same style as make_figures.py (Okabe-Ito colours, Computer Modern, 7-8 pt). Drawn 6.0 in wide for the
supplement (A4, 15-mm margins) and included at 0.85 textwidth, i.e. printed 1:1.
Numbers (n_eff, standard error) are computed exactly as in l1l5_uncertainty.py.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = Path(__file__).resolve().parents[1] / "results" / "l1l5"   # l1l5_paired.csv of the dual L1+L5 receiver runs
RUNS = [("21/22 Dec, 5.96 h", R / "overnight_l1l5_20261221_2329", "#E69F00"),
        ("23 Dec, 1.93 h", R / "matched_l1l5_20261223_2012", "#009E73"),
        ("24 Dec, 1.75 h", R / "matched_l1l5_20261224_1917", "#CC79A7"),
        ("25 Dec, 12.8 h", R / "l1l5_24h_20261224_2359", "#0072B2")]
OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)
W = 6.0
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": False, "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 7, "legend.frameon": True, "legend.framealpha": 0.9, "legend.edgecolor": "0.8",
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5, "axes.linewidth": 0.6, "lines.linewidth": 1.0,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "savefig.dpi": 300, "figure.dpi": 150, "pdf.fonttype": 42})


def panel(ax, s):
    ax.text(0.025, 0.965, s, transform=ax.transAxes, fontsize=8, fontweight="bold", va="top", ha="left",
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85), zorder=10)


def load(d):
    a = np.genfromtxt(d / "l1l5_paired.csv", delimiter=",", names=True)
    return a["tow_s"], a["L1_minus_L5_m"]


def blocks(t, x, L):
    k = ((t - t[0]) // L).astype(int)
    n = np.bincount(k); s = np.bincount(k, x)
    ok = n >= 0.5 * L
    tc = t[0] + (np.arange(len(n)) + 0.5) * L
    return tc[ok], s[ok] / n[ok]


def acf(x, kmax):
    x = x - x.mean(); v = np.dot(x, x) / len(x)
    return np.array([np.dot(x[:len(x) - k], x[k:]) / len(x) / v for k in range(kmax + 1)])


def neff(x):
    r = acf(x, len(x) // 4); tau, m = 1.0, 1
    while m + 1 < len(r):
        p = r[m] + r[m + 1]
        if p <= 0: break
        tau += 2 * p; m += 2
    return len(x) / tau


def ist_h(tow):                     # GPS TOW -> hours of the IST day (GPS-UTC = 18 s, IST = UTC + 5.5 h)
    return ((tow - 18 + 19800) % 86400) / 3600


fig, ax = plt.subplots(1, 2, figsize=(W, 0.44 * W), gridspec_kw={"wspace": 0.27, "width_ratios": [1, 1.35]})

# (a) autocorrelation
a = ax[0]
for lab, d, c in RUNS:
    t, x = load(d); _, b = blocks(t, x, 300)
    kmax = min(36, len(b) // 3)
    r = acf(b, kmax)
    a.plot(np.arange(kmax + 1) * 5 / 60, r, "-o", ms=2.0, color=c, label=f"{lab} ($n_{{\\rm eff}}$ = {neff(b):.0f}/{len(b)})")
n12 = len(blocks(*load(RUNS[-1][1]), 300)[1])
a.axhspan(-2 / np.sqrt(n12), 2 / np.sqrt(n12), color="0.85", zorder=0, lw=0)
a.axhline(0, color="k", lw=0.6)
a.set_xlim(0, 3); a.set_ylim(-0.45, 1.02)
a.set_xlabel("lag (h)"); a.set_ylabel("autocorrelation of 5-min means")
a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handlelength=1.4, columnspacing=0.8, borderpad=0.3, labelspacing=0.25)
panel(a, "a")

# (b) 12.8-h run
a = ax[1]
t, x = load(RUNS[-1][1])
tb, b = blocks(t, x, 300); th, h = blocks(t, x, 3600)
th = th.copy(); th[-1] = t[0] + (12 + 0.5 * (t[-1] - t[0] - 12 * 3600) / 3600) * 3600   # last, partial hour centred
se = b.std(ddof=1) / np.sqrt(neff(b)); m = x.mean()
a.axhspan(m - se, m + se, color="#0072B2", alpha=0.15, lw=0, label=f"mean ${m:+.1f} \\pm {se:.1f}$ m (s.e.)")
a.axhline(m, color="#0072B2", lw=0.8)
a.axhline(0, color="k", lw=0.6)
a.plot(ist_h(tb), b, ".", ms=3, color="#56B4E9", label="5-min means")
a.plot(ist_h(th), h, "s-", ms=3.5, color="#D55E00", lw=1.0, label="1-h means")
a.set_xlim(0, 13); a.set_xticks(range(0, 14, 2))
a.set_xlabel("IST on 25 December (h)"); a.set_ylabel("L1 $-$ L5, PRN 10 $-$ PRN 12 (m)")
a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handlelength=1.4, columnspacing=0.8, borderpad=0.3, labelspacing=0.25)
a.set_ylim(-14, 9)
panel(a, "b")

fig.savefig(OUT / "fig_l1l5_acf.pdf", bbox_inches="tight", pad_inches=0.02)
print("  fig_l1l5_acf.pdf  se", round(se, 2), "mean", round(m, 2))
