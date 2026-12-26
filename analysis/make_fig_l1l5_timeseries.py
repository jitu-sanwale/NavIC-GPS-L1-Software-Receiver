"""Article figure: time history of the NavIC range difference on L1 and L5 in the 12.8-h simultaneous run.

  fig_l1l5_timeseries.pdf  (a) d_t PRN 10 minus PRN 12 on L1, (b) the same on L5, (c) L1 minus L5,
                           each as 5-min and 1-h means, with the run mean; (c) also its standard error,
                           computed as in l1l5_uncertainty.py / make_fig_l1l5_acf.py (effective number of
                           independent 5-min means from their autocorrelation). PRN 12 elevation in (a).

Same style as make_figures.py (Okabe-Ito colours, Computer Modern, 7-8 pt), drawn at the article text width.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUN = Path(__file__).resolve().parents[1] / "results" / "l1l5" / "l1l5_24h_20261224_2359"
OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)
W = 6.3
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": False, "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 7, "legend.frameon": True, "legend.framealpha": 0.9, "legend.edgecolor": "0.8",
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5, "axes.linewidth": 0.6, "lines.linewidth": 1.0,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "savefig.dpi": 300, "figure.dpi": 150, "pdf.fonttype": 42})


def panel(ax, s):
    ax.text(0.012, 0.95, s, transform=ax.transAxes, fontsize=8, fontweight="bold", va="top", ha="left",
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85), zorder=10)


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


a = np.genfromtxt(RUN / "l1l5_paired.csv", delimiter=",", names=True)
t = a["tow_s"]
series = [("d_L1_m", "L1 $d_t$ (m)", "#0072B2", "a"),
          ("d_L5_m", "L5 $d_t$ (m)", "#009E73", "b"),
          ("L1_minus_L5_m", "L1 $-$ L5 (m)", "#D55E00", "c")]

fig, ax = plt.subplots(3, 1, figsize=(W, 0.78 * W), sharex=True, gridspec_kw={"hspace": 0.08})
for i, (col, lab, c, p) in enumerate(series):
    x = a[col]
    tb, b = blocks(t, x, 300); th, h = blocks(t, x, 3600)
    th = th.copy(); th[-1] = t[0] + (12 + 0.5 * (t[-1] - t[0] - 12 * 3600) / 3600) * 3600   # partial last hour centred
    m = x.mean()
    s = ax[i]
    if col == "L1_minus_L5_m":
        se = b.std(ddof=1) / np.sqrt(neff(b))
        s.axhspan(m - se, m + se, color=c, alpha=0.15, lw=0, label=f"mean ${m:+.2f} \\pm {se:.1f}$ m (s.e.)")
        print(f"  L1-L5 mean {m:+.2f} se {se:.2f} n_eff {neff(b):.1f}/{len(b)}")
    else:
        s.plot([], [], " ", label=f"mean ${m:+.2f}$ m, s.d. of 5-min means {b.std(ddof=1):.1f} m")
        print(f"  {col} mean {m:+.2f}  5-min sd {b.std(ddof=1):.2f}")
    s.axhline(m, color=c, lw=0.8)
    s.axhline(0, color="k", lw=0.6)
    s.plot(ist_h(tb), b, ".", ms=3, color=c, alpha=0.55, label="5-min means")
    s.plot(ist_h(th), h, "s-", ms=3.2, color=c, lw=1.0, label="1-h means")
    s.set_ylabel(lab)
    s.set_ylim(-14, 13)
    s.legend(loc="upper right", ncol=3, handlelength=1.3, columnspacing=0.8, borderpad=0.3)
    panel(s, p)
    if i == 0:
        e = s.twinx()
        e.plot(ist_h(t[::60]), a["el_b"][::60], "--", color="0.45", lw=0.8)
        e.set_ylim(0, 90); e.set_ylabel("PRN 12 elev. ($^\\circ$)", color="0.35")
        e.grid(False); e.tick_params(direction="in", labelsize=7, colors="0.35")
ax[-1].set_xlim(0, 13); ax[-1].set_xticks(range(0, 14, 1))
ax[-1].set_xlabel("IST on 25 December (h)")

fig.savefig(OUT / "fig_l1l5_timeseries.pdf", bbox_inches="tight", pad_inches=0.02)
print("  fig_l1l5_timeseries.pdf")
