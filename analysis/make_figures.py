"""Figures for the paper, from the verified runs in ../results (run from anywhere).

All figures are drawn at the journal text width (372 pt = 5.15 in, sn-jnl) so that they are printed
1:1: Computer Modern serif text at 7-8 pt, colour-blind-safe (Okabe-Ito) colours, panel labels,
vector PDF with only the dense point clouds rasterized (300 dpi).

  fig_iq.pdf         prompt I/Q of pilot and data, NavIC L1 PRN 12 and GPS L1C PRN 18 (60-s recording)
  fig_acf.pdf        NavIC L1 PRN 12: code autocorrelation and measured correlation function
  fig_cn0.pdf        4.3-h live run: pilot C/N0 of the NavIC L1 and GPS L1C channels (10-s medians)
  fig_longrun.pdf    4.3-h live run: horizontal / vertical error (10-s means), satellites, PDOP
  fig_residuals.pdf  4.3-h live run: NavIC L1 and two GPS code residuals (10-s means)
  fig_smooth.pdf     10-min live run: raw vs carrier-smoothed NavIC+GPS solution
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"
LONG = R / "live_long_20261216_0040"
SMOOTH = R / "live_smooth_20261216_0505"
REC = ROOT / "captures" / "sky_L1_8M_60s_c.cs8"
DUMP = R / "cpp_c_targeted"
OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "python"))

W = 372.0 / 72.27                                   # text width in inches
C = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "red": "#D55E00", "purple": "#CC79A7",
     "sky": "#56B4E9", "yellow": "#F0E442", "grey": "#7F7F7F", "black": "#000000"}
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": False, "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 7, "legend.frameon": True, "legend.framealpha": 0.9, "legend.edgecolor": "0.8",
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5, "axes.linewidth": 0.6, "lines.linewidth": 1.0,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "savefig.dpi": 300, "figure.dpi": 150, "pdf.fonttype": 42})


def panel(ax, s, x=None, y=None):
    """panel label inside the top-left corner (x, y ignored: kept for call compatibility)"""
    ax.text(0.025, 0.965, s, transform=ax.transAxes, fontsize=8, fontweight="bold", va="top", ha="left",
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85), zorder=10)


def save(fig, name):
    fig.savefig(OUT / name, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("  ", name)


def rows(p):
    return [r for r in csv.DictReader(open(p)) if None not in r.values()]


def errs(p, tmin=0):
    r = [x for x in rows(p) if float(x["t_s"]) >= tmin]
    if not p.name.startswith("pvt_gps"):                  # combined solutions: fixes containing NavIC only
        r = [x for x in r if int(x["n_navic"]) >= 1]
    t = np.array([float(x["t_s"]) for x in r])
    e = np.array([[float(x["err_e_m"]), float(x["err_n_m"]), float(x["err_u_m"])] for x in r])
    ng = np.array([int(x["n_gps"]) for x in r]); ni = np.array([int(x["n_navic"]) for x in r])
    pd = np.array([float(x["pdop"]) for x in r])
    return t, e, ng, ni, pd


def bin_mean(t, y, w=10.0, fn=np.mean):
    k = np.floor(t / w).astype(int)
    u = np.unique(k)
    return (u + 0.5) * w, np.array([fn(y[k == i], axis=0) for i in u])


DT = np.dtype([("pos", "<i8"), ("remCode", "<f8"), ("codeFreq", "<f8"), ("carrFreq", "<f8"),
               ("ve", "<f4", 2), ("e", "<f4", 2), ("p", "<f4", 2), ("l", "<f4", 2), ("vl", "<f4", 2), ("d", "<f4", 2)])

# ------------------------------------------------------------------ fig_iq
fig = plt.figure(figsize=(W, 0.66 * W))
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.5], hspace=0.28, wspace=0.38, left=0.13, right=0.99, top=0.93, bottom=0.17)
heads = ["pilot prompt", "data prompt", "prompts over 1 s (10-ms integration)"]
for r, (tag, name) in enumerate((("I12", "NavIC L1\nPRN 12"), ("G18", "GPS L1C\nPRN 18"))):
    d = np.fromfile(DUMP / f"dump_{tag}.bin", dtype=DT)[200:]
    P = (d["p"][:, 0] + 1j * d["p"][:, 1]) * 1e-3; D = (d["d"][:, 0] + 1j * d["d"][:, 1]) * 1e-3
    lim = 1.15 * max(np.abs(P).max(), np.abs(D).max())
    for k, (z, col) in enumerate(((P, C["blue"]), (D, C["red"]))):
        ax = fig.add_subplot(gs[r, k])
        ax.scatter(z.real, z.imag, s=0.6, color=col, alpha=0.35, linewidths=0, rasterized=True)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.axhline(0, color="k", lw=0.4); ax.axvline(0, color="k", lw=0.4)
        ax.set_xticks([-200, 0, 200]); ax.set_yticks([-200, 0, 200])
        if r == 1: ax.set_xlabel(r"$I$ ($\times 10^3$)")
        else: ax.tick_params(labelbottom=False)
        ax.set_ylabel(r"$Q$ ($\times 10^3$)")
        frac = 100 * np.mean(z.real ** 2) / np.mean(np.abs(z) ** 2)
        ax.text(0.5, 0.04, f"{frac:.1f} % in $I$", transform=ax.transAxes, ha="center", va="bottom", fontsize=6.5,
                bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85))
        if r == 0: ax.set_title(heads[k])
        panel(ax, "(" + "abcdef"[3 * r + k] + ")")
        if k == 0:
            ax.text(-0.62, 0.5, name, transform=ax.transAxes, rotation=90, ha="center", va="center", fontsize=8, fontweight="bold")
    ax = fig.add_subplot(gs[r, 2])
    t = np.arange(100) * 0.01
    l1, = ax.plot(t, P.real[:100], color=C["blue"], lw=0.9)
    l2, = ax.plot(t, P.imag[:100], color=C["sky"], lw=0.7, ls="--")
    l3, = ax.plot(t, D.real[:100], color=C["red"], lw=0.9)
    l4, = ax.plot(t, D.imag[:100], color=C["orange"], lw=0.7, ls="--")
    ax.set_xlim(0, 1); ax.set_ylabel(r"prompt ($\times 10^3$)")
    if r == 1: ax.set_xlabel("time (s)")
    else: ax.tick_params(labelbottom=False)
    if r == 0: ax.set_title(heads[2])
    panel(ax, "(" + "abcdef"[3 * r + 2] + ")")
from matplotlib.lines import Line2D
hd = [Line2D([], [], color=C["blue"], lw=1.6), Line2D([], [], color=C["sky"], lw=1.6, ls="--"),
      Line2D([], [], color=C["red"], lw=1.6), Line2D([], [], color=C["orange"], lw=1.6, ls="--")]
fig.legend(hd, [r"$I_P$ pilot", r"$Q_P$ pilot", r"$I_P$ data", r"$Q_P$ data"], ncol=4, loc="lower center",
           bbox_to_anchor=(0.56, 0.0), handlelength=1.8, columnspacing=1.2)
save(fig, "fig_iq.pdf")

# ------------------------------------------------------------------ fig_acf (measured curve cached)
from navic_l1 import codes  # noqa: E402
prn = 12
pc = 1.0 - 2.0 * codes.pilot_code(prn); dc = 1.0 - 2.0 * codes.data_code(prn)
Fp, Fd = np.fft.fft(pc), np.fft.fft(dc)
acf = np.fft.ifft(Fp * np.conj(Fp)).real / pc.size
xcf = np.fft.ifft(Fp * np.conj(Fd)).real / pc.size
lag = np.arange(pc.size); lag = np.where(lag > pc.size // 2, lag - pc.size, lag); o = np.argsort(lag)
cache = DUMP / "acf_I12_measured.npz"           # measured curve, computed once from the raw capture
if not cache.exists():
    if not REC.exists():
        sys.exit(f"{cache} is missing and the raw capture {REC} is not available to recompute it")
    fs = 8e6
    d = np.fromfile(DUMP / "dump_I12.bin", dtype=DT)
    raw = np.memmap(REC, dtype=np.int8, mode="r")
    offs = np.arange(-1.5, 1.5001, 0.02); acc = np.zeros(offs.size)
    for k in range(300, 350):
        pos, rem, cf, fd = int(d["pos"][k]), d["remCode"][k], d["codeFreq"][k], d["carrFreq"][k]
        n = int(np.ceil((10230 - rem) / (cf / fs)))
        a = np.asarray(raw[2 * pos: 2 * (pos + n)], dtype=np.float32)
        x = (a[0::2] + 1j * a[1::2]) * np.exp(-2j * np.pi * fd * np.arange(n) / fs)
        tt = rem + np.arange(n) * cf / fs
        for i, off in enumerate(offs):
            c = tt + off; f = np.floor(c)
            acc[i] += np.abs(np.dot(x, pc[f.astype(np.int64) % 10230] * np.where(c - f < 0.5, 1.0, -1.0))) ** 2
    meas = np.sqrt(acc / 50); meas /= meas.max()
    np.savez(cache, offs=offs, meas=meas)
z = np.load(cache); offs, meas = z["offs"], z["meas"]
boc = lambda tau: np.where(np.abs(tau) <= 0.5, 1 - 3 * np.abs(tau), np.where(np.abs(tau) <= 1, np.abs(tau) - 1, 0.0))
fig, ax = plt.subplots(1, 2, figsize=(W, 0.40 * W), gridspec_kw={"wspace": 0.32})
db = lambda v: 20 * np.log10(np.maximum(np.abs(v), 1e-6))
ax[0].plot(lag[o], db(xcf[o]), color=C["orange"], lw=0.25, rasterized=True, label="pilot $\\times$ data")
ax[0].plot(lag[o], db(acf[o]), color=C["blue"], lw=0.25, rasterized=True, label="pilot autocorrelation")
side = db(np.max(np.abs(acf[1:])))
ax[0].axhline(side, color="k", ls="--", lw=0.6)
ax[0].text(-4900, side + 7, f"max. sidelobe {side:.1f} dB", fontsize=7, bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))
ax[0].set_xlim(-5115, 5115); ax[0].set_ylim(-60, 5)
ax[0].set_xlabel("code lag (chips)"); ax[0].set_ylabel("normalized correlation (dB)")
ax[0].legend(loc="lower right", markerscale=1); panel(ax[0], "(a)", x=-0.15)
for lh in ax[0].get_legend().get_lines(): lh.set_linewidth(1.2)
tt = np.linspace(-1.5, 1.5, 601)
ax[1].plot(tt, np.abs(boc(tt)), color=C["grey"], lw=1.2, label="ideal BOC(1,1)")
ax[1].plot(offs, meas, "o-", color=C["red"], ms=1.8, lw=0.8, label="measured (sky)")
for x0, lab, ha in ((-0.5, "VE", "center"), (-0.125, "E", "right"), (0.0, "P", "center"), (0.125, "L", "left"), (0.5, "VL", "center")):
    ax[1].axvline(x0, color=C["green"], lw=0.6, ls=":")
    dx = {"right": -0.03, "left": 0.03, "center": 0.0}[ha]
    ax[1].text(x0 + dx, 1.13, lab, ha=ha, va="bottom", fontsize=6.5, color=C["green"])
ax[1].set_xlim(-1.5, 1.5); ax[1].set_ylim(0, 1.12)
ax[1].set_title(" ", pad=6)
ax[1].set_xlabel("code offset from the prompt (chips)"); ax[1].set_ylabel("$|R|$ (normalized)")
ax[1].legend(loc="upper right", fontsize=6.5); panel(ax[1], "(b)", x=-0.15)
save(fig, "fig_acf.pdf")

# ------------------------------------------------------------------ fig_cn0 (10-s medians)
ch = defaultdict(lambda: ([], []))
for r in rows(LONG / "channels.csv"):
    if r["state"] in ("SYNC", "TRK"):
        k = r["sys"] + r["prn"]; ch[k][0].append(float(r["t_s"])); ch[k][1].append(float(r["cn0_dbhz"]))
fig, ax = plt.subplots(figsize=(W, 0.36 * W))
style = {"I10": (C["blue"], "-"), "I12": (C["red"], "-"), "G1": (C["grey"], "--"), "G18": (C["green"], "--"),
         "G23": (C["orange"], "--"), "G28": (C["purple"], "--"), "G20": (C["sky"], "--")}
for k in sorted(ch, key=lambda s: (s[0] != "I", int(s[1:]))):
    if len(ch[k][0]) < 300:
        continue
    t, v = np.array(ch[k][0]), np.array(ch[k][1])
    tb, vb = bin_mean(t, v, 60.0, np.median)
    # break the line where the channel was absent
    gap = np.r_[False, np.diff(tb) > 120]; vb = vb.astype(float); vb[gap] = np.nan
    col, ls = style.get(k, (C["black"], ":"))
    lab = ("NavIC L1 PRN " if k[0] == "I" else "GPS L1C PRN ") + k[1:]
    ax.plot(tb / 3600, vb, color=col, ls=ls, lw=1.3 if k[0] == "I" else 0.9, label=lab)
ax.set_ylabel("pilot $C/N_0$ (dB-Hz)"); ax.set_xlabel("time since start (h)"); ax.set_ylim(28, 50); ax.set_xlim(0, 4.35)
ax.legend(ncol=3, loc="lower left", fontsize=6.5)
save(fig, "fig_cn0.pdf")

# ------------------------------------------------------------------ fig_longrun (10-s means)
t, e, ng, ni, pd = errs(LONG / "pvt.csv")
tg, eg, *_ = errs(LONG / "pvt_gps.csv")
tb, eb = bin_mean(t, e); tgb, egb = bin_mean(tg, eg)
fig, ax = plt.subplots(3, 1, figsize=(W, 0.78 * W), sharex=True, gridspec_kw={"hspace": 0.12, "height_ratios": [1, 1, 0.75]})
ax[0].plot(tgb / 3600, np.hypot(egb[:, 0], egb[:, 1]), color=C["grey"], lw=0.8, label="GPS only (reference)")
ax[0].plot(tb / 3600, np.hypot(eb[:, 0], eb[:, 1]), color=C["blue"], lw=0.9, label="NavIC L1 + GPS")
ax[0].set_ylabel("horizontal error (m)"); ax[0].legend(loc="upper right", ncol=2); ax[0].set_ylim(0, None)
ax[1].plot(tgb / 3600, egb[:, 2], color=C["grey"], lw=0.8); ax[1].plot(tb / 3600, eb[:, 2], color=C["blue"], lw=0.9)
ax[1].axhline(0, color="k", lw=0.4); ax[1].set_ylabel("vertical error (m)")
_, nib = bin_mean(t, ni.astype(float)); _, ngb = bin_mean(t, ng.astype(float)); _, pdb = bin_mean(t, pd)
ax[2].step(tb / 3600, nib, color=C["red"], where="mid", lw=2.0, zorder=5, label="NavIC L1 SVs")
ax[2].step(tb / 3600, ngb, color=C["green"], where="mid", lw=1.0, label="GPS SVs")
ax[2].plot(tb / 3600, pdb, color=C["black"], lw=0.7, ls="--", zorder=4, label="PDOP")
ax[2].set_ylabel("count / PDOP"); ax[2].set_ylim(0, 13.5); ax[2].set_yticks([0, 2, 4, 6, 8, 10]); ax[2].legend(ncol=3, loc="upper right", fontsize=6.5)
ax[2].set_xlabel("time since start (h); 16 Dec 2026, 00:40--05:00 IST"); ax[2].set_xlim(0, 4.35)
for a, p in zip(ax, "abc"):
    panel(a, f"({p})", x=-0.09)
save(fig, "fig_longrun.pdf")

# ------------------------------------------------------------------ fig_residuals (10-s means)
res = defaultdict(lambda: ([], []))
for r in rows(LONG / "residuals.csv"):
    k = r["sys"] + r["prn"]; res[k][0].append(float(r["t_s"])); res[k][1].append(float(r["resid_m"]))
fig, ax = plt.subplots(figsize=(W, 0.40 * W))
for k, col, lw in (("G32", C["grey"], 0.8), ("G10", C["green"], 0.8), ("I10", C["blue"], 1.3), ("I12", C["red"], 1.3)):
    t, v = np.array(res[k][0]), np.array(res[k][1])
    tb, vb = bin_mean(t, v)
    lab = ("NavIC PRN " if k[0] == "I" else "GPS PRN ") + k[1:] + f" (mean {np.mean(v):+.1f} m)"
    ax.plot(tb / 3600, vb, color=col, lw=lw, label=lab)
ax.axhline(0, color="k", lw=0.4)
ax.set_ylabel("code residual (m)"); ax.set_xlabel("time since start (h)"); ax.set_ylim(-8, 8); ax.set_xlim(0, 4.35)
ax.legend(ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.01), fontsize=6.5)
save(fig, "fig_residuals.pdf")

# ------------------------------------------------------------------ fig_smooth
fig, ax = plt.subplots(1, 2, figsize=(W, 0.42 * W), gridspec_kw={"wspace": 0.3})
for name, lab, col in (("pvt_raw.csv", "raw code", C["grey"]), ("pvt.csv", "carrier-smoothed", C["blue"])):
    tt, ee, *_ = errs(SMOOTH / name, tmin=200)
    ax[0].scatter(ee[:, 0], ee[:, 1], s=0.8, color=col, alpha=0.4, linewidths=0, rasterized=True, label=lab)
    h = np.sort(np.hypot(ee[:, 0], ee[:, 1]))
    ax[1].plot(h, np.arange(1, h.size + 1) / h.size, color=col, lw=1.3, label=f"{lab} (95 %: {np.percentile(h, 95):.2f} m)")
ax[0].plot(0, 0, "k+", ms=8, mew=1.2); ax[0].set_aspect("equal"); ax[0].set_xlim(-10, 10); ax[0].set_ylim(-10, 10)
ax[0].set_xlabel("east error (m)"); ax[0].set_ylabel("north error (m)")
lg = ax[0].legend(loc="lower right", markerscale=8, fontsize=6.5)
for hdl in lg.legend_handles: hdl.set_alpha(1)
ax[1].set_xlabel("horizontal error (m)"); ax[1].set_ylabel("cumulative probability"); ax[1].set_xlim(0, 12); ax[1].set_ylim(0, 1.01)
ax[1].axhline(0.95, color="k", lw=0.4, ls=":"); ax[1].legend(loc="center right", fontsize=6.5)
panel(ax[0], "(a)", x=-0.2); panel(ax[1], "(b)", x=-0.2)
save(fig, "fig_smooth.pdf")
print("figures written to", OUT)
