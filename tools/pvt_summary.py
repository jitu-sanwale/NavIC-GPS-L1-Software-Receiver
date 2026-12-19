"""Summarize an l1_rx run: position accuracy vs the surveyed reference (GPS+NavIC and GPS-only),
satellite counts, inter-system bias, C/N0, navigation decoding; writes summary.md and summary.png.

usage: python3 tools/pvt_summary.py results/<run> [--from S] [--to S]
"""
import csv, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

run = Path(sys.argv[1])
t0 = float(sys.argv[sys.argv.index("--from") + 1]) if "--from" in sys.argv else 0.0
t1 = float(sys.argv[sys.argv.index("--to") + 1]) if "--to" in sys.argv else 1e12


def load(name):
    p = run / name
    if not p.exists():
        return []
    rows = [r for r in csv.DictReader(open(p)) if None not in r.values()]   # skip a partly written last line
    return [r for r in rows if t0 <= float(r.get("t_s", 0) or 0) <= t1]


def stats(rows):
    if not rows:
        return None
    e = np.array([[float(r["err_e_m"]), float(r["err_n_m"]), float(r["err_u_m"])] for r in rows])
    h = np.hypot(e[:, 0], e[:, 1])
    return dict(n=len(rows), mean=e.mean(0), std=e.std(0), hrms=np.sqrt((h ** 2).mean()), vrms=np.sqrt((e[:, 2] ** 2).mean()),
                h95=np.percentile(h, 95), v95=np.percentile(np.abs(e[:, 2]), 95),
                t=np.array([float(r["t_s"]) for r in rows]), e=e,
                ng=np.array([int(r["n_gps"]) for r in rows]), ni=np.array([int(r["n_navic"]) for r in rows]),
                isb=np.array([float(r["isb_m"]) for r in rows]), pdop=np.array([float(r["pdop"]) for r in rows]))


comb, gps = stats(load("pvt.csv")), stats(load("pvt_gps.csv"))
L = [f"# l1_rx run summary: {run.name}", ""]
L.append("| Solution | Fixes | Mean E/N/U (m) | Std E/N/U (m) | RMS H / V (m) | 95% H / V (m) |")
L.append("|---|---|---|---|---|---|")
for name, s in (("GPS + NavIC L1", comb), ("GPS only", gps)):
    if s:
        L.append(f"| {name} | {s['n']} | {s['mean'][0]:+.2f} / {s['mean'][1]:+.2f} / {s['mean'][2]:+.2f} | "
                 f"{s['std'][0]:.2f} / {s['std'][1]:.2f} / {s['std'][2]:.2f} | {s['hrms']:.2f} / {s['vrms']:.2f} | {s['h95']:.2f} / {s['v95']:.2f} |")
if comb:
    L += ["", f"Satellites in the combined fix: GPS {comb['ng'].min()}-{comb['ng'].max()} (median {int(np.median(comb['ng']))}), "
              f"NavIC {comb['ni'].min()}-{comb['ni'].max()}; PDOP median {np.median(comb['pdop']):.2f}; "
              f"ISB (NavIC - GPS) median {np.median(comb['isb'][comb['ni'] > 0]) if (comb['ni'] > 0).any() else float('nan'):+.2f} m; "
              f"fix span {comb['t'][0]:.0f}-{comb['t'][-1]:.0f} s"]
nav = load("nav_frames.csv")
if nav:
    d = defaultdict(lambda: [0, 0, 0, 0])
    for r in nav:
        k = r["sys"] + r["prn"]; d[k][0] += 1; d[k][1] += int(r["sf2_crc"]); d[k][2] += int(r["sf3_crc"]); d[k][3] += int(r["null_data"])
    L += ["", "| Signal | Frames | SF2 CRC ok | SF3 CRC ok | null data |", "|---|---|---|---|---|"]
    L += [f"| {k} L1{' SPS' if k[0] == 'I' else 'C'} | {v[0]} | {v[1]} | {v[2]} | {v[3]} |" for k, v in sorted(d.items())]
res = load("residuals.csv")
if res:
    d = defaultdict(list)
    for r in res:
        d[r["sys"] + r["prn"]].append((float(r["resid_m"]), float(r["el_deg"]), float(r["cn0"])))
    L += ["", "| Satellite | Epochs | Residual mean / std (m) | Elevation (deg) | C/N0 (dB-Hz) |", "|---|---|---|---|---|"]
    for k, v in sorted(d.items()):
        a = np.array(v)
        L.append(f"| {k} | {len(a)} | {a[:, 0].mean():+.2f} / {a[:, 0].std():.2f} | {a[:, 1].min():.0f}-{a[:, 1].max():.0f} | {np.median(a[:, 2]):.1f} |")
(run / "summary.md").write_text("\n".join(L) + "\n")
print("\n".join(L))

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if comb:
        fig, ax = plt.subplots(4, 1, figsize=(11, 11), sharex=True)
        for s, lab, c in ((gps, "GPS only", "tab:gray"), (comb, "GPS + NavIC L1", "tab:blue")):
            if not s:
                continue
            th = s["t"] / 3600
            ax[0].plot(th, np.hypot(s["e"][:, 0], s["e"][:, 1]), ".", ms=1, color=c, label=lab)
            ax[1].plot(th, s["e"][:, 2], ".", ms=1, color=c, label=lab)
        ax[0].set_ylabel("horizontal error (m)"); ax[1].set_ylabel("vertical error (m)")
        ax[2].plot(comb["t"] / 3600, comb["ng"], label="GPS"); ax[2].plot(comb["t"] / 3600, comb["ni"], label="NavIC")
        ax[2].plot(comb["t"] / 3600, comb["pdop"], label="PDOP"); ax[2].set_ylabel("count / PDOP")
        m = comb["ni"] > 0
        ax[3].plot(comb["t"][m] / 3600, comb["isb"][m], ".", ms=1); ax[3].set_ylabel("ISB NavIC-GPS (m)")
        ax[3].set_xlabel("hours since start")
        for a in ax:
            a.grid(alpha=0.3)
        ax[0].legend(markerscale=8); ax[2].legend()
        fig.suptitle(f"l1_rx {run.name}: GPS L1 C/A + NavIC L1 SPS, HackRF One + Raspberry Pi 5")
        fig.tight_layout(); fig.savefig(run / "summary.png", dpi=110)
        print("plot:", run / "summary.png")
except ImportError:
    print("matplotlib not available: no plot")
