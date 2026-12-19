"""I/Q scatter of the prompt correlators (pilot and data) from l1_rx epoch dumps (--dump).

usage: python3 tools/plot_iq.py results/<run> I12 G18 [--skip 2] [--out figures/iq_scatter.png]
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

run = Path(sys.argv[1])
tags = [a for a in sys.argv[2:] if not a.startswith("--") and not a.replace(".", "").isdigit() and "/" not in a]
skip = float(sys.argv[sys.argv.index("--skip") + 1]) if "--skip" in sys.argv else 2.0
out = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else run / "iq_scatter.png"
dt = np.dtype([("pos", "<i8"), ("remCode", "<f8"), ("codeFreq", "<f8"), ("carrFreq", "<f8"),
               ("ve", "<f4", 2), ("e", "<f4", 2), ("p", "<f4", 2), ("l", "<f4", 2), ("vl", "<f4", 2), ("d", "<f4", 2)])
names = {"I": "NavIC L1 SPS", "G": "GPS L1C"}
fig, ax = plt.subplots(len(tags), 3, figsize=(15, 4.6 * len(tags)), gridspec_kw={"width_ratios": [1, 1, 1.6]})
ax = np.atleast_2d(ax)
for r, tag in enumerate(tags):
    d = np.fromfile(run / f"dump_{tag}.bin", dtype=dt)[int(skip / 0.01):]
    P = d["p"][:, 0] + 1j * d["p"][:, 1]; D = d["d"][:, 0] + 1j * d["d"][:, 1]
    sc = 1e-3
    lim = 1.15 * sc * max(np.abs(P).max(), np.abs(D).max())
    title = f"{names[tag[0]]} PRN {int(tag[1:])}"
    for k, (z, lab, col) in enumerate(((P, "pilot", "tab:blue"), (D, "data", "tab:orange"))):
        a = ax[r, k]
        a.plot(z.real * sc, z.imag * sc, ".", ms=1.5, color=col, alpha=0.5)
        a.set_xlim(-lim, lim); a.set_ylim(-lim, lim); a.set_aspect("equal"); a.grid(alpha=0.3)
        a.axhline(0, color="k", lw=0.5); a.axvline(0, color="k", lw=0.5)
        a.set_xlabel("I (x1000)"); a.set_ylabel("Q (x1000)")
        pw_i, pw_q = np.mean(z.real ** 2), np.mean(z.imag ** 2)
        a.set_title(f"{title}: {lab} prompt\n{100 * pw_i / (pw_i + pw_q):.1f} % of power in I")
    t = np.arange(P.size) * 0.01 + skip
    a = ax[r, 2]
    a.plot(t, P.real * sc, lw=0.6, label="I_P pilot"); a.plot(t, P.imag * sc, lw=0.6, label="Q_P pilot")
    a.plot(t, D.real * sc, lw=0.6, label="I_P data"); a.plot(t, D.imag * sc, lw=0.6, label="Q_P data")
    a.set_xlim(t[0], t[0] + 3.0); a.set_xlabel("time (s)"); a.set_ylabel("prompt (x1000)"); a.grid(alpha=0.3)
    a.set_title(f"{title}: 3 s of prompt correlator outputs (10-ms integration)")
    a.legend(ncol=4, fontsize=8, loc="lower right")
fig.suptitle("Tracking-loop prompt correlators, HackRF One sky recording (8 Msps), pilot-led Costas PLL", y=1.0)
fig.tight_layout()
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=120, bbox_inches="tight")
print("saved", out)
