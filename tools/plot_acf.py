"""Autocorrelation of a NavIC L1 satellite: (a) code autocorrelation / data-pilot cross-correlation
over all 10230 lags; (b) correlation function measured on a sky recording around the tracked code
phase (BOC(1,1) replica), against the ideal BOC(1,1) autocorrelation.

usage: python3 tools/plot_acf.py captures/rec.cs8 results/<run with --dump> I12 [--out figures/acf_I12.png]
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1 import codes

cap, run, tag = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
out = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else Path("figures") / f"acf_{tag}.png"
prn = int(tag[1:]); fs = 8e6
pc = 1.0 - 2.0 * codes.pilot_code(prn); dc = 1.0 - 2.0 * codes.data_code(prn)

# (a) circular auto- and cross-correlation of the primary codes (chip-level)
Fp, Fd = np.fft.fft(pc), np.fft.fft(dc)
acf = np.fft.ifft(Fp * np.conj(Fp)).real / pc.size
xcf = np.fft.ifft(Fp * np.conj(Fd)).real / pc.size
lag = np.arange(pc.size); lag = np.where(lag > pc.size // 2, lag - pc.size, lag)
o = np.argsort(lag)
side = np.max(np.abs(acf[1:])); cross = np.max(np.abs(xcf))

# (b) measured correlation around the tracked code phase
dt = np.dtype([("pos", "<i8"), ("remCode", "<f8"), ("codeFreq", "<f8"), ("carrFreq", "<f8"),
               ("ve", "<f4", 2), ("e", "<f4", 2), ("p", "<f4", 2), ("l", "<f4", 2), ("vl", "<f4", 2), ("d", "<f4", 2)])
d = np.fromfile(run / f"dump_{tag}.bin", dtype=dt)
raw = np.memmap(cap, dtype=np.int8, mode="r")
offs = np.arange(-1.5, 1.5001, 0.02)
acc = np.zeros(offs.size)
ep = range(300, 350)                       # 50 epochs (0.5 s) after pull-in
for k in ep:
    pos, rem, cf, fd = int(d["pos"][k]), d["remCode"][k], d["codeFreq"][k], d["carrFreq"][k]
    n = int(np.ceil((10230 - rem) / (cf / fs)))
    a = np.asarray(raw[2 * pos: 2 * (pos + n)], dtype=np.float32)
    x = (a[0::2] + 1j * a[1::2]) * np.exp(-2j * np.pi * fd * np.arange(n) / fs)
    t = rem + np.arange(n) * cf / fs
    for i, off in enumerate(offs):
        c = t + off; f = np.floor(c)
        r = pc[f.astype(np.int64) % 10230] * np.where(c - f < 0.5, 1.0, -1.0)
        acc[i] += np.abs(np.dot(x, r)) ** 2
meas = np.sqrt(acc / len(ep)); meas /= meas.max()
# ideal BOC(1,1) autocorrelation (infinite bandwidth)
def boc11(tau):
    a = np.abs(tau)
    return np.where(a <= 0.5, 1 - 3 * a, np.where(a <= 1.0, a - 1, 0.0))
tt = np.linspace(-1.5, 1.5, 601)

fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
ax[0].plot(lag[o], 20 * np.log10(np.maximum(np.abs(xcf[o]), 1e-6)), lw=0.4, color="tab:orange", label="pilot x data (cross-correlation)")
ax[0].plot(lag[o], 20 * np.log10(np.maximum(np.abs(acf[o]), 1e-6)), lw=0.4, color="tab:blue", label="pilot autocorrelation")
ax[0].axhline(20 * np.log10(side), color="tab:blue", ls="--", lw=0.8)
ax[0].text(-5000, 20 * np.log10(side) + 2, f"max sidelobe {20 * np.log10(side):.1f} dB", color="tab:blue", fontsize=8)
ax[0].set_ylim(-60, 5); ax[0].set_xlim(-5115, 5115)
ax[0].set_xlabel("code lag (chips)"); ax[0].set_ylabel("normalized correlation (dB)")
ax[0].set_title(f"(a) NavIC L1 PRN {prn} primary codes, 10230 chips\nmax cross-correlation pilot/data {20 * np.log10(cross):.1f} dB")
ax[0].legend(fontsize=8, loc="lower right"); ax[0].grid(alpha=0.3)
ax[1].plot(tt, np.abs(boc11(tt)), color="0.5", lw=1.2, label="ideal |R| BOC(1,1)")
ax[1].plot(offs, meas, ".-", color="tab:red", ms=3, lw=0.8, label="measured (sky, 0.5 s, |R| normalized)")
for x0, lab in ((-0.5, "VE"), (-0.125, "E"), (0.0, "P"), (0.125, "L"), (0.5, "VL")):
    ax[1].axvline(x0, color="tab:green", lw=0.6, ls=":")
    ax[1].text(x0, 1.04, lab, ha="center", fontsize=8, color="tab:green")
ax[1].set_xlim(-1.5, 1.5); ax[1].set_ylim(0, 1.1)
ax[1].set_xlabel("code offset from the tracked prompt (chips)"); ax[1].set_ylabel("|correlation| (normalized)")
ax[1].set_title(f"(b) NavIC L1 PRN {prn} pilot: correlation function on the sky\n(HackRF One, 8 Msps, 7-MHz filter; BOC(1,1) replica)")
ax[1].legend(fontsize=8, loc="upper left"); ax[1].grid(alpha=0.3)
fig.tight_layout(); out.parent.mkdir(parents=True, exist_ok=True); fig.savefig(out, dpi=130)
print("saved", out, f"| sidelobe {20 * np.log10(side):.1f} dB, cross {20 * np.log10(cross):.1f} dB, measured |R| at +-0.5: {meas[np.argmin(abs(offs + 0.5))]:.2f}/{meas[np.argmin(abs(offs - 0.5))]:.2f}")
