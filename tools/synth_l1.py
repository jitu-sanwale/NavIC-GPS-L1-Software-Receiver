"""Synthesize a NavIC L1 / GPS L1C test signal as HackRF cs8.

BOC(1,1) pilot in I. Data: NavIC in Q (ICD eq. 10), GPS L1C in phase with the pilot (IS-GPS-800),
both verified on sky data 2026-12-15.

usage: synth_l1.py out.cs8 system prn seconds doppler_hz code_start_chips cn0_dbhz [seed]
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1.acq import SIGNALS, CHIP_RATE, L1
from navic_l1 import codes, gps_l1c

out, system, prn, secs, fd, c0, cn0 = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
rng = np.random.default_rng(int(sys.argv[8]) if len(sys.argv) > 8 else 1)
fs = 8e6; sigma = 20.0
pil, dat, ovf, ppow = {"navic": ("navic_l1p", "navic_l1d", codes.overlay_code, 0.5818),
                       "gps": ("gps_l1cp", "gps_l1cd", gps_l1c.overlay_code, 0.75)}[system]
pc, dc, ov = SIGNALS[pil].code(prn), SIGNALS[dat].code(prn), ovf(prn)
sym = rng.integers(0, 2, 100000).astype(np.uint8)
A = np.sqrt(10 ** (cn0 / 10) * 2 * sigma ** 2 / fs)
rate = CHIP_RATE * (1 + fd / L1)
N = int(secs * fs); chunk = 1_000_000
with open(out, "wb") as f:
    for s0 in range(0, N, chunk):
        n = np.arange(s0, min(N, s0 + chunk), dtype=np.float64)
        chips = c0 + rate * n / fs
        fl = np.floor(chips); epoch = (fl // 10230).astype(np.int64); ci = fl.astype(np.int64) % 10230
        sub = np.where(chips - fl < 0.5, 1.0, -1.0)
        p = (1 - 2.0 * pc[ci]) * sub * (1 - 2.0 * ov[epoch % 1800])
        d = (1 - 2.0 * dc[ci]) * sub * (1 - 2.0 * sym[epoch % sym.size])
        dph = 1j if system == "navic" else 1.0
        s = A * (np.sqrt(ppow) * p + dph * np.sqrt(1 - ppow) * d) * np.exp(2j * np.pi * fd * n / fs + 0.7j)
        s = s + sigma * (rng.standard_normal(n.size) + 1j * rng.standard_normal(n.size))
        iq = np.empty(2 * n.size, np.int8)
        iq[0::2] = np.clip(np.round(s.real), -127, 127); iq[1::2] = np.clip(np.round(s.imag), -127, 127)
        iq.tofile(f)
np.save(out + ".symbols.npy", sym)
# true code start sample (first epoch boundary at or after sample 0) and its overlay chip index
k0 = int(np.ceil(c0 / 10230)); print(f"first full epoch k={k0} at sample {(k0*10230 - c0)/rate*fs:.2f}, overlay idx {k0 % 1800}")
