"""Acquire GPS L1C pilot (around known C/A Dopplers) and NavIC L1 pilot (all PRNs)."""
import sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1.acq import acquire, load_cs8

path = sys.argv[1]; fs = 8e6
x = load_cs8(path, n_samples=int(0.1 * fs), offset=int(0.2 * fs))
ca = {5: -3000, 10: 2000, 15: 250, 18: 1250, 20: -1750, 23: 1000, 25: -2750, 29: 250}
print("== GPS L1C pilot (BOC(1,1) narrowband replica, 10 ms coherent x 3) ==", flush=True)
for prn, fd in ca.items():
    for sig in ("gps_l1cp", "gps_l1cd"):
        r, _ = acquire(x, fs, sig, prn, np.arange(fd - 300, fd + 301, 25.0), n_noncoh=3)
        print(f"{'*' if r.metric > 2 else ' '} {sig} PRN{prn:2d} metric {r.metric:5.2f} snr {r.snr_db:5.1f} dB dopp {r.doppler_hz:+7.0f} code {r.code_phase_chips:8.2f} chips", flush=True)
print("== NavIC L1 pilot, PRN 1-64, Doppler +-3 kHz ==", flush=True)
t0 = time.time()
for prn in range(1, 65):
    r, _ = acquire(x, fs, "navic_l1p", prn, np.arange(-3000, 3001, 40.0), n_noncoh=2)
    if r.metric > 1.8 or prn % 16 == 0:
        print(f"{'*' if r.metric > 2 else ' '} navic_l1p PRN{prn:2d} metric {r.metric:5.2f} snr {r.snr_db:5.1f} dB dopp {r.doppler_hz:+7.0f} code {r.code_phase_chips:8.2f}  [{time.time()-t0:.0f}s]", flush=True)
