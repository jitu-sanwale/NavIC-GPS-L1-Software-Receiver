"""Scan GPS C/A PRN 1-32 to find satellites and the HackRF clock offset."""
import sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1.acq import acquire, load_cs8

path = sys.argv[1]; fs = float(sys.argv[2]) if len(sys.argv) > 2 else 8e6
x = load_cs8(path, n_samples=int(0.05 * fs), offset=int(0.2 * fs))
dop = np.arange(-40000, 40001, 250.0)
t0 = time.time(); hits = []
for prn in range(1, 33):
    r, _ = acquire(x, fs, "gps_ca", prn, dop, n_noncoh=20)
    flag = "*" if r.metric > 1.8 else " "
    print(f"{flag} C/A PRN{prn:2d} metric {r.metric:5.2f} snr {r.snr_db:5.1f} dB  dopp {r.doppler_hz:+8.0f} Hz  code {r.code_phase_chips:7.1f}", flush=True)
    if r.metric > 1.8: hits.append(r)
print(f"elapsed {time.time()-t0:.1f}s; detected {[h.prn for h in hits]}")
if hits:
    print("median Doppler of detections (clock offset + mean sat Doppler):", np.median([h.doppler_hz for h in hits]))
