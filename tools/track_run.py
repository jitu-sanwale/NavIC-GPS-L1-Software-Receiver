"""Acquire (fine) and track one NavIC L1 / GPS L1C satellite in a HackRF cs8 recording.

usage: track_run.py file.cs8 system prn doppler_guess seconds out.npz [start_s]
"""
import sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1.acq import acquire, load_cs8
from navic_l1.track import Channel

path, system, prn, fd0, secs, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
start_s = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
pll_bw = float(sys.argv[8]) if len(sys.argv) > 8 else 8.0
fs = 8e6
s0 = int(start_s * fs)
x = load_cs8(path, n_samples=int(0.04 * fs), offset=s0)
sig = {"navic": "navic_l1p", "gps": "gps_l1cp"}[system]
r, _ = acquire(x, fs, sig, prn, np.arange(fd0 - 800, fd0 + 801, 10.0), n_noncoh=3)
print(f"acq {system} PRN{prn}: metric {r.metric:.1f} snr {r.snr_db:.1f} dB dopp {r.doppler_hz:+.0f} code start sample {r.code_phase_samples}", flush=True)
raw = np.memmap(path, dtype=np.int8, mode="r")
nmax = raw.size // 2
ch = Channel(system, prn, fs, s0 + r.code_phase_samples, r.doppler_hz, pll_bw=pll_bw)
end = s0 + int(secs * fs); t0 = time.time(); dc = None
while True:
    blk = ch.next_block()
    if ch.pos + blk > min(end, nmax): break
    a = np.asarray(raw[2 * ch.pos: 2 * (ch.pos + blk)], dtype=np.float32)
    z = (a[0::2] + 1j * a[1::2]).astype(np.complex64)
    if dc is None: dc = z.mean()
    ch.step(z - dc)
    if ch.epoch % 500 == 0:
        P = ch.log.P[-1]; print(f"  t={ch.epoch*0.01:5.1f}s f={ch.carr_freq:+8.2f} Hz |P|={abs(P):8.0f} ang={np.degrees(np.angle(P)):+6.1f} [{time.time()-t0:.0f}s]", flush=True)
np.savez(out, fs=fs, system=system, prn=prn, acq_doppler=r.doppler_hz, false_lock_fixes=np.array(ch.false_lock_fixes).reshape(-1, 2), **ch.log.arrays())
print("false-lock corrections:", ch.false_lock_fixes)
print(f"saved {out}: {ch.epoch} epochs in {time.time()-t0:.0f}s")
