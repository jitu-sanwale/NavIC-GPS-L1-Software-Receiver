"""Analyze a tracking log: lock, C/N0, BOC side-peak check, overlay sync, data symbols.

usage: track_analyze.py trk.npz [skip_s] [truth_symbols.npy|-] [end_s]
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1.track import cn0_mom, overlay_sync
from navic_l1 import codes, gps_l1c

d = np.load(sys.argv[1]); skip = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0
system, prn = str(d["system"]), int(d["prn"])
i0 = int(skip / 0.01)
i1 = int(float(sys.argv[4]) / 0.01) if len(sys.argv) > 4 else None
P, D, E, L, VE, VL = (d[k][i0:i1] for k in ("P", "D", "E", "L", "VE", "VL"))
f = d["carr_freq"][i0:i1]
pli = np.mean((P.real**2 - P.imag**2)) / np.mean(np.abs(P)**2)
cn0p = np.nanmedian(cn0_mom(P)); cn0d = np.nanmedian(cn0_mom(D))
print(f"{system} PRN{prn}: epochs {d['P'].size} (analysed from {skip}s)")
print(f"  carrier freq mean {f.mean():+.2f} Hz, std {f.std():.2f} Hz, drift {np.polyfit(np.arange(f.size)*0.01, f, 1)[0]:+.3f} Hz/s")
print(f"  PLI (pilot) {pli:.3f}   C/N0 pilot {cn0p:.1f} dB-Hz, data {cn0d:.1f} dB-Hz  (pilot-data {cn0p-cn0d:+.1f} dB)")
print(f"  |E|/|P| {np.mean(np.abs(E))/np.mean(np.abs(P)):.3f}  |L|/|P| {np.mean(np.abs(L))/np.mean(np.abs(P)):.3f}  |VE|/|P| {np.mean(np.abs(VE))/np.mean(np.abs(P)):.3f}  |VL|/|P| {np.mean(np.abs(VL))/np.mean(np.abs(P)):.3f}")
print(f"  DLL err std {np.std(d['dll_err'][i0:i1]):.4f}, PLL err std {np.degrees(np.std(d['pll_err'][i0:i1])*2*np.pi):.1f} deg")
# data-vs-pilot phase relation (data expected in quadrature: D ~ j*P*sym)
rel = D * np.conj(P) / np.abs(P)
print(f"  data component: in-phase {np.mean(np.abs(rel.real)):.0f}  quadrature {np.mean(np.abs(rel.imag)):.0f}")
ovf = codes.overlay_code if system == "navic" else gps_l1c.overlay_code
ps = np.sign(P.real)
k, c = overlay_sync(ps, ovf(prn))
print(f"  overlay sync: first analysed epoch = overlay chip {k}, correlation {c:+.3f} over {min(ps.size,1800)} epochs")
pol = np.sign(c)
ov = 1 - 2.0 * ovf(prn)[(k + np.arange(ps.size)) % 1800]
# D*conj(P) cancels the carrier (Costas) ambiguity but keeps the pilot overlay chip: remove it
dsym_q = np.sign(rel.imag) * ov; dsym_i = np.sign(rel.real) * ov
print(f"  overlay chip errors after sync: {int(np.sum(ps*pol != ov))} / {ps.size}")
epoch0 = int(round(skip / 0.01))
if len(sys.argv) > 3 and sys.argv[3] != "-":
    truth = 1 - 2.0 * np.load(sys.argv[3])
    # epoch index of analysed start in truth = overlay chip k (synthetic starts with overlay idx 1 at epoch 0)
    t_idx = (k + np.arange(ps.size)) % 1800  # same modulo for symbols as written by synth (epoch % len)
    true_ep = k + np.arange(ps.size) + 1800 * ((epoch0 + 1) // 1800)
    sym = truth[true_ep % truth.size]
    for name, s in (("Q", dsym_q), ("I", dsym_i)):
        print(f"  data symbols ({name}) vs truth: error rate {np.mean(s != sym):.4f}")
np.save(sys.argv[1].replace(".npz", "_symbols.npy"), np.stack([dsym_q, dsym_i]).astype(np.int8))
