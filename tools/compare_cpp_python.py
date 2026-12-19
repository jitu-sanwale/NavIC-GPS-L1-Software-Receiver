"""Compare C++ l1_rx data symbols / tracking with the Python reference, aligned by sample index.

usage: compare_cpp_python.py cpp_out_dir python_results_prefix
"""
import sys, csv
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1 import codes, gps_l1c
cdir, pyprefix = Path(sys.argv[1]), sys.argv[2]
dt = np.dtype([("pos", "<i8"), ("remCode", "<f8"), ("codeFreq", "<f8"), ("carrFreq", "<f8"),
               ("ve", "<f4", 2), ("e", "<f4", 2), ("p", "<f4", 2), ("l", "<f4", 2), ("vl", "<f4", 2), ("d", "<f4", 2)])
for tag, name in (("I10", "navic10"), ("I12", "navic12"), ("G18", "gps18"), ("G20", "gps20"), ("G23", "gps23")):
    py = Path(f"{pyprefix}_{name}.npz")
    if not py.exists(): py = Path(str(py).replace("sky_c2_", "sky_c_"))
    d = np.load(py); dump = np.fromfile(cdir / f"dump_{tag}.bin", dtype=dt)
    rows = list(csv.DictReader(open(cdir / f"sym_{tag}.csv")))
    ep = np.array([int(r["epoch"]) for r in rows]); sym = np.array([int(r["symbol"]) for r in rows])
    cpos = dump["pos"][ep]
    # Python symbols: D P* with the overlay removed, from the Python tracking log
    P = d["P"]; D = d["D"]; spos = d["sample"]
    rel = D * np.conj(P); v = rel.imag if tag[0] == "I" else rel.real
    # overlay chip per Python epoch: use C++ overlay index at the same sample
    ovi = {int(p): int(r["overlay_index"]) for p, r in zip(cpos, rows)}
    prn = int(tag[1:]); ov = (codes.overlay_code if tag[0] == "I" else gps_l1c.overlay_code)(prn)
    n = agree = 0; dpos = []
    for k, sp in enumerate(spos):
        j = np.searchsorted(cpos, sp)
        for jj in (j - 1, j):
            if 0 <= jj < cpos.size and abs(cpos[jj] - sp) <= 3:
                o = 1 - 2 * int(ov[ovi[int(cpos[jj])]])
                ps = (1 if v[k] >= 0 else -1) * o
                n += 1; agree += (ps == sym[jj]); dpos.append(cpos[jj] - sp)
    cn = 10 * np.log10(np.mean(np.abs(dump["p"][-3000:, 0] + 1j * dump["p"][-3000:, 1]) ** 2))
    print(f"{tag}: {n} common epochs (sample offset mean {np.mean(dpos):+.2f}), symbol agreement {agree}/{n} = {agree/max(n,1):.4f}; "
          f"C++ symbols {sym.size}, carrier freq C++ {dump['carrFreq'][-1]:+.1f} Hz")
