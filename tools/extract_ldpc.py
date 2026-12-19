"""Extract NavIC L1 LDPC parity-check matrices (ICD Appendix J, Tables 30-41) -> tables/navic_l1_H{2,3}.npz
(row, col index arrays of the 1s, 0-based) and compare with the GPS L1C matrices of FGI-GSRx."""
import re, sys
from pathlib import Path
import numpy as np
txt = Path(sys.argv[1]).read_text()
root = Path(__file__).resolve().parents[1]
def seg(start_pat, end_pat):
    a = txt.rindex(start_pat.split(" (")[0].split(" *")[0]) if False else None
    starts = [m.start() for m in re.finditer(re.escape(start_pat), txt)]
    s = starts[-1] if len(starts) == 1 else starts[1]   # skip the list-of-tables entry
    e = txt.index(end_pat, s + 10)
    return txt[s:e]
order = ["A", "B", "C", "D", "E", "T"]
tabno = {2: dict(zip(order, range(30, 36))), 3: dict(zip(order, range(36, 42)))}
out = {}
for sf, m, n in ((2, 600, 1200), (3, 274, 548)):
    sub = {}
    for k in order:
        t = tabno[sf][k]
        nxt = f"Table {t+1}:" if t < 41 else "Table 42:"
        # all occurrences of the table header (TOC + body sheets): take body from first body header
        hdr = f"Table {t}: LDPC Submatrix {k} for Subframe {sf}"
        idx = [m_.start() for m_ in re.finditer(re.escape(hdr), txt)]
        s = idx[1] if len(idx) > 1 else idx[0]
        e = [m_.start() for m_ in re.finditer(re.escape(nxt), txt) if m_.start() > s][0]
        body = re.sub(r"\(sheet \d+ of \d+\)", "", txt[s + len(hdr):e])
        pairs = np.array([(int(a), int(b)) for a, b in re.findall(r"(\d+)\s*,\s*(\d+)", body)])
        sub[k] = pairs
    g = int(max(sub["B"][:, 1].max(), sub["C"][:, 0].max(), sub["D"].max(), sub["E"][:, 0].max()))   # g from every block spanning it
    nm = n - m
    print(f"SF{sf}: m={m} n={n} g={g}; entries " + ", ".join(f"{k}:{len(sub[k])}" for k in order))
    rows, cols = [], []
    def put(P, r0, c0):
        rows.extend(P[:, 0] - 1 + r0); cols.extend(P[:, 1] - 1 + c0)
    put(sub["A"], 0, 0); put(sub["B"], 0, nm); put(sub["T"], 0, nm + g)
    put(sub["C"], m - g, 0); put(sub["D"], m - g, nm); put(sub["E"], m - g, nm + g)
    H = np.zeros((m, n), np.uint8); H[rows, cols] = 1
    print(f"   H ones {H.sum()} (unique {len(set(zip(rows, cols)))}), row weights {np.bincount(H.sum(1))[1:].nonzero()[0]+1}, max coord ok: {max(rows) < m and max(cols) < n}")
    np.savez(root / f"tables/navic_l1_H{sf}.npz", rows=np.array(rows), cols=np.array(cols), m=m, n=n)
    out[sf] = H
try:
    import scipy.io as sio
    for sf in (2, 3):
        mat = sio.loadmat(sys.argv[2] + f"/gpsl1cH{sf}.mat")
        key = [k for k in mat if not k.startswith("__")][0]
        Hg = mat[key]; Hg = Hg.toarray() if hasattr(Hg, "toarray") else np.asarray(Hg)
        print(f"GPS L1C H{sf} ({key}) shape {Hg.shape}; identical to NavIC: {Hg.shape == out[sf].shape and np.array_equal(Hg.astype(np.uint8), out[sf])}; "
              f"differing entries {int(np.sum(Hg.astype(np.uint8) != out[sf])) if Hg.shape == out[sf].shape else 'n/a'}")
except Exception as ex:
    print("FGI comparison skipped:", ex)
