"""Decode NavIC L1 / GPS L1C navigation frames from l1_rx symbol files (sym_XNN.csv).

usage: decode_nav.py out_dir [tag ...]     tags like I10 G18 (default: all sym_*.csv)
Tries symbol polarity, interleaver direction and (NavIC) BCH orientation; prints CRC results.
"""
import csv, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1 import navdata as nd

d = Path(sys.argv[1])
tags = sys.argv[2:] or sorted(p.stem[4:] for p in d.glob("sym_*.csv"))
results = {}
for tag in tags:
    system = "navic" if tag[0] == "I" else "gps"
    rows = list(csv.DictReader(open(d / f"sym_{tag}.csv")))
    ep = np.array([int(r["epoch"]) for r in rows]); ov = np.array([int(r["overlay_index"]) for r in rows])
    sy = np.array([int(r["symbol"]) for r in rows], dtype=float)
    starts = np.nonzero(ov == 0)[0]
    print(f"== {tag}: {sy.size} symbols, {len(starts)} frame starts")
    for s in starts:
        if s + 1800 > sy.size or ep[s + 1799] - ep[s] != 1799:
            continue
        f = sy[s:s + 1800]
        best = None
        for pol in (1, -1):
            llr = 4.0 * pol * f                       # + = bit 0
            for var in (0,):
                toi, c = nd.decode_toi(pol * f, system, var)
                for mode in (0, 1):
                    nav = nd.deinterleave(llr[52:], mode)
                    b2, syn2, it2 = nd.ldpc_decode(nav[:1200], system, 2)
                    ok2 = syn2 == 0 and nd.crc24q_ok(b2[:600])
                    b3, syn3, it3 = nd.ldpc_decode(nav[1200:], system, 3)
                    ok3 = syn3 == 0 and nd.crc24q_ok(b3[:274])
                    score = (ok2 + ok3, abs(c))
                    if best is None or score > best[0]:
                        best = (score, pol, var, mode, toi, c, ok2, ok3, syn2, syn3, it2, it3, b2, b3)
        _, pol, var, mode, toi, c, ok2, ok3, syn2, syn3, it2, it3, b2, b3 = best
        line = (f"  frame at epoch {ep[s]}: pol {pol:+d} bch-var {var} ilv {mode}  TOI {toi} (corr {c:+.2f})  "
                f"SF2 syn {syn2} it {it2} CRC {'OK' if ok2 else 'FAIL'}  SF3 syn {syn3} it {it3} CRC {'OK' if ok3 else 'FAIL'}")
        if ok3:
            line += f"  SF3 msg id {int(''.join(map(str, b3[:6])), 2)}"
        print(line)
        if ok2:
            eph = nd.parse_navic_sf2(b2) if system == "navic" else nd.parse_gps_sf2(b2)
            tow = eph["ITOW"] * 7200 + 18 * (toi - 1) if toi > 0 else None
            keys = ["WN", "ITOW", "toec", "health", "dA", "e", "PRN"] if system == "navic" else ["WN", "ITOW", "toec", "health", "dA", "e"]
            print("     SF2:", ", ".join(f"{k}={eph[k]:.6g}" if isinstance(eph[k], float) else f"{k}={eph[k]}" for k in keys if k in eph),
                  f" -> frame start TOW {tow}")
            results[tag] = {k: float(v) for k, v in eph.items()}
            results[tag]["TOI"] = toi; results[tag]["frame_epoch"] = int(ep[s])
json.dump(results, open(d / "ephemeris.json", "w"), indent=1)
print("saved", d / "ephemeris.json")
