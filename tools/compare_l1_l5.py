#!/usr/bin/env python3
"""Compare the NavIC PRN a - PRN b fixed-position range difference on L1 and on L5 at the same
satellite geometry, from runs on different days.

Input: per-second CSVs written with --out by navic_diff_fixedpos.py (L1) and l5_diff_fixedpos.py
(L5); both have tow_s, diff_fixedpos_m, el_a, el_b. The geometry of the geostationary and inclined
geosynchronous NavIC satellites repeats after one sidereal day, so an L5 epoch is paired with the L1
epoch whose time of week is earlier by --shift seconds (default: whole sidereal days between the
runs, computed from the TOW difference). The pairing is checked with the elevations of both
satellites.

usage: compare_l1_l5.py L1.csv L5.csv [--days N] [--block 300]
"""
import argparse, csv, collections, statistics as st

SID = 86164.0905  # sidereal day, s


def load(path):
    out = {}
    for r in csv.DictReader(open(path)):
        try:
            out[round(float(r["tow_s"]))] = (float(r["diff_fixedpos_m"]), float(r["el_a"]), float(r["el_b"]))
        except (TypeError, ValueError, KeyError):
            pass
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("l1"); ap.add_argument("l5")
    ap.add_argument("--days", type=float, help="days from the L1 run to the L5 run (default: from TOW, same GPS week)")
    ap.add_argument("--block", type=float, default=300.0)
    a = ap.parse_args()
    l1, l5 = load(a.l1), load(a.l5)
    days = a.days if a.days is not None else round((st.median(l5) - st.median(l1)) / 86400)
    shift = round(days * SID)
    print(f"L1 {len(l1)} s, L5 {len(l5)} s; L5 epoch paired with L1 epoch {shift} s earlier ({days:g} sidereal days)")
    pairs = []
    for t5, v5 in sorted(l5.items()):
        v1 = l1.get(t5 - shift)
        if v1:
            pairs.append((t5, v1, v5))
    if not pairs:
        print("no paired epochs"); return
    del_a = [abs(p[1][1] - p[2][1]) for p in pairs]; del_b = [abs(p[1][2] - p[2][2]) for p in pairs]
    print(f"paired {len(pairs)} s; elevation mismatch PRN a max {max(del_a):.2f} deg, PRN b max {max(del_b):.2f} deg")
    d1 = [p[1][0] for p in pairs]; d5 = [p[2][0] for p in pairs]
    print(f"  L1: mean {st.mean(d1):+.2f} m  sd {st.pstdev(d1):.2f}")
    print(f"  L5: mean {st.mean(d5):+.2f} m  sd {st.pstdev(d5):.2f}")
    dd = [x - y for x, y in zip(d1, d5)]
    print(f"  L1 - L5: mean {st.mean(dd):+.2f} m  sd {st.pstdev(dd):.2f}")
    if st.pstdev(d1) > 0 and st.pstdev(d5) > 0:
        m1, m5 = st.mean(d1), st.mean(d5)
        cov = sum((x - m1) * (y - m5) for x, y in zip(d1, d5)) / len(d1)
        print(f"  correlation of 1-s values {cov / st.pstdev(d1) / st.pstdev(d5):+.2f}")
    blk = collections.defaultdict(list)
    for p in pairs:
        blk[int((p[0] - pairs[0][0]) // a.block)].append(p)
    print(f"  {a.block:.0f}-s blocks: start TOW(L5)  el a/b   L1     L5    L1-L5")
    for k, v in sorted(blk.items()):
        if len(v) < a.block / 3:
            continue
        x1 = st.mean(p[1][0] for p in v); x5 = st.mean(p[2][0] for p in v)
        print(f"    {v[0][0]:9d}  {v[0][2][1]:4.1f}/{v[0][2][2]:4.1f}  {x1:+6.2f} {x5:+6.2f} {x1 - x5:+6.2f}")


if __name__ == "__main__":
    main()
