#!/usr/bin/env python3
"""NavIC PRN a - PRN b code-residual difference against a FIXED antenna position.

l1_rx writes post-fit residuals (residuals.csv) against its own solved position x_s, and the
solution's error against the --ref point (pvt.csv err_e/n/u). For two satellites of the same
system the receiver clock and ISB cancel in the difference, so the residual difference at a
fixed true position x_t is (linear in the position error, exact to mm for metre-level errors):

    d_t = d_s - (u_a - u_b) . (x_s - x_t),      u = unit vector receiver -> satellite (ENU)

x_s - x_t = err_enu - move_enu, where move_enu is the antenna offset from the --ref point
(zero for runs at the surveyed mount).

Also lists NavIC ephemeris changes (new toec / IODEC) so steps in d_t can be checked against them.

usage: navic_diff_fixedpos.py RUN_DIR [--move E,N,U] [--prns 10,12] [--block 300]
"""
import argparse, csv, collections, math, statistics as st, sys


def los(el_deg, az_deg):
    e, a = math.radians(el_deg), math.radians(az_deg)
    return (math.cos(e) * math.sin(a), math.cos(e) * math.cos(a), math.sin(e))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--move", default="0,0,0", help="antenna offset from --ref point, E,N,U metres")
    ap.add_argument("--prns", default="10,12")
    ap.add_argument("--block", type=float, default=300.0)
    ap.add_argument("--out", help="write per-second CSV here")
    a = ap.parse_args()
    move = [float(v) for v in a.move.split(",")]
    pa, pb = a.prns.split(",")

    # position-fix error per epoch (pvt.csv is 2 Hz; residuals are on whole seconds)
    err = {}
    for r in csv.DictReader(open(f"{a.run}/pvt.csv")):
        try:
            err[round(float(r["t_s"]) * 2) / 2] = (float(r["err_e_m"]), float(r["err_n_m"]), float(r["err_u_m"]), r["tow_s"])
        except (TypeError, ValueError):
            pass

    res = collections.defaultdict(dict)
    for r in csv.DictReader(open(f"{a.run}/residuals.csv")):
        if r["sys"] == "I" and r["prn"] in (pa, pb):
            res[float(r["t_s"])][r["prn"]] = (float(r["resid_m"]), float(r["el_deg"]), float(r["az_deg"]))

    rows = []
    for t in sorted(res):
        v = res[t]
        if pa not in v or pb not in v:
            continue
        e = err.get(round(t * 2) / 2) or err.get(round(t * 2) / 2 - 0.5)
        if e is None:
            continue
        ua, ub = los(*v[pa][1:]), los(*v[pb][1:])
        dx = [e[i] - move[i] for i in range(3)]
        ds = v[pa][0] - v[pb][0]
        dt = ds - sum((ua[i] - ub[i]) * dx[i] for i in range(3))
        rows.append((t, float(e[3]), ds, dt, v[pa][1], v[pb][1]))

    if not rows:
        sys.exit("no common epochs")
    ds = [r[2] for r in rows]; dt = [r[3] for r in rows]
    print(f"run {a.run}  move E,N,U = {move}  epochs {len(rows)} ({len(rows)/3600:.2f} h)")
    print(f"  post-fit  I{pa}-I{pb}: mean {st.mean(ds):+.2f} m  sd {st.pstdev(ds):.2f}")
    print(f"  fixed-pos I{pa}-I{pb}: mean {st.mean(dt):+.2f} m  sd {st.pstdev(dt):.2f}  median {st.median(dt):+.2f}")
    blk = collections.defaultdict(list)
    for r in rows:
        blk[int(r[0] // a.block)].append(r[3])
    m = [(k * a.block, st.mean(v)) for k, v in sorted(blk.items()) if len(v) > a.block / 3]
    print(f"  {a.block:.0f}-s means (fixed-pos): " + " ".join(f"{v:+.1f}" for _, v in m))
    print(f"  spread of block means {max(v for _, v in m) - min(v for _, v in m):.1f} m; "
          f"el I{pa} {rows[0][4]:.1f}->{rows[-1][4]:.1f}, I{pb} {rows[0][5]:.1f}->{rows[-1][5]:.1f} deg")

    # ephemeris changes: first frame (console.log) carrying a new (toec, IODEC) per PRN
    import re, random
    pat = re.compile(r"^\[\s*([\d.]+) s\] I(\d+) frame: .* toec (\d+) IODEC (\d+)")
    seen, sw = set(), []
    try:
        con = open(f"{a.run}/console.log", errors="replace").readlines()
    except FileNotFoundError:
        con = []
        print("  (no console.log: ephemeris switch test skipped)")
    for line in con:
        mm = pat.match(line)
        if not mm or mm.group(2) not in (pa, pb):
            continue
        key = (mm.group(2), mm.group(3), mm.group(4))
        if any(k[0] == key[0] for k in seen) and key not in seen:
            sw.append((float(mm.group(1)), key))
        seen.add(key)
    tt = [r[0] for r in rows]; dd = [r[3] for r in rows]
    import bisect
    def jump(t, w=120.0):
        i0, i1, i2 = bisect.bisect_left(tt, t - w), bisect.bisect_left(tt, t), bisect.bisect_left(tt, t + w)
        if i1 - i0 < w / 2 or i2 - i1 < w / 2:
            return None
        return st.mean(dd[i1:i2]) - st.mean(dd[i0:i1])
    js = [(t, k, jump(t)) for t, k in sw]
    js = [x for x in js if x[2] is not None]
    rnd = random.Random(1)
    ref = [j for j in (jump(rnd.uniform(tt[0] + 130, tt[-1] - 130)) for _ in range(2000)) if j is not None]
    print(f"  ephemeris switches with 120-s windows either side: {len(js)}")
    for t, k, j in js:
        print(f"    t {t:7.1f} s  I{k[0]} toec {k[1]} IODEC {k[2]}  step {j:+.2f} m")
    if js and ref:
        rs = sorted(abs(x) for x in ref)
        print(f"  |step| at switches: mean {st.mean(abs(x[2]) for x in js):.2f} m; at random times: mean {st.mean(rs):.2f} m, "
              f"95th pct {rs[int(0.95 * len(rs))]:.2f} m")
    if a.out:
        with open(a.out, "w") as f:
            f.write("t_s,tow_s,diff_postfit_m,diff_fixedpos_m,el_a,el_b\n")
            for r in rows:
                f.write("%.1f,%.3f,%.3f,%.3f,%.2f,%.2f\n" % r)


if __name__ == "__main__":
    main()
