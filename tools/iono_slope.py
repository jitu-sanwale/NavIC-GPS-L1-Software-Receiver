#!/usr/bin/env python3
"""Ionosphere-model error seen by the GPS satellites of one run, as a slope against the Klobuchar
obliquity factor F = 1 + 16 (0.53 - E)^3 (E = elevation in semicircles).

For each epoch, the GPS code residuals against the FIXED antenna position, r_i = r_s,i - u_i.(x_s - x_t),
are regressed on F_i with a free intercept (the receiver clock): r_i = c + s F_i. If the broadcast model
misses a vertical delay V (at the band's frequency), s = V; elevation-dependent troposphere errors also
enter s, but they are the same on L1 and L5, so the L1 - L5 slope difference is ionospheric.
The slope predicts the ionospheric part of a NavIC difference a - b as s (F_a - F_b).

usage: iono_slope.py l1 RUN_DIR --move E,N,U        (l1_rx: residuals.csv + pvt.csv err_e/n/u)
       iono_slope.py l5 RUN_DIR --ref LAT,LON,H     (l5_rx: channels.csv + pvt_ls.csv)
       [--block 300] [--out csv]   (out: block start TOW, slope, n epochs)
"""
import argparse, collections, csv, math, statistics as st, sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l5_diff_fixedpos import llh2xyz, xyz2enu, los  # noqa: E402


def F(el_deg):
    return 1.0 + 16.0 * (0.53 - el_deg / 180.0) ** 3


def slope(pts):
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    mx, my = st.mean(xs), st.mean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    return None if sxx < 0.05 else sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["l1", "l5"]); ap.add_argument("run")
    ap.add_argument("--move", default="0,0,0"); ap.add_argument("--ref")
    ap.add_argument("--block", type=float, default=300.0); ap.add_argument("--out")
    ap.add_argument("--min-sats", type=int, default=5)
    a = ap.parse_args()
    ep = collections.defaultdict(list)  # key -> [(F, r_t)]
    tow = {}
    if a.kind == "l1":
        mv = [float(v) for v in a.move.split(",")]
        err = {}
        for r in csv.DictReader(open(f"{a.run}/pvt.csv")):
            try:
                err[round(float(r["t_s"]) * 2) / 2] = ([float(r[k]) - mv[i] for i, k in enumerate(("err_e_m", "err_n_m", "err_u_m"))], float(r["tow_s"]))
            except (TypeError, ValueError):
                pass
        for r in csv.DictReader(open(f"{a.run}/residuals.csv")):
            if r["sys"] != "G":
                continue
            t = float(r["t_s"]); e = err.get(round(t * 2) / 2)
            if e is None:
                continue
            el, az = float(r["el_deg"]), float(r["az_deg"])
            u = los(el, az)
            ep[t].append((F(el), float(r["resid_m"]) - sum(u[i] * e[0][i] for i in range(3))))
            tow[t] = round(e[1])
    else:
        lat, lon, h = (float(v) for v in a.ref.split(","))
        xt = llh2xyz(lat, lon, h)
        pos = {}
        for r in csv.DictReader(open(f"{a.run}/pvt_ls.csv")):
            try:
                x = (float(r["x_m"]), float(r["y_m"]), float(r["z_m"]))
            except (TypeError, ValueError):
                continue
            pos[round(float(r["t_stream_s"]) * 10)] = (xyz2enu([x[i] - xt[i] for i in range(3)], lat, lon), float(r["tow_s"]))
        for r in csv.DictReader(open(f"{a.run}/channels.csv")):
            if r["sys"] != "G" or r["used"] != "1":
                continue
            k = round(float(r["t_stream_s"]) * 10)
            if k % 10 or k not in pos:
                continue
            el, az = float(r["el_deg"]), float(r["az_deg"])
            u = los(el, az); e = pos[k]
            ep[k].append((F(el), float(r["resid_m"]) - sum(u[i] * e[0][i] for i in range(3))))
            tow[k] = round(e[1])
    sl = []
    for k, pts in sorted(ep.items()):
        if len(pts) >= a.min_sats:
            s = slope(pts)
            if s is not None:
                sl.append((tow[k], s))
    if not sl:
        sys.exit("no epochs")
    print(f"{a.kind} {a.run}: {len(sl)} epochs, slope mean {st.mean(x[1] for x in sl):+.2f} m per unit F, median {st.median(x[1] for x in sl):+.2f}")
    blk = collections.defaultdict(list)
    for t, s in sl:
        blk[int((t - sl[0][0]) // a.block)].append((t, s))
    rows = [(v[0][0], st.mean(x[1] for x in v), len(v)) for _, v in sorted(blk.items()) if len(v) > a.block / 3]
    print("  block slopes: " + " ".join(f"{r[1]:+.1f}" for r in rows))
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["tow_s", "slope_m", "n"])
            for t, s in sl:
                w.writerow([t, f"{s:.3f}", 1])


if __name__ == "__main__":
    main()
