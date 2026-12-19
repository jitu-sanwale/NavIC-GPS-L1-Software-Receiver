#!/usr/bin/env python3
"""NavIC PRN a - PRN b range difference against a FIXED antenna position, from l5_rx logs.

The L5 counterpart of navic_diff_fixedpos.py (same formula, same output columns), for the L1-L5
comparison. l5_rx writes, per 10-Hz epoch, the combined least-squares solution (pvt_ls.csv) and the
post-fit residual of each satellite used in it (channels.csv: used=1, resid_m, el_deg, az_deg,
sys=I for NavIC). Receiver clock and ISB cancel in a NavIC-NavIC difference, so at the true position

    d_t = d_s - (u_a - u_b) . (x_s - x_t),      u = unit vector receiver -> satellite (ENU)

Use only runs with scalar tracking: with vector tracking the least-squares pseudoranges follow the
filter and per-satellite range errors are hidden in the residuals.

usage: l5_diff_fixedpos.py RUN_DIR --ref LAT,LON,H [--prns 10,12] [--block 300] [--t0 s] [--out csv]
"""
import argparse, csv, collections, math, statistics as st, sys

A, F = 6378137.0, 1 / 298.257223563
E2 = F * (2 - F)


def llh2xyz(lat, lon, h):
    la, lo = math.radians(lat), math.radians(lon)
    n = A / math.sqrt(1 - E2 * math.sin(la) ** 2)
    return ((n + h) * math.cos(la) * math.cos(lo), (n + h) * math.cos(la) * math.sin(lo), (n * (1 - E2) + h) * math.sin(la))


def xyz2enu(d, lat, lon):
    la, lo = math.radians(lat), math.radians(lon)
    e = -math.sin(lo) * d[0] + math.cos(lo) * d[1]
    n = -math.sin(la) * math.cos(lo) * d[0] - math.sin(la) * math.sin(lo) * d[1] + math.cos(la) * d[2]
    u = math.cos(la) * math.cos(lo) * d[0] + math.cos(la) * math.sin(lo) * d[1] + math.sin(la) * d[2]
    return (e, n, u)


def klobuchar(a, b, lat, lon, az, el, t):
    """Klobuchar L1 delay (s), as in l5_rx pvt.hpp; angles in degrees, t = time of week (s)."""
    phiU, lamU, E = lat / 180, lon / 180, el / 180
    azr = math.radians(az)
    psi = 0.0137 / (E + 0.11) - 0.022
    phiI = max(-0.416, min(0.416, phiU + psi * math.cos(azr)))
    lamI = lamU + psi * math.sin(azr) / math.cos(phiI * math.pi)
    phiM = phiI + 0.064 * math.cos((lamI - 1.617) * math.pi)
    tl = (4.32e4 * lamI + t) % 86400.0
    F = 1.0 + 16.0 * (0.53 - E) ** 3
    amp = max(a[0] + phiM * (a[1] + phiM * (a[2] + phiM * a[3])), 0.0)
    per = max(b[0] + phiM * (b[1] + phiM * (b[2] + phiM * b[3])), 72000.0)
    x = 2 * math.pi * (tl - 50400.0) / per
    return F * (5e-9 + amp * (1 - x * x / 2 + x ** 4 / 24)) if abs(x) < 1.57 else F * 5e-9


C = 299792458.0
K_L1L5 = (1575.42 / 1176.45) ** 2


def los(el_deg, az_deg):
    e, a = math.radians(el_deg), math.radians(az_deg)
    return (math.cos(e) * math.sin(a), math.cos(e) * math.cos(a), math.sin(e))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--ref", required=True, help="true antenna position lat,lon,h (deg, deg, m)")
    ap.add_argument("--prns", default="10,12")
    ap.add_argument("--block", type=float, default=300.0)
    ap.add_argument("--t0", type=float, default=0.0, help="ignore epochs before this stream time")
    ap.add_argument("--rate", type=float, default=1.0, help="output rate, Hz (epochs on whole 1/rate s)")
    ap.add_argument("--out")
    ap.add_argument("--gps-iono", action="store_true",
                    help="replace the NavIC (MT 11) ionosphere applied by l5_rx with the GPS broadcast "
                         "Klobuchar model scaled to L5, the model the L1 receiver applies to NavIC")
    a = ap.parse_args()
    lat, lon, h = (float(v) for v in a.ref.split(","))
    xt = llh2xyz(lat, lon, h)
    pa, pb = (int(v) for v in a.prns.split(","))

    def key(t):
        return round(float(t) * 10)  # 0.1-s epochs

    pos = {}
    for r in csv.DictReader(open(f"{a.run}/pvt_ls.csv")):
        try:
            x = (float(r["x_m"]), float(r["y_m"]), float(r["z_m"]))
        except (TypeError, ValueError):
            continue
        pos[key(r["t_stream_s"])] = (xyz2enu([x[i] - xt[i] for i in range(3)], lat, lon), r["tow_s"], r.get("pc_utc", ""))

    ionoN, ionoG = [], []  # (t, alpha, beta) updates
    try:
        for r in csv.DictReader(open(f"{a.run}/iono.csv")):
            v = ([float(r[f"alpha{i}"]) for i in range(4)], [float(r[f"beta{i}"]) for i in range(4)])
            (ionoN if r["sys"] == "I" else ionoG).append((float(r["t_stream_s"]), *v))
    except FileNotFoundError:
        pass

    def latest(lst, t):
        c = [x for x in lst if x[0] <= t]
        return c[-1] if c else None

    res = collections.defaultdict(dict)
    step = round(10 / a.rate)
    for r in csv.DictReader(open(f"{a.run}/channels.csv")):
        if r["sys"] != "I" or r["used"] != "1":
            continue
        p = int(r["prn"])
        if p not in (pa, pb):
            continue
        k = key(r["t_stream_s"])
        if k % step:
            continue
        res[k][p] = (float(r["resid_m"]), float(r["el_deg"]), float(r["az_deg"]))

    rows = []
    for k in sorted(res):
        v = res[k]
        if pa not in v or pb not in v or k not in pos or k / 10 < a.t0:
            continue
        err, tow, utc = pos[k]
        ua, ub = los(*v[pa][1:]), los(*v[pb][1:])
        ds = v[pa][0] - v[pb][0]
        if a.gps_iono:
            n, g = latest(ionoN, k / 10), latest(ionoG, k / 10)
            if n is None or g is None:
                continue
            twk = float(tow)
            def corr(p):  # applied NavIC-model delay minus GPS-model delay at L5 (m)
                el, az = v[p][1], v[p][2]
                return C * klobuchar(n[1], n[2], lat, lon, az, el, twk) - K_L1L5 * C * klobuchar(g[1], g[2], lat, lon, az, el, twk)
            # residual = measured - predicted; predicted contains the applied iono, so swapping the
            # model changes the residual by (applied - new)
            ds += corr(pa) - corr(pb)
        dt = ds - sum((ua[i] - ub[i]) * err[i] for i in range(3))
        rows.append((k / 10, tow, ds, dt, v[pa][1], v[pb][1], v[pa][2], v[pb][2], utc, v[pa][0], v[pb][0], err))

    if not rows:
        sys.exit("no common epochs")
    ds = [r[2] for r in rows]; dt = [r[3] for r in rows]
    print(f"run {a.run}  ref {a.ref}  epochs {len(rows)} ({len(rows) / a.rate / 3600:.2f} h) from {rows[0][8]}")
    print(f"  post-fit  I{pa}-I{pb}: mean {st.mean(ds):+.2f} m  sd {st.pstdev(ds):.2f}")
    print(f"  fixed-pos I{pa}-I{pb}: mean {st.mean(dt):+.2f} m  sd {st.pstdev(dt):.2f}  median {st.median(dt):+.2f}")
    me = [st.mean(r[11][i] for r in rows) for i in range(3)]
    print(f"  mean LS position error E/N/U {me[0]:+.2f} {me[1]:+.2f} {me[2]:+.2f} m")
    blk = collections.defaultdict(list)
    for r in rows:
        blk[int(r[0] // a.block)].append(r[3])
    m = [st.mean(v) for _, v in sorted(blk.items()) if len(v) > a.block * a.rate / 3]
    if m:
        print(f"  {a.block:.0f}-s means (fixed-pos): " + " ".join(f"{v:+.1f}" for v in m))
    print(f"  el/az I{pa} {rows[0][4]:.1f}/{rows[0][6]:.1f} -> {rows[-1][4]:.1f}/{rows[-1][6]:.1f}, "
          f"I{pb} {rows[0][5]:.1f}/{rows[0][7]:.1f} -> {rows[-1][5]:.1f}/{rows[-1][7]:.1f} deg")
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["t_s", "tow_s", "diff_postfit_m", "diff_fixedpos_m", "el_a", "el_b", "az_a", "az_b"])
            for r in rows:
                w.writerow([f"{r[0]:.1f}", r[1], f"{r[2]:.3f}", f"{r[3]:.3f}", f"{r[4]:.2f}", f"{r[5]:.2f}", f"{r[6]:.2f}", f"{r[7]:.2f}"])


if __name__ == "__main__":
    main()
