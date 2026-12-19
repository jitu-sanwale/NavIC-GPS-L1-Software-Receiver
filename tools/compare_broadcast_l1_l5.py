#!/usr/bin/env python3
"""Compare the NavIC broadcast orbit and clock of the L1 message (l1_rx ephemeris.csv) with those of the
L5 message (l5_rx ephemeris.csv) for the same satellites at common epochs.

For each satellite and epoch t (s of week) it evaluates both ephemerides and reports
  dclk  : (L1 clock incl. -TGD + ISC_L1P [RSF=1]) - (L5 clock incl. -TGD_L5), in ns and m
  dlos  : (L1 position - L5 position) projected on the line of sight from the antenna, m
  dpred : change of the predicted pseudorange, L1 model minus L5 model = dlos - c dclk, m
A NavIC a - b range difference that both receivers form against their own broadcast models differs
between L1 and L5 by -(dpred_a - dpred_b) if the signals themselves are consistent, i.e. if the
L1-minus-L5 broadcast differences describe the true L1-minus-L5 delays of each satellite.

usage: compare_broadcast_l1_l5.py L1_EPH.csv L5_EPH.csv --ref LAT,LON,H [--prns 10,12] [--t TOW ...]
       (default epochs: every 15 min over the span between the two sets of ephemerides)
"""
import argparse, csv, math, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l5_diff_fixedpos import llh2xyz  # noqa: E402

MU = 3.986005e14
OMEGA_E = 7.2921151467e-5
F_REL = -4.442807633e-10
C = 299792458.0


def wrap(dt):
    return dt - 604800 if dt > 302400 else dt + 604800 if dt < -302400 else dt


def kepler(sqrta_or_a, ecc, i0, Om0, w, M0, dn, Odot, idot, cuc, cus, crc, crs, cic, cis, toe, t, a_dot=0.0, dn_dot=0.0, is_a=False):
    tk = wrap(t - toe)
    A0 = sqrta_or_a if is_a else sqrta_or_a ** 2
    a = A0 + a_dot * tk
    n = math.sqrt(MU / A0 ** 3) + dn + 0.5 * dn_dot * tk
    M = M0 + n * tk
    E = M
    for _ in range(30):
        E = M + ecc * math.sin(E)
    v = math.atan2(math.sqrt(1 - ecc ** 2) * math.sin(E), math.cos(E) - ecc)
    phi = v + w
    u = phi + cus * math.sin(2 * phi) + cuc * math.cos(2 * phi)
    r = a * (1 - ecc * math.cos(E)) + crs * math.sin(2 * phi) + crc * math.cos(2 * phi)
    inc = i0 + cis * math.sin(2 * phi) + cic * math.cos(2 * phi) + idot * tk
    xp, yp = r * math.cos(u), r * math.sin(u)
    Om = Om0 + (Odot - OMEGA_E) * tk - OMEGA_E * toe
    pos = (xp * math.cos(Om) - yp * math.cos(inc) * math.sin(Om), xp * math.sin(Om) + yp * math.cos(inc) * math.cos(Om), yp * math.sin(inc))
    return pos, F_REL * ecc * math.sqrt(A0) * math.sin(E)


def l1_state(e, t):
    f = lambda k: float(e[k])
    pos, rel = kepler(f("Aref") + f("dA"), f("e"), f("i0"), f("Omega0"), f("omega"), f("M0"), f("dn0"), f("OmegaDot"), f("IDOT"),
                      f("Cuc"), f("Cus"), f("Crc"), f("Crs"), f("Cic"), f("Cis"), f("toec"), t, f("Adot"), f("dn0dot"), is_a=True)
    tk = wrap(t - f("toec"))
    clk = f("af0") + f("af1") * tk + f("af2") * tk * tk + rel - f("TGD") + (f("ISC1") if int(float(e["RSF"])) == 1 else 0.0)
    return pos, clk


def l5_state(e, t):
    f = lambda k: float(e[k])
    pos, rel = kepler(f("sqrta"), f("ecc"), f("i0"), f("omega0"), f("w"), f("m0"), f("deltan"), f("omegadot"), f("idot"),
                      f("cuc"), f("cus"), f("crc"), f("crs"), f("cic"), f("cis"), f("toe"), t)
    tk = wrap(t - f("toc"))
    clk = f("af0") + f("af1") * tk + f("af2") * tk * tk + rel - f("tgd")
    return pos, clk


def nearest(ephs, t, key):
    return min(ephs, key=lambda e: abs(wrap(t - float(e[key]))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("l1"); ap.add_argument("l5")
    ap.add_argument("--ref", required=True); ap.add_argument("--prns", default="10,12")
    ap.add_argument("--t", type=float, nargs="*")
    a = ap.parse_args()
    lat, lon, h = (float(v) for v in a.ref.split(","))
    rx = llh2xyz(lat, lon, h)
    prns = [int(p) for p in a.prns.split(",")]
    e1 = {p: [r for r in csv.DictReader(open(a.l1)) if r["sys"] == "I" and int(r["prn"]) == p] for p in prns}
    e5 = {p: [r for r in csv.DictReader(open(a.l5)) if int(r["prn"]) == p and r.get("plausible", "1") in ("1", "")] for p in prns}
    for p in prns:
        if not e1[p] or not e5[p]:
            sys.exit(f"PRN {p}: no ephemeris in {'L1' if not e1[p] else 'L5'} file")
        # one row per distinct ephemeris
        e1[p] = list({(r["toec"], r["IODEC"]): r for r in e1[p]}.values())
        e5[p] = list({(r["toe"], r["iodec"]): r for r in e5[p]}.values())
    if a.t:
        ts = a.t
    else:
        t1 = [float(r["toec"]) for p in prns for r in e1[p]]; t5 = [float(r["toe"]) for p in prns for r in e5[p]]
        lo, hi = min(min(t1), min(t5)), max(max(t1), max(t5))
        ts = [lo + k * 900 for k in range(int((hi - lo) // 900) + 1)]
    print(" t (TOW)   PRN  L1 toec / L5 toe     dclk ns   c*dclk m   dlos m   dpred m")
    res = {}
    for t in ts:
        for p in prns:
            r1 = nearest(e1[p], t, "toec"); r5 = nearest(e5[p], t, "toe")
            (p1, c1), (p5, c5) = l1_state(r1, t), l5_state(r5, t)
            d = [p5[i] - rx[i] for i in range(3)]; rr = math.sqrt(sum(x * x for x in d)); u = [x / rr for x in d]
            dlos = sum((p1[i] - p5[i]) * u[i] for i in range(3))
            dpos = math.sqrt(sum((p1[i] - p5[i]) ** 2 for i in range(3)))
            dclk = c1 - c5
            dpred = dlos - C * dclk
            res[(t, p)] = dpred
            print(f"{t:9.0f}  I{p:02d}  {float(r1['toec']):7.0f} / {float(r5['toe']):7.0f}  {dclk*1e9:+9.2f}  {C*dclk:+8.2f}  {dlos:+7.2f}  {dpred:+7.2f}   (|dpos| {dpos:.1f} m)")
        if len(prns) == 2:
            pa, pb = prns
            print(f"          I{pa}-I{pb}: dpred difference {res[(t, pa)] - res[(t, pb)]:+.2f} m  -> expected (L1 - L5) of the a-b range difference {-(res[(t, pa)] - res[(t, pb)]):+.2f} m")


if __name__ == "__main__":
    main()
