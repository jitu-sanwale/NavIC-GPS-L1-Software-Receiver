#!/usr/bin/env python3
"""to_rinex.py - RINEX 4.02 observation and navigation files from an l1_rx run directory.

    python3 tools/to_rinex.py results/<run> [--lo-rate M_PER_S] [--marker NAME] [--observer X] [--agency Y]

Inputs (written by l1_rx):
  obs.csv            1-Hz measurement journal: t_s, rx_tow, week, sys, prn, sig, pr_m, adr_cyc, dopp_hz, cn0, pli, rx_off_s
  ca_ephemeris.csv   GPS LNAV ephemerides (C/A)
  ephemeris.csv      NavIC L1 (L1NV) ephemerides (rows with sys = I; RSF and tx_tow columns if present)
  iono.csv           GPS LNAV Klobuchar parameters (optional)
  time_offsets.csv   NavIC-GPS time offset, message type 17 (optional)
Outputs, in the run directory:
  <run>_obs.rnx, <run>_nav.rnx

Observables (RINEX 4.02, Table 16 and the GPS table):
  GPS L1 C/A           C1C L1C D1C S1C
  GPS L1C pilot        C1L L1L D1L S1L   (BOC(1,1) replica; the TMBOC BOC(6,1) chips are not used)
  NavIC L1 SPS pilot   C1P L1P D1P S1P   (BOC(1,1) replica)

Carrier phase. The HackRF LO is tuned with a small fixed error relative to the sample clock, so the raw
accumulated phase drifts against the code by a constant rate r_LO (about 4.19 m/s on our unit), the
same on every channel. r_LO is estimated here as the median, over continuous arcs of at least 300 s,
of the fitted rate of (code + lambda * carrier), and removed from phase and Doppler, so that code and
phase are consistent as in any receiver. The receiver-time re-anchoring (rx_off) shifts the code of all
satellites by c * dt; the same shift is applied to the phase. Each arc's phase is offset by an integer
number of cycles to start near the pseudorange; the first epoch of each arc carries LLI = 1.
"""
import argparse
import csv
import datetime as dt
import math
import os
import statistics
import sys
from collections import defaultdict

C = 299792458.0
F_L1 = 1575.42e6
LAM = C / F_L1
GPS_EPOCH = dt.datetime(1980, 1, 6)
OBS_TYPES = {"G": ["C1C", "L1C", "D1C", "S1C", "C1L", "L1L", "D1L", "S1L"], "I": ["C1P", "L1P", "D1P", "S1P"]}
SIG_SLOT = {("G", "C"): 0, ("G", "L"): 4, ("I", "P"): 0}


def gps_cal(week, sow):
    return GPS_EPOCH + dt.timedelta(weeks=week, seconds=sow)


def hl(content, label):
    return f"{content:<60.60}{label:<20}\n"


def e19(x):
    return " " * 19 if x is None else f"{x:19.12e}"


def orbit(*vals):
    return "    " + "".join(e19(v) for v in vals) + "\n"


def epoch6(t):
    return f"{t.year:4d} {t.month:02d} {t.day:02d} {t.hour:02d} {t.minute:02d} {t.second:02d}"


def read_csv(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return [r for r in csv.DictReader(f) if None not in r.values()]


# ------------------------------------------------------------------------------------ observations
def load_obs(run):
    rows = read_csv(os.path.join(run, "obs.csv"))
    out = []
    for r in rows:
        week = int(r["week"])
        if week <= 0:
            continue
        out.append(dict(t=float(r["t_s"]), tow=float(r["rx_tow"]), week=week, sys=r["sys"], prn=int(r["prn"]), sig=r["sig"],
                        pr=float(r["pr_m"]), adr=float(r["adr_cyc"]), dop=float(r["dopp_hz"]), cn0=float(r["cn0"]),
                        off=float(r["rx_off_s"])))
    return out


def split_arcs(recs, r0, dt_nom):
    """records of one signal (time-sorted) -> list of arcs; break on gaps or code-carrier jumps > 15 m"""
    arcs, cur = [], []
    for k, r in enumerate(recs):
        if cur:
            p = cur[-1]
            gap = r["t"] - p["t"]
            y1 = r["pr"] - C * r["off"] + LAM * r["adr"]
            y0 = p["pr"] - C * p["off"] + LAM * p["adr"]
            if gap > 1.5 * dt_nom or abs(y1 - y0 - r0 * gap) > 15.0:
                arcs.append(cur)
                cur = []
        cur.append(r)
    if cur:
        arcs.append(cur)
    return arcs


def estimate_lo_rate(by_sig, dt_nom):
    diffs = []
    for recs in by_sig.values():
        for a, b in zip(recs, recs[1:]):
            g = b["t"] - a["t"]
            if 0 < g <= 1.5 * dt_nom:
                ya = a["pr"] - C * a["off"] + LAM * a["adr"]
                yb = b["pr"] - C * b["off"] + LAM * b["adr"]
                diffs.append((yb - ya) / g)
    if not diffs:
        return None, 0, 0.0
    r0 = statistics.median(diffs)
    slopes = []
    for recs in by_sig.values():
        for arc in split_arcs(recs, r0, dt_nom):
            if arc[-1]["t"] - arc[0]["t"] < 300.0 or len(arc) < 50:
                continue
            t = [r["t"] for r in arc]
            y = [r["pr"] - C * r["off"] + LAM * r["adr"] for r in arc]
            tm, ym = sum(t) / len(t), sum(y) / len(y)
            stt = sum((a - tm) ** 2 for a in t)
            slopes.append(sum((a - tm) * (b - ym) for a, b in zip(t, y)) / stt)
    if not slopes:
        return r0, 0, 0.0
    spread = statistics.pstdev(slopes) if len(slopes) > 1 else 0.0
    return statistics.median(slopes), len(slopes), spread


def write_obs(run, name, obs, lo_rate, n_arcs_lo, lo_spread, args):
    by_sig = defaultdict(list)
    for r in sorted(obs, key=lambda r: r["t"]):
        by_sig[(r["sys"], r["prn"], r["sig"])].append(r)
    ts = sorted({r["t"] for r in obs})
    dt_nom = statistics.median([b - a for a, b in zip(ts, ts[1:])]) if len(ts) > 1 else 1.0
    t_ref = ts[0]
    # per-record RINEX values
    vals = {}
    n_arcs = 0
    for key, recs in by_sig.items():
        for arc in split_arcs(recs, lo_rate, dt_nom):
            n_arcs += 1
            nint = None
            for k, r in enumerate(arc):
                L = -(r["adr"] - lo_rate * (r["t"] - t_ref) / LAM) + C * r["off"] / LAM
                if nint is None:
                    nint = round(r["pr"] / LAM - L)
                vals[(r["t"], key)] = (r["pr"], L + nint, r["dop"] - lo_rate / LAM, r["cn0"], 1 if k == 0 else 0)
    epochs = defaultdict(dict)
    tow_of = {}
    for r in obs:
        epochs[r["t"]][(r["sys"], r["prn"], r["sig"])] = vals[(r["t"], (r["sys"], r["prn"], r["sig"]))]
        tow_of[r["t"]] = (r["week"], r["tow"])

    def cal(t):
        """(calendar time to the whole second, seconds with the full fraction) of the receiver epoch"""
        w, s = tow_of[t]
        whole = math.floor(s)
        c = gps_cal(w, whole)
        return c, c.second + (s - whole)

    (first, sec_first), (last, sec_last) = cal(ts[0]), cal(ts[-1])
    # approximate position: mean of the combined solution
    xyz = [0.0, 0.0, 0.0]
    pvt = read_csv(os.path.join(run, "pvt_gps.csv")) or read_csv(os.path.join(run, "pvt.csv"))
    if pvt:
        xyz = [statistics.fmean(float(r[k]) for r in pvt) for k in ("x_m", "y_m", "z_m")]
    sats = sorted({(k[0], k[1]) for e in epochs.values() for k in e})
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%d %H%M%S UTC")
    path = os.path.join(run, f"{name}_obs.rnx")
    with open(path, "w") as f:
        f.write(hl(f"{4.02:9.2f}{'':11}{'OBSERVATION DATA':<20}{'M':<20}", "RINEX VERSION / TYPE"))
        f.write(hl(f"{'to_rinex.py':<20}{args.run_by:<20}{now:<20}", "PGM / RUN BY / DATE"))
        for c in [
            "l1_rx: open-source NavIC L1 + GPS L1 C/A / L1C receiver,",
            "HackRF One 8 Msps, 7-MHz filter, BOC(1,1) replicas.",
            "L1L, L1P: pilot tracked with BOC(1,1) replica only.",
            f"Front-end LO rate removed from phase and Doppler:",
            f"  {lo_rate:+.4f} m/s ({lo_rate / LAM:+.3f} Hz), median of {n_arcs_lo} arcs >= 300 s,",
            f"  arc scatter {lo_spread:.4f} m/s.",
            "Receiver-time re-anchoring applied equally to code and phase.",
            "All pseudoranges on one receiver clock (GPS time); the NavIC",
            "minus GPS system time offset is NOT removed (see nav STO).",
            "Phase: integer offset per arc; LLI=1 at each arc start.",
        ]:
            f.write(hl(c, "COMMENT"))
        f.write(hl(args.marker, "MARKER NAME"))
        f.write(hl("NON_GEODETIC", "MARKER TYPE"))
        f.write(hl(f"{args.observer:<20}{args.agency:<40}", "OBSERVER / AGENCY"))
        f.write(hl(f"{'1':<20}{'HACKRF ONE + L1_RX':<20}{'l1_rx':<20}", "REC # / TYPE / VERS"))
        f.write(hl(f"{'1':<20}{'UNKNOWN':<20}", "ANT # / TYPE"))
        f.write(hl(f"{xyz[0]:14.4f}{xyz[1]:14.4f}{xyz[2]:14.4f}", "APPROX POSITION XYZ"))
        f.write(hl(f"{0:14.4f}{0:14.4f}{0:14.4f}", "ANTENNA: DELTA H/E/N"))
        for s, types in OBS_TYPES.items():
            f.write(hl(f"{s}  {len(types):3d}" + "".join(f" {o}" for o in types), "SYS / # / OBS TYPES"))
        f.write(hl(f"{'DBHZ':<20}", "SIGNAL STRENGTH UNIT"))
        f.write(hl(f"{dt_nom:10.3f}", "INTERVAL"))
        for lab, t, sec in (("TIME OF FIRST OBS", first, sec_first), ("TIME OF LAST OBS", last, sec_last)):
            f.write(hl(f"{t.year:6d}{t.month:6d}{t.day:6d}{t.hour:6d}{t.minute:6d}{sec:13.7f}{'':5}GPS", lab))
        f.write(hl("", "END OF HEADER"))
        for t in ts:
            e = epochs[t]
            ep, sec = cal(t)
            sats_e = sorted({(k[0], k[1]) for k in e})
            f.write(f"> {ep.year:4d} {ep.month:02d} {ep.day:02d} {ep.hour:02d} {ep.minute:02d}{sec:11.7f}  0{len(sats_e):3d}\n")
            for s, prn in sats_e:
                nt = len(OBS_TYPES[s])
                fields = [" " * 16] * nt
                for (ss, pp, sig), (P, L, D, S, lli) in e.items():
                    if ss != s or pp != prn:
                        continue
                    i0 = SIG_SLOT[(s, sig)]
                    ssi = max(1, min(9, int(S // 6)))
                    fields[i0] = f"{P:14.3f}  "
                    fields[i0 + 1] = f"{L:14.3f}{lli:1d}{ssi:1d}"
                    fields[i0 + 2] = f"{D:14.3f}  "
                    fields[i0 + 3] = f"{S:14.3f}  "
                f.write(f"{s}{prn:02d}" + "".join(fields).rstrip() + "\n")
    return path, len(ts), len(sats), n_arcs, first, last


# ------------------------------------------------------------------------------------ navigation
def ts_to_gps(obs):
    """map stream time t_s -> (week, GPS seconds of week) using the journal (receiver time ~ GPS time)"""
    pts = sorted({(r["t"], r["week"], r["tow"]) for r in obs})
    if not pts:
        return lambda t: None
    t0, w0, s0 = pts[0]

    def f(t):
        s = s0 + (t - t0)
        return w0 + int(s // 604800), s % 604800
    return f


def ura_m(n):
    n = int(n)
    if n <= 6:
        return round(2 ** (1 + n / 2), 1)
    return float(2 ** (n - 2)) if n < 15 else 8192.0


def write_nav(run, name, obs, args):
    t2g = ts_to_gps(obs)
    path = os.path.join(run, f"{name}_nav.rnx")
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%d %H%M%S UTC")
    counts = defaultdict(int)
    with open(path, "w") as f:
        f.write(hl(f"{4.02:9.2f}{'':11}{'N: GNSS NAV DATA':<20}{'M: MIXED':<20}", "RINEX VERSION / TYPE"))
        f.write(hl(f"{'to_rinex.py':<20}{args.run_by:<20}{now:<20}", "PGM / RUN BY / DATE"))
        f.write(hl(f"{'1':<20}{'HACKRF ONE + L1_RX':<20}{'l1_rx':<20}", "REC # / TYPE / VERS"))
        f.write(hl(f"{18:6d}", "LEAP SECONDS"))
        f.write(hl("", "END OF HEADER"))
        # GPS Klobuchar (LNAV)
        seen = set()
        for r in read_csv(os.path.join(run, "iono.csv")):
            key = tuple(r[k] for k in ("a0", "a1", "a2", "a3", "b0", "b1", "b2", "b3"))
            if key in seen:
                continue
            seen.add(key)
            g = t2g(float(r["t_s"]))
            if g is None:
                continue
            a = [float(r[k]) for k in ("a0", "a1", "a2", "a3")]
            b = [float(r[k]) for k in ("b0", "b1", "b2", "b3")]
            f.write("> ION G   LNAV\n")
            f.write(f"    {epoch6(gps_cal(g[0], round(g[1])))}{e19(a[0])}{e19(a[1])}{e19(a[2])}\n")
            f.write(orbit(a[3], b[0], b[1], b[2]))
            f.write(orbit(b[3]))
            counts["ION G"] += 1
        # NavIC-GPS time offset (message type 17): STO IRGP, t_NavIC - t_GPS = A0 + A1 (t - t_ot)
        seen = set()
        for r in read_csv(os.path.join(run, "time_offsets.csv")):
            key = (r["prn"], r["A0_s"], r["A1"], r["tug_s"], r["WNug"])
            if key in seen:
                continue
            seen.add(key)
            g = t2g(float(r["t_s"]))
            tx = g[1] if g else 0.999999999999e9
            tot = gps_cal(int(r["WNug"]) + 1024, float(r["tug_s"]))
            f.write(f"> STO I{int(r['prn']):02d} L1NV\n")
            f.write(f"    {epoch6(tot)} {'IRGP':<18}\n")
            f.write(orbit(tx, float(r["A0_s"]), float(r["A1"]), 0.0))
            counts["STO I"] += 1
        # GPS LNAV ephemerides
        seen = set()
        for r in read_csv(os.path.join(run, "ca_ephemeris.csv")):
            key = (r["prn"], r["iode"], r["toe"])
            if key in seen:
                continue
            seen.add(key)
            v = {k: float(x) for k, x in r.items()}
            week = int(v["week"])
            g = t2g(v["t_s"])
            tx = g[1] - 6.0 if g else 0.999999999999e9            # end of subframe 3 ~ decode time
            if g and abs(g[0] - week) == 1:
                tx += 604800.0 * (g[0] - week)
            f.write(f"> EPH G{int(v['prn']):02d} LNAV\n")
            f.write(f"G{int(v['prn']):02d} {epoch6(gps_cal(week, v['toc']))}{e19(v['af0'])}{e19(v['af1'])}{e19(v['af2'])}\n")
            f.write(orbit(v["iode"], v["crs"], v["deltan"], v["m0"]))
            f.write(orbit(v["cuc"], v["ecc"], v["cus"], v["sqrta"]))
            f.write(orbit(v["toe"], v["cic"], v["omega0"], v["cis"]))
            f.write(orbit(v["i0"], v["crc"], v["w"], v["omegadot"]))
            f.write(orbit(v["idot"], 0.0, float(week), 0.0))
            f.write(orbit(ura_m(v["ura"]), v["health"], v["tgd"], v["iodc"]))
            f.write(orbit(tx, 4.0))
            counts["EPH G"] += 1
        # NavIC L1NV ephemerides
        seen = set()
        warned = False
        for r in read_csv(os.path.join(run, "ephemeris.csv")):
            if r["sys"] != "I":
                continue
            key = (r["prn"], r["IODEC"], r["toec"])
            if key in seen:
                continue
            seen.add(key)
            v = {k: (float(x) if k != "sys" else x) for k, x in r.items()}
            rsf = int(v["RSF"]) if "RSF" in v else None
            if rsf is None:
                rsf = 1
                if not warned:
                    print("  note: ephemeris.csv has no RSF column (older l1_rx); RSF = 1 assumed", file=sys.stderr)
                    warned = True
            tx = v["tx_tow"] if "tx_tow" in v else 0.999999999999e9
            week = int(v["WN"]) + 1024                           # NavIC week -> GPS-epoch calendar week
            prn = int(v["prn"])
            f.write(f"> EPH I{prn:02d} L1NV\n")
            f.write(f"I{prn:02d} {epoch6(gps_cal(week, v['toec']))}{e19(v['af0'])}{e19(v['af1'])}{e19(v['af2'])}\n")
            f.write(orbit(v["Adot"], v["Crs"], v["dn0"], v["M0"]))
            f.write(orbit(v["Cuc"], v["e"], v["Cus"], math.sqrt(v["Aref"] + v["dA"])))
            f.write(orbit(v["IODEC"], v["Cic"], v["Omega0"], v["Cis"]))
            f.write(orbit(v["i0"], v["Crc"], v["omega"], v["OmegaDot"]))
            f.write(orbit(v["IDOT"], v["dn0dot"], None, float(rsf)))
            if rsf == 0:
                f.write(orbit(v["URAI"], v["health"], v["TGD"], None))
                f.write(orbit(v["ISC1"], v["ISC2"], None, None))
            else:
                f.write(orbit(v["URAI"], v["health"], None, v["TGD"]))
                f.write(orbit(None, None, v["ISC1"], v["ISC2"]))
            f.write(orbit(tx))
            counts["EPH I"] += 1
    return path, dict(counts)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--lo-rate", type=float, help="front-end LO rate (m/s); default: estimated from the data")
    ap.add_argument("--marker", default="L1RX")
    ap.add_argument("--observer", default="unknown")
    ap.add_argument("--agency", default="unknown")
    ap.add_argument("--run-by", default="l1_rx")
    ap.add_argument("--name", help="output file stem (default: run directory name)")
    args = ap.parse_args()
    run = args.run.rstrip("/")
    name = args.name or os.path.basename(run)
    obs = load_obs(run)
    if not obs:
        sys.exit(f"{run}: no usable records in obs.csv (run l1_rx with --obs 1, the default)")
    by_sig = defaultdict(list)
    for r in sorted(obs, key=lambda r: r["t"]):
        by_sig[(r["sys"], r["prn"], r["sig"])].append(r)
    ts = sorted({r["t"] for r in obs})
    dt_nom = statistics.median([b - a for a, b in zip(ts, ts[1:])]) if len(ts) > 1 else 1.0
    if args.lo_rate is not None:
        lo, n_lo, spread = args.lo_rate, 0, 0.0
    else:
        lo, n_lo, spread = estimate_lo_rate(by_sig, dt_nom)
        if n_lo == 0:
            print(f"  warning: no arc of 300 s; LO rate {lo:+.4f} m/s from epoch differences only", file=sys.stderr)
    p, ne, ns, na, first, last = write_obs(run, name, obs, lo, n_lo, spread, args)
    print(f"{p}: {ne} epochs, {ns} satellites, {na} arcs, {first:%Y-%m-%d %H:%M:%S} - {last:%H:%M:%S} GPS")
    print(f"  LO rate removed: {lo:+.4f} m/s ({lo / LAM:+.3f} Hz) from {n_lo} arcs, scatter {spread:.4f} m/s")
    p, counts = write_nav(run, name, obs, args)
    print(f"{p}: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    main()
