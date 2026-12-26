"""Compare the stepped-attenuation replays (tools/add_noise.py profile 0:0,60:3,...,160:18,180:0).

usage: python3 weak_matched.py <run_dir> [...]   (each <run_dir> has pvt.csv, pvt_vt.csv and <run_dir>.out)
For each run: C/A and NavIC loss-of-lock times and the C/N0 at loss (nominal 30-60 s mean minus the attenuation),
the end of continuous least-squares and vector solutions after 60 s, the extra attenuation the vector solution
survived, its horizontal/vertical RMS error after the least-squares stop, and when fixes resumed after 180 s.
"""
import re, sys, csv
from pathlib import Path
import numpy as np


def att(t):                                     # attenuation profile in dB
    return 0.0 if t < 60 or t >= 180 else 3.0 * (int((t - 60) // 20) + 1)


def fixes(p):
    if not p.exists(): return np.empty(0), np.empty((0, 3))
    r = list(csv.DictReader(open(p)))
    if not r: return np.empty(0), np.empty((0, 3))
    t = np.array([float(x["t_s"]) for x in r])
    e = np.array([[float(x["err_e_m"]), float(x["err_n_m"]), float(x["err_u_m"])] for x in r])
    return t, e


def stop_time(t, gap=2.0):                      # end of the continuous run of fixes that covers t = 60 s
    s = t[(t >= 55) & (t < 180)]
    if s.size == 0: return float("nan")
    d = np.diff(s); k = np.nonzero(d > gap)[0]
    return s[k[0]] if k.size else s[-1]


for d in map(Path, sys.argv[1:]):
    out = open(str(d) + ".out", errors="replace").read().splitlines()
    nom, cur = {}, None
    for ln in out:
        m = re.match(r"---- t +([\d.]+) s", ln)
        if m: cur = float(m.group(1)); continue
        m = re.match(r"\s+(C/A G\d+|I\d+)\s+\S+\s+C/N0\s+([\d.]+)", ln)
        if m and cur is not None and 30 <= cur < 60: nom.setdefault(m.group(1), []).append(float(m.group(2)))
    nom = {k: np.mean(v) for k, v in nom.items()}
    lost = {}
    for ln in out:
        m = re.match(r"\[\s*([\d.]+) s\] (C/A G\d+|I\d+) lost", ln)
        if m and 60 <= float(m.group(1)) < 180 and m.group(2) not in lost: lost[m.group(2)] = float(m.group(1))
    ca = [(k, t, nom[k] - att(t)) for k, t in sorted(lost.items(), key=lambda x: x[1]) if k.startswith("C/A") and k in nom]
    nv = [(k, t, nom.get(k, np.nan) - att(t)) for k, t in lost.items() if k.startswith("I")]
    tl, el = fixes(d / "pvt.csv"); tv, ev = fixes(d / "pvt_vt.csv")
    sl, sv = stop_time(tl), stop_time(tv)
    print(f"\n== {d.name}")
    print(f"  C/A lost (60-180 s): {len(ca)} of {sum(k.startswith('C/A') for k in nom)}; mean C/N0 at loss "
          f"{np.mean([c for *_, c in ca]):.1f} dB-Hz" if ca else "  C/A lost: none")
    print("   ", ", ".join(f"{k[4:]} {t:.0f}s/{c:.1f}" for k, t, c in ca))
    print("  NavIC lost:", ", ".join(f"{k} {t:.0f}s/{c:.1f}" for k, t, c in nv) or "none")
    print(f"  LS fixes end {sl:.1f} s (att {att(sl):.0f} dB)" + (f"; resume {tl[tl >= 180].min():.1f} s" if (tl >= 180).any() else ""))
    if tv.size:
        print(f"  VT fixes end {sv:.1f} s (att {att(sv):.0f} dB)" + (f"; resume {tv[tv >= 180].min():.1f} s" if (tv >= 180).any() else ""))
        w = (tv > sl) & (tv <= sv)
        if w.any() and sv > sl:
            h = np.sqrt(np.mean(ev[w, 0] ** 2 + ev[w, 1] ** 2)); v = np.sqrt(np.mean(ev[w, 2] ** 2))
            print(f"  VT beyond LS stop: {sv - sl:.1f} s, +{att(sv) - att(sl):.0f} dB, horiz RMS {h:.1f} m, vert RMS {v:.1f} m")
