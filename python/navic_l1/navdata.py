"""Navigation-data decoding for NavIC L1 SPS (ICD v1.0 sec. 5-6) and GPS L1C CNAV-2 (IS-GPS-800,
layout as in FGI-GSRx gpsl1cDecodeEphemeris.m).

Frame (both systems): 1800 symbols / 18 s, aligned with the pilot overlay (overlay chip 0 = symbol 1):
  SF1: 52 symbols, BCH-coded 9-bit TOI     SF2+SF3: 1748 symbols, block-interleaved (38 rows x 46 cols)
  SF2: LDPC rate 1/2, 1200 -> 600 bits (576 data + CRC-24Q)   SF3: 548 -> 274 bits (250 + CRC-24Q)
Symbols are soft values (+ = bit 0 by default; the polarity is resolved by the CRC).
"""
from __future__ import annotations

import functools
from pathlib import Path

import numpy as np

_TABLES = Path(__file__).resolve().parents[2] / "tables"
PI = 3.1415926535898


# ------------------------------------------------------------------ CRC-24Q
_CRC24Q_POLY = 0x1864CFB


def crc24q_ok(bits: np.ndarray) -> bool:
    """bits: data followed by the 24 parity bits (MSB first). True if the remainder is zero."""
    reg = 0
    for b in bits.astype(np.uint8):
        reg = (reg << 1) | int(b)
        if reg & (1 << 24):
            reg ^= _CRC24Q_POLY
    return reg == 0


# ------------------------------------------------------------------ SF1: TOI (BCH)
def _lfsr_word(init_bits, taps, n_out):
    st = list(init_bits)
    out = []
    for _ in range(n_out):
        out.append(st[0])
        fb = 0
        for t in taps:
            fb ^= st[t]
        st = st[1:] + [fb]
    return out


@functools.lru_cache(maxsize=None)
def toi_codebook(system: str, variant: int = 0) -> np.ndarray:
    """(n_candidates, 52) codewords in 0/1.

    GPS L1C: IS-GPS-800 BCH(51,8) (octal 763) on the 8 LSBs, MSB sent first and XORed onto the rest
    (FGI-GSRx TOIcoder.m). NavIC L1: BCH(52,9), g(x) = 1767 octal, 9-stage register loaded MSB first
    and shifted 52 times; `variant` selects the register orientation (0/1), settled on sky data.
    """
    words = []
    if system == "gps":
        g = [1, 1, 1, 1, 1, 0, 0, 1]
        for v in range(512):
            bits = [(v >> (8 - i)) & 1 for i in range(9)]
            msb, lsb = bits[0], bits[1:]
            st = list(lsb); lf = []
            for _ in range(51):
                lf.append(st[0])
                fb = sum(a & b for a, b in zip(g, st)) & 1
                st = st[1:] + [fb]
            words.append([msb] + [x ^ msb for x in lf])
    else:
        # Systematic: symbols 1-9 are the TOI (MSB first), then the 9-stage register runs on with
        #   o[k+9] = o[k] ^ o[k+1] ^ o[k+2] ^ o[k+3] ^ o[k+4] ^ o[k+5] ^ o[k+7] ^ o[k+8]
        # (characteristic x^9+x^8+x^7+x^5+x^4+x^3+x^2+x+1, the reciprocal of the ICD's g(x) = 1767 octal,
        # i.e. the same code with the register numbered from the other end). Recovered uniquely from
        # four consecutive sky frames (TOI 155-158, PRN 10 and 12, 2026-12-15).
        taps = (0, 1, 2, 3, 4, 5, 7, 8)
        for v in range(512):
            o = [(v >> (8 - i)) & 1 for i in range(9)]
            for k in range(43):
                fb = 0
                for j in taps:
                    fb ^= o[k + j]
                o.append(fb)
            words.append(o)
    return np.array(words, dtype=np.uint8)


def decode_toi(soft: np.ndarray, system: str, variant: int = 0) -> tuple[int, float]:
    """Maximum-likelihood TOI: (value, normalized correlation in [-1, 1]; sign = symbol polarity)."""
    cb = 1.0 - 2.0 * toi_codebook(system, variant)
    c = cb @ soft[:52] / (np.sum(np.abs(soft[:52])) + 1e-12)
    k = int(np.argmax(np.abs(c)))
    return k, float(c[k])


# ------------------------------------------------------------------ interleaver
def deinterleave(sym1748: np.ndarray, mode: int = 0) -> np.ndarray:
    """mode 0: as FGI-GSRx (deinterleaved[i*46 + j] = received[i + 38 j]); mode 1: the transpose."""
    out = np.empty(1748, dtype=sym1748.dtype)
    if mode == 0:
        for i in range(38):
            out[i * 46:(i + 1) * 46] = sym1748[i::38]
    else:
        for j in range(46):
            out[j * 38:(j + 1) * 38] = sym1748[j::46]
    return out


# ------------------------------------------------------------------ LDPC (normalized min-sum)
@functools.lru_cache(maxsize=None)
def parity_matrix(system: str, sf: int):
    if system == "navic":
        z = np.load(_TABLES / f"navic_l1_H{sf}.npz")
        return z["rows"].astype(np.int64), z["cols"].astype(np.int64), int(z["m"]), int(z["n"])
    import scipy.io as sio
    p = _TABLES / f"gps_l1c_H{sf}.npz"
    if not p.exists():
        raise FileNotFoundError(p)
    z = np.load(p)
    return z["rows"].astype(np.int64), z["cols"].astype(np.int64), int(z["m"]), int(z["n"])


def ldpc_decode(llr: np.ndarray, system: str, sf: int, iters: int = 50, alpha: float = 0.75):
    """llr > 0 means bit 0. Returns (hard bits, syndrome weight, iterations used)."""
    rows, cols, m, n = parity_matrix(system, sf)
    E = rows.size
    order = np.argsort(rows, kind="stable")
    rows, cols = rows[order], cols[order]
    rstart = np.searchsorted(rows, np.arange(m + 1))
    msg_cv = np.zeros(E)
    hard = (llr < 0).astype(np.uint8)
    for it in range(iters):
        total = llr.copy()
        np.add.at(total, cols, msg_cv)
        hard = (total < 0).astype(np.uint8)
        syn = np.bincount(rows, weights=hard[cols], minlength=m) % 2
        if not syn.any():
            return hard, 0, it
        vc = total[cols] - msg_cv                       # variable -> check
        sgn = np.where(vc < 0, -1.0, 1.0)
        mag = np.abs(vc)
        new = np.empty(E)
        for r in range(m):
            a, b = rstart[r], rstart[r + 1]
            s = sgn[a:b]; g = mag[a:b]
            prod = np.prod(s)
            i1 = np.argmin(g); m1 = g[i1]
            g2 = g.copy(); g2[i1] = np.inf; m2 = g2.min()
            mm = np.full(b - a, m1); mm[i1] = m2
            new[a:b] = alpha * prod * s * mm
        msg_cv = new
    syn = np.bincount(rows, weights=hard[cols], minlength=m) % 2
    return hard, int(syn.sum()), iters


# ------------------------------------------------------------------ field parsing
def _u(bits, a, b):                       # 1-based inclusive, MSB first
    v = 0
    for x in bits[a - 1:b]:
        v = (v << 1) | int(x)
    return v


def _s(bits, a, b):
    v = _u(bits, a, b); n = b - a + 1
    return v - (1 << n) if v >> (n - 1) else v


def parse_navic_sf2(b: np.ndarray) -> dict:
    """ICD Table 13 (+ WN 1-13, ITOW 14-21, alert 22, PRN ID 571-576)."""
    return dict(
        WN=_u(b, 1, 13), ITOW=_u(b, 14, 21), alert=_u(b, 22, 22), health=_u(b, 23, 23), IODEC=_u(b, 24, 27),
        URAI=_s(b, 28, 32), toec=_u(b, 33, 43) * 300.0,
        dA=_s(b, 44, 69) * 2**-9, Adot=_s(b, 70, 95) * 2**-21,
        dn0=_s(b, 96, 114) * 2**-44 * PI, dn0dot=_s(b, 115, 137) * 2**-57 * PI,
        M0=_s(b, 138, 170) * 2**-32 * PI, e=_u(b, 171, 203) * 2**-34,
        omega=_s(b, 204, 236) * 2**-32 * PI, Omega0=_s(b, 237, 269) * 2**-32 * PI,
        OmegaDot=_s(b, 270, 294) * 2**-44 * PI, i0=_s(b, 295, 327) * 2**-32 * PI, IDOT=_s(b, 328, 342) * 2**-44 * PI,
        Cis=_s(b, 343, 358) * 2**-30, Cic=_s(b, 359, 374) * 2**-30, Crs=_s(b, 375, 398) * 2**-8, Crc=_s(b, 399, 422) * 2**-8,
        Cus=_s(b, 423, 443) * 2**-30, Cuc=_s(b, 444, 464) * 2**-30,
        af0=_s(b, 465, 493) * 2**-35, af1=_s(b, 494, 515) * 2**-50, af2=_s(b, 516, 530) * 2**-66,
        TGD=_s(b, 531, 542) * 2**-35, ISC1=_s(b, 543, 554) * 2**-35, ISCL1D=_s(b, 555, 566) * 2**-35,
        RSF=_u(b, 567, 567), PRN=_u(b, 571, 576), A_REF=42164200.0)


def parse_gps_sf2(b: np.ndarray) -> dict:
    """IS-GPS-800 CNAV-2 subframe 2 (bit positions as FGI-GSRx gpsl1cDecodeEphemeris.m)."""
    return dict(
        WN=_u(b, 1, 13), ITOW=_u(b, 14, 21), top=_u(b, 22, 32) * 300.0, health=_u(b, 33, 33), URA_ED=_s(b, 34, 38),
        toec=_u(b, 39, 49) * 300.0, dA=_s(b, 50, 75) * 2**-9, Adot=_s(b, 76, 100) * 2**-21,
        dn0=_s(b, 101, 117) * 2**-44 * PI, dn0dot=_s(b, 118, 140) * 2**-57 * PI,
        M0=_s(b, 141, 173) * 2**-32 * PI, e=_u(b, 174, 206) * 2**-34,
        omega=_s(b, 207, 239) * 2**-32 * PI, Omega0=_s(b, 240, 272) * 2**-32 * PI, i0=_s(b, 273, 305) * 2**-32 * PI,
        dOmegaDot=_s(b, 306, 322) * 2**-44 * PI, IDOT=_s(b, 323, 337) * 2**-44 * PI,
        Cis=_s(b, 338, 353) * 2**-30, Cic=_s(b, 354, 369) * 2**-30, Crs=_s(b, 370, 393) * 2**-8, Crc=_s(b, 394, 417) * 2**-8,
        Cus=_s(b, 418, 438) * 2**-30, Cuc=_s(b, 439, 459) * 2**-30,
        af0=_s(b, 471, 496) * 2**-35, af1=_s(b, 497, 516) * 2**-48, af2=_s(b, 517, 526) * 2**-60,
        TGD=_s(b, 527, 539) * 2**-35, ISC_L1CP=_s(b, 540, 552) * 2**-35, ISC_L1CD=_s(b, 553, 565) * 2**-35,
        A_REF=26559710.0, OMEGADOT_REF=-2.6e-9 * PI)


# ------------------------------------------------------------------ satellite position (ICD App. A)
MU = 3.986005e14
OMEGA_E = 7.2921151467e-5


def sat_pos(eph: dict, t: float, system: str):
    """ECEF position (m) and clock offset (s, without group delays) at transmit time t (s of week)."""
    tk = t - eph["toec"]
    if tk > 302400: tk -= 604800
    if tk < -302400: tk += 604800
    A0 = eph["A_REF"] + eph["dA"]
    a = A0 + eph["Adot"] * tk
    n0 = np.sqrt(MU / A0**3)
    n = n0 + eph["dn0"] + 0.5 * eph["dn0dot"] * tk
    M = eph["M0"] + n * tk
    E = M
    for _ in range(30):
        E = M + eph["e"] * np.sin(E)
    v = np.arctan2(np.sqrt(1 - eph["e"]**2) * np.sin(E), np.cos(E) - eph["e"])
    phi = v + eph["omega"]
    du = eph["Cus"] * np.sin(2 * phi) + eph["Cuc"] * np.cos(2 * phi)
    dr = eph["Crs"] * np.sin(2 * phi) + eph["Crc"] * np.cos(2 * phi)
    di = eph["Cis"] * np.sin(2 * phi) + eph["Cic"] * np.cos(2 * phi)
    u = phi + du; r = a * (1 - eph["e"] * np.cos(E)) + dr; i = eph["i0"] + di + eph["IDOT"] * tk
    xp, yp = r * np.cos(u), r * np.sin(u)
    odot = eph["OmegaDot"] if system == "navic" else eph["OMEGADOT_REF"] + eph["dOmegaDot"]
    Om = eph["Omega0"] + (odot - OMEGA_E) * tk - OMEGA_E * eph["toec"]
    pos = np.array([xp * np.cos(Om) - yp * np.cos(i) * np.sin(Om), xp * np.sin(Om) + yp * np.cos(i) * np.cos(Om), yp * np.sin(i)])
    dtr = -4.442807633e-10 * eph["e"] * np.sqrt(A0) * np.sin(E)
    clk = eph["af0"] + eph["af1"] * tk + eph["af2"] * tk**2 + dtr
    return pos, clk
