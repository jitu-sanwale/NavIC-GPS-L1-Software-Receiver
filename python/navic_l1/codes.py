"""NavIC L1 SPS ranging codes (ISRO-NAVIC-ICD-SPS-L1-1.0, Aug 2023, Section 4).

Primary codes (data and pilot): IZ4 sequences, 10230 chips, 1.023 Mcps, 10 ms.
  Two 55-tap registers R0/R1 plus a 5-tap pure-cycling register C.
  Output IZ4(t) = C(t,0) xor R1(t,0); feedback enters tap 54; output taken from tap 0.
Pilot overlay codes: Z4-linear codes of period 2046 short-cycled to 1800 chips,
  100 chips/s, 18 s. Two 10-tap registers R0/R1, output is R1(0).

All generators are vectorised across PRNs with numpy and verified against the
first/last 24 chips listed in ICD Tables 7, 8 and 9 (see tests/test_codes.py).
Bits are returned as uint8 0/1. Map to BPSK with  1 - 2*bit  (0 -> +1, 1 -> -1).
"""
from __future__ import annotations

import csv
import functools
from pathlib import Path

import numpy as np

PRIMARY_LEN = 10230
OVERLAY_LEN = 1800
CHIP_RATE = 1.023e6
N_PRN = 64

_TABLES = Path(__file__).resolve().parents[2] / "tables"


def _read_table(name: str) -> list[dict]:
    with open(_TABLES / f"{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


def icd_octal_ic_to_bits(s: str) -> np.ndarray:
    """55-bit initial condition in the ICD's octal notation.

    The first (leftmost) symbol is a single bit; the remaining 18 octal digits
    are 54 bits in conventional octal. Leftmost bit is R(0).
    """
    assert len(s) == 19 and s[0] in "01"
    bits = [int(s[0])]
    for ch in s[1:]:
        v = int(ch, 8)
        bits += [(v >> 2) & 1, (v >> 1) & 1, v & 1]
    return np.array(bits, dtype=np.uint8)


def octal_chips_to_bits(s: str) -> np.ndarray:
    """Conventional octal chip pattern (first/last 24 chips), leftmost = first chip."""
    bits = []
    for ch in s:
        v = int(ch, 8)
        bits += [(v >> 2) & 1, (v >> 1) & 1, v & 1]
    return np.array(bits, dtype=np.uint8)


def _iz4_generate(r0: np.ndarray, r1: np.ndarray, c: np.ndarray, n: int = PRIMARY_LEN) -> np.ndarray:
    """Run the IZ4 generator for a batch of PRNs.

    r0, r1: (P, 55) uint8; c: (P, 5) uint8. Returns (P, n) uint8 chips.
    """
    r0 = r0.copy()
    r1 = r1.copy()
    c = c.copy()
    P = r0.shape[0]
    out = np.empty((P, n), dtype=np.uint8)
    for t in range(n):
        out[:, t] = c[:, 0] ^ r1[:, 0]
        a = r0  # contents at time t
        # Eq. (13): linear feedback of R0
        fb0 = a[:, 50] ^ a[:, 45] ^ a[:, 40] ^ a[:, 20] ^ a[:, 10] ^ a[:, 5] ^ a[:, 0]
        # Eq. (14)-(17): non-linear sigma terms
        s2a = (a[:, 50] ^ a[:, 45] ^ a[:, 40]) & (a[:, 20] ^ a[:, 10] ^ a[:, 5] ^ a[:, 0])
        s2b = ((a[:, 50] ^ a[:, 45]) & a[:, 40]) ^ ((a[:, 20] ^ a[:, 10]) & (a[:, 5] ^ a[:, 0]))
        s2c = (a[:, 50] & a[:, 45]) ^ (a[:, 20] & a[:, 10]) ^ (a[:, 5] & a[:, 0])
        s2 = s2a ^ s2b ^ s2c
        # Eq. (18)-(20)
        r1a = s2 ^ a[:, 40] ^ a[:, 35] ^ a[:, 30] ^ a[:, 25] ^ a[:, 15] ^ a[:, 0]
        r1b = r1[:, 50] ^ r1[:, 45] ^ r1[:, 40] ^ r1[:, 20] ^ r1[:, 10] ^ r1[:, 5] ^ r1[:, 0]
        fb1 = r1a ^ r1b
        # shift towards tap 0, feedback into tap 54
        r0[:, :-1] = r0[:, 1:]
        r0[:, -1] = fb0
        r1[:, :-1] = r1[:, 1:]
        r1[:, -1] = fb1
        c = np.roll(c, -1, axis=1)  # pure cycling: C(0) -> C(4)
    return out


def _overlay_generate(r0: np.ndarray, r1: np.ndarray, n: int = OVERLAY_LEN) -> np.ndarray:
    """Overlay (secondary) code generator, ICD eq. (21)-(27). Output is R1(0)."""
    r0 = r0.copy()
    r1 = r1.copy()
    P = r0.shape[0]
    out = np.empty((P, n), dtype=np.uint8)
    for t in range(n):
        out[:, t] = r1[:, 0]
        a = r0
        fb0 = a[:, 5] ^ a[:, 2] ^ a[:, 1] ^ a[:, 0]
        s2a = (a[:, 5] ^ a[:, 2]) & (a[:, 1] ^ a[:, 0])
        s2b = (a[:, 5] & a[:, 2]) ^ (a[:, 1] & a[:, 0])
        s2 = s2a ^ s2b
        r1a = s2 ^ a[:, 6] ^ a[:, 3] ^ a[:, 2] ^ a[:, 0]
        r1b = r1[:, 5] ^ r1[:, 2] ^ r1[:, 1] ^ r1[:, 0]
        fb1 = r1a ^ r1b
        r0[:, :-1] = r0[:, 1:]
        r0[:, -1] = fb0
        r1[:, :-1] = r1[:, 1:]
        r1[:, -1] = fb1
    return out


@functools.lru_cache(maxsize=None)
def _all_primary(kind: str) -> np.ndarray:
    rows = _read_table(f"l1_{kind}_primary")
    r0 = np.stack([icd_octal_ic_to_bits(r["r0_oct"]) for r in rows])
    r1 = np.stack([icd_octal_ic_to_bits(r["r1_oct"]) for r in rows])
    c = np.array([[int(b) for b in r["c_bin"]] for r in rows], dtype=np.uint8)
    codes = _iz4_generate(r0, r1, c)
    codes.setflags(write=False)
    return codes


@functools.lru_cache(maxsize=None)
def _all_overlay() -> np.ndarray:
    rows = _read_table("l1_pilot_overlay")
    r0 = np.array([[int(b) for b in r["r0_bin"]] for r in rows], dtype=np.uint8)
    r1 = np.array([[int(b) for b in r["r1_bin"]] for r in rows], dtype=np.uint8)
    codes = _overlay_generate(r0, r1)
    codes.setflags(write=False)
    return codes


def data_code(prn: int) -> np.ndarray:
    """L1 data primary code bits (10230,) for PRN ID 1..64."""
    return _all_primary("data")[prn - 1]


def pilot_code(prn: int) -> np.ndarray:
    """L1 pilot primary code bits (10230,) for PRN ID 1..64."""
    return _all_primary("pilot")[prn - 1]


def overlay_code(prn: int) -> np.ndarray:
    """L1 pilot overlay (secondary) code bits (1800,) for PRN ID 1..64."""
    return _all_overlay()[prn - 1]


def icd_reference(kind: str) -> list[dict]:
    """Rows of the ICD table ('data', 'pilot' or 'overlay') for verification."""
    return _read_table("l1_pilot_overlay" if kind == "overlay" else f"l1_{kind}_primary")
