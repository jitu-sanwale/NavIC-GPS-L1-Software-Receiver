"""GPS L1C ranging codes (IS-GPS-800), ported from FGI-GSRx v2.1.3 (GPL-3.0).

Primary: Weil codes of length 10223 with the 7-chip pad 0110100 inserted at
index p (1-based), giving 10230 chips at 1.023 Mcps (10 ms). PRN 1..210
(1..63 GPS, 193+ QZSS per IS-GPS-800 numbering continues in table order).
Overlay (L1Cp only): 11-stage LFSR, 1800 chips at 100 cps (18 s), PRN 1..63.

Bits are uint8 0/1; BPSK mapping is 1 - 2*bit.
"""
from __future__ import annotations

import csv
import functools
from pathlib import Path

import numpy as np

PRIMARY_LEN = 10230
OVERLAY_LEN = 1800
_N_WEIL = 10223
_PAD = np.array([0, 1, 1, 0, 1, 0, 0], dtype=np.uint8)
_TABLES = Path(__file__).resolve().parents[2] / "tables"


def _read(name):
    with open(_TABLES / f"{name}.csv", newline="") as f:
        return list(csv.DictReader(f))


@functools.lru_cache(maxsize=1)
def _legendre() -> np.ndarray:
    L = np.zeros(_N_WEIL, dtype=np.uint8)
    L[(np.arange(_N_WEIL, dtype=np.int64) ** 2) % _N_WEIL] = 1
    L[0] = 0
    return L


def _weil_code(w: int, p: int) -> np.ndarray:
    L = _legendre()
    t = np.arange(_N_WEIL)
    W = L ^ L[(t + w) % _N_WEIL]
    return np.concatenate([W[: p - 1], _PAD, W[p - 1:]]).astype(np.uint8)


@functools.lru_cache(maxsize=None)
def _primary(kind: str, prn: int) -> np.ndarray:
    row = _read(f"gps_l1c_{kind}_weil")[prn - 1]
    c = _weil_code(int(row["weil_index"]), int(row["insertion_index"]))
    assert c.size == PRIMARY_LEN
    c.setflags(write=False)
    return c


def pilot_code(prn: int) -> np.ndarray:
    return _primary("pilot", prn)


def data_code(prn: int) -> np.ndarray:
    return _primary("data", prn)


def _hex_bits(h: str) -> list[int]:
    return [int(b) for b in bin(int(h, 16))[2:].zfill(4 * len(h))]


@functools.lru_cache(maxsize=None)
def overlay_code(prn: int) -> np.ndarray:
    row = _read("gps_l1c_overlay")[prn - 1]
    coef = np.array(_hex_bits(row["s1_poly_hex"])[:11], dtype=np.uint8)
    state = np.array(_hex_bits(row["init_state_hex"])[1:12], dtype=np.uint8)
    out = np.empty(OVERLAY_LEN, dtype=np.uint8)
    for i in range(OVERLAY_LEN):
        out[i] = state[0]
        fb = int(np.sum(coef & state) & 1)
        state = np.roll(state, -1)
        state[-1] = fb
    out.setflags(write=False)
    return out
