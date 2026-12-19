"""FFT-based parallel code-phase acquisition for L1-band signals.

Signals supported (all on 1575.42 MHz, so one HackRF stream serves all):
  'gps_ca'      GPS L1 C/A, 1 ms BPSK(1)  -- used to bootstrap the front-end clock offset
  'gps_l1cp'    GPS L1C pilot,  10 ms, BOC(1,1) narrowband replica
  'navic_l1p'   NavIC L1 SPS pilot, 10 ms, BOC(1,1) narrowband replica
  'gps_l1cd' / 'navic_l1d'  data channels (same structure, data-modulated)
"""
from __future__ import annotations

import functools
from dataclasses import dataclass

import numpy as np

from . import codes as navic
from . import gps_l1c

CHIP_RATE = 1.023e6
L1 = 1575.42e6

# GPS C/A G2 phase-selector taps (IS-GPS-200), PRN 1..32
_CA_TAPS = [(2, 6), (3, 7), (4, 8), (5, 9), (1, 9), (2, 10), (1, 8), (2, 9), (3, 10), (2, 3),
            (3, 4), (5, 6), (6, 7), (7, 8), (8, 9), (9, 10), (1, 4), (2, 5), (3, 6), (4, 7),
            (5, 8), (6, 9), (1, 3), (4, 6), (5, 7), (6, 8), (7, 9), (8, 10), (1, 6), (2, 7),
            (3, 8), (4, 9)]


@functools.lru_cache(maxsize=None)
def ca_code(prn: int) -> np.ndarray:
    g1 = [1] * 10
    g2 = [1] * 10
    t1, t2 = _CA_TAPS[prn - 1]
    out = np.empty(1023, dtype=np.uint8)
    for i in range(1023):
        out[i] = g1[9] ^ g2[t1 - 1] ^ g2[t2 - 1]
        f1 = g1[2] ^ g1[9]
        f2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]
        g1 = [f1] + g1[:9]
        g2 = [f2] + g2[:9]
    return out


@dataclass(frozen=True)
class SignalDef:
    name: str
    code_len: int
    boc11: bool

    def code(self, prn: int) -> np.ndarray:
        return {
            "gps_ca": ca_code, "gps_l1cp": gps_l1c.pilot_code, "gps_l1cd": gps_l1c.data_code,
            "navic_l1p": navic.pilot_code, "navic_l1d": navic.data_code,
        }[self.name](prn)

    @property
    def period_s(self) -> float:
        return self.code_len / CHIP_RATE


SIGNALS = {
    "gps_ca": SignalDef("gps_ca", 1023, False),
    "gps_l1cp": SignalDef("gps_l1cp", 10230, True),
    "gps_l1cd": SignalDef("gps_l1cd", 10230, True),
    "navic_l1p": SignalDef("navic_l1p", 10230, True),
    "navic_l1d": SignalDef("navic_l1d", 10230, True),
}


def sampled_replica(bits: np.ndarray, fs: float, n: int, boc11: bool, code_phase_chips: float = 0.0) -> np.ndarray:
    """Sample a (BOC(1,1)-modulated) code at fs for n samples, starting at code_phase_chips."""
    L = bits.size
    t_chips = code_phase_chips + np.arange(n) * (CHIP_RATE / fs)
    idx = np.floor(t_chips).astype(np.int64) % L
    rep = (1.0 - 2.0 * bits[idx]).astype(np.float32)
    if boc11:  # sine-phased BOC(1,1): +1 first half chip, -1 second half
        frac = t_chips - np.floor(t_chips)
        rep *= np.where(frac < 0.5, 1.0, -1.0).astype(np.float32)
    return rep


@dataclass
class AcqResult:
    signal: str
    prn: int
    metric: float          # peak / second-highest (outside +-1.5 chip) ratio
    snr_db: float          # peak power over mean noise floor
    doppler_hz: float
    code_phase_samples: int
    code_phase_chips: float


def acquire(x: np.ndarray, fs: float, signal: str, prn: int, dopplers: np.ndarray,
            n_noncoh: int = 1, start: int = 0) -> tuple[AcqResult, np.ndarray]:
    """Circular-correlation acquisition over one code period, non-coherently summed.

    x: complex64 baseband at fs. Returns the result and the (doppler, codephase) power grid.
    """
    sd = SIGNALS[signal]
    N = int(round(fs * sd.period_s))
    rep = sampled_replica(sd.code(prn), fs, N, sd.boc11)
    R = np.conj(np.fft.fft(rep)).astype(np.complex64)
    t = (np.arange(N) / fs).astype(np.float64)
    grid = np.zeros((dopplers.size, N), dtype=np.float32)
    blocks = [x[start + k * N: start + (k + 1) * N] for k in range(n_noncoh)]
    for k, blk in enumerate(blocks):
        t0 = (start + k * N) / fs
        for i, fd in enumerate(dopplers):
            wipe = np.exp(-2j * np.pi * fd * (t + t0)).astype(np.complex64)
            c = np.fft.ifft(np.fft.fft(blk * wipe) * R)
            grid[i] += (c.real ** 2 + c.imag ** 2).astype(np.float32)
    i_d, i_c = np.unravel_index(np.argmax(grid), grid.shape)
    row = grid[i_d]
    excl = int(np.ceil(1.5 * fs / CHIP_RATE))
    mask = np.ones(N, bool)
    lo = i_c - excl
    mask[np.arange(lo, lo + 2 * excl + 1) % N] = False
    second = row[mask].max()
    noise = np.median(grid) / np.log(2)  # median of exp-distributed power -> mean
    res = AcqResult(signal, prn, float(row[i_c] / second), float(10 * np.log10(row[i_c] / noise)),
                    float(dopplers[i_d]), int(i_c), float(i_c * CHIP_RATE / fs))
    return res, grid


def load_cs8(path: str, n_samples: int | None = None, offset: int = 0) -> np.ndarray:
    """Read HackRF interleaved int8 IQ into complex64 (DC removed)."""
    count = -1 if n_samples is None else 2 * n_samples
    raw = np.fromfile(path, dtype=np.int8, count=count, offset=2 * offset).astype(np.float32)
    z = (raw[0::2] + 1j * raw[1::2]).astype(np.complex64)
    return z - z.mean()
