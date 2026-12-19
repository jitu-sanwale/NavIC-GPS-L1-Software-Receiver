"""Reference scalar tracking for NavIC L1 / GPS L1C (pilot-led, 10 ms blocks).

Structure mirrors l5_rx/src/channel.hpp (the HackRF L5 receiver) so the C++ port is direct:
  - SoftGNSS-form loop coefficients (loop_coef), FLL pull-in, Costas PLL, carrier-aided DLL
  - one code period (10230 chips = 10 ms) per block, remCode carried between blocks
Differences for L1:
  - BOC(1,1) narrowband replicas; E/L at +-D_EL chip, VE/VL at +-0.5 chip (BOC side-peak watch)
  - pilot correlators (VE, E, P, L, VL) drive the loops; data prompt shares the same NCOs
  - Costas discriminator until overlay sync (overlay flips the pilot like data at 100 cps)
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .acq import CHIP_RATE, L1, SIGNALS

TWO_PI = 2 * np.pi
D_EL = 0.15          # early/late offset (chips)
D_VEL = 0.5          # very-early/very-late offset (chips)


def loop_coef(bw: float, zeta: float, k: float) -> tuple[float, float]:
    wn = bw * 8 * zeta / (4 * zeta * zeta + 1)
    return k / (wn * wn), 2 * zeta / wn


def boc_replica(bits: np.ndarray, chips: np.ndarray) -> np.ndarray:
    fl = np.floor(chips)
    idx = fl.astype(np.int64) % bits.size
    sgn = 1.0 - 2.0 * bits[idx]
    return np.where(chips - fl < 0.5, sgn, -sgn).astype(np.float32)


@dataclass
class TrackLog:
    sample: list = field(default_factory=list)      # absolute sample index of block start (code epoch)
    rem_code: list = field(default_factory=list)
    code_freq: list = field(default_factory=list)
    carr_freq: list = field(default_factory=list)
    P: list = field(default_factory=list)            # pilot prompt (complex)
    E: list = field(default_factory=list)
    L: list = field(default_factory=list)
    VE: list = field(default_factory=list)
    VL: list = field(default_factory=list)
    D: list = field(default_factory=list)            # data prompt (complex)
    pll_err: list = field(default_factory=list)
    dll_err: list = field(default_factory=list)

    def arrays(self) -> dict:
        return {k: np.asarray(v) for k, v in self.__dict__.items()}


class Channel:
    def __init__(self, system: str, prn: int, fs: float, code_start: int, doppler: float,
                 pll_bw: float = 8.0, dll_bw: float = 1.0, fll_epochs: int = 100):
        pil, dat = {"navic": ("navic_l1p", "navic_l1d"), "gps": ("gps_l1cp", "gps_l1cd")}[system]
        self.pcode = SIGNALS[pil].code(prn)
        self.dcode = SIGNALS[dat].code(prn)
        self.system, self.prn, self.fs = system, prn, fs
        self.pos = int(code_start)
        self.rem_code = 0.0
        self.carr_freq = float(doppler)
        self.code_freq = CHIP_RATE * (1 + doppler / L1)
        self.carr_phase = 0.0
        self.epoch = 0
        self.fll_epochs = fll_epochs
        self.state = "PULLIN"
        self.pll = loop_coef(pll_bw, 0.707, 0.25)
        self.dll = loop_coef(dll_bw, 0.707, 1.0)
        self.carr_nco = 0.0
        self.carr_basis = self.carr_freq
        self.old_carr_err = 0.0
        self.code_nco = 0.0
        self.old_code_err = 0.0
        self.last_p = 0j
        self.fl_acc, self.fl_n = 0j, 0
        self.false_lock_fixes: list[tuple[int, float]] = []
        self.log = TrackLog()

    def next_block(self) -> int:
        return int(np.ceil((10230 - self.rem_code) / (self.code_freq / self.fs)))

    def step(self, iq: np.ndarray) -> None:
        """iq: complex64 samples [pos, pos + next_block())."""
        blk = iq.size
        cstep = self.code_freq / self.fs
        n = np.arange(blk, dtype=np.float64)
        ph = self.carr_phase + self.carr_freq / self.fs * n
        bb = iq * np.exp(-1j * TWO_PI * ph).astype(np.complex64)
        t = self.rem_code + n * cstep
        corr = {}
        for name, off in (("VE", -D_VEL), ("E", -D_EL), ("L", D_EL), ("VL", D_VEL)):
            corr[name] = complex(np.dot(bb, boc_replica(self.pcode, t + off)))
        # prompt in two halves: their phase difference is a frequency discriminator with
        # +-100 Hz range that is immune to the 100-Hz overlay/symbol sign flips (which only
        # occur at block edges); it resolves the +-50 Hz false lock of 10-ms Costas loops
        rp = boc_replica(self.pcode, t)
        h = blk // 2
        p1, p2 = complex(np.dot(bb[:h], rp[:h])), complex(np.dot(bb[h:], rp[h:]))
        corr["P"] = p1 + p2
        corr["D"] = complex(np.dot(bb, boc_replica(self.dcode, t)))
        T = blk / self.fs

        lg = self.log
        lg.sample.append(self.pos); lg.rem_code.append(self.rem_code)
        lg.code_freq.append(self.code_freq); lg.carr_freq.append(self.carr_freq)
        for k in ("P", "E", "L", "VE", "VL", "D"):
            getattr(lg, k).append(corr[k])

        self.carr_phase = (self.carr_phase + self.carr_freq * T) % 1.0
        self.rem_code = self.rem_code + blk * cstep - 10230
        self.pos += blk

        P = corr["P"]
        perr = 0.0
        half_dphi = p2 * np.conj(p1)                    # phase advance over T/2
        if self.state == "PULLIN":
            # half-block FLL (+-100 Hz): first 60 % of pull-in; then the narrower
            # epoch-to-epoch FLL (+-25 Hz, lower noise) finishes the pull-in
            if self.epoch < 0.6 * self.fll_epochs:
                self.carr_freq += 0.1 * np.angle(half_dphi) / (TWO_PI * T / 2)
            elif self.epoch > 0:
                dot = (P * np.conj(self.last_p)).real
                cross = (P * np.conj(self.last_p)).imag
                if dot != 0:
                    self.carr_freq += 0.2 * np.arctan(cross / dot) / (TWO_PI * T)
            if self.epoch >= self.fll_epochs:
                self.state = "TRACK"
                self.carr_basis, self.carr_nco, self.old_carr_err = self.carr_freq, 0.0, 0.0
        else:
            perr = np.arctan(P.imag / P.real) / TWO_PI if P.real != 0 else 0.0
            tau1, tau2 = self.pll
            self.carr_nco += tau2 / tau1 * (perr - self.old_carr_err) + perr * (T / tau1)
            self.old_carr_err = perr
            # false-lock monitor: mean half-block phase advance over 0.5 s
            self.fl_acc += half_dphi
            self.fl_n += 1
            if self.fl_n == 50:
                ferr = np.angle(self.fl_acc) / (TWO_PI * T / 2)
                if abs(ferr) > 25.0:                 # locked ~50 Hz off: jump to the true peak
                    self.carr_basis += 50.0 * np.sign(ferr)
                    self.false_lock_fixes.append((self.epoch, float(ferr)))
                self.fl_acc, self.fl_n = 0j, 0
            self.carr_freq = self.carr_basis + self.carr_nco
        aE, aL = abs(corr["E"]), abs(corr["L"])
        cerr = (aE - aL) / (aE + aL) if aE + aL > 0 else 0.0
        tau1, tau2 = self.dll
        self.code_nco += tau2 / tau1 * (cerr - self.old_code_err) + cerr * (T / tau1)
        self.old_code_err = cerr
        self.code_freq = CHIP_RATE * (1 + self.carr_freq / L1) - self.code_nco
        lg.pll_err.append(perr); lg.dll_err.append(cerr)
        self.last_p = P
        self.epoch += 1


def cn0_mom(P: np.ndarray, T: float = 0.01, win: int = 100) -> np.ndarray:
    """Moment-method C/N0 (dB-Hz) per window of `win` prompts (as l5_rx cn0Moment)."""
    Z = (np.abs(P) ** 2)
    n = Z.size // win
    out = np.full(n, np.nan)
    for k in range(n):
        z = Z[k * win:(k + 1) * win]
        m2, m4 = z.mean(), (z ** 2).mean()
        pd = np.sqrt(max(2 * m2 * m2 - m4, 0))
        pn = m2 - pd
        if pn > 0 and pd > 0:
            out[k] = 10 * np.log10(pd / pn / T)
    return out


def overlay_sync(p_sign: np.ndarray, overlay_bits: np.ndarray) -> tuple[int, float]:
    """Circular correlation of pilot prompt signs (+-1) with the overlay code.

    Returns (overlay chip index of the first epoch, normalized peak in [-1, 1]).
    """
    ov = 1.0 - 2.0 * overlay_bits.astype(np.float64)
    n = min(p_sign.size, ov.size)
    best, best_k = 0.0, 0
    s = p_sign[:n]
    for k in range(ov.size):
        c = np.dot(s, np.roll(ov, -k)[:n]) / n
        if abs(c) > abs(best):
            best, best_k = c, k
    return best_k, best
