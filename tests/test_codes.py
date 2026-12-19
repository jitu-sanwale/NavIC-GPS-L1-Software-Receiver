"""Verify generated NavIC L1 codes against ICD Tables 7, 8 and 9.

Run:  python3 -I tests/test_codes.py   (from navic_l1_rx/)
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from navic_l1 import codes as C  # noqa: E402


def check(kind, gen, length):
    bad = []
    for row in C.icd_reference(kind):
        prn = int(row["prn"])
        code = gen(prn)
        assert code.shape == (length,)
        if not (np.array_equal(code[:24], C.octal_chips_to_bits(row["first24_oct"]))
                and np.array_equal(code[-24:], C.octal_chips_to_bits(row["last24_oct"]))):
            bad.append(prn)
    print(f"{kind:8s}: {64 - len(bad)}/64 PRNs match ICD first/last 24 chips" + (f"  FAIL {bad}" if bad else ""))
    return not bad


def balance_and_xcorr():
    d = np.stack([1 - 2 * C.data_code(p).astype(np.int32) for p in range(1, 65)])
    p = np.stack([1 - 2 * C.pilot_code(q).astype(np.int32) for q in range(1, 65)])
    print(f"code balance (mean |sum|): data {np.abs(d.sum(1)).mean():.1f}, pilot {np.abs(p.sum(1)).mean():.1f}")
    # periodic auto/cross-correlation peak of a few codes (sanity)
    fd = np.fft.fft(d[:8], axis=1)
    fp = np.fft.fft(p[:8], axis=1)
    ac = np.fft.ifft(fp * np.conj(fp), axis=1).real
    xc = np.fft.ifft(fp * np.conj(fd), axis=1).real
    side = np.abs(ac[:, 1:]).max() / 10230
    print(f"pilot autocorr worst sidelobe (PRN1-8): {20*np.log10(side):.1f} dB; "
          f"pilot-vs-data xcorr worst: {20*np.log10(np.abs(xc).max()/10230):.1f} dB")


if __name__ == "__main__":
    ok = all([check("data", C.data_code, C.PRIMARY_LEN),
              check("pilot", C.pilot_code, C.PRIMARY_LEN),
              check("overlay", C.overlay_code, C.OVERLAY_LEN)])
    balance_and_xcorr()
    sys.exit(0 if ok else 1)
