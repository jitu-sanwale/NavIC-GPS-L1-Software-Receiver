"""Lower the C/N0 of a cs8 recording in steps by adding white Gaussian noise, keeping the output power
(and so the int8 quantization and clipping) the same as the input.

For a C/N0 reduction of D dB the noise power is raised by F = 10^(D/10): y = (x + n) / sqrt(F) with
var(n) = (F - 1) var(x). The signals are far below the noise, so var(x) is the noise power.

usage: python3 tools/add_noise.py in.cs8 out.cs8 "t0:D0,t1:D1,..."   (D applies from t_i s on)
       e.g. "0:0,60:3,80:6,100:9,120:12,140:15,160:18,180:0"
"""
import sys
import numpy as np

fs = 8_000_000
src, dst, prof = sys.argv[1], sys.argv[2], sys.argv[3]
steps = sorted((float(a), float(b)) for a, b in (p.split(":") for p in prof.split(",")))
rng = np.random.default_rng(12345)
with open(src, "rb") as fi, open(dst, "wb") as fo:
    sec = 0
    var0 = None
    while True:
        x = np.frombuffer(fi.read(2 * fs), dtype=np.int8)
        if x.size == 0:
            break
        xf = x.astype(np.float32)
        if var0 is None:
            var0 = float(xf.var())                     # per-component input power (first second)
        D = [d for t, d in steps if t <= sec][-1]
        if D > 0:
            F = 10 ** (D / 10)
            xf += rng.standard_normal(xf.size, dtype=np.float32) * np.float32(np.sqrt((F - 1) * var0))
            xf /= np.float32(np.sqrt(F))
        y = np.clip(np.rint(xf), -127, 127).astype(np.int8)
        fo.write(y.tobytes())
        if sec % 20 == 0:
            sys.stderr.write(f"t {sec:4d} s  D {D:4.1f} dB  rms {y.astype(np.float32).std():.1f}\n")
        sec += 1
sys.stderr.write(f"done: {sec} s, input rms {np.sqrt(var0):.1f}\n")
