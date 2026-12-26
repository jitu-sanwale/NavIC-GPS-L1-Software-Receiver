# Raw IQ recordings behind the article

The raw sample recordings are not in this repository (about 95 GB). They are kept on local disk by the
corresponding author and are available on reasonable request. Each file can be checked against the SHA-256
below (`sha256sum <file>`). All are complex 8-bit I/Q, interleaved, from a HackRF One at the same rooftop
antenna and RF chain.

## NavIC / GPS L1 (1575.42 MHz, 8 Msps, IF 0, `.cs8`)

Replay: `l1_rx --file <file> --fs 8e6` (see `captures/*.txt` for the front-end settings of each recording).

| File | Bytes | Recorded (IST) | SHA-256 | Used for |
|---|---:|---|---|---|
| `sky_L1_8M_a.cs8` | 32,000,000 | 15 Dec 2026 | `4f9bd431a779507392fcaf49fc2072a16b8a765b722ae3a2ef3ed1d360e3c061` | first acquisition and decoding tests |
| `sky_L1_8M_60s_c.cs8` | 960,000,000 | 15 Dec 2026 | `ec50b356ab4e7dee763493fea4a99c29d26f649961b0cd50303bb4a46c9aa127` | C++/Python tracker verification, power-split check, prompt scatter and measured correlation (Figs. 2-3) |
| `sky_L1_8M_240s_20261217_1720.cs8` | 3,840,000,000 | 17 Dec 2026 17:20 | `7eb56c2e114191a9a40c3c6c3de18c78ba0e5bae32f6f9ac2ef3e5ad5717a021` | false-lock test, Pocket SDR comparison, thread profile (Supplement S4, S6, S7) |
| `sky_L1_8M_1800s_20261217_1834.cs8` | 28,800,000,000 | 17 Dec 2026 18:34 | `7ad66339543bb9e2ce686af8842b4b01be9a1e1dae8c474b9bacb2458cdef536` | 30-min positioning replay, Pocket SDR comparison and sample-loss recovery, correlator-spacing test (Tables 5-6, Supplement S7-S8) |
| `tmp_sky_240s_weak.cs8` | 3,840,000,000 | derived | `3d9f2ef6cd170b99d66a7bc2308fc1da6cce9bbde54862c68bf3562bccbedf24` | the 240-s recording with white noise added in 3-dB steps (constant total power) for the weak-signal scalar/vector tests (Supplement S11, `results/weak_*`) |

## NavIC / GPS L5 (1176.45 MHz, 16 Msps, IF 0, `.bin`)

Recorded live by the L5 receiver (`--hackrf --lna 40 --vga 40 --fs 16e6 --if 0 --record ...`).

| File | Bytes | Recorded (IST) | SHA-256 | Used for |
|---|---:|---|---|---|
| `live_L5_20261207_234412_Fs16MHz_IF0.bin` | 28,799,548,416 | 7 Dec 2026 23:44 | `38cc00670fa7b644dae6cde130effa7fcab589f4028c49f0a1671c5f756d9abc` | L5 PRN 10 - PRN 12 at the first antenna position (`results/l5/l1l5_scalar_20261207_234412`) |
| `live_L5_20261208_001312_Fs16MHz_IF0.bin` | 28,799,548,416 | 8 Dec 2026 00:13 | `775d297194cf9c6632a2a60d237ad3ba7dda9617a2bc059ed7ec5056804be2b6` | the same (`results/l5/l1l5_scalar_20261208_001312`) |

All other results (live runs, the simultaneous L1 + L5 runs and the zero-baseline test) were processed live;
no recordings were made of them, and their outputs are in `results/`.
