# l1_rx: real-time NavIC L1 SPS + GPS L1 C/A / L1C software receiver

An open-source receiver that acquires, tracks, decodes and positions with NavIC from the L1 SPS
signal alone, together with GPS L1 C/A and L1C, in real time on a Raspberry Pi 5 with a HackRF One.
C++17, no build-time dependencies (libhackrf is loaded at run time).

## Layout

```
cpp/src/        receiver (header-only modules + l1_rx.cpp, selftest.cpp, bench.cpp, falselock.cpp)
  ca/           GPS L1 C/A acquisition, tracking and LNAV decoding (from our GPS/GAGAN receiver)
cpp/test/       reference vectors for the self-test
python/         reference implementation (codes, acquisition, tracking, navigation data)
tables/         code, overlay and LDPC tables
tools/          analysis scripts (position statistics, Pocket SDR comparison, NavIC range
                differences against a fixed position, L1-L5 comparison, figures)
tests/          Python tests
ARCHITECTURE.md design notes
```

## Build

```
cmake -S cpp -B cpp/build && cmake --build cpp/build -j4
cpp/build/l1_selftest
```

## Run

```
cpp/build/l1_rx --live --lna 32 --vga 30 --amp --dur 3600 --out results/run1     # HackRF One, live
cpp/build/l1_rx --file rec.cs8 --fs 8e6 --out results/rec1                         # recording (int8 I/Q)
```

Common options: `--navic 1-14`, `--gps 1-32`, `--no-vt` (scalar tracking only), `--acq-threads 2`,
`--status 1`. Logs (PVT, residuals, channels, ephemerides, navigation frames) are written as CSV to
the `--out` folder.

## Licence

GNU General Public License v3 (see `LICENSE`). Some tables are derived from FGI-GSRx (GPL-3.0).
