# GPS L1C-enhanced NavIC L1 real-time receiver — HackRF One + Raspberry Pi 5

## Why L1C + NavIC L1 together

Both signals sit on 1575.42 MHz and share almost the same design, so one engine serves both:

| | GPS L1C (IS-GPS-800) | NavIC L1 SPS (ICD v1.0) |
|---|---|---|
| Primary code | Weil, 10230 chips, 10 ms | IZ4, 10230 chips, 10 ms |
| Pilot overlay | 1800 chips, 18 s (LFSR) | 1800 chips, 18 s (truncated Z4) |
| Modulation | TMBOC (pilot), BOC(1,1) (data) | SBOC: BOC(1,1)+BOC(6,1) |
| Narrowband BOC(1,1) loss (pilot) | 29/33 of pilot power → 0.56 dB | 60/64 → 0.28 dB |
| Pilot/data power | 75 / 25 % | 58.18 / 41.82 % |
| Data | 100 sps; SF1 BCH TOI (52 sym); SF2 LDPC 1200; SF3 LDPC 548; block interleaver | same sizes and layout (different H matrices / interleaver dims) |

NavIC L1 is on one usable satellite today (NVS-01), so GPS L1C (plus C/A for bootstrapping and extra
measurements) provides the geometry for PVT; NavIC adds a regional measurement and its own time scale.

## Front end

- HackRF One r7, 1575.42 MHz, **8 Msps** complex int8 (HackRF quality degrades below 8 Msps), baseband filter 7 MHz,
  RF amp on, LNA 32 dB, VGA ~30 dB → I/Q σ ≈ 25 LSB, no clipping (measured 2026-12-15).
- DC spike at 0 Hz is harmless for BOC(1,1) (spectral null at DC); removed by a DC-blocker for C/A.
- Clock: measured offset small (all C/A Dopplers within ±3 kHz). An external 10 MHz reference / TCXO is
  still recommended for stable 10 ms coherent integration.
- Decimate 8 → 4 Msps (half-band FIR, int16) before correlators: keeps BOC(1,1) main lobes (±2.046 MHz),
  halves correlator cost.

## Threads (Pi 5, 4× Cortex-A76)

```
 USB (libhackrf callback) ──► ring buffer (int8, ~4 s) ──► DC block + half-band decim ─► int16 ring
                                                                  │
          ┌───────────────────────────────────────────────────────┼───────────────────────┐
   Acquisition thread                                  Tracking workers (2 cores)       Nav/PVT thread
   - C/A cold search (clock offset)                    - per-channel NCOs               - overlay sync (18 s)
   - L1C / NavIC pilot, ±300 Hz around aiding          - NEON int16 correlators         - BCH TOI, LDPC SF2/SF3
   - FFT (FFTW/pocketfft), snapshot from ring          - VE/E/P/L/VL on pilot,          - ephemeris, observables
                                                         P on data                      - LSQ → EKF PVT, NMEA/RINEX
```

Rough load at 4 Msps: carrier wipe + 6 complex correlators ≈ 0.2 GOPS/channel → 12 channels ≈ 2.4 GOPS,
within 2 NEON cores using int16 SIMD (as GNSS-SDR's VOLK kernels do). Pure Python cannot do this in real time;
Python is the reference/verification layer.

## Tracking (per channel, pilot-led)

1. Pull-in: FLL-assisted PLL at 10 ms integration (the code period; no 1 ms option as with C/A), FLL 10–15 Hz,
   using C/A-derived Doppler as aiding for GPS satellites to start within ±25 Hz.
2. Steady state: 3rd-order PLL (Costas not needed — pilot has no data, overlay sign known after sync), 2nd-order DLL
   aided by carrier. Data channel shares the NCOs (code/carrier coherent with pilot).
3. BOC ambiguity: E/L at ±0.1–0.15 chip, VE/VL at ±0.5 chip for bump-jumping side-peak detection.
4. Overlay sync: correlate pilot prompt signs with the 1800-chip overlay → 18 s epoch, frame start, and
   unlocks coherent integration > 10 ms for weak signals.
5. Lock detectors: PLI (narrowband phase lock), C/N0 (NWPR/MOM), loss-of-lock → re-acquire with aiding.

## Navigation data

- SF1: BCH TOI (9 bits → 52 symbols) — exhaustive 512-word correlation (as FGI-GSRx `TOIcoder.m`).
- SF2/SF3: de-interleave, LDPC min-sum decode; GPS H matrices from FGI-GSRx (`gpsl1cH2/H3.mat`),
  NavIC H from ICD Appendix J (Tables 30–41).
- Ephemeris: GPS CNAV-2; NavIC L1 SF2 (higher-precision ephemeris than L5).

## Measurements and PVT

- Transmit time = TOI/frame epoch + symbol count × 10 ms + code phase. Pseudoranges at 10 Hz.
- Unknowns: x, y, z, GPS clock bias, NavIC–GPS system time offset (or apply broadcast GGTO-type term).
- Weighted LSQ for first fix → EKF (pos/vel/clock/drift) for continuous output; NMEA over UDP/serial, RINEX 3.

## Milestones

1. ✅ Code generators: NavIC L1 data/pilot/overlay verified 64/64 against ICD tables; GPS L1C ported from FGI-GSRx.
2. ✅ HackRF capture + C/A acquisition (8 GPS SVs on first sky snapshot).
3. ✅ L1C / NavIC acquisition on recorded data: GPS L1C PRN 18/20/23 (pilot+data);
   NavIC L1 PRN 10 (~18 dB, Doppler ≈ 0) and PRN 12 (~21 dB, ≈ −530 Hz), pilot and data at the same code phase,
   stable over 1 s (PRN 12 code drift +0.38 chip/s matches its Doppler).
4. ✅ Python reference tracking (`python/navic_l1/track.py`, loops modelled on l5_rx `channel.hpp`).
   Synthetic 45 dB-Hz: code σ 0.004 chip, 0 overlay / 0 symbol errors. Sky, 60 s RAM capture:
   NavIC 10/12 at 41/46 dB-Hz, GPS L1C 18/20/23 at 37–45 dB-Hz, 0 overlay-chip errors after sync.
   Lessons for the C++ core:
   - PLL bandwidth ≤ 10 Hz with the SoftGNSS loop form at T = 10 ms (15 Hz → 22° jitter);
     or use the 3rd-order discretization of the BDS-3 B1C SDR (`calcLoopCoefCarr`, 12 Hz).
   - **±50 Hz false lock**: non-aligned 10 ms acquisition blocks split the peak at ±50 Hz and the
     10 ms Costas/FLL cannot see it (half the 100 cps flip rate). Fixed by a half-block FLL
     (phase of P2·P1*, ±100 Hz range) during pull-in plus a running false-lock monitor.
   - Data phase: NavIC L1 data is in **quadrature** to the pilot, GPS L1C data **in phase**.
   - Measured pilot−data C/N0: NavIC +1.6…1.9 dB, GPS +3.4…4.2 dB (consistent with ICD power splits).
   - Never write to the USB disk in the sample path (NTFS stalls dropped samples at ~20 s).
   - From the BDS-3 B1C SDR: power-weighted joint data+pilot discriminators, optional wideband
     BOC(1,1)+BOC(6,1) pilot correlation.
5. ✅ C++ real-time core (`cpp/`, built on l5_rx stream.hpp / fft.hpp / common.hpp):
   - `l1_codes.hpp` (382 codes match the Python reference), `l1_correlator.hpp` (exact 1/8-chip BOC
     table, 6 correlators, NEON: 310 µs per 10-ms block at 8 Msps ≈ 32 channels/core),
     `l1_channel.hpp` (half-block FLL, PLL, DLL, false-lock monitor, overlay sync, symbols),
     `l1_acquisition.hpp` (65536-pt FFT, bin-shift Doppler, ~1.6 s per PRN), `l1_rx.cpp`.
   - Recording: data symbols identical to Python on 13,880 symbols of 5 satellites.
   - Live HackRF 2026-12-15, 90 s: x1.00 real time, 0 drops; I10, I12, G18, G20, G23 synced, 39–46 dB-Hz.
   - To do: faster cold acquisition (float FFT, more threads, C/A-aided GPS), vector tracking port.
6. ✅ Navigation decoding (`python/navic_l1/navdata.py` reference, `cpp/src/l1_nav.hpp` in the receiver):
   - NavIC L1: LDPC H from ICD App. J (`tools/extract_ldpc.py`; differs completely from GPS L1C's H),
     interleaver as FGI-GSRx, CRC-24Q, SF2 per ICD Table 13, satellite position per App. A.
   - NavIC TOI code: systematic, o[k+9] = o[k]^o[k+1]^o[k+2]^o[k+3]^o[k+4]^o[k+5]^o[k+7]^o[k+8]
     (reciprocal of the ICD's g(x) = 1767 octal), recovered from four sky frames.
   - Live 2026-12-15: every NavIC frame of PRN 10 and 12 decoded (TOI corr 1.00, SF2/SF3 CRC OK);
     PRN 10 GEO at 129.4°E, PRN 12 IGSO (i = 29.9°) near 108°E; WN 1425, TOW consistent with UTC.
   - **GPS L1C (PRN 18, 20, 23) broadcasts all-zero data** (no CNAV-2 content): GPS ephemeris and time
     must come from L1 C/A LNAV for now.
   - Self-test decodes a real frame with 30 LDPC + 3 TOI symbol errors injected.
7. ✅ GPS L1 C/A + PVT:
   - C/A acquisition, tracking and LNAV decoding reused unchanged from the GAGAN-GPS receiver
     (`cpp/src/ca/`, namespace l1). Live: 7 SVs, 0 parity failures in 176 subframes, ephemerides complete.
   - GPS L1C channels started from C/A time (L1C 10-ms epochs at multiples of 10 ms of GPS time):
     overlay chip found by the L1C channel = chip predicted from C/A TOW (MATCH); no L1C FFT search.
     Satellites without L1C are dropped after 3 s below 25 dB-Hz (retry in 10 min).
   - `l1_pvt.hpp`: WLS GPS C/A + NavIC L1 pilot (TGD/ISC per RSF), Klobuchar, MOPS troposphere,
     Sagnac, NavIC-GPS inter-system bias; GPS-only solution in parallel; errors vs the CSRS-PPP reference.
   - Recording (6 GPS + 2 NavIC, PDOP 2.3, raw code, 10 Hz): mean error E/N/U -0.25/+0.46/+1.55 m,
     H RMS 4.6 m (GPS-only mean vertical +3.95 m).
   - Live 4.3 h (2026-12-16 00:40-05:00 IST, raw code): 155,705 fixes, 0 drops; NavIC 865/865 frames per SV;
     GPS+NavIC mean E/N/U +0.54/+1.75/+0.27 m, RMS H/V 4.30/7.96 m. GPS L1C (G1, G18, G23, G28): null data all night.
8. ✅ Carrier smoothing (`l1_smooth.hpp`, GAGAN-GPS Smooth filter, 100 s; `--smooth 0` = raw), continuous
   receiver time with re-anchoring; `pvt_raw.csv` logged alongside. Live 10 min (t > 200 s, 7 GPS + 2 NavIC):
   GPS+NavIC RMS H/V 3.84/7.04 m (raw) -> 1.59/3.17 m (smoothed), 95 % epoch step 11 m -> 5 cm;
   GPS-only smoothed 1.14/2.81 m.
   - Open: NavIC residual offsets I10 -2.8 m / I12 +3.2 m, constant over 4 h (sigma 1.5 m), so NavIC
     does not yet improve the fix: check TGD/ISC/RSF handling and the ionosphere model for GEO/IGSO.
9. ✅ Vector tracking (`l1_vt.hpp`, from the GAGAN-GPS / l5_rx filters): 13 states (p, v, a, b, bd, LO
   offset d, NavIC-GPS ISB), GPS LNAV + NavIC L1 satellite models, VDLL with scalar PLLs, 0.1-s updates;
   discriminator scale C/A 0.5, NavIC BOC(1,1) (1-3/8)/3 chip; NavIC code noise floor 3 m (otherwise the
   unexplained +-3 m NavIC offsets fail the 5-sigma gate and one NavIC channel is steered unaccepted).
   Starts after 3 s of combined fixes with >= 5 SVs; stops on < 4 meas for 15 s, < 2 for 1 s, NIS > 25.
   - Live 15 min (2026-12-16 05:23 IST, results/live_vt_20261216_0523, t > 200 s, 7 GPS + 2 NavIC):
     ran the whole run without stopping, NIS 1.0-1.4, LO offset d +4.19 m/s (GAGAN receiver: 4.19 m/s).
     VT: std E/N/U 0.61/0.67/1.64 m, RMS H/V 4.03/3.90 m, 95 % H 4.84 m, epoch step 95 % 3.9 cm.
     Smoothed LS in the same run: std 0.42/0.43/0.95 m, RMS H/V 4.18/3.72 m, step 4.6 cm.
     Common mean error +2.3/+3.3/+3.5 m in all solutions (GPS only too): atmosphere/broadcast, not VT.
   - With VT on, LS on raw replica times reproduces the VT solution (replicas follow the filter), so
     `pvt_raw.csv` is not an independent baseline in VT runs; compare with a `--no-vt` run.
   - NavIC was in VT from 59.9 s to the end (2 NavIC accepted at every status line, no NavIC smoothing
     restart). Its LS residuals collapse to +-0.02 m in VT runs (replicas steered to the prediction, ISB free),
     so with 2 NavIC SVs and a free ISB, LS GPS+NavIC = GPS only within 2 cm.
   - Klobuchar (SF4 p18) only from 467 s in this cold start: vertical mean +4.4-4.6 m before, +2.9-3.1 m
     after; the horizontal mean (+2.1..2.6 E, +3.0..3.8 N) stays in all solutions incl. GPS only.
   - Open: at VT start G26/G28 jumped > 30 m against their carrier (flagged as an input discontinuity):
     the code NCO step when channels outside the starting set enter VT, not a sample break; mask the
     jump test for an epoch after enterVT. NavIC +-3 m offsets (scalar runs).
10. Closed-loop tests with the NavIC L1 signal generator (known Doppler/delay/C/N0).

## Build and run (Raspberry Pi 5)

No extra packages: libhackrf is loaded at run time (as in l5_rx).

```
cd cpp && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j4
./build/l1_selftest test/l1_codes_ref.bin
./build/l1_rx --live --amp --lna 32 --vga 30 --navic 1-14 --gps 1-32 --out ../results/live
./build/l1_rx --file ../captures/sky_L1_8M_60s_c.cs8 --navic 10,12 --gps 18,20,23 --out ../results/replay --dump
```

Record to RAM (`/tmp`), not to the USB disk: NTFS write stalls drop samples.

## Licensing note

GPS L1C tables/algorithms are ported from FGI-GSRx (GPL-3.0). Code derived from it must stay GPL-3.0.
