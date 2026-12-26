# Simultaneous L1 + L5 runs and the L5 zero-baseline test

Outputs of the dual-band receiver (`dual_rx`: one L1 receiver and one L5 receiver on two HackRF One front
ends fed from the same antenna and inline LNA through a two-way splitter, on one Raspberry Pi 5), copied
here as data. The dual-band receiver code is not part of this repository. Each run folder has `L1/` and
`L5/` receiver outputs (zero-baseline runs: `A_r10/`, `B_r7/`), `run_info.txt` (start, settings, how it
ended), `dual_rx.log`, `cpu.log` (system CPU every 10 s) and, for the paired runs, `l1l5_paired.csv`
(PRN 10 - PRN 12 range difference against the surveyed position on L1 and L5, paired by GPS time of week),
`diff_L1.csv`, `diff_L5.csv` and `l1l5_summary.txt`.

Files larger than 1 MB are xz-compressed (`xz -d file.csv.xz`, or `pandas.read_csv("file.csv.xz")`).
Front ends: L1 = HackRF r7 (serial ...f77c60dc263868c3), L5 = HackRF r10 (...78d063dc2b0d4c67), L5 VGA 38 dB,
HackRF antenna power off on both (LNA powered externally). All at the second (moved) antenna position.

| Run | Start (IST) | Length | Use in the article |
|---|---|---|---|
| `live_trial_20261221_2236` | 21 Dec 22:36 | 10 min | first trial; NavIC PRN 12 locked on a BOC side peak, which led to the side-peak monitor (Supplement S9) |
| `live_trial_20261221_2313` | 21 Dec 23:13 | 10 min | trial with the side-peak monitor; first simultaneous 8-min comparison |
| `overnight_l1l5_20261221_2329` | 21 Dec 23:29 | 5.96 h | simultaneous run 1: L1 - L5 = -3.32 m (Table "L1 against L5") |
| `matched_l1l5_20261223_2012` | 23 Dec 20:12 | 1.93 h | simultaneous run 2: -3.03 m |
| `zb_l5_20261223_2220_aborted_r7_clipping` | 23 Dec 22:20 | aborted | zero-baseline start abandoned: r7 clipped 7.6 % at L5 VGA 38 |
| `zb_l5_20261223_2222` | 23 Dec 22:22 | 8.61 h | zero-baseline L5 test (both HackRFs on L5; B at VGA 34): A - B sd 0.14 m per s, 0.03 m between 5-min means, correlation 0.999 |
| `matched_l1l5_20261224_1917` | 24 Dec 19:17 | 2 h (1.75 h paired) | simultaneous run 3, one sidereal day after run 2: -2.34 m |
| `l1l5_24h_20261224_2125` | 24 Dec 21:25 | 2.5 h | first segment of the 24-h campaign, stopped after L5 overflows at 0-4 % idle CPU; not used |
| `l1l5_24h_20261224_2359` | 24 Dec 23:59 | 13.1 h | simultaneous run 4: the 12.8-h segment 00:01-12:52 gives -3.23 m (Fig. 8); at 12:52 NVS-02 (PRN 11) was first decoded, at 13:04 an RF/power fault stopped both front ends |
| `l1l5_11h_20261225_1313` | 25 Dec 13:13 | partial | restart after the fault; L5 HackRF lost by USB disconnect at 14:36; not used |
| `l1l5_9h_20261225_1442` | 25 Dec 14:42 | 4 min | retry, stopped; not used |

The article's statistics on these runs come from `analysis/l1l5_uncertainty.py` and
`analysis/make_fig_l1l5_acf.py` / `make_fig_l1l5_timeseries.py`, which read the copies of `l1l5_paired.csv`
in `../l1l5/`.
