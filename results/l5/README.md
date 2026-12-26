# NavIC L5 runs used in the article (L1 against L5)

Outputs of the NavIC/GPS L5 receiver (`l5_rx`, 16 Msps, same antenna and RF chain), copied here as data
so that every number of the article can be recomputed from this repository. The receiver code itself is
not part of this repository. Files larger than 1 MB are xz-compressed (`xz -d file.csv.xz`, or read
directly with `pandas.read_csv("file.csv.xz")`).

| Run | Date (IST) | Use in the article |
|---|---|---|
| `l1l5_live_L5_20261219_2013` | 19 Dec 2026 20:13-21:36, live, scalar tracking, moved antenna | sidereal-paired with the L1 run of 18 Dec (`../live_relocated_20261218_1941`): L1 -2.09, L5 +1.74, L1 - L5 -3.84 m (Table "L1 against L5", first row) |
| `l1l5_scalar_20261207_234412` | 7 Dec 2026 23:44, 15-min recording replayed, first antenna position | L5 PRN 10 - PRN 12 of -1.5 m (footnote a of the same table) |
| `l1l5_scalar_20261208_001312` | 8 Dec 2026 00:13, 15-min recording replayed, first antenna position | L5 PRN 10 - PRN 12 of -2.4 m (footnote a) |

Each run folder holds the receiver outputs (`channels.csv`, `pvt*.csv`, `ephemeris.csv`, `gps_ephemeris.csv`,
`iono.csv`, `state.csv`, `run_info.txt`) and the fixed-position range differences
`l5_diff_fixedpos_gpsiono.csv` (GPS broadcast ionosphere model scaled to L5) and, for the 19 Dec run,
`l5_diff_fixedpos_navicono.csv` (NavIC broadcast model). The `.out` file next to each folder is its console log.

The two raw L5 recordings (`live_L5_20261207_234412_Fs16MHz_IF0.bin`, `live_L5_20261208_001312_Fs16MHz_IF0.bin`)
are listed in `../../data/RAW_IQ_MANIFEST.md`.

Tools: `tools/l5_diff_fixedpos.py`, `tools/compare_l1_l5.py`, `tools/iono_slope.py`,
`tools/compare_broadcast_l1_l5.py`.
