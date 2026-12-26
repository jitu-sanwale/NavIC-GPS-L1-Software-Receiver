# Reference antenna positions

All position errors and the fixed-position range differences of the article are taken against
reference positions of the antenna phase centre from carrier-phase precise point positioning
(Natural Resources Canada CSRS-PPP), computed from static observations of a Quectel LG290P receiver
connected to the same antenna and RF chain.

| Antenna position | Used for runs | Latitude (deg) | Longitude (deg) | Ellipsoidal height (m) | Source |
|---|---|---|---|---|---|
| First | up to 17 December 2026 | 20.108493703 | 73.953308936 | 532.373 | CSRS-PPP of 6 December 2026 (4-h static, ambiguities fixed; 95 % uncertainty 4.2 cm horizontal, 10.6 cm vertical); default `--ref` of `l1_rx` |
| Second (moved 6.05 m) | from 18 December 2026 | 20.108530031 | 73.953265728 | 532.815 | CSRS-PPP of 18 December 2026 (6-h static, float solution; uncertainty about 6 cm horizontal, 10 cm vertical) |

Second position in ECEF: X 1656376.536, Y 5758739.272, Z 2179166.302 m. Move from the first to the second
position: E -4.519, N +4.022, U +0.442 m (`tools/navic_diff_fixedpos.py --move -4.52,4.02,0.44`).

The CSRS-PPP survey files themselves are kept outside this repository; only the resulting coordinates
are recorded here and in `cpp/src/l1_rx.cpp`.
