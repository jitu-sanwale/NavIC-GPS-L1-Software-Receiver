# Analysis and figure scripts

Statistics and figures computed from the run outputs in `../results`. Run from the repository root
(Python 3 with numpy and matplotlib; `make_figures.py` also imports `../python/navic_l1`).

| Script | Input | Output |
|---|---|---|
| `make_figures.py` | `results/live_long_20261216_0040`, `live_smooth_20261216_0505`, `cpp_c_targeted` | `analysis/figures/fig_*.pdf` |
| `make_fig_l1l5_acf.py` | `results/l1l5/*/l1l5_paired.csv` | `analysis/figures/fig_l1l5_acf.pdf` |
| `make_fig_l1l5_timeseries.py` | `results/l1l5/l1l5_24h_20261224_2359/l1l5_paired.csv` | `analysis/figures/fig_l1l5_timeseries.pdf` (L1, L5 and L1−L5 over 12.8 h) |
| `l1l5_uncertainty.py` | one or more `l1l5_paired.csv` | mean L1−L5 difference, autocorrelation time, n_eff, standard error, block bootstrap |
| `pvt_rms_stats.py` | `results/live_long_*`, `replay_1800s_novt_20261217_1834` | RMS position-error differences with moving-block bootstrap |
| `geometry_isb.py` | `residuals.csv` of a run (default `results/live_long_20261216_0040`) | expected HDOP/VDOP for GPS only and NavIC+GPS with estimated or fixed ISB |
| `weak_matched.py` | `results/weak_matched_*` run directories and their `.out` logs | loss-of-lock times and C/N0, end of least-squares and vector fixes |
| `spacing_compare.py` | `navic_diff_fixedpos.csv` of the ±1/8- and ±1/4-chip replays | paired change of the PRN 10 − PRN 12 range difference |

```bash
python3 analysis/make_figures.py
python3 analysis/make_fig_l1l5_acf.py
python3 analysis/make_fig_l1l5_timeseries.py
python3 analysis/geometry_isb.py
python3 analysis/geometry_isb.py results/live_long_smooth_20261216_1704
python3 analysis/l1l5_uncertainty.py results/l1l5/*/l1l5_paired.csv
python3 analysis/pvt_rms_stats.py
python3 analysis/weak_matched.py results/weak_matched_scalar_native results/weak_matched_vector_native results/weak_matched_scalar_vthr results/weak_matched_vector_sthr
python3 analysis/spacing_compare.py results/spacing_el1_1800s/navic_diff_fixedpos.csv results/spacing_el2_1800s/navic_diff_fixedpos.csv
```

The raw IQ recordings are not in the repository. `make_figures.py` uses the cached measured correlation
curve `results/cpp_c_targeted/acf_I12_measured.npz` and needs `captures/sky_L1_8M_60s_c.cs8` only if that file is deleted.

Range differences against the surveyed antenna position come from `tools/navic_diff_fixedpos.py`: use
`--move 0,0,0` for runs up to 17 December 2026 and `--move -4.52,4.02,0.44` (antenna relocated) from 18 December.

The Pocket SDR comparison runs (`results/pocketsdr_*`) use `tools/compare_pocketsdr.py` against the
no-vector-tracking replays (`results/replay_*_novt_*`). Each `results/pocketsdr_v023_*/cmd.txt` gives the
Pocket SDR v0.23 command; NavIC L1 pseudoranges need `tools/pocket_trk_navic_l1.conf` and the one-line
RTKLIB change `tools/pocketsdr_rtkcmn_navic_l1.patch`.
