# Data manifest

The simulated data of the paper are deposited on Zenodo
(<https://doi.org/10.5281/zenodo.18472237>, CC-BY-4.0). Unzip them into the
repository root: every folder below then sits where the scripts expect it.

The archive holds only data that are plotted in the paper, together with the
inputs and intermediate results needed to regenerate them: **807 `.mat`
files, about 1.7 GB.** The plotted arrays of every figure
(`figures/<fig>/<fig>_source_data.mat`, 19 files, 31.5 MB) are part of the
code repository. So is `figures/main_figures_data/main_figures_data.mat`
(9 MB): the variables of the 287 data files read by the plotting scripts of
Figs. 1-3, values unchanged, so that `figures/make_main_figures.m` redraws
the main-text figures without the Zenodo data.

Sizes are in MB = 2^20 bytes and count only the `.mat` files.

---

## Inputs

| Folder | Files | Size | Content | Used for |
|---|---|---|---|---|
| `freq_disorders/M_*` | 160 | 0.5 MB | Sorted Gaussian frequency detunings, sigma = 14 rad/ns: 20 realizations for each of the 8 array sizes `M = 24 ... 1000` (written by `freq_disorder_gen.m`) | every stage |

## Main pipeline, `M = 24 ... 1000`

| Folder | Files | Size | Content | Used for |
|---|---|---|---|---|
| `stage_1_2_connect_frac_scan/data_connect_scan` | 160 | 30.4 MB | Stage 1: `<S>` versus `chi` of the hub matrices (`A_list`), every `M`, 20 realizations | Figs. 2(a), S7, S9, S17 |
| `stage_1_2_connect_frac_scan/data_frac_scan_pro` | 24 | 36.3 MB | Stage 2: `<S>` of 1000 random rewirings per fraction (`0:0.05:1`) at each scanned `chi`, one file per `(M, rngw)` | Figs. 2(a), S7, S8, S9 |
| `stage_1_2_connect_frac_scan/data_random_coupling_scan` | 24 | 0.6 MB | Erdős-Rényi benchmark: `<S>` of 100 random graphs per `chi` | Figs. 2(a), S7, S9, S17 |
| `stage_3_piga_sparse/adjMatrix_rand_top` | 24 | 331.7 MB | Stage 3 initial populations: the 1000 best Stage-2 matrices per `(M, rngw)`, sorted by `<S>` | input of Stage 3; Fig. S17 |
| `stage_3_piga_sparse/data_piga` | 24 | 0.7 MB | Stage 3 results: best fitness per generation and the optimized binary coupling matrix | Figs. 2(a), S4, S7, S17 |
| `stage_3_piga_sparse/network_plot.mat` | 1 | 31.3 MB | Degree distributions of Fig. S17, as computed by `network_plot_1.m` | Fig. S17 |
| `stage_4_phase_transfer/phase_transfer_results` | 27 | 552.4 MB | Stage 4 for every `M` (three realizations each): per-laser phases, link mismatches, `S(t)`, phase patterns. Also the phase-prediction results (Table S1) and the random-initial-phase tests (Figs. S5, S15) | Figs. 2(a), S5, S15, Table S1 |

## Weight tuning and phase transfer at `M = 1000`

| Folder | Files | Size | Content | Used for |
|---|---|---|---|---|
| `stage_3_weight_tuning_M1000/data_piga_weighted_M1000` | 10 | 82.3 MB | Weight-GA runs on the Stage-3 optimum of `rngw 701`, budgets `rho = 0.5 ... 1` (`best_fitness`, `best_of_run.w`, link lists, populations); see below | Figs. 2(c), 3, S16 |
| `stage_3_weight_tuning_M1000/phase_transfer_weighted_results`: `phase_transfer_weighted_M1000_rng701_bfrac_0.7.mat` | 1 | 172.5 MB | 400-ns Stage-4 runs on the `rho = 0.7` weighted optimum: tuned weights, measured and predicted `psi`, lock checks, `S(t)`, `cos Omega_p(t)` over `[0, 400]` ns. **Larger than GitHub's 100 MB file limit.** | Fig. 3 |
| `stage_3_weight_tuning_M1000/phase_transfer_weighted_results`: `predicted_phase_random_init_M1000_bfrac_*.mat` | 6 | 0.6 MB | 20 random-initial-phase 400-ns runs per budget `rho = 0.7 ... 1`: locked frequency, mode index, per-laser frequency spread, `<S>` with five output-phase patterns, measured `psi`. The files for `rho = 0.5, 0.6` hold only the excluded-budget entries | Fig. S16 |

Which files of `data_piga_weighted_M1000` belong to which figure:

* `*_final.mat` (`rho = 0.6, 0.7, 0.8`) and `*_ckpt.mat` (`rho = 0.5, 0.9, 1`):
  the runs continued to 1600-2000 generations, shown in Fig. 2(c).
* `*_ckpt_gen<N>.mat`: earlier checkpoints of the same runs, used for Fig. 3
  (`rho = 0.7` after 1550 generations) and Fig. S16 (`rho = 0.7, 0.8, 0.9, 1`
  after 1550, 1450, 500 and 450 generations).

## Robustness, Fig. S4 (`M = 100 ... 1000`)

| Folder | Files | Size | Content | Used for |
|---|---|---|---|---|
| `SM/robust/data_noise_phase` | 18 | 9.7 MB | `<S>` versus spontaneous-emission rate `R_sp` (10 samples per point) | Fig. S4(a) |
| `SM/robust/data_perbw_phase` | 18 | 14.1 MB | `<S>` versus an additional frequency disorder | Fig. S4(b) |
| `SM/robust/data_flip_coupling_phase` | 18 | 10.0 MB | `<S>` versus the fraction of flipped links | Fig. S4(c) |
| `SM/robust/data_perb_phase` | 18 | 32.3 MB | `<S>` versus Gaussian errors of the coupling phases | Fig. S4(d) |

## Link strength and weight tuning at `M = 100`

| Folder | Files | Size | Content | Used for |
|---|---|---|---|---|
| `SM/hub_scan/data_connect_scan` | 66 | 81.0 MB | Stage-1 scans with link strength `kappa = 0.5:0.1:1.5` | Fig. S10 |
| `SM/beyond_unit_binary_links/data_frac_scan` | 46 | 6.5 MB | Stage-2 scans for `kappa = 0.5, 1, 1.5`, one file per `chi` index (input of `frac_scan_pro.m`) | Fig. S11 |
| `SM/beyond_unit_binary_links/data_frac_scan_pro` | 3 | 6.7 MB | Aggregated Stage-2 scans, one file per `kappa` | Fig. S11 |
| `SM/beyond_unit_binary_links/data_piga_gen_500` | 63 | 160.1 MB | Binary GA optima (3 seeds per `kappa`) and weighted GA runs after 500 generations (3 seeds x 6 budgets x 3 `kappa`), with final populations; the weighted runs are the starting point of `data_piga_gen_1000` | Figs. 2(b), S11, S13 |
| `SM/beyond_unit_binary_links/data_piga_gen_1000` | 54 | 137.3 MB | Weighted GA runs continued to 1000 generations | Figs. 2(b), S13 |
| `SM/beyond_unit_binary_links/data_phase_pattern` | 7 | 0.7 MB | Tailored phases of the binary and weighted optima | Figs. 1, S12, S14 |

## Laser models at `M = 20`, Sec. S1

| Folder | Files | Size | Content | Used for |
|---|---|---|---|---|
| `SM/ga_complex_small_SI/freq_disorders/M_20` | 1 | < 0.1 MB | Detunings of the `M = 20` array, `rng 1234` | Figs. S1-S3 |
| `SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/*_data` | 4 | 0.2 MB | `<S>` versus coupling budget, frequency-proportional coupling, forward sweep from the same fixed initial state | Fig. S1(a-d) |
| `SM/ga_complex_small_SI/GA_complex_small/*_balanced` | 20 | 0.4 MB | GA optima with continuous real couplings (`ga_real_*`, 5 seeds): diode `alpha 5, tau 3`; VCSEL `alpha 2, tau 1` and `alpha 0, tau 0.1`; Kuramoto | Figs. S1(e-h), S2, S3 |
| `SM/ga_complex_small_SI/GA_complex_small/phase_transfer_results` | 10 | 85.7 MB | Phase transfer of the continuous diode and VCSEL optima (5 seeds each) | Figs. S2, S3 |

---

## Total

| | Files | Size |
|---|---|---|
| Data on Zenodo (all tables above) | 807 | 1.7 GB |
| Source data in the code repository (`figures/<fig>/<fig>_source_data.mat`) | 19 | 31.5 MB |
| **All** | **826** | **1.8 GB** |

## File-name conventions

| Token | Meaning |
|---|---|
| `M` | number of lasers |
| `rngw`, `rng`, `num_rng_w` | frequency-disorder realization: `(i-1)*100 + k` for the `i`-th size in `24, 50, 100, 200, 300, 500, 800, 1000` (`k = 1 ... 20`) |
| `n_cores` | parallel workers of the GA run (only part of the file name) |
| `kappa` | link strength in ns^-1 |
| `chi_idx` | index into the Stage-1 `chi` grid |
| `bfrac` | total-coupling ratio `rho = K_tot/K_0` |
