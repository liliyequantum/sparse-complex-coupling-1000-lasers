# Sparse Complex Coupling Synchronizes 1000 Disordered Semiconductor Lasers

MATLAB code and simulated data for the paper

> Li-Li Ye, Nathan Vigne, Hui Cao, and Ying-Cheng Lai,
> *Sparse Complex Coupling Synchronizes 1000 Disordered Semiconductor Lasers* (2026).

We optimize sparse coupling networks of `M = 24 ... 1000` diode lasers,
modelled by the Lang-Kobayashi (LK) equations, with a four-stage
physics-informed protocol:

1. **Hub prescription**: a hub network that pairs oppositely detuned lasers.
2. **Random rewiring** of a fraction of its links.
3. **Genetic algorithm** (GA) on ring-connected islands.
4. **Coupling-phase transfer**: phases on the existing links that remove the
   synchronization ceiling of real coupling.

This repository holds the code that produced every data set, the plotting
script of every figure, and a per-figure index (`figures/`). The simulated
data (about 1.7 GB) are on Zenodo; see [Data](#data).

---

## Quick start

1. **Main-text figures.** Clone this repository and run, in
   MATLAB,

   ```matlab
   cd figures
   make_main_figures  % redraws Figs. 1-3 from the data pack in this repository
   ```

   `figures/main_figures_data/main_figures_data.mat` (9 MB) holds the
   variables of the Zenodo data files that the plotting scripts of Figs. 1-3
   read, values unchanged, and nothing else (the time trace of Fig. 3(c) is
   cut to the plotted window 350-400 ns). It was made from the full data by
   `build_main_figures_data.m` in the same folder. The original plotting
   scripts run unchanged on it; Figs. 1 and 3 come out pixel-identical to the
   published ones, Fig. 2 with the same data and a legend in place of the
   curve labels.
2. **Get the data.** Download the data from Zenodo,
   <https://doi.org/10.5281/zenodo.18472237>, and unzip them into the
   repository root, so that the folders land where
   [`DATA_MANIFEST.md`](DATA_MANIFEST.md) lists them (for example
   `stage_3_piga_sparse/data_piga/`).
3. **All figures in one go.**

   ```matlab
   cd figures
   make_all_figures   % Figs. 1-3 and S1-S17 (no S6, a schematic), 10-20 min
   ```

   It first checks the data files each figure reads
   (`figures/required_data.txt`), names the missing ones and the Zenodo link,
   and skips the figures without data (Figs. 1-3 then come from the data
   pack). Each MATLAB window (86 in all) is saved as
   `figures/redrawn/<fig>/<fig>_run<r>_<n>.png` and closed.
4. **Redraw one figure.** Every figure has a folder in `figures/`:

   ```matlab
   cd figures/fig3
   make_fig3          % redraws Fig. 3 from the released data
   ```

   `make_<fig>(true)` also rewrites `<fig>_source_data.mat/.txt`, the
   plotted arrays of that figure.
5. **Find out where a figure comes from.** Open `figures/<fig>/README.md`.
   It names the plotting script, the simulation script and the data files of
   that figure.

**Requirements.** MATLAB R2025b or R2026a; no toolbox is required. With the
Parallel Computing Toolbox, the GA scripts evaluate the population with
`parfor` when `n_cores > 1`; otherwise they run serially.

**How to run scripts.** Always `cd` into a script's own folder first. The
scripts reach the shared solvers in the repository root with `addpath('../')`
(`addpath('../../')` in the `SM/` folders) and the data of other stages through
relative paths. The `run_*.sh` files are
the batch launchers used for the paper (`matlab -batch` with `nohup`/`taskset`,
or Slurm for `*_slurm.sh`); they record the parameters, and every job can also
be started by hand with the MATLAB call they print.

---

## Repository layout

```
.                                   shared solvers and network builders (see below)
├── freq_disorders/                 frequency detunings of the lasers (input of every stage)
├── stage_1_2_connect_frac_scan/    Stage 1 (hub scan), Stage 2 (rewiring), Erdős-Rényi benchmark
├── stage_3_piga_sparse/            Stage 3: genetic algorithm; degree distributions (Fig. S17)
├── stage_3_weight_tuning_M1000/    M = 1000 weight tuning of the Stage-3 optimum (Fig. 2(c)), Fig. 3, Fig. S16
├── stage_4_phase_transfer/         Stage 4: phase transfer; phase prediction, Table S1, Figs. S5, S15
├── SM/                             studies shown mainly in the Supplemental Material
│   ├── beyond_unit_binary_links/   M = 100: link strength kappa and weight tuning (Figs. 1, 2(b), S11-S14)
│   ├── hub_scan/                   Stage 1 at several link strengths kappa (Fig. S10)
│   ├── robust/                     robustness to noise, detuning drift, wiring and phase errors (Fig. S4)
│   └── ga_complex_small_SI/        M = 20, four laser/oscillator models (Figs. S1-S3)
├── figures/                        one folder per paper figure: the published figure file, README,
│                                   make script, source data, PowerPoint layout of multi-panel figures
└── DATA_MANIFEST.md                every data folder with its size and content
```

In each pipeline folder the code sits at the top level and the data sit in
the `data_*/` or `*_results/` subfolders.

### Shared code in the repository root

| File | What it does |
|---|---|
| `lk_dde23_sparse.m` | Solves the LK equations (Eq. (1) of the main text, without noise) with `dde23`. The coupling term is `C*E(t-tau)`; `C` is a sparse strict-upper matrix (real, symmetric coupling) or a full matrix (complex coupling). |
| `lk_dde23_sparse_phase_opt.m` | The same solver with three optional `params` fields: per-laser initial phases `init_phase` (rad; default 0), run length `max_t` (ns; default 100) and a linear coupling switch-on `ramp_t` (ns; default 0 = off, not used by the released scripts). Used by Stage 4, the phase-pattern runs and the complex-coupling robustness scans. |
| `lk_abm4milshtein_sparse.m` | Stochastic LK equations with spontaneous-emission and carrier noise, integrated with a fourth-order Adams-Bashforth-Moulton/Milstein scheme. Used for Fig. S4(a). |
| `calculateSpatialCoherence_sparse.m` | **The fitness function.** Diode parameters of the main text (`alpha = 5`, `tau = 3 ns`, `J0 = 4 J_th`); integrates to 100 ns and returns the order parameter `<S>` averaged over `t in [50, 100] ns`. |
| `time_evolution_sparse.m`, `time_evolution_sparse_abm.m` | Same parameters; return the full time traces `E_p(t)`, `N_p(t)`, `S(t)`. |
| `physics_informed_coupling.m` | Stage 1: hub matrix with the reciprocal degree distribution `n_p = floor(c/p)` at a target connectivity `chi`. |
| `random_coupling.m` | Erdős-Rényi (ER) benchmark matrices at a fixed connectivity. |
| `flip_random_sparse.m` | Stage 2 and GA mutation: random link swaps that keep the number of links. |
| `flip_legacy.m` | The earlier version of `flip_random_sparse` (with an index bug in `k2upper`) that generated the released Stage-2/Stage-3 data; see [Notes](#notes-on-the-archive). |

---

## The pipeline

| Stage | Folder | Run | Output (in the folder) |
|---|---|---|---|
| 1. Hub prescription: `<S>` versus connectivity `chi` | `stage_1_2_connect_frac_scan/` | `connect_scan(M, r, chi_start, chi_step, chi_end)`; `run_connect_scan.sh` | `data_connect_scan/` |
| ER benchmark: 100 random graphs per `chi` | `stage_1_2_connect_frac_scan/` | `random_coupling_scan(M, r, ...)`; `run_random_coupling_scan.sh` | `data_random_coupling_scan/` |
| 2. Random rewiring: 1000 rewirings per fraction `0:0.05:1` | `stage_1_2_connect_frac_scan/` | `frac_scan(M, r, chi_shift_idx, frac)`; `run_frac_scan.sh` or `run_frac_scan_slurm.sh`; then `frac_scan_pro(M, r)` aggregates | `data_frac_scan_pro/` |
| 3. Genetic algorithm: population 200 on 4 islands, 500 generations | `stage_3_piga_sparse/` | `build_adjMatrix_rand_top(M, r)` builds the initial population from the best Stage-2 samples; `piga_sparse(M, r, r, n_cores, 'large_lasers')`; `run_piga_sparse.sh` or `run_piga_sparse_slurm.sh` | `adjMatrix_rand_top/`, `data_piga/` |
| 4. Phase transfer | `stage_4_phase_transfer/` | `phase_transfer_run.m` (set `M`, `num_rng_w`, `cores`): run 1 with the binary `K`; measure the link mismatches; solve `L psi = b`; run 2 with `K e^{i(psi_q - psi_p)}` | `phase_transfer_results/` |
| Weight tuning at `M = 1000` | `stage_3_weight_tuning_M1000/` | `piga_sparse_weighted_M1000.m`; `run_piga_sparse_weighted_M1000.sh`. Weight GA on the Stage-3 link support of `rngw 701`, budgets `rho = K_tot/K_0 = 0.5 ... 1` | `data_piga_weighted_M1000/` |
| Phase transfer on the weighted `M = 1000` optimum (Fig. 3) | `stage_3_weight_tuning_M1000/` | `phase_transfer_weighted_run.m`: 400-ns run with the tuned real weights; frequency-lock check over `[350, 400]` ns; `psi` **predicted** from the detunings (Eq. (S7.48) of the SM, `s_p = Delta_p - mean(Delta)`, weighted Laplacian); 400-ns run with `K e^{i(psi_q - psi_p)}` | `phase_transfer_weighted_results/` |

**Which GA run each figure uses at `M = 1000`.** Fig. 2(c) shows the weight-GA
runs continued to 1600-2000 generations (`*_final.mat` and `*_ckpt.mat`).
Fig. 3 and Fig. S16 used earlier checkpoints of the same runs, kept as
`*_ckpt_gen<N>.mat`; the run scripts select them with `use_paper_ckpt = true`.
Fig. 3 uses `rho = 0.7` after 1550 generations (GA `<S> = 0.9126`); its
phase-transfer loop residual is `rms eps = 6.9e-8` rad.

---

## Figure index

Each published figure file is in its folder `figures/<fig>/`, whose `README.md`
gives the full list of scripts and data files of that figure.

### Main text

| Figure | Plotting script | Data |
|---|---|---|
| Fig. 1: schematic of the protocol, drawn from `M = 100` data (`kappa = 0.5`, `rngw 201`, 994 links) | `figures/fig1/plot_fig1_overview_v2.m` | `SM/beyond_unit_binary_links/data_phase_pattern/`, `freq_disorders/M_100/` |
| Fig. 2: (a) the four stages versus `M`; (b, c) weight tuning at `M = 100` and `M = 1000` | `figures/fig2/fig2_scaling.m` | (a) `stage_1_2_connect_frac_scan/data_*`, `stage_3_piga_sparse/data_piga`, `stage_4_phase_transfer/phase_transfer_results`; (b) `SM/beyond_unit_binary_links/data_piga_gen_500`, `data_piga_gen_1000`; (c) `stage_3_weight_tuning_M1000/data_piga_weighted_M1000` |
| Fig. 3: phase transfer at `M = 1000`, `rho = 0.7` | `stage_3_weight_tuning_M1000/phase_transfer_weighted_plot.m` | `stage_3_weight_tuning_M1000/phase_transfer_weighted_results/` |

### Supplementary Material

| Figure | Plotting script | Simulation script | Data |
|---|---|---|---|
| S1(a-d): `<S>` versus coupling budget, frequency-proportional coupling, four models, `M = 20` | `SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/plot_S1.m` | `run.sh` in the same folder (`coupling_topology` -> `freq_prop` -> `exp_sync`) | `freq_prop_scan_fix_init_S1/*_data/` |
| S1(e-h): GA on continuous real couplings, `M = 20` | `SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m` | `ga_complex_small.m`, `run_ga_complex_small_{diode,vcsel,kuramoto}.sh` (5 seeds) | `GA_complex_small/*_balanced/` |
| S2, S3: phase transfer of the diode and VCSEL optima | `SM/ga_complex_small_SI/GA_complex_small/phase_transfer_plot.m` | `phase_transfer_run.m` | `GA_complex_small/phase_transfer_results/` |
| S4: robustness | `SM/robust/plot_noise.m`, `plot_perb_frequency.m`, `plot_flip_coupling.m`, `plot_perb_phase.m` | `noise_scan.m`, `perturb_frequency.m`, `flip_coupling_matrix.m`, `perturb_coupling_phase.m` (+ `run_*.sh`) | `SM/robust/data_*/` |
| S5: random initial phases, binary optimum, `M = 100` | `stage_4_phase_transfer/predicted_phase_random_init_plot_bin3.m` | `predicted_phase_random_init_bin3_T100.m` | `phase_transfer_results/` |
| S6: schematic of the pipeline | none (drawn by hand) | | |
| S7: Stages 1-3 at `M = 1000` (`rngw 701`) | `figures/figS07/supp_stage123.m` | Stages 1-3 | `stage_1_2_connect_frac_scan/data_*`, `stage_3_piga_sparse/data_piga` |
| S8: rewiring fraction, `M = 500, 800, 1000` | `stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m` | Stage 2 | `stage_1_2_connect_frac_scan/data_frac_scan_pro/` |
| S9: optimal connectivity versus `1/(M-1)` | `figures/figS09/supp_connectivity_scaling.m` | Stages 1, 2, ER | `stage_1_2_connect_frac_scan/data_*` |
| S10: Stage 1 at `kappa = 0.5 ... 1.5` | `SM/hub_scan/connect_scan_plot.m` (a-f), `kappa_chi_star_vs_M_plot.m` (g) | `SM/hub_scan/connect_scan.m` (`physics_informed_coupling_kappa.m`), `run_connect_scan.sh` | `SM/hub_scan/data_connect_scan/` |
| S11: Stages 1-3 at `kappa = 0.5, 1, 1.5`, `M = 100` | `SM/beyond_unit_binary_links/frac_connect_plot.m` (a-c), `piga_binary_convergence_plot.m` (d-f) | `frac_scan.m`, `frac_scan_pro.m`, `piga_sparse_binary.m` (+ `run_*.sh`) | `SM/beyond_unit_binary_links/data_frac_scan*/`, `data_piga_gen_500/` |
| S12: phase transfer of the binary optima | `SM/beyond_unit_binary_links/piga_binary_phase_pattern_plot.m` | `piga_binary_phase_pattern_run.m` | `SM/beyond_unit_binary_links/data_phase_pattern/` |
| S13: weight tuning, `rho = 0.5 ... 1`, `M = 100` | `SM/beyond_unit_binary_links/piga_weighted_convergence_plot.m` | `piga_sparse_weighted.m` (500 generations), `piga_sparse_weighted_continue.m` (to 1000) | `data_piga_gen_500/`, `data_piga_gen_1000/` |
| S14: phase transfer of the weighted optima | `SM/beyond_unit_binary_links/piga_weighted_phase_pattern_plot.m` | `piga_weighted_phase_pattern_run.m` | `SM/beyond_unit_binary_links/data_phase_pattern/` |
| S15: random initial phases, weighted optima, `M = 100` | `stage_4_phase_transfer/predicted_phase_random_init_plot.m` | `predicted_phase_random_init_long_wt20.m` | `phase_transfer_results/` |
| S16: random initial phases, weighted optima, `M = 1000` | `stage_3_weight_tuning_M1000/supp_initial_phase_M1000_plot.m` | `predicted_phase_random_init_M1000.m` (`run_predicted_phase_random_init_M1000.sh`) | `stage_3_weight_tuning_M1000/phase_transfer_weighted_results/` |
| S17: degree distributions, `M = 500, 800, 1000` | `stage_3_piga_sparse/network_plot_1.m` | Stages 1-3, ER | `stage_1_2_connect_frac_scan/data_*`, `stage_3_piga_sparse/`; cached in `stage_3_piga_sparse/network_plot.mat` |
| Table S1 and Sec. S7-D/E (phases predicted from the detunings) | `stage_4_phase_transfer/table_rows_M100_M1000.m` | `predicted_phase_run.m` (log in `predicted_phase_run.log`) | `phase_transfer_results/` |

Figs. 2, S1, S4, S8, S10-S14 and S17 were assembled from panels written by
these scripts (Fig. 2 also has hand-placed curve labels), so a redrawn panel
matches the paper but the page layout may differ slightly.

---

## Details for reproducing the simulations

### Frequency disorder

`freq_disorders/freq_disorder_gen.m` draws `Delta_p ~ N(0, 14^2) rad/ns`,
sorts the detunings and writes
`freq_disorders/M_<M>/freq_disorder_M_<M>_num_rng_w_<r>_std_w_14.mat`.
The realization index is `r = (i-1)*100 + k` for the `i`-th size in
`M = 24, 50, 100, 200, 300, 500, 800, 1000`; for example `r = 1, 2, ...` for
`M = 24`, `201, 202, ...` for `M = 100` and `701, 702, ...` for `M = 1000`.
The script writes 100 realizations per size; the paper uses the first 20
(`k = 1..20`, Stage 1 in Fig. 2(a) and Fig. S9), and the first three
(`k = 1, 2, 3`) everywhere else. Only these 20 per size are released.

**`rngw 701`.** Fig. S7, Table S1 and the `M = 1000` case of
`predicted_phase_run.m` use realization 701, the only `M = 1000` realization
whose Stage-2 scan covers the full connectivity range (19 values of `chi`;
702 and 703 were scanned only around the optimum). Its Stage-3 optimum has
connectivity 1.166 % and loop residual `rms eps = 5.6e-5` rad; it is also the
link support tuned in Fig. 2(c) and Fig. 3. The Stage-3 optima of 702 and
703 have connectivity 1.244 % and 1.241 %.

### Scan grids (Stage 1 and ER benchmark)

| `M` | Stage-1 `chi` grid | ER `chi` grid | GA `n_cores` in the file name |
|---|---|---|---|
| 24, 50 | `0:0.01:0.7` | `0.1:0.01:0.5`, `0.1:0.01:0.3` | 1 |
| 100 | `0:0.005:0.5` | `0.05:0.005:0.2` | 2 |
| 200 | `0:0.0025:0.25` | `0.025:0.0025:0.1` | 11 |
| 300 | `0:0.0025:0.2` | `0.01:0.0025:0.06` | 16 |
| 500 | `0:0.0015:0.15` | `0.01:0.0015:0.04` | 16 |
| 800 | `0:0.001:0.1` | `0.005:0.001:0.02` | 20 |
| 1000 | `0:0.001:0.1` | `0.005:0.001:0.02` | 32 |

The GA evaluates fitness with `parfor`; the `data_piga` file names carry the
worker count (`n_cores`), which the plotting scripts need to find the files.

### GA settings (`case_type` presets of the same algorithm)

| Preset | Used for | Mutation | Elite | Migration |
|---|---|---|---|---|
| `'large_lasers'` | Stage 3, `stage_3_piga_sparse/piga_sparse.m` (Sec. S3) | 5 %, flips of up to 5 % of the links | 4 per island | every 20 generations, replaces the worst 10 % |
| `'local_minima'` | binary GA of Fig. S11, `SM/beyond_unit_binary_links/piga_sparse_binary.m` | 10 %, flips of up to 10 % of the links | 4 | every 20 generations, replaces the worst 30 % by rewirings of up to 20 % of the best matrix; three seeds, best shown |
| `'balanced'` | weight GA of Fig. S13 and `M = 1000` (`piga_sparse_weighted*.m`) | 15 %, relative Gaussian weight perturbations of 15 % on up to 30 % of the links | 4 | every 10 generations |

### Main output variables

| File | Variables |
|---|---|
| `data_connect_scan/connect_scan_M_<M>_rngw_<r>.mat` | `chis`, `chi_real_array`, `A_list`, `S_array` |
| `data_frac_scan_pro/M_<M>_rngw_<r>.mat` | `chi_sel_values`, `chi_shift_values`, `frac_array`, `S_cell{i}` (21 x 1000 `<S>` samples), `S_max_array`, `frac_star_array` |
| `data_piga/piga_sparse_M_<M>_rng_<r>_n_cores<c>.mat` | `best_fitness`, `best_of_run.adj/val/gen` |
| `phase_transfer_results/phase_transfer_run_M<M>_rng<r>.mat` | `psi`, `lp`, `lq`, `dm1`, `dpsi`, `eps_link`, `res_rms`, `wbar1`, `S1`, `S3`, `aveS1`, `aveS3`, `cosOm_*`, `dvphi_*` |
| `phase_transfer_weighted_results/phase_transfer_weighted_M1000_rng701_bfrac_0.7.mat` | `w_link`, `psi`, `pred`, `corr_pred`, `psi_meas`, `lock1`, `lock3`, `S1`, `S3`, `cosOm_*` |

### Settings of the Fig. S1 scans

Fig. S1(a-d): forward sweep only; every coupling budget `kbar` is integrated
from the same fixed initial state (free-running lasers with equal phases);
`<S>` is averaged over `[100, 200]` ns, and for the Kuramoto model
`<S> = <r>^2` over the second half of the run. All models use the `M = 20`
detunings of `SM/ga_complex_small_SI/freq_disorders/M_20/` (`rng 1234`).
Fig. S1(e-h): diode `alpha 5, tau 3, K 7`; VCSEL `alpha 2, tau 1, K 10` and
`alpha 0, tau 0.1, K 20`; Kuramoto `K 20`; panels show the mean `|K_pq|` over
five seeds. The GA (`'balanced'` preset: population 200, 600 generations, 4
islands) starts from random matrices (`init_mode = 'warm'`: 600 matrices with
amplitudes `|N(0,1) + i N(0,1)|`, rescaled to the budget, of which the best
200 form the first population), so no hub or pairing structure is imposed.
The same five optima per model are used for the phase transfer of Figs. S2, S3.

---

## Notes on the archive

* **Reconstructed processing scripts.** `stage_1_2_connect_frac_scan/frac_scan_pro.m` and
  `stage_3_piga_sparse/build_adjMatrix_rand_top.m` were written afterwards to document
  two steps whose original scripts were not kept: aggregating the Stage-2
  output into `data_frac_scan_pro/`, and building the Stage-3 initial
  population `adjMatrix_rand_top/`.
  * `frac_scan_pro.m` reproduces the released aggregated files exactly
    (checked for `M = 24` and `M = 1000`). The raw per-file Stage-2 output
    (`stage_1_2_connect_frac_scan/data_frac_scan/`, about 5000 small files) is not
    included; `S_cell` in the aggregated files holds every sample.
  * `build_adjMatrix_rand_top.m` rebuilds the population from the best
    Stage-2 samples at the optimal connectivity with
    `flip_random_sparse(A_hub, frac, seed)`, the recipe also used by
    `SM/beyond_unit_binary_links/piga_sparse_binary.m`. The released
    `adjMatrix_rand_top` files were collected at and around the optimal
    rewiring fraction with the earlier flip function (`flip_legacy.m`), so
    they share the best matrix and the connectivity but not every seed. They
    are the populations the Stage-3 runs of the paper started from.
* **Legacy flip.** Because of the `flip_legacy.m` index bug, the link counts of
  the Stage-2/Stage-3 data of the `kappa` study drift a few percent above the
  nominal `chi`; `SM/beyond_unit_binary_links/piga_binary_convergence_plot.m`
  reports the drift. The connectivities quoted in the SM are the actual ones
  of the optimized matrices.
* **Paths.** Only relative paths were changed when the archive was assembled:
  `stage_4_phase_transfer/phase_transfer_run.m` uses `../` (it was run one
  level deeper); the two `predicted_phase_random_init_plot*.m` scripts write
  their PDF into `./phase_transfer_results/`, and
  `stage_3_weight_tuning_M1000/supp_initial_phase_M1000_plot.m` writes into
  `./phase_transfer_weighted_results/`. `freq_prop_scan_fix_init_S1/`
  (Fig. S1(a-d)) lives under `SM/ga_complex_small_SI/`, next to the
  `freq_disorders/M_20/` file it reads.

---

## Data

* **Code:** <https://github.com/liliyequantum/sparse-complex-coupling-1000-lasers>
* **Code archive:** Zenodo, <https://doi.org/10.5281/zenodo.25259660>
  (release v1.0 of this repository).
* **Data:** Zenodo, <https://doi.org/10.5281/zenodo.18472237>. This DOI always
  resolves to the latest version of the record; the version for this paper is
  v2.0, <https://doi.org/10.5281/zenodo.25259709>, and contains every folder
  listed in [`DATA_MANIFEST.md`](DATA_MANIFEST.md) (807 `.mat` files, about
  1.7 GB, CC-BY-4.0).
* **License:** code MIT ([`LICENSE.txt`](LICENSE.txt)); data CC-BY-4.0.

Unzip the data into the repository root; the folder paths in the archive
match the paths in this repository. The plotted arrays of every figure
(`figures/<fig>/<fig>_source_data.mat`, at most about 11 MB each) are part of
this repository and need no other file. `.gitignore` keeps every other
`.mat` file out of git, so the data folders can sit in a clone without being
committed.

---

## Citation

If you use this code or data, please cite the paper and the archives:

* Li-Li Ye, Nathan Vigne, Hui Cao, and Ying-Cheng Lai, *Sparse Complex
  Coupling Synchronizes 1000 Disordered Semiconductor Lasers* (2026).
* Li-Li Ye, Code for "Sparse Complex Coupling Synchronizes 1000 Disordered
  Semiconductor Lasers", Zenodo, v1.0 (2026),
  <https://doi.org/10.5281/zenodo.25259660>.
* Li-Li Ye, Simulation data for "Sparse Complex Coupling Synchronizes 1000
  Disordered Semiconductor Lasers", Zenodo, v2.0 (2026),
  <https://doi.org/10.5281/zenodo.25259709>.
