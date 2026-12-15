# Fig. 2 - `fig2_scaling_budget.pdf`

⟨S⟩\* vs M for Stages 1-4 + ER (a); weight-tuning budget scans for M = 100 (b) and M = 1000 (c)

Figure as published: [fig2_scaling_budget.pdf](fig2_scaling_budget.pdf).

## Reproduce

```matlab
cd figures/fig2
make_fig2          % redraw with the original plotting script(s)
make_fig2(true)    % also rewrite fig2_source_data.mat/.txt
```

`make_fig2` needs the Zenodo data. Without them, [`../make_main_figures.m`](../make_main_figures.m) redraws Figs. 1-3 with the same plotting script from the small data pack in [`../main_figures_data/`](../main_figures_data/) (in this repository).

Runs:
- (a)-(c): [fig2_scaling.m](fig2_scaling.m)

## Source data

[fig2_source_data.mat](fig2_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [fig2_source_data.txt](fig2_source_data.txt) lists the contents.

## Plotting code
- [fig2_scaling.m](fig2_scaling.m) (in this folder) -> `fig2_scaling_budget_redrawn.pdf` in this folder. The data are those of the published figure; no script for the published layout (curve labels instead of a legend, `M` labels inside panels b, c) was kept, so the redrawn file differs in layout only.

## Simulation code
- (a) Stage 1: [stage_1_2_connect_frac_scan/connect_scan.m](../../stage_1_2_connect_frac_scan/connect_scan.m) + `run_connect_scan.sh`; ER: [stage_1_2_connect_frac_scan/random_coupling_scan.m](../../stage_1_2_connect_frac_scan/random_coupling_scan.m); Stage 2: [stage_1_2_connect_frac_scan/frac_scan.m](../../stage_1_2_connect_frac_scan/frac_scan.m) + [stage_1_2_connect_frac_scan/frac_scan_pro.m](../../stage_1_2_connect_frac_scan/frac_scan_pro.m); Stage 3: [stage_3_piga_sparse/piga_sparse.m](../../stage_3_piga_sparse/piga_sparse.m) (initial population [stage_3_piga_sparse/build_adjMatrix_rand_top.m](../../stage_3_piga_sparse/build_adjMatrix_rand_top.m)); Stage 4: [stage_4_phase_transfer/phase_transfer_run.m](../../stage_4_phase_transfer/phase_transfer_run.m)
- (b) M = 100: [SM/beyond_unit_binary_links/piga_sparse_weighted.m](../../SM/beyond_unit_binary_links/piga_sparse_weighted.m) + [SM/beyond_unit_binary_links/piga_sparse_weighted_continue.m](../../SM/beyond_unit_binary_links/piga_sparse_weighted_continue.m) (binary baseline [SM/beyond_unit_binary_links/piga_sparse_binary.m](../../SM/beyond_unit_binary_links/piga_sparse_binary.m))
- (c) M = 1000: [stage_3_weight_tuning_M1000/piga_sparse_weighted_M1000.m](../../stage_3_weight_tuning_M1000/piga_sparse_weighted_M1000.m) + `run_piga_sparse_weighted_M1000.sh`
- Shared solvers (repository root): [lk_dde23_sparse.m](../../lk_dde23_sparse.m) (LK equations, dde23), [calculateSpatialCoherence_sparse.m](../../calculateSpatialCoherence_sparse.m) (fitness ⟨S⟩ over t in [50,100] ns), [time_evolution_sparse.m](../../time_evolution_sparse.m), [physics_informed_coupling.m](../../physics_informed_coupling.m) (Stage-1 hub), [random_coupling.m](../../random_coupling.m) (ER), [flip_random_sparse.m](../../flip_random_sparse.m) (Stage-2 swaps). Frequency disorder: [freq_disorders/freq_disorder_gen.m](../../freq_disorders/freq_disorder_gen.m).

## Data
- [stage_1_2_connect_frac_scan/data_connect_scan](../../stage_1_2_connect_frac_scan/data_connect_scan)
- [stage_1_2_connect_frac_scan/data_frac_scan_pro](../../stage_1_2_connect_frac_scan/data_frac_scan_pro)
- [stage_1_2_connect_frac_scan/data_random_coupling_scan](../../stage_1_2_connect_frac_scan/data_random_coupling_scan)
- [stage_3_piga_sparse/data_piga](../../stage_3_piga_sparse/data_piga)
- [stage_4_phase_transfer/phase_transfer_results](../../stage_4_phase_transfer/phase_transfer_results)
- [SM/beyond_unit_binary_links/data_piga_gen_1000](../../SM/beyond_unit_binary_links/data_piga_gen_1000) / `data_piga_gen_500`
- [stage_3_weight_tuning_M1000/data_piga_weighted_M1000](../../stage_3_weight_tuning_M1000/data_piga_weighted_M1000)

## Notes
- Panel (c) shows the weight GA at M = 1000 continued to 1600-2000 generations (`stage_3_weight_tuning_M1000/data_piga_weighted_M1000/*_final.mat` or `*_ckpt.mat`). The published figure has a different layout (curve labels next to the curves instead of a legend), arranged outside these scripts; `fig2_scaling.m` draws the same data.

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
