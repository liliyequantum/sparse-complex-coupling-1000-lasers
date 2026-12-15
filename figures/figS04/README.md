# Fig. S4 - `supp_robust.pdf`

Robustness: noise (a), frequency drift (b), flipped links (c), coupling-phase errors (d); M = 100-1000

Figure as published: [supp_robust.pdf](supp_robust.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_robust.pptx](supp_robust.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS04
make_figS04          % redraw with the original plotting script(s)
make_figS04(true)    % also rewrite figS04_source_data.mat/.txt
```

Runs:
- (a) noise R_sp: [SM/robust/plot_noise.m](../../SM/robust/plot_noise.m)
- (b) frequency drift: [SM/robust/plot_perb_frequency.m](../../SM/robust/plot_perb_frequency.m)
- (c) flipped links: [SM/robust/plot_flip_coupling.m](../../SM/robust/plot_flip_coupling.m)
- (d) coupling-phase errors: [SM/robust/plot_perb_phase.m](../../SM/robust/plot_perb_phase.m)

## Source data

[figS04_source_data.mat](figS04_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS04_source_data.txt](figS04_source_data.txt) lists the contents.

## Plotting code
- (a) [SM/robust/plot_noise.m](../../SM/robust/plot_noise.m)
- (b) [SM/robust/plot_perb_frequency.m](../../SM/robust/plot_perb_frequency.m)
- (c) [SM/robust/plot_flip_coupling.m](../../SM/robust/plot_flip_coupling.m)
- (d) [SM/robust/plot_perb_phase.m](../../SM/robust/plot_perb_phase.m)

## Simulation code
- (a) [SM/robust/noise_scan.m](../../SM/robust/noise_scan.m) + `run_noise.sh` (stochastic LK: [time_evolution_sparse_abm.m](../../time_evolution_sparse_abm.m) / [lk_abm4milshtein_sparse.m](../../lk_abm4milshtein_sparse.m))
- (b) [SM/robust/perturb_frequency.m](../../SM/robust/perturb_frequency.m) + `run_perturb_frequency.sh`
- (c) [SM/robust/flip_coupling_matrix.m](../../SM/robust/flip_coupling_matrix.m) + `run_flip_coupling.sh`
- (d) [SM/robust/perturb_coupling_phase.m](../../SM/robust/perturb_coupling_phase.m) + `run_perturb_coupling_phase.sh` ([lk_dde23_sparse_phase_opt.m](../../lk_dde23_sparse_phase_opt.m))
- All start from the Stage-3 optima (`stage_3_piga_sparse/data_piga`) with the Stage-4 phases (`stage_4_phase_transfer/phase_transfer_results`).

## Data
- [SM/robust/data_noise_phase](../../SM/robust/data_noise_phase)
- [SM/robust/data_perbw_phase](../../SM/robust/data_perbw_phase)
- [SM/robust/data_flip_coupling_phase](../../SM/robust/data_flip_coupling_phase)
- [SM/robust/data_perb_phase](../../SM/robust/data_perb_phase)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
