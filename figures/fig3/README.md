# Fig. 3 - `fig3_phase_transfer.pdf`

Tailored coupling-phase correction on the weight-tuned optimum, M = 1000, rho = 0.7, rngw 701

Figure as published: [fig3_phase_transfer.pdf](fig3_phase_transfer.pdf).

## Reproduce

```matlab
cd figures/fig3
make_fig3          % redraw with the original plotting script(s)
make_fig3(true)    % also rewrite fig3_source_data.mat/.txt
```

`make_fig3` needs the Zenodo data. Without them, [`../make_main_figures.m`](../make_main_figures.m) redraws Figs. 1-3 with the same plotting script from the small data pack in [`../main_figures_data/`](../main_figures_data/) (in this repository).

Runs:
- (a)-(c): [stage_3_weight_tuning_M1000/phase_transfer_weighted_plot.m](../../stage_3_weight_tuning_M1000/phase_transfer_weighted_plot.m)

## Source data

[fig3_source_data.mat](fig3_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [fig3_source_data.txt](fig3_source_data.txt) lists the contents.

## Plotting code
- [stage_3_weight_tuning_M1000/phase_transfer_weighted_plot.m](../../stage_3_weight_tuning_M1000/phase_transfer_weighted_plot.m) -> `phase_transfer_weighted_results/fig3_phase_transfer_weighted.pdf`, renamed to `fig3_phase_transfer.pdf` for the paper.

## Simulation code
- [stage_3_weight_tuning_M1000/phase_transfer_weighted_run.m](../../stage_3_weight_tuning_M1000/phase_transfer_weighted_run.m) (400-ns run with real tuned weights, psi predicted from detunings, 400-ns run with complex coupling)
- Upstream: [stage_3_weight_tuning_M1000/piga_sparse_weighted_M1000.m](../../stage_3_weight_tuning_M1000/piga_sparse_weighted_M1000.m) (weight GA at rho = 0.7 on the Stage-3 rngw-701 support)

## Data
- [stage_3_weight_tuning_M1000/phase_transfer_weighted_results](../../stage_3_weight_tuning_M1000/phase_transfer_weighted_results) (`phase_transfer_weighted_M1000_rng701_bfrac_0.7.mat`)
- [stage_3_weight_tuning_M1000/data_piga_weighted_M1000](../../stage_3_weight_tuning_M1000/data_piga_weighted_M1000)

## Notes
- Fig. 3 uses the rho = 0.7 optimum after 1550 generations (GA ⟨S⟩ = 0.9126), kept as `data_piga_weighted_M1000/piga_weighted_M_1000_rngw_701_kappa_1_bfrac_0.7_ckpt_gen1550.mat`; `phase_transfer_weighted_run.m` selects it (`use_paper_ckpt = true`). The point at rho = 0.7 in Fig. 2(c) is the same GA continued to 2000 generations (⟨S⟩ = 0.9204).
- The script writes `fig3_phase_transfer_weighted.pdf`; the paper file `fig3_phase_transfer.pdf` is that output renamed.

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
