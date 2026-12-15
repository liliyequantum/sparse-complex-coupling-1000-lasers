# Fig. S16 - `supp_initial_phase_M1000.pdf`

Initial-phase test of the weight-tuned optima at M = 1000, rho = 0.7-1

Figure as published: [supp_initial_phase_M1000.pdf](supp_initial_phase_M1000.pdf).

## Reproduce

```matlab
cd figures/figS16
make_figS16          % redraw with the original plotting script(s)
make_figS16(true)    % also rewrite figS16_source_data.mat/.txt
```

Runs:
- (a)-(c): [stage_3_weight_tuning_M1000/supp_initial_phase_M1000_plot.m](../../stage_3_weight_tuning_M1000/supp_initial_phase_M1000_plot.m)

## Source data

[figS16_source_data.mat](figS16_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS16_source_data.txt](figS16_source_data.txt) lists the contents.

## Plotting code
- [stage_3_weight_tuning_M1000/supp_initial_phase_M1000_plot.m](../../stage_3_weight_tuning_M1000/supp_initial_phase_M1000_plot.m) -> writes `stage_3_weight_tuning_M1000/phase_transfer_weighted_results/supp_initial_phase_M1000.pdf`

## Simulation code
- [stage_3_weight_tuning_M1000/predicted_phase_random_init_M1000.m](../../stage_3_weight_tuning_M1000/predicted_phase_random_init_M1000.m) + [stage_3_weight_tuning_M1000/run_predicted_phase_random_init_M1000.sh](../../stage_3_weight_tuning_M1000/run_predicted_phase_random_init_M1000.sh)
- Upstream optima: [stage_3_weight_tuning_M1000/piga_sparse_weighted_M1000.m](../../stage_3_weight_tuning_M1000/piga_sparse_weighted_M1000.m)

## Data
- [stage_3_weight_tuning_M1000/phase_transfer_weighted_results](../../stage_3_weight_tuning_M1000/phase_transfer_weighted_results) (`predicted_phase_random_init_M1000_bfrac_{0.7,0.8,0.9,1}.mat`)

## Notes
- Computed from the same earlier checkpoints as Fig. 3: rho = 0.7, 0.8, 0.9, 1 after 1550, 1450, 500, 450 generations (`*_ckpt_gen<N>.mat`, selected by `predicted_phase_random_init_M1000.m` with `use_paper_ckpt = true`), not from the continued optima of Fig. 2(c).

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
