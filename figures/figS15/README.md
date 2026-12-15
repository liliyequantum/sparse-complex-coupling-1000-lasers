# Fig. S15 - `supp_initial_phase.pdf`

Robustness of tailored phases to initial phases, weighted optima M = 100 (kappa = 1), rho = 0.5-1

Figure as published: [supp_initial_phase.pdf](supp_initial_phase.pdf).

## Reproduce

```matlab
cd figures/figS15
make_figS15          % redraw with the original plotting script(s)
make_figS15(true)    % also rewrite figS15_source_data.mat/.txt
```

Runs:
- (a)-(c): [stage_4_phase_transfer/predicted_phase_random_init_plot.m](../../stage_4_phase_transfer/predicted_phase_random_init_plot.m)

## Source data

[figS15_source_data.mat](figS15_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS15_source_data.txt](figS15_source_data.txt) lists the contents.

## Plotting code
- [stage_4_phase_transfer/predicted_phase_random_init_plot.m](../../stage_4_phase_transfer/predicted_phase_random_init_plot.m) -> `./phase_transfer_results/supp_initial_phase.pdf`

## Simulation code
- [stage_4_phase_transfer/predicted_phase_random_init_long_wt20.m](../../stage_4_phase_transfer/predicted_phase_random_init_long_wt20.m)

## Data
- [stage_4_phase_transfer/phase_transfer_results](../../stage_4_phase_transfer/phase_transfer_results) (`predicted_phase_random_init_long_wt20.mat`)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
