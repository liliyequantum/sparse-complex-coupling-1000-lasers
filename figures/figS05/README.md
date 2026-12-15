# Fig. S5 - `supp_initial_phase_binary.pdf`

Initial-phase sensitivity of the binary optimum, M = 100, 20 random initial phases

Figure as published: [supp_initial_phase_binary.pdf](supp_initial_phase_binary.pdf).

## Reproduce

```matlab
cd figures/figS05
make_figS05          % redraw with the original plotting script(s)
make_figS05(true)    % also rewrite figS05_source_data.mat/.txt
```

Runs:
- (a)-(b): [stage_4_phase_transfer/predicted_phase_random_init_plot_bin3.m](../../stage_4_phase_transfer/predicted_phase_random_init_plot_bin3.m)

## Source data

[figS05_source_data.mat](figS05_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS05_source_data.txt](figS05_source_data.txt) lists the contents.

## Plotting code
- [stage_4_phase_transfer/predicted_phase_random_init_plot_bin3.m](../../stage_4_phase_transfer/predicted_phase_random_init_plot_bin3.m) -> `./phase_transfer_results/supp_initial_phase_binary.pdf`; byte-identical to the published [supp_initial_phase_binary.pdf](supp_initial_phase_binary.pdf) in this folder

## Simulation code
- [stage_4_phase_transfer/predicted_phase_random_init_bin3_T100.m](../../stage_4_phase_transfer/predicted_phase_random_init_bin3_T100.m)

## Data
- [stage_4_phase_transfer/phase_transfer_results](../../stage_4_phase_transfer/phase_transfer_results) (`predicted_phase_random_init_bin3_T100.mat`)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
