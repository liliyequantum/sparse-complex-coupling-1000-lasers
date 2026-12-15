# Fig. 1 - `fig1_overview_v2.pdf`

Physics-informed protocol overview (M = 100, rngw 201, kappa = 0.5 chain)

Figure as published: [fig1_overview_v2.pdf](fig1_overview_v2.pdf).

## Reproduce

```matlab
cd figures/fig1
make_fig1          % redraw with the original plotting script(s)
make_fig1(true)    % also rewrite fig1_source_data.mat/.txt
```

`make_fig1` needs the Zenodo data. Without them, [`../make_main_figures.m`](../make_main_figures.m) redraws Figs. 1-3 with the same plotting script from the small data pack in [`../main_figures_data/`](../main_figures_data/) (in this repository).

Runs:
- (a)-(c): [plot_fig1_overview_v2.m](plot_fig1_overview_v2.m)

## Source data

[fig1_source_data.mat](fig1_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [fig1_source_data.txt](fig1_source_data.txt) lists the contents.

## Plotting code
- [plot_fig1_overview_v2.m](plot_fig1_overview_v2.m) (in this folder) -> `fig1_overview_v2_redrawn.pdf` and `.png` in this folder (pixel-identical to the published `fig1_overview_v2.pdf`, which is never overwritten).

## Simulation code
- [SM/beyond_unit_binary_links/piga_binary_phase_pattern_run.m](../../SM/beyond_unit_binary_links/piga_binary_phase_pattern_run.m) (Stage-4 phases psi of the kappa = 0.5 binary optimum, the data drawn in panels a-c)
- Upstream binary optimum: [SM/beyond_unit_binary_links/piga_sparse_binary.m](../../SM/beyond_unit_binary_links/piga_sparse_binary.m) (Stage 3), [SM/beyond_unit_binary_links/frac_scan.m](../../SM/beyond_unit_binary_links/frac_scan.m) (Stage 2), [SM/hub_scan/connect_scan.m](../../SM/hub_scan/connect_scan.m) (Stage 1, kappa scan)

## Data
- [SM/beyond_unit_binary_links/data_phase_pattern](../../SM/beyond_unit_binary_links/data_phase_pattern) (`piga_binary_phase_pattern_M_100_rngw_201.mat`)
- [freq_disorders/M_100](../../freq_disorders/M_100)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
