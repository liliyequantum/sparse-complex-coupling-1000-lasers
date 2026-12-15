# Fig. S14 - `supp_weighted_kappa_2.pdf`

Tailored coupling phases applied to the weighted optima of Fig. S13

Figure as published: [supp_weighted_kappa_2.pdf](supp_weighted_kappa_2.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_weighted_kappa_2.pptx](supp_weighted_kappa_2.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS14
make_figS14          % redraw with the original plotting script(s)
make_figS14(true)    % also rewrite figS14_source_data.mat/.txt
```

Runs:
- (a)-(i): [SM/beyond_unit_binary_links/piga_weighted_phase_pattern_plot.m](../../SM/beyond_unit_binary_links/piga_weighted_phase_pattern_plot.m)

## Source data

[figS14_source_data.mat](figS14_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS14_source_data.txt](figS14_source_data.txt) lists the contents.

## Plotting code
- [SM/beyond_unit_binary_links/piga_weighted_phase_pattern_plot.m](../../SM/beyond_unit_binary_links/piga_weighted_phase_pattern_plot.m)

## Simulation code
- [SM/beyond_unit_binary_links/piga_weighted_phase_pattern_run.m](../../SM/beyond_unit_binary_links/piga_weighted_phase_pattern_run.m)

## Data
- [SM/beyond_unit_binary_links/data_phase_pattern](../../SM/beyond_unit_binary_links/data_phase_pattern) (`piga_weighted_phase_pattern_M_100_rngw_201_bfrac_*.mat`)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
