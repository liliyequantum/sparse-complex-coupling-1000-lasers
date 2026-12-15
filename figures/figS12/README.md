# Fig. S12 - `supp_kappa_2.pdf`

Stage-4 phase transfer for the binary optima of Fig. S11 (M = 100)

Figure as published: [supp_kappa_2.pdf](supp_kappa_2.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_kappa_2.pptx](supp_kappa_2.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS12
make_figS12          % redraw with the original plotting script(s)
make_figS12(true)    % also rewrite figS12_source_data.mat/.txt
```

Runs:
- (a)-(f): [SM/beyond_unit_binary_links/piga_binary_phase_pattern_plot.m](../../SM/beyond_unit_binary_links/piga_binary_phase_pattern_plot.m)

## Source data

[figS12_source_data.mat](figS12_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS12_source_data.txt](figS12_source_data.txt) lists the contents.

## Plotting code
- [SM/beyond_unit_binary_links/piga_binary_phase_pattern_plot.m](../../SM/beyond_unit_binary_links/piga_binary_phase_pattern_plot.m) -> `piga_binary_phase_pattern_M_100.png`, `piga_binary_phase_matrix_M_100.png`

## Simulation code
- [SM/beyond_unit_binary_links/piga_binary_phase_pattern_run.m](../../SM/beyond_unit_binary_links/piga_binary_phase_pattern_run.m) on the Stage-3 optima of Fig. S11

## Data
- [SM/beyond_unit_binary_links/data_phase_pattern](../../SM/beyond_unit_binary_links/data_phase_pattern) (`piga_binary_phase_pattern_M_100_rngw_201.mat`)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
