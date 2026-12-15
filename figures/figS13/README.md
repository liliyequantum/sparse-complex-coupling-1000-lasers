# Fig. S13 - `supp_weighted_kappa_1.pdf`

Weight tuning between Stages 3 and 4 (M = 100): best ⟨S⟩ vs rho, weight matrices at rho = 0.6

Figure as published: [supp_weighted_kappa_1.pdf](supp_weighted_kappa_1.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_weighted_kappa_1.pptx](supp_weighted_kappa_1.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS13
make_figS13          % redraw with the original plotting script(s)
make_figS13(true)    % also rewrite figS13_source_data.mat/.txt
```

Runs:
- (a)-(c) figures 2-4, (d)-(f) figure 5: [SM/beyond_unit_binary_links/piga_weighted_convergence_plot.m](../../SM/beyond_unit_binary_links/piga_weighted_convergence_plot.m)

## Source data

[figS13_source_data.mat](figS13_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS13_source_data.txt](figS13_source_data.txt) lists the contents.

## Plotting code
- [SM/beyond_unit_binary_links/piga_weighted_convergence_plot.m](../../SM/beyond_unit_binary_links/piga_weighted_convergence_plot.m) (figures 2-4 = panels a-c, figure 5 = panels d-f)

## Simulation code
- [SM/beyond_unit_binary_links/piga_sparse_weighted.m](../../SM/beyond_unit_binary_links/piga_sparse_weighted.m) + `run_piga_sparse_weighted.sh` (500 generations)
- [SM/beyond_unit_binary_links/piga_sparse_weighted_continue.m](../../SM/beyond_unit_binary_links/piga_sparse_weighted_continue.m) + `run_piga_sparse_weighted_continue.sh` (to 1000 generations)

## Data
- [SM/beyond_unit_binary_links/data_piga_gen_500](../../SM/beyond_unit_binary_links/data_piga_gen_500)
- [SM/beyond_unit_binary_links/data_piga_gen_1000](../../SM/beyond_unit_binary_links/data_piga_gen_1000)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
