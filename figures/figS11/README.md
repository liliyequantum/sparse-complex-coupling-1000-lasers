# Fig. S11 - `supp_kappa_1.pdf`

Stages 1-3 for M = 100 at kappa = 0.5, 1.0, 1.5 (rngw 201)

Figure as published: [supp_kappa_1.pdf](supp_kappa_1.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_kappa_1.pptx](supp_kappa_1.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS11
make_figS11          % redraw with the original plotting script(s)
make_figS11(true)    % also rewrite figS11_source_data.mat/.txt
```

Runs:
- (a)-(c) Stage 1 and Stage 2, kappa = 0.5, 1, 1.5: [SM/beyond_unit_binary_links/frac_connect_plot.m](../../SM/beyond_unit_binary_links/frac_connect_plot.m)
- (d)-(f) Stage-3 matrices: [SM/beyond_unit_binary_links/piga_binary_convergence_plot.m](../../SM/beyond_unit_binary_links/piga_binary_convergence_plot.m)

## Source data

[figS11_source_data.mat](figS11_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS11_source_data.txt](figS11_source_data.txt) lists the contents.

## Plotting code
- (a-c) [SM/beyond_unit_binary_links/frac_connect_plot.m](../../SM/beyond_unit_binary_links/frac_connect_plot.m)
- (d-f) [SM/beyond_unit_binary_links/piga_binary_convergence_plot.m](../../SM/beyond_unit_binary_links/piga_binary_convergence_plot.m)

## Simulation code
- Stage 1: [SM/hub_scan/connect_scan.m](../../SM/hub_scan/connect_scan.m)
- Stage 2: [SM/beyond_unit_binary_links/frac_scan.m](../../SM/beyond_unit_binary_links/frac_scan.m) + `run_frac_scan.sh`, [SM/beyond_unit_binary_links/frac_scan_pro.m](../../SM/beyond_unit_binary_links/frac_scan_pro.m)
- Stage 3: [SM/beyond_unit_binary_links/piga_sparse_binary.m](../../SM/beyond_unit_binary_links/piga_sparse_binary.m) + `run_piga_sparse_binary.sh` (3 GA seeds)

## Data
- [SM/hub_scan/data_connect_scan](../../SM/hub_scan/data_connect_scan)
- [SM/beyond_unit_binary_links/data_frac_scan](../../SM/beyond_unit_binary_links/data_frac_scan)
- [SM/beyond_unit_binary_links/data_frac_scan_pro](../../SM/beyond_unit_binary_links/data_frac_scan_pro)
- [SM/beyond_unit_binary_links/data_piga_gen_500](../../SM/beyond_unit_binary_links/data_piga_gen_500) (`piga_sparse_binary_*`)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
