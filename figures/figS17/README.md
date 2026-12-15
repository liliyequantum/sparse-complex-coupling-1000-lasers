# Fig. S17 - `supp_degree.pdf`

Degree distributions P(k) for ER, Stage 1, 2, 3 at M = 500, 800, 1000

Figure as published: [supp_degree.pdf](supp_degree.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_degree.pptx](supp_degree.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS17
make_figS17          % redraw with the original plotting script(s)
make_figS17(true)    % also rewrite figS17_source_data.mat/.txt
```

Runs:
- single panel: [stage_3_piga_sparse/network_plot_1.m](../../stage_3_piga_sparse/network_plot_1.m) with `^save\('network_plot\.mat','-v7\.3'\)` -> `% (cache network_plot.mat not rewritten by make_figS17)`, `^exportgraphics\(h, 'my_plot\.emf'\);` -> `exportgraphics(h, 'my_plot.png', 'Resolution', 300);`

## Source data

[figS17_source_data.mat](figS17_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS17_source_data.txt](figS17_source_data.txt) lists the contents.

## Plotting code
- [stage_3_piga_sparse/network_plot_1.m](../../stage_3_piga_sparse/network_plot_1.m) (writes `my_plot.emf`; cached distributions in `stage_3_piga_sparse/network_plot.mat`)

## Simulation code
- No new simulation - re-analyses the matrices from [stage_1_2_connect_frac_scan/random_coupling_scan.m](../../stage_1_2_connect_frac_scan/random_coupling_scan.m) (ER), [stage_1_2_connect_frac_scan/connect_scan.m](../../stage_1_2_connect_frac_scan/connect_scan.m) (Stage 1), [stage_3_piga_sparse/build_adjMatrix_rand_top.m](../../stage_3_piga_sparse/build_adjMatrix_rand_top.m) (Stage 2), [stage_3_piga_sparse/piga_sparse.m](../../stage_3_piga_sparse/piga_sparse.m) (Stage 3)

## Data
- [stage_1_2_connect_frac_scan/data_random_coupling_scan](../../stage_1_2_connect_frac_scan/data_random_coupling_scan)
- [stage_1_2_connect_frac_scan/data_connect_scan](../../stage_1_2_connect_frac_scan/data_connect_scan)
- [stage_3_piga_sparse/adjMatrix_rand_top](../../stage_3_piga_sparse/adjMatrix_rand_top)
- [stage_3_piga_sparse/data_piga](../../stage_3_piga_sparse/data_piga)

## Notes
- The script recomputes the degree distributions (about a minute per system size); `make_figS17` leaves the cache `stage_3_piga_sparse/network_plot.mat` unchanged.

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
