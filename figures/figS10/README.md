# Fig. S10 - `supp_kappa_chi_scaling.pdf`

Stage-1 hub structure for link strengths kappa = 0.5-1.5, M = 24 and 1000; kappa·chi\* vs 1/(M-1)

Figure as published: [supp_kappa_chi_scaling.pdf](supp_kappa_chi_scaling.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_kappa_chi_scaling.pptx](supp_kappa_chi_scaling.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS10
make_figS10          % redraw with the original plotting script(s)
make_figS10(true)    % also rewrite figS10_source_data.mat/.txt
```

Runs:
- (a) M = 24, kappa = 0.5: [SM/hub_scan/connect_scan_plot.m](../../SM/hub_scan/connect_scan_plot.m) with `^M = 100;` -> `M = 24;`, `^rngw = 201;` -> `rngw = 1;`, `^kappa =1;` -> `kappa = 0.5;`
- (b) M = 24, kappa = 1: [SM/hub_scan/connect_scan_plot.m](../../SM/hub_scan/connect_scan_plot.m) with `^M = 100;` -> `M = 24;`, `^rngw = 201;` -> `rngw = 1;`, `^kappa =1;` -> `kappa = 1;`
- (c) M = 24, kappa = 1.5: [SM/hub_scan/connect_scan_plot.m](../../SM/hub_scan/connect_scan_plot.m) with `^M = 100;` -> `M = 24;`, `^rngw = 201;` -> `rngw = 1;`, `^kappa =1;` -> `kappa = 1.5;`
- (d) M = 1000, kappa = 0.5: [SM/hub_scan/connect_scan_plot.m](../../SM/hub_scan/connect_scan_plot.m) with `^M = 100;` -> `M = 1000;`, `^rngw = 201;` -> `rngw = 701;`, `^kappa =1;` -> `kappa = 0.5;`
- (e) M = 1000, kappa = 1: [SM/hub_scan/connect_scan_plot.m](../../SM/hub_scan/connect_scan_plot.m) with `^M = 100;` -> `M = 1000;`, `^rngw = 201;` -> `rngw = 701;`, `^kappa =1;` -> `kappa = 1;`
- (f) M = 1000, kappa = 1.5: [SM/hub_scan/connect_scan_plot.m](../../SM/hub_scan/connect_scan_plot.m) with `^M = 100;` -> `M = 1000;`, `^rngw = 201;` -> `rngw = 701;`, `^kappa =1;` -> `kappa = 1.5;`
- (g) kappa·chi\* vs 1/(M-1): [SM/hub_scan/kappa_chi_star_vs_M_plot.m](../../SM/hub_scan/kappa_chi_star_vs_M_plot.m)

## Source data

[figS10_source_data.mat](figS10_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS10_source_data.txt](figS10_source_data.txt) lists the contents.

## Plotting code
- (a-f) [SM/hub_scan/connect_scan_plot.m](../../SM/hub_scan/connect_scan_plot.m)
- (g) [SM/hub_scan/kappa_chi_star_vs_M_plot.m](../../SM/hub_scan/kappa_chi_star_vs_M_plot.m)

## Simulation code
- [SM/hub_scan/connect_scan.m](../../SM/hub_scan/connect_scan.m) + `run_connect_scan.sh`, using [SM/hub_scan/physics_informed_coupling_kappa.m](../../SM/hub_scan/physics_informed_coupling_kappa.m)

## Data
- [SM/hub_scan/data_connect_scan](../../SM/hub_scan/data_connect_scan) (`connect_scan_M_<M>_rngw_<r>_kappa_<k>.mat`)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
