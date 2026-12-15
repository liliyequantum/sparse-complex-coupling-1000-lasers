# Fig. S8 - `supp_frac.pdf`

Optimal random-rewiring fraction in Stage 2, M = 500/800/1000, three disorder realizations

Figure as published: [supp_frac.pdf](supp_frac.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_frac.pptx](supp_frac.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS08
make_figS08          % redraw with the original plotting script(s)
make_figS08(true)    % also rewrite figS08_source_data.mat/.txt
```

Runs:
- (a) M = 500, rngw 501: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 500;`, `^rngw = 703;` -> `rngw = 501;`
- (b) M = 500, rngw 502: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 500;`, `^rngw = 703;` -> `rngw = 502;`
- (c) M = 500, rngw 503: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 500;`, `^rngw = 703;` -> `rngw = 503;`
- (d) M = 800, rngw 601: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 800;`, `^rngw = 703;` -> `rngw = 601;`
- (e) M = 800, rngw 602: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 800;`, `^rngw = 703;` -> `rngw = 602;`
- (f) M = 800, rngw 603: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 800;`, `^rngw = 703;` -> `rngw = 603;`
- (g) M = 1000, rngw 701: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 1000;`, `^rngw = 703;` -> `rngw = 701;`
- (h) M = 1000, rngw 702: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 1000;`, `^rngw = 703;` -> `rngw = 702;`
- (i) M = 1000, rngw 703: [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) with `^M = 1000;` -> `M = 1000;`, `^rngw = 703;` -> `rngw = 703;`

## Source data

[figS08_source_data.mat](figS08_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS08_source_data.txt](figS08_source_data.txt) lists the contents.

## Plotting code
- [stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m](../../stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m) (one panel per (M, rngw), PNG to `frac_scan_pro_plot/`)

## Simulation code
- [stage_1_2_connect_frac_scan/frac_scan.m](../../stage_1_2_connect_frac_scan/frac_scan.m) + `run_frac_scan.sh` / `run_frac_scan_slurm.sh` (1000 swaps per fraction), aggregated by [stage_1_2_connect_frac_scan/frac_scan_pro.m](../../stage_1_2_connect_frac_scan/frac_scan_pro.m); Stage-1 baseline [stage_1_2_connect_frac_scan/connect_scan.m](../../stage_1_2_connect_frac_scan/connect_scan.m)
- Shared solvers (repository root): [lk_dde23_sparse.m](../../lk_dde23_sparse.m) (LK equations, dde23), [calculateSpatialCoherence_sparse.m](../../calculateSpatialCoherence_sparse.m) (fitness ⟨S⟩ over t in [50,100] ns), [time_evolution_sparse.m](../../time_evolution_sparse.m), [physics_informed_coupling.m](../../physics_informed_coupling.m) (Stage-1 hub), [random_coupling.m](../../random_coupling.m) (ER), [flip_random_sparse.m](../../flip_random_sparse.m) (Stage-2 swaps). Frequency disorder: [freq_disorders/freq_disorder_gen.m](../../freq_disorders/freq_disorder_gen.m).

## Data
- [stage_1_2_connect_frac_scan/data_frac_scan_pro](../../stage_1_2_connect_frac_scan/data_frac_scan_pro) (rngw 501-503, 601-603, 701-703)

## Notes
- Each panel spreads the 1000 samples per rewiring fraction by a random horizontal jitter; the source data also store `x_unjittered` (fraction in %).

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
