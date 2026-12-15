# Fig. S9 - `supp_connectivity_scaling.pdf`

Optimal connectivity chi\* vs 1/(M-1) for Stage 1, Stage 2 and ER

Figure as published: [supp_connectivity_scaling.pdf](supp_connectivity_scaling.pdf).

## Reproduce

```matlab
cd figures/figS09
make_figS09          % redraw with the original plotting script(s)
make_figS09(true)    % also rewrite figS09_source_data.mat/.txt
```

Runs:
- single panel: [supp_connectivity_scaling.m](supp_connectivity_scaling.m)

## Source data

[figS09_source_data.mat](figS09_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS09_source_data.txt](figS09_source_data.txt) lists the contents.

## Plotting code
- [supp_connectivity_scaling.m](supp_connectivity_scaling.m) (in this folder) -> `supp_connectivity_scaling_redrawn.pdf` in this folder (same as the published `supp_connectivity_scaling.pdf` up to a 1-pt bounding box; the published file is never overwritten).

## Simulation code
- Stage 1 [stage_1_2_connect_frac_scan/connect_scan.m](../../stage_1_2_connect_frac_scan/connect_scan.m), Stage 2 [stage_1_2_connect_frac_scan/frac_scan.m](../../stage_1_2_connect_frac_scan/frac_scan.m) + `frac_scan_pro.m`, ER [stage_1_2_connect_frac_scan/random_coupling_scan.m](../../stage_1_2_connect_frac_scan/random_coupling_scan.m)
- Shared solvers (repository root): [lk_dde23_sparse.m](../../lk_dde23_sparse.m) (LK equations, dde23), [calculateSpatialCoherence_sparse.m](../../calculateSpatialCoherence_sparse.m) (fitness ⟨S⟩ over t in [50,100] ns), [time_evolution_sparse.m](../../time_evolution_sparse.m), [physics_informed_coupling.m](../../physics_informed_coupling.m) (Stage-1 hub), [random_coupling.m](../../random_coupling.m) (ER), [flip_random_sparse.m](../../flip_random_sparse.m) (Stage-2 swaps). Frequency disorder: [freq_disorders/freq_disorder_gen.m](../../freq_disorders/freq_disorder_gen.m).

## Data
- [stage_1_2_connect_frac_scan/data_connect_scan](../../stage_1_2_connect_frac_scan/data_connect_scan)
- [stage_1_2_connect_frac_scan/data_frac_scan_pro](../../stage_1_2_connect_frac_scan/data_frac_scan_pro)
- [stage_1_2_connect_frac_scan/data_random_coupling_scan](../../stage_1_2_connect_frac_scan/data_random_coupling_scan)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
