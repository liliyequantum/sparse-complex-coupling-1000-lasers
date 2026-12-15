# Fig. S7 - `supp_stage123.pdf`

Stages 1-3 for M = 1000 (rngw 701): ⟨S⟩ vs chi, rewiring clouds, GA learning curve, final matrix

Figure as published: [supp_stage123.pdf](supp_stage123.pdf).

## Reproduce

```matlab
cd figures/figS07
make_figS07          % redraw with the original plotting script(s)
make_figS07(true)    % also rewrite figS07_source_data.mat/.txt
```

Runs:
- (a)-(d): [supp_stage123.m](supp_stage123.m)

## Source data

[figS07_source_data.mat](figS07_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS07_source_data.txt](figS07_source_data.txt) lists the contents.

## Plotting code
- [supp_stage123.m](supp_stage123.m) (in this folder) -> `supp_stage123_redrawn.pdf` and `.png` in this folder (pixel-identical to the published `supp_stage123.pdf`, which is never overwritten).

## Simulation code
- (a) [stage_1_2_connect_frac_scan/connect_scan.m](../../stage_1_2_connect_frac_scan/connect_scan.m), [stage_1_2_connect_frac_scan/random_coupling_scan.m](../../stage_1_2_connect_frac_scan/random_coupling_scan.m), [stage_1_2_connect_frac_scan/frac_scan.m](../../stage_1_2_connect_frac_scan/frac_scan.m) + [stage_1_2_connect_frac_scan/frac_scan_pro.m](../../stage_1_2_connect_frac_scan/frac_scan_pro.m)
- (b) [stage_1_2_connect_frac_scan/frac_scan.m](../../stage_1_2_connect_frac_scan/frac_scan.m)
- (c,d) [stage_3_piga_sparse/piga_sparse.m](../../stage_3_piga_sparse/piga_sparse.m) + `run_piga_sparse.sh` (initial population [stage_3_piga_sparse/build_adjMatrix_rand_top.m](../../stage_3_piga_sparse/build_adjMatrix_rand_top.m))
- Shared solvers (repository root): [lk_dde23_sparse.m](../../lk_dde23_sparse.m) (LK equations, dde23), [calculateSpatialCoherence_sparse.m](../../calculateSpatialCoherence_sparse.m) (fitness ⟨S⟩ over t in [50,100] ns), [time_evolution_sparse.m](../../time_evolution_sparse.m), [physics_informed_coupling.m](../../physics_informed_coupling.m) (Stage-1 hub), [random_coupling.m](../../random_coupling.m) (ER), [flip_random_sparse.m](../../flip_random_sparse.m) (Stage-2 swaps). Frequency disorder: [freq_disorders/freq_disorder_gen.m](../../freq_disorders/freq_disorder_gen.m).

## Data
- [stage_1_2_connect_frac_scan/data_connect_scan](../../stage_1_2_connect_frac_scan/data_connect_scan)
- [stage_1_2_connect_frac_scan/data_frac_scan_pro](../../stage_1_2_connect_frac_scan/data_frac_scan_pro)
- [stage_1_2_connect_frac_scan/data_random_coupling_scan](../../stage_1_2_connect_frac_scan/data_random_coupling_scan)
- [stage_3_piga_sparse/data_piga](../../stage_3_piga_sparse/data_piga)

## Notes
- Panel (b) spreads the 1000 samples per rewiring fraction by a random horizontal jitter; the source data also store `x_unjittered` (fraction in %).

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
