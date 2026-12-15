# Fig. S1 - `supp_models.pdf`

Generality of the optimal coupling structure across laser models (M = 20)

Figure as published: [supp_models.pdf](supp_models.pdf).
The panels exported by the plotting scripts were arranged, and the panel letters added, in PowerPoint: [supp_models.pptx](supp_models.pptx) (saved as PDF from PowerPoint).

## Reproduce

```matlab
cd figures/figS01
make_figS01          % redraw with the original plotting script(s)
make_figS01(true)    % also rewrite figS01_source_data.mat/.txt
```

Runs:
- (a)-(d) ⟨S⟩ vs kbar, four models: [SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/plot_S1.m](../../SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/plot_S1.m)
- (e) diode, alpha = 5, tau = 3 ns, kbar = 7 (figure 6 = mean |K|): [SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m](../../SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m)
- (f) VCSEL, alpha = 2, tau = 1 ns, kbar = 10 (figure 6 = mean |K|): [SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m](../../SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m) with `^alpha = 5;` -> `alpha = 2;`, `^tau = 3;` -> `tau = 1;`, `^laser_type = 'diode';` -> `laser_type = 'vcsel';`, `^target_K = 7;` -> `target_K = 10;`
- (g) VCSEL, alpha = 0, tau = 0.1 ns, kbar = 20 (figure 6 = mean |K|): [SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m](../../SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m) with `^alpha = 5;` -> `alpha = 0;`, `^tau = 3;` -> `tau = 0.1;`, `^laser_type = 'diode';` -> `laser_type = 'vcsel';`, `^target_K = 7;` -> `target_K = 20;`
- (h) Kuramoto, kbar = 20 (figure 6 = mean |K|): [SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m](../../SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m) with `^alpha = 5;` -> `alpha = 0;`, `^tau = 3;` -> `tau = 0;`, `^laser_type = 'diode';` -> `laser_type = 'kuramoto';`, `^target_K = 7;` -> `target_K = 20;`

## Source data

[figS01_source_data.mat](figS01_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS01_source_data.txt](figS01_source_data.txt) lists the contents.

## Plotting code
- (a-d) [SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/plot_S1.m](../../SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/plot_S1.m) -> `Fig_S1_a-d.png` + one PNG per panel
- (e-h) [SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m](../../SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m) (mean |K_pq| over 5 GA seeds)

## Simulation code
- (a-d) [SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/run.sh](../../SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/run.sh) -> `coupling_topology.m`, `freq_prop.m`, `exp_sync.m`
- (e-h) [SM/ga_complex_small_SI/GA_complex_small/ga_complex_small.m](../../SM/ga_complex_small_SI/GA_complex_small/ga_complex_small.m) with `run_ga_complex_small_{diode,vcsel,kuramoto}.sh` (`coupling_type = 'real'`); model fitness functions `diode_/vcsel_/kuramoto_calculateSpatialCoherence_complex.m`

## Data
- [SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1](../../SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1) (`diode_data`, `vcsel_data`, `kuramoto_data`)
- [SM/ga_complex_small_SI/GA_complex_small](../../SM/ga_complex_small_SI/GA_complex_small) (`*_balanced/ga_real_*`)
- [SM/ga_complex_small_SI/freq_disorders](../../SM/ga_complex_small_SI/freq_disorders)

## Notes
- Panels (e)-(h): each run opens one figure per GA seed (1-5); figure 6 is the element-wise mean |K| shown in the paper.
- Panels (e)-(h) show the GA runs started from random matrices (`init_mode = 'warm'` in `ga_complex_small.m`); the same optima feed Figs. S2 and S3. Panel files: figure 6 of each run is exported as `my_plot.png` and placed in the PowerPoint layout of the figure.

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
