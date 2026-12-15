# Fig. S2 - `supp_phase_transfer_diode.png`

Stage-4 phase transfer for the continuous diode optimum (M = 20, alpha = 5, tau = 3 ns)

Figure as published: [supp_phase_transfer_diode.png](supp_phase_transfer_diode.png).

## Reproduce

```matlab
cd figures/figS02
make_figS02          % redraw with the original plotting script(s)
make_figS02(true)    % also rewrite figS02_source_data.mat/.txt
```

Runs:
- (a)-(f) diode: [SM/ga_complex_small_SI/GA_complex_small/phase_transfer_plot.m](../../SM/ga_complex_small_SI/GA_complex_small/phase_transfer_plot.m) with `^for c = 1:numel\(cases\)` -> `for c = 1`

## Source data

[figS02_source_data.mat](figS02_source_data.mat) holds every array drawn in the figure, recorded from the plotting scripts themselves: `S = load(...)`, then `S.runs{r}.figures{f}.axes{a}.objects{o}` with fields `x`, `y`, `z`, `c` (as drawn), plus the axes title, labels and panel letter. [figS02_source_data.txt](figS02_source_data.txt) lists the contents.

## Plotting code
- [SM/ga_complex_small_SI/GA_complex_small/phase_transfer_plot.m](../../SM/ga_complex_small_SI/GA_complex_small/phase_transfer_plot.m) -> `phase_transfer_results/supp_phase_transfer_diode.png` (byte-identical to the paper figure)

## Simulation code
- [SM/ga_complex_small_SI/GA_complex_small/phase_transfer_run.m](../../SM/ga_complex_small_SI/GA_complex_small/phase_transfer_run.m) on the GA optima of Fig. S1(e) ([SM/ga_complex_small_SI/GA_complex_small/ga_complex_small.m](../../SM/ga_complex_small_SI/GA_complex_small/ga_complex_small.m))

## Data
- [SM/ga_complex_small_SI/GA_complex_small/phase_transfer_results](../../SM/ga_complex_small_SI/GA_complex_small/phase_transfer_results) (`phase_transfer_run_diode_M20_rng{1..5}.mat`)

Simulation scripts are run from their own folder (they reach the shared solvers with `addpath('../')`); the data folders are on Zenodo, see `DATA_MANIFEST.md`.
