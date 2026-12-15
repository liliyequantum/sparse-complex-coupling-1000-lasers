# Figures of the paper

One folder per figure of the main text (Figs. 1-3) and of the Supplemental Material (Figs. S1-S17). Each folder holds the figure as published, a README naming its plotting script, simulation scripts and data, a `make_<fig>.m` that redraws it from the released data with the original plotting scripts, and `<fig>_source_data.mat` with every array drawn in it (not for the hand-drawn schematic Fig. S6).

The code and the simulated data stay in the pipeline folders of the repository (one copy each, shared by several figures); these folders only point to them.

```matlab
cd figures
make_main_figures    % Figs. 1-3 from the small data pack in this repository
make_all_figures     % every figure, needs the Zenodo data (https://doi.org/10.5281/zenodo.18472237)

cd figS10
make_figS10          % redraw Fig. S10
make_figS10(true)    % redraw and rewrite figS10_source_data.mat/.txt
```

One-click scripts in this folder:

* `make_main_figures.m` redraws Figs. 1-3 without the Zenodo data. It reads `main_figures_data/main_figures_data.mat` (9 MB): the variables of the Zenodo files that the three plotting scripts read, with unchanged values, and nothing else (Fig. 3(c): the time trace cut to the plotted window 350-400 ns). It writes these into a temporary copy of the repository folders, runs the original plotting scripts there, and deletes the copy. The figures stay open and are saved as `fig1/fig1_overview_v2_redrawn.pdf/.png`, `fig2/fig2_scaling_budget_redrawn.pdf` and `fig3/fig3_phase_transfer_redrawn.pdf/.png`. Figs. 1 and 3 are pixel-identical to the published ones; Fig. 2 shows the same data with a legend where the paper has curve labels. `main_figures_data/build_main_figures_data.m` makes the pack from the full Zenodo data.
* `make_all_figures.m` runs every `make_<fig>.m` (Figs. 1-3, S1-S5, S7-S17). It first checks the data files each figure reads, listed in `required_data.txt`; if some are missing it prints them with the Zenodo link and skips those figures, except Figs. 1-3, which it then draws from the data pack. The plotting scripts open 86 windows in all; each is saved as `redrawn/<fig>/<fig>_run<r>_<n>.png` and closed. `make_all_figures({'fig3','figS16'})` draws only the figures listed.

Helpers in this folder: `run_figure_scripts.m` (runs the plotting scripts, with per-run parameter lines replaced on a temporary copy), `fig_run.m` (describes one run), `extract_plotted_data.m` (records the plotted arrays), `required_data.txt` (data files read by each figure, recorded by tracing every `load` call).

| Folder | Paper | File | Content |
|---|---|---|---|
| [fig1](fig1/README.md) | Fig. 1 | `fig1_overview_v2.pdf` | Physics-informed protocol overview (M = 100, rngw 201, kappa = 0.5 chain) |
| [fig2](fig2/README.md) | Fig. 2 | `fig2_scaling_budget.pdf` | ⟨S⟩\* vs M for Stages 1-4 + ER (a); weight-tuning budget scans for M = 100 (b) and M = 1000 (c) |
| [fig3](fig3/README.md) | Fig. 3 | `fig3_phase_transfer.pdf` | Tailored coupling-phase correction on the weight-tuned optimum, M = 1000, rho = 0.7, rngw 701 |
| [figS01](figS01/README.md) | Fig. S1 | `supp_models.pdf` | Generality of the optimal coupling structure across laser models (M = 20) |
| [figS02](figS02/README.md) | Fig. S2 | `supp_phase_transfer_diode.png` | Stage-4 phase transfer for the continuous diode optimum (M = 20, alpha = 5, tau = 3 ns) |
| [figS03](figS03/README.md) | Fig. S3 | `supp_phase_transfer_vcsel.png` | Stage-4 phase transfer for the continuous VCSEL optimum (M = 20, alpha = 2, tau = 1 ns) |
| [figS04](figS04/README.md) | Fig. S4 | `supp_robust.pdf` | Robustness: noise (a), frequency drift (b), flipped links (c), coupling-phase errors (d); M = 100-1000 |
| [figS05](figS05/README.md) | Fig. S5 | `supp_initial_phase_binary.pdf` | Initial-phase sensitivity of the binary optimum, M = 100, 20 random initial phases |
| [figS06](figS06/README.md) | Fig. S6 | `supp_algorithm.pdf` | Schematic of the four-stage optimization pipeline |
| [figS07](figS07/README.md) | Fig. S7 | `supp_stage123.pdf` | Stages 1-3 for M = 1000 (rngw 701): ⟨S⟩ vs chi, rewiring clouds, GA learning curve, final matrix |
| [figS08](figS08/README.md) | Fig. S8 | `supp_frac.pdf` | Optimal random-rewiring fraction in Stage 2, M = 500/800/1000, three disorder realizations |
| [figS09](figS09/README.md) | Fig. S9 | `supp_connectivity_scaling.pdf` | Optimal connectivity chi\* vs 1/(M-1) for Stage 1, Stage 2 and ER |
| [figS10](figS10/README.md) | Fig. S10 | `supp_kappa_chi_scaling.pdf` | Stage-1 hub structure for link strengths kappa = 0.5-1.5, M = 24 and 1000; kappa·chi\* vs 1/(M-1) |
| [figS11](figS11/README.md) | Fig. S11 | `supp_kappa_1.pdf` | Stages 1-3 for M = 100 at kappa = 0.5, 1.0, 1.5 (rngw 201) |
| [figS12](figS12/README.md) | Fig. S12 | `supp_kappa_2.pdf` | Stage-4 phase transfer for the binary optima of Fig. S11 (M = 100) |
| [figS13](figS13/README.md) | Fig. S13 | `supp_weighted_kappa_1.pdf` | Weight tuning between Stages 3 and 4 (M = 100): best ⟨S⟩ vs rho, weight matrices at rho = 0.6 |
| [figS14](figS14/README.md) | Fig. S14 | `supp_weighted_kappa_2.pdf` | Tailored coupling phases applied to the weighted optima of Fig. S13 |
| [figS15](figS15/README.md) | Fig. S15 | `supp_initial_phase.pdf` | Robustness of tailored phases to initial phases, weighted optima M = 100 (kappa = 1), rho = 0.5-1 |
| [figS16](figS16/README.md) | Fig. S16 | `supp_initial_phase_M1000.pdf` | Initial-phase test of the weight-tuned optima at M = 1000, rho = 0.7-1 |
| [figS17](figS17/README.md) | Fig. S17 | `supp_degree.pdf` | Degree distributions P(k) for ER, Stage 1, 2, 3 at M = 500, 800, 1000 |
