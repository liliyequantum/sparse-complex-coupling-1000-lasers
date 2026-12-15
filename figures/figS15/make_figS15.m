function src = make_figS15(save_source_data)
%MAKE_FIGS15 Redraw Fig. S15 (supp_initial_phase.pdf) from the released data.
%   Robustness of tailored phases to initial phases, weighted optima M = 100 (kappa = 1), rho = 0.5-1
%   make_figS15         runs the original plotting script(s) listed below
%   make_figS15(true)   also records every plotted array in
%                      figS15_source_data.mat and figS15_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS15', 'figure', 'Fig. S15', 'file', 'supp_initial_phase.pdf');

runs = fig_run('(a)-(c)', ...
    'stage_4_phase_transfer/predicted_phase_random_init_plot.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
