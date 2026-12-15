function src = make_figS11(save_source_data)
%MAKE_FIGS11 Redraw Fig. S11 (supp_kappa_1.pdf) from the released data.
%   Stages 1-3 for M = 100 at kappa = 0.5, 1.0, 1.5 (rngw 201)
%   make_figS11         runs the original plotting script(s) listed below
%   make_figS11(true)   also records every plotted array in
%                      figS11_source_data.mat and figS11_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS11', 'figure', 'Fig. S11', 'file', 'supp_kappa_1.pdf');

runs = fig_run('(a)-(c) Stage 1 and Stage 2, kappa = 0.5, 1, 1.5', ...
    'SM/beyond_unit_binary_links/frac_connect_plot.m', {}, 0);
runs(end+1) = fig_run('(d)-(f) Stage-3 matrices', ...
    'SM/beyond_unit_binary_links/piga_binary_convergence_plot.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
