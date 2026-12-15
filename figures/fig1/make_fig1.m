function src = make_fig1(save_source_data)
%MAKE_FIG1 Redraw Fig. 1 (fig1_overview_v2.pdf) from the released data.
%   Physics-informed protocol overview (M = 100, rngw 201, kappa = 0.5 chain)
%   make_fig1         runs the original plotting script(s) listed below
%   make_fig1(true)   also records every plotted array in
%                      fig1_source_data.mat and fig1_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'fig1', 'figure', 'Fig. 1', 'file', 'fig1_overview_v2.pdf');

runs = fig_run('(a)-(c)', ...
    'figures/fig1/plot_fig1_overview_v2.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
