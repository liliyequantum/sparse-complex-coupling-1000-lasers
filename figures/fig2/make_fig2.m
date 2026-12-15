function src = make_fig2(save_source_data)
%MAKE_FIG2 Redraw Fig. 2 (fig2_scaling_budget.pdf) from the released data.
%   <S>* vs M for Stages 1-4 + ER (a); weight-tuning budget scans for M = 100 (b) and M = 1000 (c)
%   make_fig2         runs the original plotting script(s) listed below
%   make_fig2(true)   also records every plotted array in
%                      fig2_source_data.mat and fig2_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'fig2', 'figure', 'Fig. 2', 'file', 'fig2_scaling_budget.pdf');

runs = fig_run('(a)-(c)', ...
    'figures/fig2/fig2_scaling.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
