function src = make_figS09(save_source_data)
%MAKE_FIGS09 Redraw Fig. S9 (supp_connectivity_scaling.pdf) from the released data.
%   Optimal connectivity chi* vs 1/(M-1) for Stage 1, Stage 2 and ER
%   make_figS09         runs the original plotting script(s) listed below
%   make_figS09(true)   also records every plotted array in
%                      figS09_source_data.mat and figS09_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS09', 'figure', 'Fig. S9', 'file', 'supp_connectivity_scaling.pdf');

runs = fig_run('single panel', ...
    'figures/figS09/supp_connectivity_scaling.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
