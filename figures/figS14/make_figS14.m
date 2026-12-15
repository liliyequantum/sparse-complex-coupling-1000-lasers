function src = make_figS14(save_source_data)
%MAKE_FIGS14 Redraw Fig. S14 (supp_weighted_kappa_2.pdf) from the released data.
%   Tailored coupling phases applied to the weighted optima of Fig. S13
%   make_figS14         runs the original plotting script(s) listed below
%   make_figS14(true)   also records every plotted array in
%                      figS14_source_data.mat and figS14_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS14', 'figure', 'Fig. S14', 'file', 'supp_weighted_kappa_2.pdf');

runs = fig_run('(a)-(i)', ...
    'SM/beyond_unit_binary_links/piga_weighted_phase_pattern_plot.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
