function src = make_figS13(save_source_data)
%MAKE_FIGS13 Redraw Fig. S13 (supp_weighted_kappa_1.pdf) from the released data.
%   Weight tuning between Stages 3 and 4 (M = 100): best <S> vs rho, weight matrices at rho = 0.6
%   make_figS13         runs the original plotting script(s) listed below
%   make_figS13(true)   also records every plotted array in
%                      figS13_source_data.mat and figS13_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS13', 'figure', 'Fig. S13', 'file', 'supp_weighted_kappa_1.pdf');

runs = fig_run('(a)-(c) figures 2-4, (d)-(f) figure 5', ...
    'SM/beyond_unit_binary_links/piga_weighted_convergence_plot.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
