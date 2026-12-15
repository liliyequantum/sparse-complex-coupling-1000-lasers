function src = make_figS10(save_source_data)
%MAKE_FIGS10 Redraw Fig. S10 (supp_kappa_chi_scaling.pdf) from the released data.
%   Stage-1 hub structure for link strengths kappa = 0.5-1.5, M = 24 and 1000; kappa*chi* vs 1/(M-1)
%   make_figS10         runs the original plotting script(s) listed below
%   make_figS10(true)   also records every plotted array in
%                      figS10_source_data.mat and figS10_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS10', 'figure', 'Fig. S10', 'file', 'supp_kappa_chi_scaling.pdf');

runs = fig_run('(a) M = 24, kappa = 0.5', ...
    'SM/hub_scan/connect_scan_plot.m', {'^M = 100;', 'M = 24;'; '^rngw = 201;', 'rngw = 1;'; '^kappa =1;', 'kappa = 0.5;'}, 0);
runs(end+1) = fig_run('(b) M = 24, kappa = 1', ...
    'SM/hub_scan/connect_scan_plot.m', {'^M = 100;', 'M = 24;'; '^rngw = 201;', 'rngw = 1;'; '^kappa =1;', 'kappa = 1;'}, 0);
runs(end+1) = fig_run('(c) M = 24, kappa = 1.5', ...
    'SM/hub_scan/connect_scan_plot.m', {'^M = 100;', 'M = 24;'; '^rngw = 201;', 'rngw = 1;'; '^kappa =1;', 'kappa = 1.5;'}, 0);
runs(end+1) = fig_run('(d) M = 1000, kappa = 0.5', ...
    'SM/hub_scan/connect_scan_plot.m', {'^M = 100;', 'M = 1000;'; '^rngw = 201;', 'rngw = 701;'; '^kappa =1;', 'kappa = 0.5;'}, 0);
runs(end+1) = fig_run('(e) M = 1000, kappa = 1', ...
    'SM/hub_scan/connect_scan_plot.m', {'^M = 100;', 'M = 1000;'; '^rngw = 201;', 'rngw = 701;'; '^kappa =1;', 'kappa = 1;'}, 0);
runs(end+1) = fig_run('(f) M = 1000, kappa = 1.5', ...
    'SM/hub_scan/connect_scan_plot.m', {'^M = 100;', 'M = 1000;'; '^rngw = 201;', 'rngw = 701;'; '^kappa =1;', 'kappa = 1.5;'}, 0);
runs(end+1) = fig_run('(g) kappa*chi* vs 1/(M-1)', ...
    'SM/hub_scan/kappa_chi_star_vs_M_plot.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
