function src = make_figS08(save_source_data)
%MAKE_FIGS08 Redraw Fig. S8 (supp_frac.pdf) from the released data.
%   Optimal random-rewiring fraction in Stage 2, M = 500/800/1000, three disorder realizations
%   make_figS08         runs the original plotting script(s) listed below
%   make_figS08(true)   also records every plotted array in
%                      figS08_source_data.mat and figS08_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS08', 'figure', 'Fig. S8', 'file', 'supp_frac.pdf');

runs = fig_run('(a) M = 500, rngw 501', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 500;'; '^rngw = 703;', 'rngw = 501;'}, 5);
runs(end+1) = fig_run('(b) M = 500, rngw 502', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 500;'; '^rngw = 703;', 'rngw = 502;'}, 5);
runs(end+1) = fig_run('(c) M = 500, rngw 503', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 500;'; '^rngw = 703;', 'rngw = 503;'}, 5);
runs(end+1) = fig_run('(d) M = 800, rngw 601', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 800;'; '^rngw = 703;', 'rngw = 601;'}, 5);
runs(end+1) = fig_run('(e) M = 800, rngw 602', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 800;'; '^rngw = 703;', 'rngw = 602;'}, 5);
runs(end+1) = fig_run('(f) M = 800, rngw 603', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 800;'; '^rngw = 703;', 'rngw = 603;'}, 5);
runs(end+1) = fig_run('(g) M = 1000, rngw 701', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 1000;'; '^rngw = 703;', 'rngw = 701;'}, 5);
runs(end+1) = fig_run('(h) M = 1000, rngw 702', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 1000;'; '^rngw = 703;', 'rngw = 702;'}, 5);
runs(end+1) = fig_run('(i) M = 1000, rngw 703', ...
    'stage_1_2_connect_frac_scan/fig2b_frac_scan_pro_plot.m', {'^M = 1000;', 'M = 1000;'; '^rngw = 703;', 'rngw = 703;'}, 5);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
