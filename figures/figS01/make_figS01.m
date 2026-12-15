function src = make_figS01(save_source_data)
%MAKE_FIGS01 Redraw Fig. S1 (supp_models.pdf) from the released data.
%   Generality of the optimal coupling structure across laser models (M = 20)
%   make_figS01         runs the original plotting script(s) listed below
%   make_figS01(true)   also records every plotted array in
%                      figS01_source_data.mat and figS01_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS01', 'figure', 'Fig. S1', 'file', 'supp_models.pdf');

runs = fig_run('(a)-(d) <S> vs kbar, four models', ...
    'SM/ga_complex_small_SI/freq_prop_scan_fix_init_S1/plot_S1.m', {}, 0);
runs(end+1) = fig_run('(e) diode, alpha = 5, tau = 3 ns, kbar = 7 (figure 6 = mean |K|)', ...
    'SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m', {}, 0);
runs(end+1) = fig_run('(f) VCSEL, alpha = 2, tau = 1 ns, kbar = 10 (figure 6 = mean |K|)', ...
    'SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m', {'^alpha = 5;', 'alpha = 2;'; '^tau = 3;', 'tau = 1;'; '^laser_type = ''diode'';', 'laser_type = ''vcsel'';'; '^target_K = 7;', 'target_K = 10;'}, 0);
runs(end+1) = fig_run('(g) VCSEL, alpha = 0, tau = 0.1 ns, kbar = 20 (figure 6 = mean |K|)', ...
    'SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m', {'^alpha = 5;', 'alpha = 0;'; '^tau = 3;', 'tau = 0.1;'; '^laser_type = ''diode'';', 'laser_type = ''vcsel'';'; '^target_K = 7;', 'target_K = 20;'}, 0);
runs(end+1) = fig_run('(h) Kuramoto, kbar = 20 (figure 6 = mean |K|)', ...
    'SM/ga_complex_small_SI/GA_complex_small/plot_ga_results_real_matrix.m', {'^alpha = 5;', 'alpha = 0;'; '^tau = 3;', 'tau = 0;'; '^laser_type = ''diode'';', 'laser_type = ''kuramoto'';'; '^target_K = 7;', 'target_K = 20;'}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
