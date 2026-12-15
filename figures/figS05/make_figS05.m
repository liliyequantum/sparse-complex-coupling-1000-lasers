function src = make_figS05(save_source_data)
%MAKE_FIGS05 Redraw Fig. S5 (supp_initial_phase_binary.pdf) from the released data.
%   Initial-phase sensitivity of the binary optimum, M = 100, 20 random initial phases
%   make_figS05         runs the original plotting script(s) listed below
%   make_figS05(true)   also records every plotted array in
%                      figS05_source_data.mat and figS05_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS05', 'figure', 'Fig. S5', 'file', 'supp_initial_phase_binary.pdf');

runs = fig_run('(a)-(b)', ...
    'stage_4_phase_transfer/predicted_phase_random_init_plot_bin3.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
