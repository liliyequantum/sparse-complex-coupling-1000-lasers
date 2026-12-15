function src = make_figS16(save_source_data)
%MAKE_FIGS16 Redraw Fig. S16 (supp_initial_phase_M1000.pdf) from the released data.
%   Initial-phase test of the weight-tuned optima at M = 1000, rho = 0.7-1
%   make_figS16         runs the original plotting script(s) listed below
%   make_figS16(true)   also records every plotted array in
%                      figS16_source_data.mat and figS16_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS16', 'figure', 'Fig. S16', 'file', 'supp_initial_phase_M1000.pdf');

runs = fig_run('(a)-(c)', ...
    'stage_3_weight_tuning_M1000/supp_initial_phase_M1000_plot.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
