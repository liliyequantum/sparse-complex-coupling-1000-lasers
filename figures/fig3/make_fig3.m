function src = make_fig3(save_source_data)
%MAKE_FIG3 Redraw Fig. 3 (fig3_phase_transfer.pdf) from the released data.
%   Tailored coupling-phase correction on the weight-tuned optimum, M = 1000, rho = 0.7, rngw 701
%   make_fig3         runs the original plotting script(s) listed below
%   make_fig3(true)   also records every plotted array in
%                      fig3_source_data.mat and fig3_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'fig3', 'figure', 'Fig. 3', 'file', 'fig3_phase_transfer.pdf');

runs = fig_run('(a)-(c)', ...
    'stage_3_weight_tuning_M1000/phase_transfer_weighted_plot.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
