function src = make_figS02(save_source_data)
%MAKE_FIGS02 Redraw Fig. S2 (supp_phase_transfer_diode.png) from the released data.
%   Stage-4 phase transfer for the continuous diode optimum (M = 20, alpha = 5, tau = 3 ns)
%   make_figS02         runs the original plotting script(s) listed below
%   make_figS02(true)   also records every plotted array in
%                      figS02_source_data.mat and figS02_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS02', 'figure', 'Fig. S2', 'file', 'supp_phase_transfer_diode.png');

runs = fig_run('(a)-(f) diode', ...
    'SM/ga_complex_small_SI/GA_complex_small/phase_transfer_plot.m', {'^for c = 1:numel\(cases\)', 'for c = 1'}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
