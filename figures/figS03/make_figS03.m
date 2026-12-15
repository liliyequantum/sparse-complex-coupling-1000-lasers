function src = make_figS03(save_source_data)
%MAKE_FIGS03 Redraw Fig. S3 (supp_phase_transfer_vcsel.png) from the released data.
%   Stage-4 phase transfer for the continuous VCSEL optimum (M = 20, alpha = 2, tau = 1 ns)
%   make_figS03         runs the original plotting script(s) listed below
%   make_figS03(true)   also records every plotted array in
%                      figS03_source_data.mat and figS03_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS03', 'figure', 'Fig. S3', 'file', 'supp_phase_transfer_vcsel.png');

runs = fig_run('(a)-(f) VCSEL', ...
    'SM/ga_complex_small_SI/GA_complex_small/phase_transfer_plot.m', {'^for c = 1:numel\(cases\)', 'for c = 2'}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
