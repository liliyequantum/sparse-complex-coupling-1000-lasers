function src = make_figS12(save_source_data)
%MAKE_FIGS12 Redraw Fig. S12 (supp_kappa_2.pdf) from the released data.
%   Stage-4 phase transfer for the binary optima of Fig. S11 (M = 100)
%   make_figS12         runs the original plotting script(s) listed below
%   make_figS12(true)   also records every plotted array in
%                      figS12_source_data.mat and figS12_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS12', 'figure', 'Fig. S12', 'file', 'supp_kappa_2.pdf');

runs = fig_run('(a)-(f)', ...
    'SM/beyond_unit_binary_links/piga_binary_phase_pattern_plot.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
