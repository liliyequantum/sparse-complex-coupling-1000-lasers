function src = make_figS04(save_source_data)
%MAKE_FIGS04 Redraw Fig. S4 (supp_robust.pdf) from the released data.
%   Robustness: noise (a), frequency drift (b), flipped links (c), coupling-phase errors (d); M = 100-1000
%   make_figS04         runs the original plotting script(s) listed below
%   make_figS04(true)   also records every plotted array in
%                      figS04_source_data.mat and figS04_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS04', 'figure', 'Fig. S4', 'file', 'supp_robust.pdf');

runs = fig_run('(a) noise R_sp', ...
    'SM/robust/plot_noise.m', {}, 0);
runs(end+1) = fig_run('(b) frequency drift', ...
    'SM/robust/plot_perb_frequency.m', {}, 0);
runs(end+1) = fig_run('(c) flipped links', ...
    'SM/robust/plot_flip_coupling.m', {}, 0);
runs(end+1) = fig_run('(d) coupling-phase errors', ...
    'SM/robust/plot_perb_phase.m', {}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
