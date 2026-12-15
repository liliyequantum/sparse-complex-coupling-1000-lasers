function src = make_figS17(save_source_data)
%MAKE_FIGS17 Redraw Fig. S17 (supp_degree.pdf) from the released data.
%   Degree distributions P(k) for ER, Stage 1, 2, 3 at M = 500, 800, 1000
%   make_figS17         runs the original plotting script(s) listed below
%   make_figS17(true)   also records every plotted array in
%                      figS17_source_data.mat and figS17_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS17', 'figure', 'Fig. S17', 'file', 'supp_degree.pdf');

runs = fig_run('single panel', ...
    'stage_3_piga_sparse/network_plot_1.m', {'^save\(''network_plot\.mat'',''-v7\.3''\)', '% (cache network_plot.mat not rewritten by make_figS17)'; '^exportgraphics\(h, ''my_plot\.emf''\);', 'exportgraphics(h, ''my_plot.png'', ''Resolution'', 300);'}, 0);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
