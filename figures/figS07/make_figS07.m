function src = make_figS07(save_source_data)
%MAKE_FIGS07 Redraw Fig. S7 (supp_stage123.pdf) from the released data.
%   Stages 1-3 for M = 1000 (rngw 701): <S> vs chi, rewiring clouds, GA learning curve, final matrix
%   make_figS07         runs the original plotting script(s) listed below
%   make_figS07(true)   also records every plotted array in
%                      figS07_source_data.mat and figS07_source_data.txt (this folder)
%
%   The plotting scripts are called unchanged, except for the parameter
%   lines replaced per run (see the runs list), and export their usual
%   PNG/PDF files next to themselves. Run from any folder.

if nargin < 1, save_source_data = false; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));     % run_figure_scripts, fig_run, extract_plotted_data
root = fullfile(here, '..', '..');  % repository root
info = struct('id', 'figS07', 'figure', 'Fig. S7', 'file', 'supp_stage123.pdf');

runs = fig_run('(a)-(d)', ...
    'figures/figS07/supp_stage123.m', {}, 5);

src = run_figure_scripts(root, runs, info, save_source_data, here);
end
