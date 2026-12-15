function make_main_figures
%MAKE_MAIN_FIGURES Redraw the main-text Figs. 1-3 without the Zenodo data.
%   make_main_figures   (or press Run in the MATLAB editor)
%
%   Uses only main_figures_data/main_figures_data.mat (9 MB, in this
%   repository): the variables of the Zenodo data files that the plotting
%   scripts of Figs. 1-3 read, and nothing else (made by
%   main_figures_data/build_main_figures_data.m). The original plotting
%   scripts run unchanged on these values:
%     Fig. 1  figures/fig1/plot_fig1_overview_v2.m
%     Fig. 2  figures/fig2/fig2_scaling.m
%     Fig. 3  stage_3_weight_tuning_M1000/phase_transfer_weighted_plot.m
%   To do this, the data and the three scripts are written into a temporary
%   copy of the repository folders, which is deleted at the end.
%
%   The figures stay open and are also saved as
%     figures/fig1/fig1_overview_v2_redrawn.pdf/.png
%     figures/fig2/fig2_scaling_budget_redrawn.pdf
%     figures/fig3/fig3_phase_transfer_redrawn.pdf/.png
%   Fig. 1 and Fig. 3 match the published figures; Fig. 2 shows the same
%   data, with a legend where the paper has curve labels.
%
%   With the full Zenodo data in place, figures/make_all_figures.m redraws
%   every figure of the paper (main text and SM) from the full data.

here = fileparts(mfilename('fullpath'));
addpath(here);                            % run_figure_scripts, fig_run
root = fullfile(here, '..');
pack = fullfile(here, 'main_figures_data', 'main_figures_data.mat');
if exist(pack, 'file') ~= 2
    error('make_main_figures:pack', 'data pack not found: %s', pack);
end
P = load(pack, 'files');

% temporary repository copy: the data files at their usual paths, holding
% only the stored variables, and the three plotting scripts
tmp = tempname;
mkdir(tmp);
cleaner = onCleanup(@() rmdir(tmp, 's'));
for k = 1:numel(P.files)
    f = fullfile(tmp, P.files(k).path);
    if ~isfolder(fileparts(f)), mkdir(fileparts(f)); end
    S = P.files(k).data; %#ok<NASGU>
    save(f, '-struct', 'S', '-v7');
end

figs = { ...
    'fig1', 'Fig. 1', 'fig1_overview_v2.pdf', 'figures/fig1/plot_fig1_overview_v2.m', ...
        {'figures/fig1/fig1_overview_v2_redrawn.pdf',  'figures/fig1/fig1_overview_v2_redrawn.pdf'; ...
         'figures/fig1/fig1_overview_v2_redrawn.png',  'figures/fig1/fig1_overview_v2_redrawn.png'}; ...
    'fig2', 'Fig. 2', 'fig2_scaling_budget.pdf', 'figures/fig2/fig2_scaling.m', ...
        {'figures/fig2/fig2_scaling_budget_redrawn.pdf', 'figures/fig2/fig2_scaling_budget_redrawn.pdf'}; ...
    'fig3', 'Fig. 3', 'fig3_phase_transfer.pdf', ...
        'stage_3_weight_tuning_M1000/phase_transfer_weighted_plot.m', ...
        {'stage_3_weight_tuning_M1000/phase_transfer_weighted_results/fig3_phase_transfer_weighted.pdf', ...
             'figures/fig3/fig3_phase_transfer_redrawn.pdf'; ...
         'stage_3_weight_tuning_M1000/phase_transfer_weighted_results/fig3_phase_transfer_weighted.png', ...
             'figures/fig3/fig3_phase_transfer_redrawn.png'}};

for i = 1:size(figs, 1)
    [id, name, file, script, outs] = figs{i, :};
    if ~isfolder(fileparts(fullfile(tmp, script))), mkdir(fileparts(fullfile(tmp, script))); end
    copyfile(fullfile(root, script), fullfile(tmp, script));
    info = struct('id', id, 'figure', name, 'file', file);
    run_figure_scripts(tmp, fig_run('(a)-(c)', script), info, false, '');
    keep_open(name);
    for j = 1:size(outs, 1)
        copyfile(fullfile(tmp, outs{j, 1}), fullfile(root, outs{j, 2}));
    end
    fprintf('%s saved as %s\n', name, strjoin(outs(:, 2)', ', '));
end
fprintf('\nDone: Figs. 1-3 redrawn from %s\n', pack);
end

function keep_open(name)
% Show the new figure windows and hide their handles, so that the "close all"
% at the start of the next plotting script leaves them open.
f = findobj(groot, '-depth', 1, 'Type', 'figure');   % visible handles only
for k = 1:numel(f)
    set(f(k), 'Visible', 'on', 'Name', name, 'NumberTitle', 'off', ...
        'IntegerHandle', 'off', 'HandleVisibility', 'off');
end
end
