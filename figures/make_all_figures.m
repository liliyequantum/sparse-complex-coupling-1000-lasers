function status = make_all_figures(ids)
%MAKE_ALL_FIGURES Redraw every figure of the paper (Figs. 1-3, S1-S17) in one go.
%   make_all_figures            (or press Run in the MATLAB editor)
%   make_all_figures({'fig3', 'figS16'})   only the figures listed
%
%   Runs figures/<fig>/make_<fig>.m for each figure, i.e. the original
%   plotting scripts on the simulated data. Fig. S6 is a schematic with no
%   data and is not drawn.
%
%   DATA. The simulated data (about 1.7 GB) are not in this repository but
%   on Zenodo:   https://doi.org/10.5281/zenodo.18472237
%   Download the archive(s) and unzip them into the repository root (the
%   folder that holds this figures/ folder), so that for example
%   stage_1_2_connect_frac_scan/data_connect_scan/ sits next to the code.
%   make_all_figures first checks the files each figure reads (list:
%   required_data.txt) and skips a figure whose data are missing. Figs. 1-3
%   are then drawn with make_main_figures.m from the small data pack in
%   this repository (main_figures_data/), which needs no Zenodo data.
%
%   OUTPUT. The 18 figures open 86 MATLAB windows (single panels, several
%   seeds). Each window is saved as figures/redrawn/<fig>/<fig>_run<r>_<n>.png
%   and then closed. The plotting scripts also write their usual PDF/PNG
%   files, as listed in figures/<fig>/README.md. Every figure takes seconds
%   to a few minutes; the whole set takes about 10-20 minutes.
%
%   status = make_all_figures(...) returns one row per figure.

here = fileparts(mfilename('fullpath'));
root = fileparts(here);                 % repository root
addpath(here);
all_ids = {'fig1', 'fig2', 'fig3', 'figS01', 'figS02', 'figS03', 'figS04', ...
    'figS05', 'figS07', 'figS08', 'figS09', 'figS10', 'figS11', 'figS12', ...
    'figS13', 'figS14', 'figS15', 'figS16', 'figS17'};
if nargin < 1 || isempty(ids), ids = all_ids; end
ids = cellstr(ids);
bad = setdiff(ids, all_ids);
if ~isempty(bad)
    error('make_all_figures:id', 'unknown figure id(s): %s (Fig. S6 has no script)', ...
        strjoin(bad, ', '));
end
main_ids = {'fig1', 'fig2', 'fig3'};

%% data check
txt = splitlines(strtrim(fileread(fullfile(here, 'required_data.txt'))));
txt = txt(~startsWith(txt, '%'));
parts = split(txt, sprintf('\t'));
present = cellfun(@(p) exist(fullfile(root, p), 'file') == 2, parts(:, 2));
nmiss = zeros(1, numel(ids));
for i = 1:numel(ids)
    nmiss(i) = nnz(strcmp(parts(:, 1), ids{i}) & ~present);
end
if any(nmiss)
    fprintf(['\n================================================================\n' ...
        ' %d of %d data files are missing (%d of %d figures affected).\n' ...
        ' The simulated data (about 1.7 GB) are on Zenodo:\n' ...
        '     https://doi.org/10.5281/zenodo.18472237\n' ...
        ' Download the archive(s) and unzip them into the repository root\n' ...
        '     %s\n' ...
        ' so that e.g. stage_1_2_connect_frac_scan/data_connect_scan/ sits\n' ...
        ' next to the code, then run make_all_figures again.\n' ...
        ' Figs. 1-3 are drawn now from the small data pack in this repository\n' ...
        ' (make_main_figures.m); the other figures without data are skipped.\n' ...
        '================================================================\n'], ...
        nnz(~present(ismember(parts(:, 1), ids))), nnz(ismember(parts(:, 1), ids)), ...
        nnz(nmiss), numel(ids), root);
    first = find(~present & ismember(parts(:, 1), ids), 1);
    fprintf(' first missing file: %s\n\n', parts{first, 2});
end

%% draw
outroot = fullfile(here, 'redrawn');
setappdata(groot, 'run_figure_scripts_after_run', @(id, r) save_windows(outroot, id, r));
cleaner = onCleanup(@() setappdata(groot, 'run_figure_scripts_after_run', []));
for i = 1:numel(ids)                     % remove windows saved by an earlier call
    if isfolder(fullfile(outroot, ids{i})), rmdir(fullfile(outroot, ids{i}), 's'); end
end
added = {};

status = table(ids(:), repmat({''}, numel(ids), 1), zeros(numel(ids), 1), ...
    zeros(numel(ids), 1), 'VariableNames', {'figure', 'result', 'windows', 'seconds'});
pack_done = false;
for i = 1:numel(ids)
    id = ids{i};
    t0 = tic;
    try
        if nmiss(i) == 0
            close all force
            d = fullfile(here, id);
            if ~contains([pathsep path pathsep], [pathsep d pathsep])
                addpath(d);
                added{end+1} = d; %#ok<AGROW>
            end
            feval(['make_' id]);  %#ok<FVAL>
            result = 'ok';
        elseif ismember(id, main_ids)
            if ~pack_done        % make_main_figures draws Figs. 1-3 together
                close all force
                make_main_figures;
                pack_done = true;
            end
            result = 'ok, from the GitHub data pack';
        else
            result = sprintf('skipped: %d data files missing', nmiss(i));
        end
    catch ME
        result = ['error: ' ME.message];
        fprintf(2, '[%s] %s\n', id, result);
    end
    close all force
    status.result{i} = result;
    status.seconds(i) = round(toc(t0));
end
if ~isempty(added), rmpath(added{:}); end
for i = 1:numel(ids)
    status.windows(i) = numel(dir(fullfile(outroot, ids{i}, '*.png')));
end

fprintf('\n%-8s %-36s %8s %8s\n', 'figure', 'result', 'windows', 'seconds');
for i = 1:height(status)
    fprintf('%-8s %-36s %8d %8d\n', status.figure{i}, status.result{i}, ...
        status.windows(i), status.seconds(i));
end
fprintf('\nWindows saved in %s\n', fullfile(outroot, '<fig>'));
if any(nmiss)
    fprintf(['Data missing: get them from https://doi.org/10.5281/zenodo.18472237 ' ...
        '(unzip into the repository root).\n']);
end
end

function save_windows(outroot, id, r)
% Save every open figure window of run r of figure id as PNG, then close it.
f = findall(groot, 'Type', 'figure');
if isempty(f), return; end
num = arrayfun(@(h) double(h.Number), f, 'ErrorHandler', @(varargin) inf);
[~, order] = sort(num);
f = f(order);
d = fullfile(outroot, id);
if ~isfolder(d), mkdir(d); end
for k = 1:numel(f)
    file = fullfile(d, sprintf('%s_run%d_%d.png', id, r, k));
    try
        exportgraphics(f(k), file, 'Resolution', 200);
    catch
        saveas(f(k), file);
    end
end
close(f, 'force');
end
