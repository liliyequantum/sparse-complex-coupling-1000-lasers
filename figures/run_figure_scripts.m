function src = run_figure_scripts(root, runs, info, save_source_data, outdir)
%RUN_FIGURE_SCRIPTS Run the original plotting scripts of one paper figure.
%   src = run_figure_scripts(root, runs, info, save_source_data, outdir)
%
%   root   repository root (the folder that holds stage_1_2_connect_frac_scan/, ...)
%   runs   struct array made with fig_run: one entry per call of a plotting
%          script. A script whose parameters are set in its first lines
%          (M, rngw, kappa, ...) is run on a temporary copy in which those
%          lines are replaced (fields .subs, regular expressions matched at
%          the start of a line, each replaced once). The copy is written
%          next to the original, so its relative paths still work, and it
%          is deleted afterwards. The original script is never modified.
%   info   struct with fields id, figure, file
%   save_source_data  true: record every plotted object (extract_plotted_data)
%          and write <id>_source_data.mat and <id>_source_data.txt to outdir
%
%   The plotting scripts export their usual PNG/PDF files as before.

if nargin < 4, save_source_data = false; end
src = struct('figure', info.figure, 'paper_file', info.file, ...
    'created', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), ...
    'matlab', version, 'runs', {cell(1, numel(runs))});

for r = 1:numel(runs)
    R = runs(r);
    script = fullfile(root, R.script);
    if exist(script, 'file') ~= 2
        error('run_figure_scripts:missing', 'script not found: %s', script);
    end
    sdir = fileparts(script);
    txt = fileread(script);
    for k = 1:size(R.subs, 1)
        if isempty(regexp(txt, R.subs{k, 1}, 'once', 'lineanchors'))
            error('run_figure_scripts:subs', 'pattern "%s" not found in %s', ...
                R.subs{k, 1}, R.script);
        end
        txt = regexprep(txt, R.subs{k, 1}, R.subs{k, 2}, 'once', 'lineanchors');
    end
    % a fresh file name for every call: MATLAB caches scripts by name, and
    % a reused name could run an earlier temporary copy
    rs = RandStream('mt19937ar', 'Seed', 'shuffle');
    token = sprintf('%s_%d_%s', info.id, r, char('a' + randi(rs, [0 25], 1, 8)));
    tmpname = ['tmp_make_' token];
    tmpfile = fullfile(sdir, [tmpname '.m']);
    fid = fopen(tmpfile, 'w');
    fprintf(fid, 'setappdata(groot, ''run_figure_scripts_token'', ''%s'');\n', token);
    fwrite(fid, txt);
    fclose(fid);
    cleaner = onCleanup(@() delete_if_exists(tmpfile));
    rehash;
    setappdata(groot, 'run_figure_scripts_token', '');

    fprintf('\n[%s] run %d/%d: %s  (%s)\n', info.id, r, numel(runs), R.script, R.panels);
    rng(1);                                   % reproducible jitter, if any
    here = pwd;
    try
        % the scripts start with "clear": run them in a workspace of their own
        run_isolated(tmpfile);
    catch ME
        cd(here);
        clear cleaner
        close all force
        rethrow(ME);
    end
    cd(here);
    clear cleaner
    if ~strcmp(getappdata(groot, 'run_figure_scripts_token'), token)
        close all force
        error('run_figure_scripts:stale', ...
            'MATLAB did not run the intended copy of %s', R.script);
    end

    % make_all_figures.m saves and closes the windows of every run here
    after_run = getappdata(groot, 'run_figure_scripts_after_run');
    if ~save_source_data && ~isempty(after_run)
        after_run(info.id, r);
    end

    if save_source_data
        figs = findall(groot, 'Type', 'figure');
        src.runs{r} = struct('panels', R.panels, 'script', R.script, ...
            'replacements', {R.subs}, ...
            'figures', {extract_plotted_data(figs, R.jitter_step)});
        close(figs);
    end
end

if save_source_data
    matfile = fullfile(outdir, [info.id '_source_data.mat']);
    save(matfile, '-struct', 'src', '-v7');
    write_source_data_index(src, fullfile(outdir, [info.id '_source_data.txt']));
    fprintf('\nsource data written to %s\n', matfile);
end
end

function run_isolated(script_file__)
run(script_file__);
end

function delete_if_exists(f)
if exist(f, 'file') == 2, delete(f); end
end

function write_source_data_index(src, txtfile)
fid = fopen(txtfile, 'w');
c = onCleanup(@() fclose(fid));
fprintf(fid, '%s (%s): plotted data recorded from the plotting scripts\n', ...
    src.figure, src.paper_file);
fprintf(fid, 'created %s with MATLAB %s\n', src.created, src.matlab);
fprintf(fid, ['Load with S = load(''<file>.mat''); S.runs{r}.figures{f}.axes{a}.objects{o}\n' ...
    'Each object holds the arrays exactly as drawn (x, y, z, c, ...).\n\n']);
for r = 1:numel(src.runs)
    R = src.runs{r};
    fprintf(fid, 'runs{%d}: %s  --  %s\n', r, R.panels, R.script);
    for k = 1:size(R.replacements, 1)
        fprintf(fid, '    with "%s" -> "%s"\n', R.replacements{k, 1}, R.replacements{k, 2});
    end
    for f = 1:numel(R.figures)
        F = R.figures{f};
        fprintf(fid, '  figures{%d}: MATLAB figure %s\n', f, F.number);
        for a = 1:numel(F.axes)
            A = F.axes{a};
            fprintf(fid, '    axes{%d}: panel "%s" | title "%s" | x "%s" | y "%s"\n', ...
                a, A.panel_label, oneline(A.title), oneline(A.xlabel), oneline(A.ylabel));
            for o = 1:numel(A.objects)
                O = A.objects{o};
                fprintf(fid, '      objects{%d}: %-10s %s%s\n', o, O.type, describe(O), ...
                    name_part(O));
            end
        end
    end
    fprintf(fid, '\n');
end
end

function s = oneline(s)
s = regexprep(char(s), '\s+', ' ');
end

function s = name_part(O)
s = '';
if isfield(O, 'display_name') && ~isempty(O.display_name)
    s = sprintf('  "%s"', oneline(O.display_name));
elseif isfield(O, 'string') && ~isempty(O.string)
    s = sprintf('  "%s"', oneline(O.string));
end
end

function s = describe(O)
parts = {};
for fn = {'x', 'y', 'z', 'c', 'values', 'bin_edges', 'value'}
    if isfield(O, fn{1}) && ~isempty(O.(fn{1}))
        parts{end+1} = sprintf('%s[%s]', fn{1}, strjoin(arrayfun(@num2str, ...
            size(O.(fn{1})), 'UniformOutput', false), 'x')); %#ok<AGROW>
    end
end
s = strjoin(parts, ' ');
end
