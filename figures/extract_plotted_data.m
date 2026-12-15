function F = extract_plotted_data(figs, jitter_step)
%EXTRACT_PLOTTED_DATA Record the data of every graphics object in figures.
%   F = extract_plotted_data(figs) returns one struct per figure with its
%   axes (ordered top-left to bottom-right) and, for each axes, the panel
%   label found in its title or text ("(a)", "(b)", ...), labels, limits
%   and every plotted object with the arrays exactly as drawn:
%   line/scatter/area/bar/errorbar/stair: x, y (z, c if present);
%   image/surface: x, y, z, c; patch (shaded bands): x, y;
%   histogram: bin_edges, values; text: string, position.
%
%   F = extract_plotted_data(figs, jitter_step) with jitter_step > 0 adds
%   x_unjittered = round(x/jitter_step)*jitter_step to scatter objects, for
%   scripts that spread overlapping points by a random horizontal jitter.

if nargin < 2 || isempty(jitter_step), jitter_step = 0; end
if isempty(figs), F = {}; return; end
nums = arrayfun(@fig_number, figs);
[~, ord] = sort(nums);
figs = figs(ord);
F = cell(1, numel(figs));
for i = 1:numel(figs)
    fig = figs(i);
    s = struct('number', num2str(fig_number(fig)), 'name', char(fig.Name), ...
        'axes', {{}});
    axs = [findall(fig, 'Type', 'axes'); findall(fig, 'Type', 'polaraxes')];
    if ~isempty(axs)
        pos = zeros(numel(axs), 2);
        for a = 1:numel(axs)
            p = getpixelposition(axs(a), true);
            pos(a, :) = [-round(p(2) + p(4)), round(p(1))];   % top first, then left
        end
        [~, ao] = sortrows(pos);
        axs = axs(ao);
    end
    s.axes = cell(1, numel(axs));
    for a = 1:numel(axs)
        s.axes{a} = axes_record(axs(a), jitter_step);
    end
    F{i} = s;
end
end

function n = fig_number(fig)
n = fig.Number;
if isempty(n), n = inf; end
end

function A = axes_record(ax, jitter_step)
A = struct();
A.panel_label = '';
A.title = txt(ax.Title.String);
if isprop(ax, 'XLabel')
    A.xlabel = txt(ax.XLabel.String);
    A.ylabel = txt(ax.YLabel.String);
else
    A.xlabel = ''; A.ylabel = '';
end
A.xlim = []; A.ylim = []; A.xscale = ''; A.yscale = ''; A.clim = [];
if isprop(ax, 'XLim')
    A.xlim = ax.XLim; A.ylim = ax.YLim; A.xscale = ax.XScale; A.yscale = ax.YScale;
end
if isprop(ax, 'CLim'), A.clim = ax.CLim; end

kids = findall(ax);
kids = kids(kids ~= ax);
A.objects = {};
texts = {A.title};
for k = numel(kids):-1:1                     % drawing order
    h = kids(k);
    t = h.Type;
    if any(strcmp(t, {'text'}))
        if h.Parent ~= ax, continue; end      % skip axis-label text objects
        o = struct('type', t, 'string', txt(h.String), 'position', h.Position);
        texts{end+1} = o.string; %#ok<AGROW>
        A.objects{end+1} = o;
        continue
    end
    if ~any(strcmp(t, {'line', 'scatter', 'image', 'surface', 'patch', 'area', ...
            'bar', 'errorbar', 'stair', 'histogram', 'contour', 'quiver', ...
            'constantline', 'functionline', 'rectangle', 'histogram2', 'stem'}))
        continue
    end
    o = struct('type', t);
    if isprop(h, 'DisplayName'), o.display_name = char(h.DisplayName); end
    o = copy_prop(o, h, 'XData', 'x');
    o = copy_prop(o, h, 'YData', 'y');
    o = copy_prop(o, h, 'ZData', 'z');
    o = copy_prop(o, h, 'CData', 'c');
    o = copy_prop(o, h, 'SizeData', 'marker_size');
    o = copy_prop(o, h, 'YNegativeDelta', 'y_neg_delta');
    o = copy_prop(o, h, 'YPositiveDelta', 'y_pos_delta');
    o = copy_prop(o, h, 'LData', 'l_err');
    o = copy_prop(o, h, 'UData', 'u_err');
    o = copy_prop(o, h, 'BinEdges', 'bin_edges');
    o = copy_prop(o, h, 'Values', 'values');
    o = copy_prop(o, h, 'Value', 'value');
    o = copy_prop(o, h, 'InterceptAxis', 'intercept_axis');
    o = copy_prop(o, h, 'Position', 'position');
    if strcmp(t, 'patch') && ~isfield(o, 'x')
        o.vertices = h.Vertices; o.faces = h.Faces;
    end
    if strcmp(t, 'scatter') && jitter_step > 0 && isfield(o, 'x')
        o.x_unjittered = round(o.x / jitter_step) * jitter_step;
    end
    A.objects{end+1} = o;
end
for k = 1:numel(texts)
    tok = regexp(texts{k}, '^\s*\(([a-z])\)', 'tokens', 'once');
    if ~isempty(tok), A.panel_label = tok{1}; break; end
end
end

function o = copy_prop(o, h, prop, field)
if isprop(h, prop)
    v = h.(prop);
    if isnumeric(v) || islogical(v) || isdatetime(v) || isduration(v)
        if ~isempty(v), o.(field) = v; end
    elseif ischar(v) || isstring(v)
        if ~isempty(v), o.(field) = char(v); end
    end
end
end

function s = txt(v)
if isempty(v), s = ''; return; end
if iscell(v) || (isstring(v) && numel(v) > 1)
    s = strjoin(cellstr(v), newline);
else
    s = char(v);
end
end
