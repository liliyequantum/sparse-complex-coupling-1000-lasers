%% plot_fig1_overview_v2.m
% Main-text Fig. 1, version 2 (three panels):
%   (a) Full-width simplified physics-informed protocol, one thumbnail per
%       stage in the Fig.-2 stage colors: detuned lasers -> Stage-1 hub
%       matrix -> Stage-2 rewired matrix -> Stage-3 optimized binary
%       matrix (real data) -> Stage-4 coupling-phase matrix (real data).
%   (b) Phase offsets versus laser number (former panel (c)) with a
%       schematic sync bar capped below 1 (the ceiling).
%   (c) Phasor picture of the phase transfer (former panel (d)) with a
%       schematic sync bar reaching 1.
% Real data, M = 100, rngw = 201, kappa = 0.5 chain, as in version 1.
% Output: fig1_overview_v2_redrawn.pdf (vector) and fig1_overview_v2_redrawn.png here
% (the published fig1_overview_v2.pdf in this folder is never overwritten).

clear; clc; close all;

here     = fileparts(mfilename('fullpath'));
code_dir = fullfile(here, '..', '..');   % repository root (code/ or github/)
bin_dir  = fullfile(code_dir, 'SM', 'beyond_unit_binary_links');

M      = 100;
rngw   = 201;
sigma  = 14;          % rad/ns, disorder strength
ik     = 1;           % kappa index: kappa_list(1) = 0.5

%% ------------------------------ data -----------------------------------
R    = load(fullfile(bin_dir, 'data_phase_pattern', ...
        sprintf('piga_binary_phase_pattern_M_%d_rngw_%d.mat', M, rngw)));
assert(abs(R.kappa_list(ik) - 0.5) < 1e-12, 'kappa_list(1) is not 0.5');
Abin  = full(R.adj_cell{ik}) > 0;            % Stage-3 binary adjacency
psi   = R.psi_cell{ik}(:);                   % measured offsets, mean removed

F  = load(fullfile(code_dir, 'freq_disorders', sprintf('M_%d', M), ...
    sprintf('freq_disorder_M_%d_num_rng_w_%d_std_w_%d.mat', M, rngw, sigma)));
Wd = F.sorted_W(:);

% Stage-1 hub prescription with the same number of links as the Stage-3
% optimum: n_p = floor(c/p) links from laser p to the most positive
% detunings, c fixed by the link budget
L = nnz(Abin)/2;
c = 1;
while true
    n = min(floor(c./(1:M-1)), M - (1:M-1));
    if sum(n) >= L, break; end
    c = c + 1;
end
A1 = false(M);
for p = 1:M-1
    q = M:-1:M-n(p)+1;
    q = q(q > p);
    A1(p, q) = true;
end
A1 = A1 | A1.';

% Stage-2: 60% uniform random rewiring of the Stage-1 links
rng(7);
A2u   = triu(A1, 1);
onidx = find(A2u);
offid = find(triu(true(M), 1) & ~A2u);
nsw   = round(0.6*numel(onidx));
A2u(onidx(randperm(numel(onidx), nsw)))  = false;
A2u(offid(randperm(numel(offid), nsw)))  = true;
A2 = A2u | A2u.';

% Stage-4: coupling phases theta_pq = psi_q - psi_p on the Stage-3 links
Th = (psi.' - psi) .* Abin;

%% ------------------------------ style ----------------------------------
s1blue   = [0 114 178]/255;           % Stage colors of main Fig. 2
s2orange = [213 94 0]/255;
s3green  = [0 158 115]/255;
s4purple = [123 102 179]/255;
lav      = [0.702 0.616 0.859];       % lavender rim of the phasor circles
lav_lt   = [0.976 0.969 0.991];       % near-white lavender circle fill
fit_gray = [0.25 0.25 0.25];
nc   = 256;
cool = [0.1294 0.4000 0.6745];  warm = [0.8392 0.3765 0.3020];
half = round(nc/2);
cw   = [interp1([0 1], [cool; 1 1 1], linspace(0,1,half)); ...
        interp1([0 1], [1 1 1; warm], linspace(0,1,nc-half))];
fs   = 23;   fsl = 25;                % one font size pair everywhere
axlw = 1.8;
arr  = {'HeadLength', 9, 'HeadWidth', 9, 'LineWidth', axlw};

fw = 19; fh = 18.2;                   % figure size (cm; two-row panel (a))
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 fw fh]);

%% ---- (a) two-row protocol: serpentine flow ----------------------------
% row 1: long frequency-disorder block -> hub seed; random rewiring sits at
% mid-height on the right; row 2 (right to left): genetic refinement ->
% tailored phases
tw  = 0.128;                          % thumbnail width (normalized)
th_ = tw*fw/fh;                       % thumbnail height, square in cm
ty1 = 0.790;  ty2 = 0.560;            % row-1 / row-2 thumbnail bottoms
tyr = (ty1 + ty2)/2;                  % random rewiring: between the rows
x_hub = 0.563;  x_rand = 0.821;  x_gen = 0.563;  x_tail = 0.274;

% frequency disorder: long strip + broad Gaussian, row 1 left
axg = axes('Position', [0.032 ty1 0.368 th_]); hold(axg, 'on');
dg  = linspace(-3.2, 3.2, 400);
pv  = 0.5*exp(-dg.^2/(2*1.3^2)) + 0.10;
image(axg, 'XData', [-3.2 3.2], 'YData', [-0.15 -0.05], ...
    'CData', reshape(cw(round(linspace(1, nc, 200)), :), 1, 200, 3));
surface(axg, [dg; dg], [pv; pv], zeros(2, numel(dg)), [dg; dg], ...
    'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 2.4);
colormap(axg, cw); clim(axg, [-3.2 3.2]);
xlim(axg, [-3.6 3.6]); ylim(axg, [-0.18 0.85]);
axis(axg, 'off');

% matrix thumbnails at the serpentine positions
mats = {A1, A2, Abin};
mcol = {s1blue, s2orange, s3green};
mpos = {[x_hub ty1 tw th_], [x_rand tyr tw th_], [x_gen ty2 tw th_]};
for k = 1:3
    ax = axes('Position', mpos{k});
    img = ones(M, M, 3);
    for ch = 1:3
        layer = ones(M);
        layer(mats{k}) = mcol{k}(ch);
        img(:, :, ch) = layer;
    end
    image(ax, img); axis(ax, 'square');
    set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'LineWidth', 0.6, ...
        'XColor', [0.55 0.55 0.55], 'YColor', [0.55 0.55 0.55], 'YDir', 'reverse');
end
ax4 = axes('Position', [x_tail ty2 tw th_]);
tn  = Th/max(abs(Th(:)));
idx = round((tn + 1)/2*(nc - 1)) + 1;
img = ones(M, M, 3);
for ch = 1:3
    layer = ones(M);
    v = cw(:, ch);
    layer(Abin) = v(idx(Abin));
    img(:, :, ch) = layer;
end
image(ax4, img); axis(ax4, 'square');
set(ax4, 'XTick', [], 'YTick', [], 'Box', 'on', 'LineWidth', 0.6, ...
    'XColor', [0.55 0.55 0.55], 'YColor', [0.55 0.55 0.55], 'YDir', 'reverse');

% serpentine arrows in the stage colors
a = annotation('arrow', [0.408 0.552], (ty1 + th_/2)*[1 1], arr{:});
a.Color = 'k';                                        % disorder -> hub
a = annotation('arrow', [0.700 0.812], [0.836 0.794], arr{:});
a.Color = s1blue;                                     % hub -> random
a = annotation('arrow', [0.812 0.700], [0.704 0.662], arr{:});
a.Color = s2orange;                                   % random -> genetic
a = annotation('arrow', [0.552 0.410], (ty2 + th_/2)*[1 1], arr{:});
a.Color = s3green;                                    % genetic -> tailored
wt_label = struct('x', 0.481, 'y', ty2 + th_/2 + 0.022);  % above the green arrow

% labels under the blocks, in the stage colors
lab  = {{'Frequency disorder'}, {'Hub seed'}, ...
        {'Random', 'rewiring'}, {'Genetic refinement'}, ...
        {'Tailored phases'}};
lcol = {'k', s1blue, s2orange, s3green, s4purple};
lx   = [0.216, x_hub + tw/2, x_rand + tw/2, x_gen + tw/2, x_tail + tw/2];
ly   = [ty1, ty1, tyr, ty2, ty2];
% figure-level text via an invisible full-figure axes
axf = axes('Position', [0 0 1 1], 'Visible', 'off');
xlim(axf, [0 1]); ylim(axf, [0 1]);
for k = 1:5
    if numel(lab{k}) == 1                          % single-line label
        text(axf, lx(k), ly(k) - 0.032, lab{k}{1}, 'Interpreter', 'latex', ...
            'FontSize', fs - 5, 'Color', lcol{k}, 'HorizontalAlignment', 'center');
    else
        text(axf, lx(k), ly(k) - 0.030, lab{k}{1}, 'Interpreter', 'latex', ...
            'FontSize', fs - 5, 'Color', lcol{k}, 'HorizontalAlignment', 'center');
        text(axf, lx(k), ly(k) - 0.058, lab{k}{2}, 'Interpreter', 'latex', ...
            'FontSize', fs - 5, 'Color', lcol{k}, 'HorizontalAlignment', 'center');
    end
end
text(axf, wt_label.x, wt_label.y + 0.028, 'Weight', 'Interpreter', 'latex', ...
    'FontSize', fs - 5, 'Color', s3green, 'HorizontalAlignment', 'center');
text(axf, wt_label.x, wt_label.y, 'tuning', 'Interpreter', 'latex', ...
    'FontSize', fs - 5, 'Color', s3green, 'HorizontalAlignment', 'center');
text(axf, 0.015, 0.965, '(a)', 'Interpreter', 'latex', 'FontSize', fsl);
text(axf, 0.42, 0.965, 'Physics-informed protocol', 'Interpreter', ...
    'latex', 'FontSize', fs - 3, 'HorizontalAlignment', 'center');

%% ---- (b) phase offsets versus laser number, with ceiling bar ----------
pos_b = [0.075 0.083 0.26 0.290];
axb = axes('Position', pos_b); hold(axb, 'on');
scatter(axb, 1:M, psi, 42, Wd, 'filled', 'MarkerEdgeColor', 'none');
colormap(axb, cw); clim(axb, max(abs(Wd))*[-1 1]);
pf = polyfit(1:M, psi.', 1);
plot(axb, [1 M], polyval(pf, [1 M]), '--', 'Color', fit_gray, 'LineWidth', 2.0);
xlim(axb, [1 M]); ylim(axb, [-0.5 0.5]);
set(axb, 'XTick', [], 'YTick', [], 'FontSize', fs, ...
    'Box', 'off', 'LineWidth', axlw, 'XColor', 'k', 'YColor', 'k', ...
    'XAxisLocation', 'origin');
text(axb, 0.075, 0.575, '$0$', 'Units', 'normalized', 'Interpreter', 'latex', ...
    'FontSize', fs, 'HorizontalAlignment', 'center');
text(axb, 0.74, 0.375, 'Laser No.', 'Units', 'normalized', ...
    'Interpreter', 'latex', 'FontSize', fs - 5, 'HorizontalAlignment', 'center');
text(axb, -0.145, 0.5, 'Phase offset', 'Units', 'normalized', 'Rotation', 90, ...
    'Interpreter', 'latex', 'FontSize', fs - 3, 'HorizontalAlignment', 'center');
text(axf, 0.015, 0.430, '(b)', 'FontSize', fsl, 'Interpreter', 'latex');
annotation('arrow', [pos_b(1)+pos_b(3)-0.045, pos_b(1)+pos_b(3)+0.017], ...
    (pos_b(2)+pos_b(4)*0.5)*[1 1], arr{:});
annotation('arrow', pos_b(1)*[1 1], ...
    [pos_b(2)+pos_b(4)-0.05, pos_b(2)+pos_b(4)+0.019], arr{:});

% sync bar on a labeled 0.90-1 scale, filled to the ceiling midway:
% the gap to 1 makes the distance of the ceiling from full synchronization
% explicit
y0 = 0.90;  y1 = 1.00;  yc = 0.95;    % scale ends and schematic ceiling
axbb = axes('Position', [0.39 0.083 0.05 0.305]); hold(axbb, 'on');
patch(axbb, [0 1 1 0], [y0 y0 yc yc], s3green, 'FaceAlpha', 0.75, ...
    'EdgeColor', 'none');
rectangle(axbb, 'Position', [0 y0 1 y1-y0], 'EdgeColor', [0.4 0.4 0.4], ...
    'LineWidth', 1.2);
plot(axbb, [-0.45 1.45], [yc yc], '--', 'Color', 'k', 'LineWidth', 1.8, ...
    'Clipping', 'off');
text(axbb, -0.30, y0, '$0.90$', 'Interpreter', 'latex', 'FontSize', fs-7, ...
    'HorizontalAlignment', 'right', 'Clipping', 'off');
text(axbb, -0.30, y1, '$1$', 'Interpreter', 'latex', 'FontSize', fs-7, ...
    'HorizontalAlignment', 'right', 'Clipping', 'off');
text(axbb, 0.5, (yc+y1)/2, 'Ceiling', 'Interpreter', 'latex', 'FontSize', fs-7, ...
    'Rotation', 90, 'HorizontalAlignment', 'center', 'Clipping', 'off');
text(axbb, 0.5, y0-0.012, 'Sync.', 'Interpreter', 'latex', 'FontSize', fs - 5, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Clipping', 'off');
xlim(axbb, [0 1]); ylim(axbb, [y0-0.005 y1+0.005]); axis(axbb, 'off');

%% ---- (c) phasor picture with full sync bar ----------------------------
dxl = [-2.5 2.5];  dyl = [-1.55 1.45];
d_w = 0.36;
d_h = d_w*fw*diff(dyl)/diff(dxl)/fh;
pos_d = [0.51, 0.229 - d_h/2, d_w, d_h];
axd = axes('Position', pos_d); hold(axd, 'on');
th2 = linspace(0, 2*pi, 200);
cL = [-1.35 0]; cR = [1.35 0]; rad = 1;
for cc = [cL; cR].'
    fill(axd, cc(1) + rad*cos(th2), cc(2) + rad*sin(th2), lav_lt, ...
        'EdgeColor', lav, 'LineWidth', 1.6);
end
cols = interp1(linspace(-1, 1, nc), cw, max(-1, min(1, Wd/max(abs(Wd)))));
for p = 1:M
    plot(axd, cL(1) + [0 rad*cos(psi(p))], cL(2) + [0 rad*sin(psi(p))], ...
        '-', 'Color', [cols(p, :) 0.55], 'LineWidth', 0.9);
end
plot(axd, cR(1) + [0 rad-0.13], cR(2) + [0 0], '-', 'Color', s4purple, ...
    'LineWidth', 2.2);
patch(axd, cR(1) + rad + [-0.14 -0.14 -0.03], [0.045 -0.045 0], s4purple, ...
    'EdgeColor', 'none');
plot(axd, [-0.28 0.18], [0 0], '-', 'Color', 'k', 'LineWidth', 1.6);
patch(axd, [0.18 0.18 0.34], [0.05 -0.05 0], 'k', 'EdgeColor', 'none');
text(axd, 0.00, 1.30, 'Phase transfer', 'Interpreter', 'latex', ...
    'FontSize', fs - 3, 'HorizontalAlignment', 'center');
axis(axd, 'equal'); xlim(axd, dxl); ylim(axd, dyl);
axis(axd, 'off');
text(axf, 0.51, 0.430, '(c)', 'FontSize', fsl, 'Interpreter', 'latex');

% sync bar on the same labeled 0.90-1 scale, filled to 1: the dashed
% ceiling line is overpainted, showing the ceiling surpassed
axcb = axes('Position', [0.925 0.083 0.055 0.305]); hold(axcb, 'on');
patch(axcb, [0 1 1 0], [y0 y0 y1 y1], s4purple, 'FaceAlpha', 0.8, ...
    'EdgeColor', 'none');
rectangle(axcb, 'Position', [0 y0 1 y1-y0], 'EdgeColor', [0.4 0.4 0.4], ...
    'LineWidth', 1.2);
plot(axcb, [-0.45 1.45], [yc yc], '--', 'Color', 'k', 'LineWidth', 1.8, ...
    'Clipping', 'off');
text(axcb, -0.30, y0, '$0.90$', 'Interpreter', 'latex', 'FontSize', fs-7, ...
    'HorizontalAlignment', 'right', 'Clipping', 'off');
text(axcb, -0.30, y1, '$1$', 'Interpreter', 'latex', 'FontSize', fs-7, ...
    'HorizontalAlignment', 'right', 'Clipping', 'off');
text(axcb, 0.5, y0-0.012, 'Sync.', 'Interpreter', 'latex', 'FontSize', fs - 5, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Clipping', 'off');
xlim(axcb, [0 1]); ylim(axcb, [y0-0.005 y1+0.005]); axis(axcb, 'off');

%% ---- export ------------------------------------------------------------
exportgraphics(fig, fullfile(here, 'fig1_overview_v2_redrawn.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(here, 'fig1_overview_v2_redrawn.png'), 'Resolution', 300);
fprintf('saved fig1_overview_v2_redrawn.pdf / .png in %s\n', here);
