%% ========================================================================
%  supp_stage123.m  (SM Fig. S7, supp_stage123.pdf)
%  Composite PRL-style figure (double-column width, 17.2 cm):
%    (a)  <S> vs chi          : benchmark / stage 1 / stage 2   (full width)
%    (b)  <S> vs kept fraction: stage-2 pruning scatter cloud   (full width)
%    (c)  <S> vs generation   : stage-3 genetic optimization    (bottom left)
%    (d)  optimized sparse coupling matrix, degree-colored spy  (bottom right)
%         + log-log degree-distribution inset
%  Output: supp_stage123_redrawn.png (600 dpi) and supp_stage123_redrawn.pdf
%% ========================================================================
clear; clc; close all;

M       = 1000;
seed_a  = 701;      % panel (a): connect / frac / random-coupling scans
seed_b  = 701;      % panel (b): stage-2 pruning cloud
seed_cd = 701;      % panels (c,d): genetic algorithm run
cores   = 32;

% ---- Okabe-Ito-based palette (colorblind safe) --------------------------
Deep_sky_blue    = [  0 114 178]./255;
Vermilion_orange = [213  94   0]./255;
Bluish_green     = [  0 158 115]./255;
Benchmark_grey   = [150 150 150]./255;
red_base         = [0.85 0.10 0.10];

%% ------------------------------------------------------------------------
%  1. Load all data
%% ------------------------------------------------------------------------
% --- (a) stage-1 connectivity scan
d = load(sprintf('../../stage_1_2_connect_frac_scan/data_connect_scan/connect_scan_M_%d_rngw_%d.mat', M, seed_a));
chi_s1 = d.chi_real_array;   S_s1 = d.S_array;
[S_s1_max, idx]  = max(S_s1);        chi_s1_star = chi_s1(idx);

% --- (a) stage-2 result vs chi
d = load(sprintf('../../stage_1_2_connect_frac_scan/data_frac_scan_pro/M_%d_rngw_%d.mat', M, seed_a));
chi_s2 = d.chi_sel_values;   S_s2 = d.S_max_array;
[S_s2_max, idx]  = max(S_s2);        chi_s2_star = chi_s2(idx);

% --- (a) random-coupling benchmark
d = load(sprintf('../../stage_1_2_connect_frac_scan/data_random_coupling_scan/random_coupling_scan_M_%d_rngw_%d.mat', M, seed_a));
chi_bm = d.chi_real_array;   S_bm = max(d.S_array, [], 2);

% --- (b) stage-2 pruning cloud (best chi slice)
d = load(sprintf('../../stage_1_2_connect_frac_scan/data_frac_scan_pro/M_%d_rngw_%d.mat', M, seed_b));
[~, ci]    = max(d.S_max_array);
S_mat      = d.S_cell{1, ci};
frac_array = d.frac_array;
frac_star  = d.frac_star_array(1, ci);
S_frac_max = d.S_max_array(1, ci);
S_orig     = S_mat(1, 1);

% --- (c,d) genetic algorithm
d = load(sprintf('../../stage_3_piga_sparse/data_piga/piga_sparse_M_%d_rng_%d_n_cores%d.mat', M, seed_cd, cores));
fit_best = d.best_fitness(:);
A        = d.best_of_run.adj;
clear d
A   = (A + A.') > 0;                 % symmetrize, binary
deg = full(sum(A, 2));               % coupling degree of each laser
fill_frac = nnz(A) / (M*(M-1));      % off-diagonal fill fraction

%% ------------------------------------------------------------------------
%  2. Figure canvas (PRL double column: 17.2 cm wide)
%% ------------------------------------------------------------------------
% Compact canvas for SINGLE-column PRL placement (8.6 cm print width).
% Fonts/lines/markers keep their point sizes; placed at 8.6 cm the whole
% figure scales by 8.6/figW, so 11 pt labels print at ~9 pt -- large and
% clear for a single-column figure.
figW = 10.5;  figH = 14.2;           % cm
fig = figure(1); clf;
set(fig, 'Units','centimeters', 'Position',[2 2 figW figH], ...
         'Color','w', 'PaperUnits','centimeters', ...
         'PaperSize',[figW figH], 'PaperPosition',[0 0 figW figH]);

FS_tick  = 11;      % tick labels
FS_label = 11;     % axis labels
FS_leg   = 11;    % legends
FS_panel = 11;   % (a),(b),(c),(d)

% axes positions in cm: [left bottom width height]
% margins are sized for the 11 pt text so nothing collides on the
% compact canvas
posA = [1.55, 10.70, 8.60, 3.00];
posB = [1.55,  6.15, 8.60, 3.00];
posC = [1.55,  1.15, 3.65, 3.30];
posD = [6.85,  1.15, 3.30, 3.30];    % square

mkAx = @(p) axes('Units','centimeters', 'Position',p, 'FontSize',FS_tick, ...
                 'TickLabelInterpreter','latex', 'Box','on', ...
                 'LineWidth',0.8, 'Layer','top', 'TickDir','in');

%% ------------------------------------------------------------------------
%  Panel (a): <S> vs chi -- benchmark / stage 1 / stage 2
%% ------------------------------------------------------------------------
axA = mkAx(posA); hold(axA,'on');

plot(axA, [chi_s1_star chi_s1_star], [0 1], '--', 'LineWidth',1.0, ...
     'Color',[Deep_sky_blue 0.55], 'HandleVisibility','off');
plot(axA, [chi_s2_star chi_s2_star], [0 1], '--', 'LineWidth',1.0, ...
     'Color',[Vermilion_orange 0.55], 'HandleVisibility','off');

% chi* markers on the top axis, colored to match the dashed lines
text(axA, chi_s1_star, 1.02, '$\chi^{*}$', 'Color',Deep_sky_blue, ...
     'Interpreter','latex', 'FontSize',FS_label, ...
     'HorizontalAlignment','center', 'VerticalAlignment','bottom');
text(axA, chi_s2_star, 1.02, '$\chi^{*}$', 'Color',Vermilion_orange, ...
     'Interpreter','latex', 'FontSize',FS_label, ...
     'HorizontalAlignment','center', 'VerticalAlignment','bottom');

plot(axA, chi_bm, S_bm, '-o', 'LineWidth',1.5, 'Color',Benchmark_grey, ...
     'MarkerSize',4.2, 'MarkerEdgeColor',Benchmark_grey, 'MarkerFaceColor','w', ...
     'DisplayName','Benchmark');
plot(axA, chi_s1, S_s1, '-s', 'LineWidth',1.8, 'Color',Deep_sky_blue, ...
     'MarkerSize',4.6, 'MarkerEdgeColor',Deep_sky_blue, 'MarkerFaceColor',[0.80 0.90 1.00], ...
     'DisplayName','Stage 1');
plot(axA, chi_s2, S_s2, '-s', 'LineWidth',1.8, 'Color',Vermilion_orange, ...
     'MarkerSize',4.6, 'MarkerEdgeColor',Vermilion_orange, 'MarkerFaceColor',[1.00 0.90 0.80], ...
     'DisplayName','Stage 2');

xlabel(axA, '$\chi$', 'Interpreter','latex', 'FontSize',FS_label);
ylabel(axA, '$\langle S\rangle$', 'Interpreter','latex', 'FontSize',FS_label);
ylim(axA, [0 1]); yticks(axA, 0:0.2:1);
xticks(axA, 0:0.02:0.08);
grid(axA,'on'); axA.GridAlpha = 0.10;
legend(axA, 'Location','northeast', 'Interpreter','latex', 'FontSize',FS_leg, ...
       'Box','off', 'NumColumns',1);
text(axA, -0.150, 1.06, '(a)', 'Units','normalized', 'Interpreter','latex', ...
     'FontSize',FS_panel, 'FontWeight','bold');

%% ------------------------------------------------------------------------
%  Panel (b): stage-2 pruning scatter cloud
%% ------------------------------------------------------------------------
axB = mkAx(posB); hold(axB,'on');

rand_state = rng(1);                      % reproducible jitter
for fidx = 1:length(frac_array)
    fv = frac_array(fidx) * 100;
    Sd = S_mat(fidx, :);
    xj = fv + (rand(size(Sd)) - 0.5) * 1.6;
    scatter(axB, xj, Sd, 7, Vermilion_orange, 'filled', ...
            'MarkerEdgeColor','none', 'MarkerFaceAlpha',0.015);
end
rng(rand_state);

plot(axB, [0 100], [0.8 0.8], '--', 'LineWidth',0.6, 'Color',[0.5 0.5 0.5 0.6]);
plot(axB, [0 100], [0.9 0.9], '--', 'LineWidth',0.6, 'Color',[0.5 0.5 0.5 0.6]);
plot(axB, [0 100], [S_orig S_orig], '--', 'LineWidth',1.6, 'Color',Deep_sky_blue);
plot(axB, frac_star*100, S_frac_max, 'x', 'MarkerSize',8, ...
     'Color',red_base, 'LineWidth',1.8);

xlabel(axB, 'Rewiring Fraction (\%)', 'Interpreter','latex', 'FontSize',FS_label);
ylabel(axB, '$\langle S\rangle$', 'Interpreter','latex', 'FontSize',FS_label);
xlim(axB, [0 100]); ylim(axB, [0 1]);
xticks(axB, 0:20:100); yticks(axB, 0:0.2:1);
grid(axB,'on'); axB.GridAlpha = 0.10;
text(axB, -0.150, 1.06, '(b)', 'Units','normalized', 'Interpreter','latex', ...
     'FontSize',FS_panel, 'FontWeight','bold');

%% ------------------------------------------------------------------------
%  Panel (c): stage-3 genetic-algorithm convergence
%% ------------------------------------------------------------------------
axC = mkAx(posC); hold(axC,'on');

lastNZ = find(fit_best ~= 0, 1, 'last');
if isempty(lastNZ), lastNZ = numel(fit_best); end
gens = 1:lastNZ-1;

plot(axC, gens, fit_best(gens), '-', 'LineWidth',1.8, 'Color',Bluish_green, ...
     'DisplayName','Stage 3');

xlabel(axC, 'Generation', 'Interpreter','latex', 'FontSize',FS_label);
ylabel(axC, '$\langle S\rangle$', 'Interpreter','latex', 'FontSize',FS_label);
xlim(axC, [1 lastNZ-1]);
ylim(axC, [0.90 0.95]); yticks(axC, [0.90 0.92 0.94]);
xticks(axC, [1 200 400]);
grid(axC,'on'); axC.GridAlpha = 0.10;
legend(axC, 'Location','southeast', 'Interpreter','latex', 'FontSize',FS_leg, 'Box','off');
text(axC, -0.360, 1.06, '(c)', 'Units','normalized', 'Interpreter','latex', ...
     'FontSize',FS_panel, 'FontWeight','bold');

%% ------------------------------------------------------------------------
%  Panel (d): optimized coupling matrix -- simple spy plot
%  white background + uniform small dots; hubs appear as dense dot lines
%% ------------------------------------------------------------------------
axD = mkAx(posD); hold(axD,'on');

[ii, jj] = find(triu(A,1));
ei = [ii; jj];  ej = [jj; ii];                     % both triangles
scatter(axD, ej, ei, 0.14, Bluish_green, 'filled');

axis(axD, 'ij');
xlim(axD, [-22 M+22]); ylim(axD, [-22 M+22]);      % margin: edge hubs stay visible
xticks(axD, [1 500 1000]); yticks(axD, [1 500 1000]);
xlabel(axD, 'Laser No.', 'Interpreter','latex', 'FontSize',FS_label);
ylabel(axD, 'Laser No.', 'Interpreter','latex', 'FontSize',FS_label);
axD.PlotBoxAspectRatio = [1 1 1];

% fill-fraction annotation (emphasizes sparsity)
text(axD, 0.06, 0.115, sprintf('$\\chi \\approx %.2f\\,\\%%$', 100*fill_frac), ...
     'Units','normalized', 'Interpreter','latex', 'FontSize',8, ...
     'BackgroundColor',[1 1 1 0.85], 'Margin',1, ...
     'VerticalAlignment','bottom', 'HorizontalAlignment','left');
text(axD, -0.300, 1.06, '(d)', 'Units','normalized', 'Interpreter','latex', ...
     'FontSize',FS_panel, 'FontWeight','bold');

%% ------------------------------------------------------------------------
%  3. Export (600 dpi PNG + PDF)
%% ------------------------------------------------------------------------
exportgraphics(fig, 'supp_stage123_redrawn.png', 'Resolution',600);
exportgraphics(fig, 'supp_stage123_redrawn.pdf', 'ContentType','image', 'Resolution',600);
fprintf('Saved supp_stage123_redrawn.png / .pdf  (fill fraction = %.3f%%)\n', 100*fill_frac);
