%% piga_weighted_phase_pattern_plot.m
% Tailored-coupling-phase results of the Stage-4 WEIGHTED GA optima over the
% coupling-budget scan bfrac * K_0, bfrac = 0.5 ... 1.0; run
% piga_weighted_phase_pattern_run.m first (it writes one file per budget,
% data_phase_pattern/piga_weighted_phase_pattern_M_..._rngw_..._bfrac_....mat).
%
% Figure 1 (1x3, one panel per kappa, one file per budget in bfrac_show_list): the per-laser
%   tailored phases psi_p versus laser index (lasers sorted by detuning),
%   i.e. the phase pattern of the tailored coupling
%   Kc(p,q) = K(p,q) e^{i(psi_q - psi_p)}. Each panel has exactly the axes
%   box and fonts of figures 3-5 (drawn first for that reason).
% Figure 2 (1x3, one file per budget in bfrac_show_list): the tailored coupling phases
%   theta_pq = psi_q - psi_p for EVERY laser pair, lasers strictly in
%   detuning order (low -> high). Colormap configuration as in
%   piga_binary_phase_pattern_plot.m (nonuniform-bin RdBu, color scale
%   [-pi/3, pi/3]); its title carries the <S> measured with the tailored
%   coupling (run 2).
% Figures 3-5 (one per kappa, same layout as figures 2-4 of
%   piga_weighted_convergence_plot): best <S> versus coupling budget (in
%   units of K_0); solid = tailored coupling Kc (run 2), dashed = the
%   weighted GA optimum itself (real weights, no phase correction).
% NOTATION (matches SI Sec. S6-B): the GA budget is the TOTAL coupling
%   K_tot = sum_{p<q} K_pq  (sum of strict-upper weights, held fixed),
% K_0 = kappa*L is K_tot of the binary optimum, and rho = K_tot/K_0 is the
% scanned ratio (bfrac). The per-laser coupling budget of SI Sec. S1,
% (1/M) sum_{p,q} K_pq, equals 2*K_tot/M. Axis labels/titles use K_tot.
clear; clc; close all;

M = 100;
rngw = 201;
bfrac_list = [0.5, 0.6, 0.7, 0.8, 0.9, 1];   % must match the run script
bfrac_show_list = 0.6;                      % budgets for figures 1 and 2 (one file each)

Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;
Bluish_green = [0 158 115]./255;
kappa_colors = {Deep_sky_blue, Bluish_green, Vermilion_orange};

% ---- load every budget ---------------------------------------------------
n_b = numel(bfrac_list);
R_all = cell(1, n_b);
for ib = 1:n_b
    f = sprintf('./data_phase_pattern/piga_weighted_phase_pattern_M_%d_rngw_%d_bfrac_%g.mat', ...
        M, rngw, bfrac_list(ib));
    if exist(f, 'file') ~= 2, warning('missing: %s', f); continue; end
    R_all{ib} = load(f);
end
loaded = find(~cellfun(@isempty, R_all), 1);
if isempty(loaded), error('no phase-pattern data found in ./data_phase_pattern'); end
kappa_list = R_all{loaded}.kappa_list;   % same for every budget
n_k = numel(kappa_list);

S_tail = nan(n_b, n_k);   % <S> with tailored coupling (run 2)
S_ga = nan(n_b, n_k);     % <S> of the weighted GA optimum (no correction)
for ib = 1:n_b
    if isempty(R_all{ib}), continue; end
    S_tail(ib, :) = R_all{ib}.aveS_tailored_arr;
    S_ga(ib, :) = R_all{ib}.S_ga_arr;
    for ik = 1:n_k
        fprintf('bfrac = %g, kappa = %g: GA <S> = %.4f, tailored <S> = %.4f\n', ...
            bfrac_list(ib), kappa_list(ik), S_ga(ib, ik), S_tail(ib, ik));
    end
end

% ColorBrewer RdBu diverging map (as in piga_binary_phase_pattern_plot.m):
% nonuniform discrete bins -- the neutral white bin spans |theta| < 0.1 pi
% (suppresses the per-laser streaks), the 4 outer bins per side are
% narrower so large phases saturate. Piecewise-constant 256-entry colormap
% over [-cl, cl], so the colorbar shows the TRUE bin widths.
rdbu = [0.0196 0.1882 0.3804; 0.1294 0.4000 0.6745; 0.2627 0.5765 0.7647; ...
        0.5725 0.7725 0.8706; 0.8196 0.8980 0.9412; 0.9686 0.9686 0.9686; ...
        0.9922 0.8588 0.7804; 0.9569 0.6471 0.5098; 0.8392 0.3765 0.3020; ...
        0.6980 0.0941 0.1686; 0.4039 0.0000 0.1216];
cl = pi/3;                               % phase color scale (rad)
bin_edges = pi*[-1/3, -0.28, -0.22, -0.16, -0.10, 0.10, 0.16, 0.22, 0.28, 1/3];
bin_cols = interp1(linspace(0,1,size(rdbu,1)), rdbu, ...
    linspace(0.1,0.9,numel(bin_edges)-1));   % 0.1-0.9: skip the darkest ends
vq = linspace(-cl, cl, 256);
cmap = bin_cols(discretize(vq, bin_edges), :);

%% ---- Figures 3-5: best <S> versus coupling budget, one figure per kappa
% Same layout as figures 2-4 of piga_weighted_convergence_plot (480 x 440,
% fonts 26/24/22). Solid line with filled markers: tailored coupling Kc
% (run 2); dashed line with open markers: the weighted GA optimum itself
% (real weights, no phase correction).
for ik = 1:n_k
    figure(2 + ik); clf;
    set(gcf, 'Position', [100 + 40*ik, 100, 480, 440], 'Color', 'w');
    hold on;

    ok_t = ~isnan(S_tail(:, ik));
    ok_g = ~isnan(S_ga(:, ik));
    h_t = plot(bfrac_list(ok_t), S_tail(ok_t, ik), '-o', ...
        'Color', kappa_colors{ik}, 'LineWidth', 2, ...
        'MarkerFaceColor', kappa_colors{ik}, 'MarkerSize', 6);
    h_g = plot(bfrac_list(ok_g), S_ga(ok_g, ik), '--s', ...
        'Color', kappa_colors{ik}, 'LineWidth', 1.25, 'MarkerSize', 6);

    xlabel('$\rho = K_{\mathrm{tot}}/K_0$', 'FontSize', 26, 'Interpreter', 'latex');
    ylabel('Best $\langle S\rangle$', 'FontSize', 26, 'Interpreter', 'latex');
    title(sprintf('$\\kappa = %.1f$', kappa_list(ik)), 'FontSize', 26, 'Interpreter', 'latex');
    set(gca, 'FontSize', 24, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
    grid on; set(gca, 'GridAlpha', 0.15);
    xlim([min(bfrac_list) - 0.02, max(bfrac_list) + 0.02]);
    ylim([0.5, 1.02]);
    yticks(0.5:0.1:1);
    legend([h_t, h_g], {'Tailored best', 'Weighted best'}, ...
        'Location', 'southeast', 'Interpreter', 'latex', 'FontSize', 22);

    drawnow;
    set(gca, 'Units', 'pixels');
    ax_box = get(gca, 'Position');   % pixel box of a single panel (reused by fig 1)
    set(gca, 'Units', 'normalized');

    out3 = sprintf('piga_weighted_phase_budget_M_%d_kappa_%g.png', M, kappa_list(ik));
    exportgraphics(gcf, out3);
    fprintf('saved %s\n', out3);
end

for bfrac_show = bfrac_show_list
ib_show = find(bfrac_list == bfrac_show, 1);
R = R_all{ib_show};
if isempty(R), warning('no data for bfrac_show = %g, skipped', bfrac_show); continue; end

%% ---- Figure 2: link phases theta_pq on the coupling matrix (bfrac_show) --
figure(2); clf;
set(gcf, 'Position', [100, 500, 1200, 380], 'Color', 'w');
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for ik = 1:n_k
    nexttile;
    psi = R.psi_cell{ik};                      % detuning order (low -> high)
    Theta = psi.' - psi;                       % theta_pq = psi_q - psi_p

    imagesc(Theta);                            % full matrix, every (p,q) pair
    colormap(gca, cmap);  clim([-cl, cl]);
    axis square; axis ij;
    xlim([0.5, M+0.5]); ylim([0.5, M+0.5]);

    if ik == n_k                    % colorbar only on the rightmost panel
        cb = colorbar;
        cb.TickLabelInterpreter = 'latex';
        cb.Ticks = [-cl, -pi/10, 0, pi/10, cl];  % white band edges +-pi/10
        cb.TickLabels = {'$-\pi/3$', '$-\pi/10$', '$0$', '$\pi/10$', '$\pi/3$'};
        cb.FontSize = 19;
        cb.Label.String = '$\theta_{pq} = \psi_q - \psi_p$ (rad)';
        cb.Label.Interpreter = 'latex';
        cb.Label.FontSize = 19;
    end

    title(sprintf('$\\kappa = %.1f$, $\\langle S\\rangle = %.3f$', ...
        kappa_list(ik), R.aveS_tailored_arr(ik)), 'FontSize', 21, 'Interpreter', 'latex');
    xlabel('Laser No.', 'FontSize', 23, 'Interpreter', 'latex');
    if ik == 1
        ylabel('Laser No.', 'FontSize', 23, 'Interpreter', 'latex');
    end
    set(gca, 'FontSize', 21, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
end

out2 = sprintf('piga_weighted_phase_matrix_M_%d_bfrac_%g.png', M, bfrac_show);
exportgraphics(gcf, out2);
fprintf('saved %s\n', out2);

%% ---- Figure 1: per-laser tailored phase psi_p (budget bfrac_show) -----
% Three panels side by side, each with EXACTLY the axes box (ax_box) and
% the fonts of the single-kappa budget figures 3-5, so every panel has the
% same width as one of those figures.
fig_w = 480; fig_h = 440;               % size of one budget figure
title_h = 60;                           % extra height for the overall title
figure(1); clf;
set(gcf, 'Position', [100, 100, n_k*fig_w, fig_h + title_h], 'Color', 'w');

for ik = 1:n_k
    ax = axes('Units', 'pixels', 'PositionConstraint', 'innerposition', ...
        'Position', [(ik-1)*fig_w + ax_box(1), ax_box(2), ax_box(3), ax_box(4)]);
    hold on;
    psi = R.psi_cell{ik};
    plot(1:M, psi, 'o', 'MarkerSize', 5, ...
        'MarkerEdgeColor', kappa_colors{ik}, ...
        'MarkerFaceColor', kappa_colors{ik});
    yline(0, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);

    title(sprintf('$\\kappa = %.1f$', kappa_list(ik)), ...
        'FontSize', 26, 'Interpreter', 'latex');
    xlabel('Laser index $p$', 'FontSize', 26, 'Interpreter', 'latex');
    ylabel('$\psi_p$ (rad)', 'FontSize', 26, 'Interpreter', 'latex');
    xlim([1, M]);
    xticks([1, 50, 100]);
    set(ax, 'FontSize', 24, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
    grid on; set(ax, 'GridAlpha', 0.15);
    set(ax, 'Units', 'normalized');
end

sgtitle(sprintf('Tailored coupling phase matrices, $M = %d$, $K_{\\mathrm{tot}} = %g\\,K_0$', ...
    M, bfrac_show), 'FontSize', 30, 'Interpreter', 'latex');
out1 = sprintf('piga_weighted_phase_pattern_M_%d_bfrac_%g.png', M, bfrac_show);
exportgraphics(gcf, out1);
fprintf('saved %s\n', out1);
end   % bfrac_show loop
