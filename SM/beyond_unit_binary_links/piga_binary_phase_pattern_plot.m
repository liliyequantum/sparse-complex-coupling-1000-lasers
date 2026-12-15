%% piga_binary_phase_pattern_plot.m
% Tailored-coupling-phase patterns of the Stage-3 binary GA optima; run
% piga_binary_phase_pattern_run.m first (it writes
% data_phase_pattern/piga_binary_phase_pattern_M_..._rngw_....mat).
%
% Figure 1 (1x3, one panel per kappa): the per-laser tailored phases psi_p
%   versus laser index (lasers sorted by detuning), i.e. the phase pattern
%   of the tailored coupling Kc(p,q) = K(p,q) e^{i(psi_q - psi_p)}.
% Figure 2 (1x3): the tailored coupling phases theta_pq = psi_q - psi_p
%   for EVERY laser pair, lasers strictly in detuning order (low -> high).
%   Colormap configuration as in panel (a) of
%   stage_4_phase_transfer/phase_transfer_plot.m (16-level RdBu, color
%   scale [-pi/2, pi/2]); its title carries the <S> measured with the
%   tailored coupling Kc(p,q) = K(p,q) e^{i theta_pq} (run 2).
% Figure 1 titles carry the kappa and the <S> of the best binary matrix.
clear; clc; close all;

M = 100;
rngw = 201;

R = load(sprintf('./data_phase_pattern/piga_binary_phase_pattern_M_%d_rngw_%d.mat', ...
    M, rngw));
kappa_list = R.kappa_list;

Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;
Bluish_green = [0 158 115]./255;
kappa_colors = {Deep_sky_blue, Bluish_green, Vermilion_orange};

% ColorBrewer RdBu diverging map (as in phase_transfer_plot.m). Same
% large-M scheme as the finalized fig3: nonuniform discrete bins -- the
% neutral white bin spans |theta| < 0.1 pi (suppresses the per-laser
% streaks), the 4 outer bins per side are narrower so large phases
% saturate. Piecewise-constant 256-entry colormap over [-cl, cl], so the
% colorbar shows the TRUE bin widths.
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

%% ---- Figure 1: per-laser tailored phase psi_p -------------------------
figure(1); clf;
set(gcf, 'Position', [100, 100, 1200, 340], 'Color', 'w');
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for ik = 1:numel(kappa_list)
    nexttile; hold on;
    psi = R.psi_cell{ik};
    plot(1:M, psi, 'o', 'MarkerSize', 5, ...
        'MarkerEdgeColor', kappa_colors{ik}, ...
        'MarkerFaceColor', kappa_colors{ik});
    yline(0, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);

    title(sprintf('$\\kappa = %.1f$', kappa_list(ik)), ...
        'FontSize', 21, 'Interpreter', 'latex');
    xlabel('Laser index $p$', 'FontSize', 23, 'Interpreter', 'latex');
    if ik == 1
        ylabel('$\psi_p$ (rad)', 'FontSize', 23, 'Interpreter', 'latex');
    end
    xlim([1, M]);
    xticks([1, 50, 100]);
    set(gca, 'FontSize', 21, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
    grid on; set(gca, 'GridAlpha', 0.15);
end

exportgraphics(gcf, sprintf('piga_binary_phase_pattern_M_%d.png', M));
fprintf('saved piga_binary_phase_pattern_M_%d.png\n', M);

%% ---- Figure 2: link phases theta_pq on the coupling matrix ------------
figure(2); clf;
set(gcf, 'Position', [100, 500, 1200, 380], 'Color', 'w');
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for ik = 1:numel(kappa_list)
    nexttile;
    psi = R.psi_cell{ik};                      % detuning order (low -> high)
    Theta = psi.' - psi;                       % theta_pq = psi_q - psi_p

    imagesc(Theta);                            % full matrix, every (p,q) pair
    colormap(gca, cmap);  clim([-cl, cl]);
    axis square; axis ij;
    xlim([0.5, M+0.5]); ylim([0.5, M+0.5]);

    if ik == numel(kappa_list)      % colorbar only on the rightmost panel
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

exportgraphics(gcf, sprintf('piga_binary_phase_matrix_M_%d.png', M));
fprintf('saved piga_binary_phase_matrix_M_%d.png\n', M);
