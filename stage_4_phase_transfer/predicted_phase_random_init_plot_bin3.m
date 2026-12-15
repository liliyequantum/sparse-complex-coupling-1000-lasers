%% predicted_phase_random_init_plot_bin3.m
% Figure for SI Sec. S2 (robustness to the initial phases, binary optimum):
% the optimized binary network at M = 100 with the highest synchronization
% among the three disorder realizations (rng 202), 20 realizations of random
% initial phases, 100 ns horizon, evaluation window [50,100] ns
% (predicted_phase_random_init_bin3_T100.m).
%   (a) locked frequency wbar of each realization with the external-cavity
%       modes (2 pi n - phi)/tau that occur;
%   (b) 1 - <S> of each realization on a log scale: real coupling K_pq, and with
%       the output phases e^{-i psi_p} measured in the same run, predicted from
%       the detunings and wbar, predicted from the detunings only, or measured
%       in realization 1 and transferred to all realizations.
% Output: ./phase_transfer_results/supp_initial_phase_binary.pdf
clear; close all;
load('./phase_transfer_results/predicted_phase_random_init_bin3_T100.mat', 'out');
rng_show = 202;  out = out([out.rng] == rng_show);
tau = 3; phi = atan(5);
n_seed = numel(out);
wbar = arrayfun(@(o) o.wbw(end), out);
S_real = arrayfun(@(o) o.Sw(end), out);
SB = cell2mat(arrayfun(@(o) o.SB(:).', out(:), 'UniformOutput', false));   % [meas full lead one]
seeds = 1:n_seed;
c = [0.20 0.45 0.75; 0.85 0.33 0.10; 0.20 0.60 0.30; 0.50 0.50 0.50];

figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 1000 420]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) locked frequency and external-cavity modes
nexttile; hold on;
n_mode = arrayfun(@(o) o.n_mode, out);
for n = unique(n_mode)
    yline((2*pi*n - phi)/tau, '--', 'Color', c(4,:), 'LineWidth', 1.2);
    idx = find(n_mode == n); xt = idx(1) + 0.5;               % label next to the first realization on this mode
    text(xt, (2*pi*n - phi)/tau, sprintf('$n=%d$', n), 'Interpreter', 'latex', 'FontSize', 16, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
end
plot(seeds, wbar, 'o', 'MarkerSize', 8, 'MarkerFaceColor', 'w', 'LineWidth', 1.2, 'Color', c(1,:));
xlabel('Realization', 'Interpreter', 'latex', 'FontSize', 22);
ylabel('$\bar{\omega}$ (rad/ns)', 'Interpreter', 'latex', 'FontSize', 22);
xlim([0.5 n_seed+0.5]); ylim([min(wbar)-0.8 max(wbar)+0.8]);
set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
title('(a)', 'Interpreter', 'latex', 'FontSize', 22, 'FontWeight', 'normal', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);

% (b) deviation of the order parameter from unity, logarithmic scale
nexttile; hold on;
plot(seeds, 1-S_real, 's', 'MarkerSize', 8, 'Color', c(4,:), 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(seeds, 1-SB(:,3), '^', 'MarkerSize', 9, 'Color', c(3,:), 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(seeds, 1-SB(:,2), 'd', 'MarkerSize', 8, 'Color', c(2,:), 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(seeds, 1-SB(:,1), 'o', 'MarkerSize', 7, 'Color', c(1,:), 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(seeds, 1-SB(:,4), 'x', 'MarkerSize', 10, 'Color', 'k', 'LineWidth', 1.4);
set(gca, 'YScale', 'log');
xlabel('Realization', 'Interpreter', 'latex', 'FontSize', 22);
ylabel('$1-\langle S\rangle$', 'Interpreter', 'latex', 'FontSize', 22);
xlim([0.5 n_seed+0.5]); ylim([2e-3 60]);
set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1, 'YTick', [1e-2 1e-1 1 10]);
legend({'real $K_{pq}$', 'predicted, $\Delta_p$ only', 'predicted, $\Delta_p$ and $\bar{\omega}$', 'measured $\psi_p$', 'measured $\psi_p$ of realization 1'}, ...
    'Interpreter', 'latex', 'FontSize', 15, 'Location', 'north', 'Box', 'off', 'NumColumns', 1);
title('(b)', 'Interpreter', 'latex', 'FontSize', 22, 'FontWeight', 'normal', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);

out_pdf = './phase_transfer_results/supp_initial_phase_binary.pdf';
exportgraphics(gcf, out_pdf, 'ContentType', 'vector');
fprintf('saved %s\n', out_pdf);
