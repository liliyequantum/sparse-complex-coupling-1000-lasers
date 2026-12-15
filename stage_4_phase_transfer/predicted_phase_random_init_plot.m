%% predicted_phase_random_init_plot.m
% Fig. S15 for SI Sec. S6-C (robustness of the weighted optimum to the
% initial phases): weighted Stage-3 optima at M = 100 on the link support of
% the binary optimum at kappa = 1 ns^-1, 20 realizations of random initial
% phases per budget rho = K_tot/K_0, integrated to 400 ns
% (predicted_phase_random_init_long_wt20.m, window [350,400] ns).
%   (a) rho = 0.5: locked frequency wbar of each realization, with the
%       external-cavity modes (2 pi n - phi)/tau for n = 0 and n = -1;
%   (b) rho = 0.5: 1 - <S> of each realization on a log scale: real coupling K,
%       and with the output phases e^{-i psi_p} measured in the same run,
%       predicted from the detunings and wbar (second level), predicted from
%       the detunings only (first level), or measured in realization 1 and
%       applied to all others;
%   (c) all budgets rho = 1, 0.8, 0.7, 0.6, 0.5: number of distinct
%       external-cavity modes reached by the 20 realizations (left axis) and
%       fraction of realizations locked on n = 0 (right axis).
% Output: ./phase_transfer_results/supp_initial_phase.pdf
clear; close all;
load('./phase_transfer_results/predicted_phase_random_init_long_wt20.mat', 'out');
tau = 3; phi = atan(5);
c = [0.20 0.45 0.75; 0.85 0.33 0.10; 0.20 0.60 0.30; 0.50 0.50 0.50; 0.49 0.18 0.56];   % (b) markers
rho_show = 0.5;  rhos = [1 0.8 0.7 0.6 0.5];

figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 1100 880]);
tl = tiledlayout(2, 2, 'TileSpacing', 'loose', 'Padding', 'loose');

% ---- (a,b): realization-resolved results at rho_show ----
o = out(strcmp({out.tag}, sprintf('wt_M100_bfrac_%g_kappa_1', rho_show)));
n_seed = numel(o);  seeds = 1:n_seed;
wbar = arrayfun(@(x) x.wbw(3), o);
S_real = arrayfun(@(x) x.Sw(3), o);
SB = cell2mat(arrayfun(@(x) x.SB(:).', o(:), 'UniformOutput', false));   % [meas full lead dflt psi1]

nexttile; hold on;
for n = [0 -1]
    yline((2*pi*n - phi)/tau, '--', 'Color', c(4,:), 'LineWidth', 1.2);
end
plot(seeds, wbar, 'o', 'MarkerSize', 8, 'MarkerFaceColor', 'w', 'LineWidth', 1.2, 'Color', c(1,:));
text(10.5, (2*pi*0 - phi)/tau + 0.12, '$n=0$', 'Interpreter', 'latex', 'FontSize', 18, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
text(10.5, (2*pi*(-1) - phi)/tau + 0.12, '$n=-1$', 'Interpreter', 'latex', 'FontSize', 18, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
xlabel('Realization', 'Interpreter', 'latex', 'FontSize', 22);
ylabel('$\bar{\omega}$ (rad/ns)', 'Interpreter', 'latex', 'FontSize', 22);
xlim([0.5 n_seed+0.5]); ylim([-3.2 0.3]);
set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
title(sprintf('(a) $\\rho=%g$', rho_show), 'Interpreter', 'latex', 'FontSize', 22, 'FontWeight', 'normal', ...
    'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);

nexttile; hold on;
plot(seeds, 1-S_real, 's', 'MarkerSize', 8, 'Color', c(4,:), 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(seeds, 1-SB(:,3), '^', 'MarkerSize', 8, 'Color', c(3,:), 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(seeds, 1-SB(:,2), 'd', 'MarkerSize', 8, 'Color', c(2,:), 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(seeds, 1-SB(:,1), 'o', 'MarkerSize', 8, 'Color', c(1,:), 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
plot(seeds, 1-SB(:,5), 'x', 'MarkerSize', 9, 'Color', c(5,:), 'LineWidth', 1.6);
set(gca, 'YScale', 'log');
xlabel('Realization', 'Interpreter', 'latex', 'FontSize', 22);
ylabel('$1-\langle S\rangle$', 'Interpreter', 'latex', 'FontSize', 22);
xlim([0.5 n_seed+0.5]); ylim([4e-5 4]);
set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1, 'YTick', [1e-4 1e-3 1e-2 1e-1 1]);
legend({'real $K_{pq}$', 'predicted, $\Delta_p$ only', 'predicted, $\Delta_p$ and $\bar{\omega}$', 'measured $\psi_p$', '$\psi_p$ of realization 1'}, ...
    'Interpreter', 'latex', 'FontSize', 14, 'Location', 'north', 'Box', 'off', 'NumColumns', 2);
title(sprintf('(b) $\\rho=%g$', rho_show), 'Interpreter', 'latex', 'FontSize', 22, 'FontWeight', 'normal', ...
    'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);

% ---- (c): number of modes reached and fraction on n = 0 versus rho ----
n_modes = zeros(size(rhos));  f0 = zeros(size(rhos));
for i = 1:numel(rhos)
    oi = out(strcmp({out.tag}, sprintf('wt_M100_bfrac_%g_kappa_1', rhos(i))));
    nm = [oi.n_mode];  n_modes(i) = numel(unique(nm));  f0(i) = mean(nm == 0);
end
ax = nexttile([1 2]); hold on;
yyaxis left;
plot(rhos, n_modes, 'o-', 'Color', c(1,:), 'LineWidth', 1.5, 'MarkerSize', 9, 'MarkerFaceColor', 'w');
ylabel('Number of modes reached', 'Interpreter', 'latex', 'FontSize', 22);
ylim([0 7]); set(gca, 'YTick', 0:7, 'YColor', c(1,:));
yyaxis right;
plot(rhos, f0, 's--', 'Color', c(2,:), 'LineWidth', 1.5, 'MarkerSize', 9, 'MarkerFaceColor', 'w');
ylabel('Fraction on $n=0$', 'Interpreter', 'latex', 'FontSize', 22);
ylim([0 1]); set(gca, 'YColor', c(2,:));
xlabel('$\rho=K_{\mathrm{tot}}/K_0$', 'Interpreter', 'latex', 'FontSize', 22);
xlim([0.45 1.05]); set(gca, 'XTick', rhos(end:-1:1));
set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
title('(c)', 'Interpreter', 'latex', 'FontSize', 22, 'FontWeight', 'normal', ...
    'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);

out_pdf = './phase_transfer_results/supp_initial_phase.pdf';
exportgraphics(gcf, out_pdf, 'ContentType', 'vector');
fprintf('saved %s\n', out_pdf);
