%% supp_initial_phase_M1000_plot.m
% SI figure: robustness of the weight-tuned M = 1000 optima to the initial
% phases (analogue of figs/supp_initial_phase.pdf at M = 100); run
% predicted_phase_random_init_M1000.m first (locally or through
% run_predicted_phase_random_init_M1000.sh on the server).
%   (a) rho = 0.7: locked frequency wbar of each of the 20 realizations of
%       random initial phases, with the external-cavity modes
%       (2 pi n - phi)/tau reached by the realizations dashed;
%   (b) rho = 0.7: 1 - <S> of each realization (log scale): real weighted
%       coupling K, and with the output phases e^{-i psi_p} measured in the
%       same run, predicted from the detunings and wbar, predicted from the
%       detunings only, or measured in realization 1 and applied to all
%       others;
%   (c) budgets rho = 1, 0.9, 0.8, 0.7: fraction of the 20 realizations
%       that are globally frequency locked in [350,400] ns and fraction
%       locked on the dominant mode n = 0. See the panel-(c) comment: at
%       the large budgets most realizations end in MODE-PARTITIONED states
%       (groups of lasers on neighboring external-cavity modes), so the
%       raw mode count of the M = 100 panel is not meaningful there.
% Output: ./phase_transfer_weighted_results/supp_initial_phase_M1000.pdf
clear; close all;
% merge the combined checkpoint (serial run) with the per-budget files of
% the server driver (RHO_ONLY jobs), deduplicating (tag, seed) pairs
resdir = './phase_transfer_weighted_results';
files = [dir(fullfile(resdir, 'predicted_phase_random_init_M1000.mat')); ...
         dir(fullfile(resdir, 'predicted_phase_random_init_M1000_bfrac_*.mat'))];
assert(~isempty(files), 'no predicted_phase_random_init_M1000*.mat found');
out = struct([]);  dflt = struct([]);
for fi = 1:numel(files)
    R = load(fullfile(files(fi).folder, files(fi).name), 'out', 'dflt');
    if isfield(R,'out') && ~isempty(R.out)
        for oo = R.out(:).'
            if isempty(out) || ~any(strcmp({out.tag}, oo.tag) & [out.seed] == oo.seed)
                if isempty(out), out = oo; else, out(end+1) = oo; end %#ok<SAGROW>
            end
        end
    end
    if isfield(R,'dflt') && ~isempty(R.dflt)
        for dd = R.dflt(:).'
            if isempty(dflt) || ~any(strcmp({dflt.tag}, dd.tag))
                if isempty(dflt), dflt = dd; else, dflt(end+1) = dd; end %#ok<SAGROW>
            end
        end
    end
end
fprintf('merged %d file(s): %d seeds, %d budgets\n', numel(files), numel(out), numel(dflt));
M = 1000;  tau = 3;  phi = atan(5);
c = [0.20 0.45 0.75; 0.85 0.33 0.10; 0.20 0.60 0.30; 0.50 0.50 0.50; 0.49 0.18 0.56];   % (b) markers
rho_show = 0.7;  rhos_c = [1 0.9 0.8 0.7];
tagf = @(rho) sprintf('wt_M%d_bfrac_%g_kappa_1', M, rho);

figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 1100 880]);
tl = tiledlayout(2, 2, 'TileSpacing', 'loose', 'Padding', 'loose');

% ---- (a,b): realization-resolved results at rho_show ----
o = out(strcmp({out.tag}, tagf(rho_show)));
[~, ix] = sort([o.seed]);  o = o(ix);
n_seed = numel(o);  seeds = 1:n_seed;
wbar = arrayfun(@(x) x.wbw(3), o);
S_real = arrayfun(@(x) x.Sw(3), o);
SB = cell2mat(arrayfun(@(x) x.SB(:).', o(:), 'UniformOutput', false));   % [meas full lead dflt psi1]
n_set = unique([o.n_mode]);

nexttile; hold on;
for n = n_set
    yline((2*pi*n - phi)/tau, '--', 'Color', c(4,:), 'LineWidth', 1.2);
    text(n_seed/2 + 0.5, (2*pi*n - phi)/tau + 0.12, sprintf('$n=%d$', n), ...
        'Interpreter', 'latex', 'FontSize', 18, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
end
locked_a = arrayfun(@(x) x.dsw(3), o) < 1e-2;   % globally locked realizations
plot(seeds(locked_a), wbar(locked_a), 'o', 'MarkerSize', 8, 'MarkerFaceColor', 'w', 'LineWidth', 1.2, 'Color', c(1,:));
plot(seeds(~locked_a), wbar(~locked_a), 'o', 'MarkerSize', 8, 'MarkerFaceColor', c(4,:), 'LineWidth', 1.2, 'Color', c(4,:));
xlabel('Realization', 'Interpreter', 'latex', 'FontSize', 22);
ylabel('$\bar{\omega}$ (rad/ns)', 'Interpreter', 'latex', 'FontSize', 22);
wl = (2*pi*min(n_set) - phi)/tau;  wh = (2*pi*max(n_set) - phi)/tau;
xlim([0.5 n_seed+0.5]); ylim([wl - 0.8, wh + 1.1]);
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
xlim([0.5 n_seed+0.5]); ylim([1e-4 4]);
set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1, 'YTick', [1e-4 1e-3 1e-2 1e-1 1]);
legend({'real $K_{pq}$', 'predicted, $\Delta_p$ only', 'predicted, $\Delta_p$ and $\bar{\omega}$', 'measured $\psi_p$', '$\psi_p$ of realization 1'}, ...
    'Interpreter', 'latex', 'FontSize', 14, 'Location', 'north', 'Box', 'off', 'NumColumns', 2);
title(sprintf('(b) $\\rho=%g$', rho_show), 'Interpreter', 'latex', 'FontSize', 22, 'FontWeight', 'normal', ...
    'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);

% ---- (c): locking reliability and mode concentration vs rho ----
% At M = 1000 the raw mode count of the M = 100 panel is not meaningful at
% the large budgets: most realizations there end in MODE-PARTITIONED
% states (groups of lasers held on neighboring external-cavity modes, the
% per-laser frequencies split by multiples of 2 pi/tau), not in a global
% locked state. Panel (c) therefore shows the fraction of realizations
% that are globally frequency locked (all per-laser frequencies within
% dw_lock of wbar) and the fraction locked on the dominant mode n = 0;
% the mode counts among the locked realizations are quoted in the SI text.
dw_lock = 1e-2;                              % rad/ns (mode spacing 2 pi/tau = 2.09)
f_lock = zeros(size(rhos_c));  f0 = zeros(size(rhos_c));  n_modes = zeros(size(rhos_c));
for i = 1:numel(rhos_c)
    oi = out(strcmp({out.tag}, tagf(rhos_c(i))));
    locked = arrayfun(@(x) x.dsw(3), oi) < dw_lock;
    nm = [oi.n_mode];
    f_lock(i) = mean(locked);
    f0(i) = mean(locked & nm == 0);
    n_modes(i) = numel(unique(nm(locked)));
    fprintf('rho = %g: locked %d/%d, modes among locked: %s, on n=0: %d\n', ...
        rhos_c(i), sum(locked), numel(oi), mat2str(unique(nm(locked))), sum(locked & nm == 0));
end
ax = nexttile([1 2]); hold on;
plot(rhos_c, f_lock, 'o-', 'Color', c(1,:), 'LineWidth', 1.5, 'MarkerSize', 9, 'MarkerFaceColor', 'w');
plot(rhos_c, f0, 's--', 'Color', c(2,:), 'LineWidth', 1.5, 'MarkerSize', 9, 'MarkerFaceColor', 'w');
ylabel('Fraction of realizations', 'Interpreter', 'latex', 'FontSize', 22);
ylim([0 1.05]);
xlabel('$\rho=K_{\mathrm{tot}}/K_0$', 'Interpreter', 'latex', 'FontSize', 22);
xlim([min(rhos_c)-0.05 max(rhos_c)+0.05]); set(gca, 'XTick', sort(rhos_c));
set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
legend({'frequency locked', 'locked on $n=0$'}, 'Interpreter', 'latex', ...
    'FontSize', 16, 'Location', 'northeast', 'Box', 'off');
title('(c)', 'Interpreter', 'latex', 'FontSize', 22, 'FontWeight', 'normal', ...
    'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);

out_pdf = './phase_transfer_weighted_results/supp_initial_phase_M1000.pdf';
exportgraphics(gcf, out_pdf, 'ContentType', 'vector');
fprintf('saved %s\n', out_pdf);
