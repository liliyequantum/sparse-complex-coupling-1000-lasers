% plot_S1.m
% Fig. S1(a-d): <S> versus the mean coupling per laser kbar for the
% frequency-proportional coupling ansatz K_pq = kappa*|Delta_p - Delta_q|,
% for the four models launched by run.sh:
%   (a) diode    alpha=5, tau=3   ns   (dashed line at kbar* = 7)
%   (b) VCSEL    alpha=2, tau=1   ns   (dashed line at kbar* = 10)
%   (c) VCSEL    alpha=0, tau=0.1 ns   (dashed line at kbar* = 20)
%   (d) Kuramoto alpha=0, tau=0        (dashed line at kbar* = 20)
% In this folder exp_sync.m integrates every K from the SAME fixed initial
% state and runs only the forward sweep, so each panel has a single curve.
%
% Output: freq_prop_fwd_<laser_type>_alpha<alpha>_tau<tau>.png (one per
% panel, 600 dpi) and Fig_S1_a-d.png (all four panels in one row).
clear; close all;

M = 20;
freq_fit_logic = 1;
coupling_type = 'freq_prop';
num_rng_w = 1234;
std_w = 14;
max_K_budget = 40;

% One row per panel: panel label, laser model, alpha, tau, GA coupling
% budget kbar_star (ns^-1, dashed line), upper x limit, model text label.
cases = { ...
    '(a)', 'diode',    5, 3,   7,  20, 'Diode'; ...
    '(b)', 'vcsel',    2, 1,   10, 20, 'VCSELs'; ...
    '(c)', 'vcsel',    0, 0.1, 20, 30, 'VCSELs'; ...
    '(d)', 'kuramoto', 0, 0,   20, 30, 'Kuramoto'};

% text-label position (normalized axes units): bottom right for (a,b),
% top left for (c,d), as in the paper figure
label_pos = {[0.95 0.12], 'right'; [0.95 0.12], 'right'; ...
             [0.05 0.90], 'left';  [0.05 0.90], 'left'};

fprintf('%-9s %6s %6s | %8s | %6s %10s\n', 'model', 'alpha', 'tau', 'K*fwd', 'kbar*', '<S> fwd');
fprintf('%s\n', repmat('-', 1, 56));

h_all = figure(100); clf;
set(h_all, 'Position', [50, 500, 1500, 340], 'Color', 'w');
tl = tiledlayout(h_all, 1, size(cases, 1), 'TileSpacing', 'compact', 'Padding', 'compact');

for ic = 1:size(cases, 1)
    panel      = cases{ic, 1};
    laser_type = cases{ic, 2};
    alpha      = cases{ic, 3};
    tau        = cases{ic, 4};
    kbar_star  = cases{ic, 5};
    x_max      = cases{ic, 6};
    model_lbl  = cases{ic, 7};

    % ---- load the scan (file names as saved by exp_sync.m) --------------
    if strcmpi(laser_type, 'kuramoto')
        fname = ['./',laser_type,'_data/',coupling_type,'_scan_M_',num2str(M),...
            '_rng_w_', num2str(num_rng_w), '_std_w_', num2str(std_w),...
            '_maxKbudget_',num2str(max_K_budget),'.mat'];
    elseif freq_fit_logic == 1
        fname = ['./',laser_type,'_data/',coupling_type,'_scan_M_',num2str(M),...
            '_alpha_',num2str(alpha),'_tau_',num2str(tau), '_rng_w_', num2str(num_rng_w), '_std_w_', num2str(std_w),...
            '_maxKbudget_',num2str(max_K_budget),'_freqs.mat'];
    else
        fname = ['./',laser_type,'_data/',coupling_type,'_scan_M_',num2str(M),...
            '_alpha_',num2str(alpha),'_tau_',num2str(tau), '_rng_w_', num2str(num_rng_w), '_std_w_', num2str(std_w),...
            '_maxKbudget_',num2str(max_K_budget),'.mat'];
    end
    if ~isfile(fname)
        warning('plot_S1:missing', 'Missing %s -- skipping panel %s.', fname, panel);
        continue
    end
    data = load(fname);

    adjMatrix_mask = data.adjMatrix_mask;
    kappa_global_array = data.kappa_global_array;
    if strcmpi(laser_type, 'kuramoto')
        S_array = data.S_array.^2;   % same convention as the lastK plots
    else
        S_array = data.S_array;
    end
    clear data

    % ---- kappa -> mean coupling per laser kbar = (kappa/M) sum|Dp-Dq| ---
    budget_0 = sum(sum(adjMatrix_mask))./M;
    kbar     = kappa_global_array * budget_0;   % ns^-1, runs 0..max_K_budget

    % ---- transition point (largest jump of <S>) and <S> at kbar* --------
    [~, idx_fwd] = max(diff(S_array));
    kbar_jump_fwd = kbar(idx_fwd);
    S_star_fwd = interp1(kbar, S_array, kbar_star);
    fprintf('%-9s %6g %6g | %8.4f | %6g %10.4f\n', ...
        laser_type, alpha, tau, kbar_jump_fwd, kbar_star, S_star_fwd);

    % ---- single-panel figure and the same panel in the combined row -----
    h = figure(ic); clf;
    set(h, 'Position', [100 + 380*(ic-1), 100, 350, 300], 'Color', 'w');
    ax_single = axes(h);
    ax_tile   = nexttile(tl, ic);
    % panel labels (a)-(d) on the single-panel figures only, not in figure(100)
    draw_panel(ax_single, kbar, S_array, kbar_star, x_max, alpha, tau, ...
        panel, model_lbl, label_pos{ic, 1}, label_pos{ic, 2});
    draw_panel(ax_tile, kbar, S_array, kbar_star, x_max, alpha, tau, ...
        '', model_lbl, label_pos{ic, 1}, label_pos{ic, 2});

    out_png = sprintf('freq_prop_fwd_%s_alpha%g_tau%g.png', laser_type, alpha, tau);
    exportgraphics(ax_single, out_png, 'Resolution', 600);
end

exportgraphics(h_all, 'Fig_S1_a-d.png', 'Resolution', 600);


function draw_panel(ax, kbar, S, kbar_star, x_max, alpha, tau, panel, model_lbl, lpos, lalign)
    hold(ax, 'on');
    plot(ax, kbar, S, '-o', 'Color', [0.8500 0.3250 0.0980], ...
        'MarkerFaceColor', [0.8500 0.3250 0.0980], 'LineWidth', 1.5, 'MarkerSize', 2.5);
    xline(ax, kbar_star, '--k', 'LineWidth', 1.2);
    xlabel(ax, '$\bar{k}\ (\mathrm{ns}^{-1})$', 'FontSize', 18, 'Interpreter', 'latex');
    ylabel(ax, '$\langle S \rangle$', 'FontSize', 18, 'Interpreter', 'latex');
    title(ax, ['$\alpha = $ ', num2str(alpha),', ', '$\tau = $ ', num2str(tau), ' $ns$'], 'Interpreter', 'latex');
    ylim(ax, [0, 1]);
    xlim(ax, [0, x_max]);
    yticks(ax, [0 0.5 1]);
    xt = unique([0, 10:10:x_max, kbar_star]);
    xticks(ax, xt);
    text(ax, lpos(1), lpos(2), model_lbl, 'Units', 'normalized', ...
        'HorizontalAlignment', lalign, 'FontSize', 16, 'FontName', 'Times New Roman');
    if ~isempty(panel)   % panel = '' -> no (a)-(d) label
        text(ax, -0.30, 1.10, ['$', panel, '$'], 'Units', 'normalized', ...
            'Interpreter', 'latex', 'FontSize', 16);
    end
    set(ax, ...
        'FontSize', 18, ...
        'FontName', 'Times New Roman', ...
        'TickLabelInterpreter', 'latex', ...
        'Box', 'on', ...
        'LineWidth', 1, ...
        'Layer', 'top');
end
