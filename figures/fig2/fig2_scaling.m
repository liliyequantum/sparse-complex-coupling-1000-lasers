clear; close all;
% Main-text Fig. 2: (a) optimal synchronization <S>* versus M for Stages
% 1-4 and the ER benchmark; (b,c) weight tuning on the Stage-3 binary
% optimum, best <S> versus the coupling-budget ratio rho = K_tot/K_0 at
% M = 100 (b) and M = 1000 (c), which shows that continuous nonnegative
% weights do not lift the ceiling of real couplings either.
% The former panel (b) (optimal connectivity chi* versus 1/(M-1)) has
% moved to the SM: figures/figS09/supp_connectivity_scaling.m.

%% --- Configuration & Data Loading ---
Ms = [24, 50, 100, 200, 300, 500, 800, 1000]; % [24, 50, 100, 200, 300, 500, 800, 1000]
num_w = 20;
num_w_frac = 3;
num_w_rand = 3;
num_w_pt = 3;

% Pre-allocate arrays
chis_critical = zeros(length(Ms), num_w);
S_max = zeros(length(Ms), num_w);
chis_critical_frac = zeros(length(Ms), num_w_frac);
S_max_frac = zeros(length(Ms), num_w_frac);
chis_critical_rand = zeros(length(Ms), num_w_rand);
S_max_rand = zeros(length(Ms), num_w_rand);
best_Ss = zeros(length(Ms), num_w_frac);
S_pt = zeros(length(Ms), num_w_pt);
cores = [1, 1, 2, 11, 16, 16, 20, 32]; % [1, 1, 2, 11, 16, 16, 20, 32]

% 1. Connection Scan Data
for Midx = 1:length(Ms)
    M = Ms(Midx);
    for widx = 1:num_w
        nrngw = (Midx-1)*100 + widx;
        data = load(['../../stage_1_2_connect_frac_scan/data_connect_scan/connect_scan_M_',num2str(M),'_rngw_',num2str(nrngw),'.mat']);
        [S_max(Midx,widx), idx_max] = max(data.S_array);
        chis_critical(Midx,widx) = data.chi_real_array(idx_max);
    end
end

% 2. Fraction Scan Data
for Midx = 1:length(Ms)
    M = Ms(Midx);
    for widx = 1:num_w_frac
        nrngw = (Midx-1)*100 + widx;
        data = load(['../../stage_1_2_connect_frac_scan/data_frac_scan_pro/M_',num2str(M),'_rngw_',num2str(nrngw),'.mat']);
        [S_max_frac(Midx,widx), idx_max] = max(data.S_max_array);
        chis_critical_frac(Midx,widx) = data.chi_sel_values(idx_max);
    end
end

% 3. Rand Scan Data
for Midx = 1:length(Ms)
    M = Ms(Midx);
    for widx = 1:num_w_rand
        nrngw = (Midx-1)*100 + widx;
        data = load(['../../stage_1_2_connect_frac_scan/data_random_coupling_scan/random_coupling_scan_M_',num2str(M),'_rngw_',num2str(nrngw),'.mat']);
        tmp = max(data.S_array, [], 2);
        [S_max_rand(Midx,widx),idx_max] = max(tmp);
        chis_critical_rand(Midx,widx) = data.chi_real_array(idx_max);
    end
end

% 4. PIGA Data
for Midx = 1:length(Ms)
    M = Ms(Midx);
    core = cores(Midx);
    for widx = 1:num_w_frac
        nrngw = (Midx-1)*100 + widx;
        data = load(['../../stage_3_piga_sparse/data_piga/piga_sparse_M_',num2str(M),...
            '_rng_',num2str(nrngw),'_n_cores',num2str(core),'.mat']);
        best_Ss(Midx, widx) = data.best_of_run.val;
    end
end

% 5. Phase Transfer (Stage 4) Data
for Midx = 1:length(Ms)
    M = Ms(Midx);
    for widx = 1:num_w_pt
        nrngw = (Midx-1)*100 + widx;
        data = load(['../../stage_4_phase_transfer/phase_transfer_results/phase_transfer_run_M',...
            num2str(M),'_rng',num2str(nrngw),'.mat']);
        S_pt(Midx, widx) = data.aveS3;
    end
end

% Compute Statistics
S_max_ave_w  = mean(S_max, 2);
S_max_std_w  = std(S_max, 0, 2);

S_max_ave_w_frac  = mean(S_max_frac, 2);
S_max_std_w_frac  = std(S_max_frac, 0, 2);

S_max_ave_w_rand  = mean(S_max_rand, 2);
S_max_std_w_rand  = std(S_max_rand, 0, 2);

best_S_ave_w = mean(best_Ss, 2);
best_S_std_w = std(best_Ss, 0, 2);

S_pt_ave_w = mean(S_pt, 2);
S_pt_std_w = std(S_pt, 0, 2);

% 6. Weight-tuning budget scans (panels b, c)
bfrac_list = [0.5, 0.6, 0.7, 0.8, 0.9, 1];

% M = 100: three GA seeds, 1000 generations (SM Sec. S6-B data)
w100.M = 100; w100.rngw = 201; w100.kappa = 1; w100.chi_idx = 11;
w100.rng_list = 1:3;
w100_weighted_dir = '../../SM/beyond_unit_binary_links/data_piga_gen_1000';
w100_binary_dir = '../../SM/beyond_unit_binary_links/data_piga_gen_500';

w100.S_best = nan(1, numel(bfrac_list));
w100.S_lo = nan(1, numel(bfrac_list));
w100.S_hi = nan(1, numel(bfrac_list));
for ib = 1:numel(bfrac_list)
    vals = [];
    for ir = w100.rng_list
        f = sprintf([w100_weighted_dir '/piga_sparse_weighted_M_%d_rngw_%d' ...
            '_kappa_%g_chi_idx_%d_rng_%d_bfrac_%g.mat'], ...
            w100.M, w100.rngw, w100.kappa, w100.chi_idx, ir, bfrac_list(ib));
        if exist(f, 'file') ~= 2, warning('missing: %s', f); continue; end
        D = load(f, 'best_fitness');
        bf = D.best_fitness(D.best_fitness > 0);
        if isempty(bf), continue; end
        vals(end+1) = max(bf); %#ok<SAGROW>
    end
    if isempty(vals), continue; end
    w100.S_best(ib) = max(vals);
    w100.S_lo(ib) = min(vals);
    w100.S_hi(ib) = max(vals);
end
w100.S_binary = -inf;
for ir = w100.rng_list
    f = sprintf([w100_binary_dir '/piga_sparse_binary_M_%d_rngw_%d' ...
        '_kappa_%g_chi_idx_%d_rng_%d.mat'], ...
        w100.M, w100.rngw, w100.kappa, w100.chi_idx, ir);
    if exist(f, 'file') ~= 2, warning('missing: %s', f); continue; end
    Db = load(f, 'best_fitness');
    w100.S_binary = max(w100.S_binary, max(Db.best_fitness(:)));
end

% M = 1000: one GA seed, read the checkpoint (or final) of each rho
w1k.M = 1000; w1k.rngw = 701; w1k.kappa = 1;
w1k_dir = '../../stage_3_weight_tuning_M1000/data_piga_weighted_M1000';

w1k.S_best = nan(1, numel(bfrac_list));
w1k.S_binary = -inf;
for ib = 1:numel(bfrac_list)
    f = sprintf([w1k_dir '/piga_weighted_M_%d_rngw_%d_kappa_%g_bfrac_%g_final.mat'], ...
        w1k.M, w1k.rngw, w1k.kappa, bfrac_list(ib));
    if exist(f, 'file') ~= 2
        f = sprintf([w1k_dir '/piga_weighted_M_%d_rngw_%d_kappa_%g_bfrac_%g_ckpt.mat'], ...
            w1k.M, w1k.rngw, w1k.kappa, bfrac_list(ib));
    end
    if exist(f, 'file') ~= 2, warning('missing: bfrac = %g', bfrac_list(ib)); continue; end
    D = load(f, 'best_fitness', 'binary_best_S');
    bf = D.best_fitness(D.best_fitness > 0);
    if isempty(bf), continue; end
    w1k.S_best(ib) = max(bf);
    w1k.S_binary = max(w1k.S_binary, D.binary_best_S);
end

%% --- Plotting ---
Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;
Bluish_green = [0 158 115]./255;
Deep_royal_purple = [123 102 179]./255;
Benchmark_grey   = [150 150 150]./255;

hFig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 550 680]);
t = tiledlayout(2, 2, 'TileSpacing', 'Compact', 'Padding', 'Compact');

% Shaded error band helper: light fill between y-dy and y+dy
shade = @(x, y, dy, c) fill([x, fliplr(x)], [(y-dy)', fliplr((y+dy)')], c, ...
    'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');

% --- Top Panel (a): Scaling of S* ---
nexttile([1 2]); hold on;
shade(Ms, S_max_ave_w, S_max_std_w, Deep_sky_blue);
shade(Ms, S_max_ave_w_frac, S_max_std_w_frac, Vermilion_orange);
shade(Ms, best_S_ave_w, best_S_std_w, Bluish_green);
shade(Ms, S_max_ave_w_rand, S_max_std_w_rand, Benchmark_grey);
shade(Ms, S_pt_ave_w, S_pt_std_w, Deep_royal_purple);

e3 = plot(Ms, S_max_ave_w, '-', 'Color', Deep_sky_blue);
e4 = plot(Ms, S_max_ave_w_frac, '-', 'Color', Vermilion_orange);
e5 = plot(Ms, best_S_ave_w, '-', 'Color', Bluish_green);
e6 = plot(Ms, S_max_ave_w_rand, '-', 'Color', Benchmark_grey);
e7 = plot(Ms, S_pt_ave_w, '-', 'Color', Deep_royal_purple);

set([e3, e4, e5, e6, e7], 'LineWidth', 2);

% Semi-transparent filled dots at the mean data points
dot_alpha = 0.5; dot_size = 45;
scatter(Ms, S_max_ave_w, dot_size, Deep_sky_blue, 'filled', ...
    'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');
scatter(Ms, S_max_ave_w_frac, dot_size, Vermilion_orange, 'filled', ...
    'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');
scatter(Ms, best_S_ave_w, dot_size, Bluish_green, 'filled', ...
    'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');
scatter(Ms, S_max_ave_w_rand, dot_size, Benchmark_grey, 'filled', ...
    'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');
scatter(Ms, S_pt_ave_w, dot_size, Deep_royal_purple, 'filled', ...
    'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');

grid on; ax2 = gca;
ax2.GridAlpha = 0.15;
xlabel('$M$', 'Interpreter', 'latex', 'FontSize', 19);
ylabel('$\langle S \rangle^{*}$', 'Interpreter', 'latex', 'FontSize', 19);
xticks(Ms(3:end)); xticklabels(string(Ms(3:end)));
ylim([0.5, 1]); yticks([0.6, 0.7, 0.8, 0.9, 1.0]);
set(ax2, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);

% Legend outside the axes (PRL style: above the figure, single strip)
lgd = legend([e3, e4, e5, e7, e6], ...
    {'Stage 1', 'Stage 2', 'Stage 3', 'Stage 4', 'Benchmark'}, ...
    'Interpreter', 'latex', 'FontSize', 16, 'Orientation', 'horizontal', ...
    'NumColumns', 3);
lgd.Layout.Tile = 'north';
lgd.Box = 'off';
lgd.ItemTokenSize = [24, 18];

% Panel label (a)
text(ax2, -0.095, 1.12, '(a)', 'Units', 'normalized', ...
    'Interpreter', 'latex', 'FontSize', 18, 'FontWeight', 'bold');

% --- Bottom panels (b, c): weight tuning versus coupling budget ----------
% Solid line: best <S> of the GA seeds at each budget rho = K_tot/K_0;
% shaded band (M = 100 only): seed-to-seed range over the three seeds;
% dashed line: the parent Stage-3 binary optimum at K_0.
for ip = 1:2
    nexttile; hold on;
    if ip == 1
        w = w100; panel_label = '(b)';
    else
        w = w1k; panel_label = '(c)';
    end

    ok = ~isnan(w.S_best);
    if ip == 1
        fill([bfrac_list(ok), fliplr(bfrac_list(ok))], ...
            [w.S_lo(ok), fliplr(w.S_hi(ok))], Bluish_green, ...
            'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    plot(bfrac_list(ok), w.S_best(ok), '-o', ...
        'Color', Bluish_green, 'LineWidth', 2, ...
        'MarkerFaceColor', Bluish_green, 'MarkerSize', 5);
    yline(w.S_binary, '--', 'Color', Bluish_green, 'LineWidth', 1.25);

    grid on; ax = gca;
    ax.GridAlpha = 0.15;
    xlabel('$\rho = K_{\mathrm{tot}}/K_0$', 'Interpreter', 'latex', 'FontSize', 19);
    if ip == 1
        ylabel('Best $\langle S\rangle$', 'Interpreter', 'latex', 'FontSize', 19);
    else
        set(ax, 'YTickLabel', []);
    end
    title(sprintf('$M = %d$', w.M), 'Interpreter', 'latex', 'FontSize', 18);
    xlim([min(bfrac_list), max(bfrac_list)]);   % axis tight in x
    xticks([0.5, 0.7, 0.9]);
    ylim([0.5, 1]); yticks([0.6, 0.7, 0.8, 0.9, 1.0]);
    set(ax, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);

    text(ax, -0.21 + 0.14*(ip-1), 1.14, panel_label, 'Units', 'normalized', ...
        'Interpreter', 'latex', 'FontSize', 18, 'FontWeight', 'bold');

    fprintf('%s M = %d: binary best = %.4f, weighted best per rho:\n', ...
        panel_label, w.M, w.S_binary);
    fprintf('   rho = %g -> %.4f\n', [bfrac_list(ok); w.S_best(ok)]);
end

%% --- Export ---
exportgraphics(hFig, 'fig2_scaling_budget_redrawn.pdf', 'ContentType', 'vector');
