% Best <S> per generation versus generation for the Stage-4 WEIGHTED GA,
% from the data in data_piga_gen_500/piga_sparse_weighted_M_..._rng_..._bfrac_....mat
% (best_fitness: numGenerations x 1 per-generation best coherence).
% Set bfrac below (1, 0.9, 0.8, 0.7, 0.6, 0.5) and rerun to get one figure
% per coupling-budget fraction.
% For each kappa the BEST of the three GA rng seeds (highest final best
% <S>) is plotted as a solid curve; the seed-to-seed robustness is shown
% by a shaded min-max envelope over ALL three seeds (computed on the
% generations completed by every seed).
% Runs saved mid-checkpoint (trailing zeros in best_fitness) are truncated
% to the last completed generation.
% Dashed horizontal lines: best Stage-3 binary GA <S> per kappa (max over
% its three seeds), the baseline the weighted stage starts from.
% Figures 2-4 (one per kappa): best <S> versus coupling budget (in units
% of K_0 = kappa*L) over ALL six budget fractions, best seed as solid
% line, min-max over seeds shaded, binary best at K_0 dashed.
% NOTATION (matches SI Sec. S6-B): the GA budget is the TOTAL coupling
%   K_tot = sum_{p<q} K_pq  (sum of strict-upper weights, held fixed),
% K_0 = kappa*L is K_tot of the binary optimum, and rho = K_tot/K_0 is the
% scanned ratio (bfrac). The per-laser coupling budget of SI Sec. S1,
% (1/M) sum_{p,q} K_pq, equals 2*K_tot/M. Axis labels/titles use K_tot.
clear; clc; close all;

M = 100;
rngw = 201;
weighted_dir = './data_piga_gen_1000';   % weighted GA data to plot
binary_dir = './data_piga_gen_500';      % binary baseline (never continued)
out_suffix = '_gen_1000';                % appended to saved figure names
bfrac = 0.5;                       % budget fraction: 1 | 0.9 | 0.8 | 0.7 | 0.6 | 0.5
kappa_list = [0.5, 1, 1.5];
chi_idx_list = [23, 11, 8];      % Stage-2 rewiring optimum per kappa
rng_list = 1:3;                  % GA seeds

Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;
Bluish_green = [0 158 115]./255;
kappa_colors = {Deep_sky_blue, Bluish_green, Vermilion_orange};

figure(1); clf;
set(gcf, 'Position', [100, 100, 640, 440], 'Color', 'w');
hold on;

h_kappa = gobjects(numel(kappa_list), 1);
legend_labels = cell(numel(kappa_list), 1);
S_binary_list = -inf(numel(kappa_list), 1);   % binary best per kappa (fig 2-4)
for ik = 1:numel(kappa_list)
    kappa = kappa_list(ik);
    chi_idx = chi_idx_list(ik);

    % best Stage-3 binary result over its three GA seeds -> dashed baseline
    S_binary = -inf;
    for ir = 1:numel(rng_list)
        binary_file = sprintf([binary_dir '/piga_sparse_binary_M_%d_rngw_%d' ...
            '_kappa_%g_chi_idx_%d_rng_%d.mat'], ...
            M, rngw, kappa, chi_idx, rng_list(ir));
        if exist(binary_file, 'file') ~= 2
            warning('missing: %s', binary_file);
            continue;
        end
        Db = load(binary_file, 'best_fitness');
        S_binary = max(S_binary, max(Db.best_fitness(:)));
    end
    if isfinite(S_binary)
        yline(S_binary, '--', 'Color', kappa_colors{ik}, ...
            'LineWidth', 1.25, 'HandleVisibility', 'off');
        fprintf('kappa = %g: binary best <S> = %.4f (dashed line)\n', ...
            kappa, S_binary);
    end
    S_binary_list(ik) = S_binary;

    % load all seeds; keep every curve for the robustness envelope
    curves = {}; seeds = []; finals = [];
    for ir = 1:numel(rng_list)
        data_file = sprintf([weighted_dir '/piga_sparse_weighted_M_%d_rngw_%d' ...
            '_kappa_%g_chi_idx_%d_rng_%d_bfrac_%g.mat'], ...
            M, rngw, kappa, chi_idx, rng_list(ir), bfrac);
        if exist(data_file, 'file') ~= 2
            warning('missing: %s', data_file);
            continue;
        end
        D = load(data_file, 'best_fitness');
        bf = D.best_fitness(:);

        % truncate an unfinished run (checkpointed): keep up to last nonzero
        last = find(bf > 0, 1, 'last');
        if isempty(last), warning('empty run: %s', data_file); continue; end
        bf = bf(1:last);

        fprintf('kappa = %g, rng = %d: %d generations, final best = %.4f\n', ...
            kappa, rng_list(ir), last, bf(end));

        curves{end+1} = bf; seeds(end+1) = rng_list(ir); finals(end+1) = bf(end); %#ok<SAGROW>
    end
    if isempty(curves), warning('no data for kappa = %g', kappa); continue; end

    % min-max envelope across seeds on the common generation range
    genC = min(cellfun(@numel, curves));
    B = cell2mat(cellfun(@(c) c(1:genC).', curves.', 'UniformOutput', false));
    lo = min(B, [], 1);  hi = max(B, [], 1);
    fill([1:genC, genC:-1:1], [lo, fliplr(hi)], kappa_colors{ik}, ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');

    % all seeds as faint thin lines (full length of each run)
    for ic = 1:numel(curves)
        plot(1:numel(curves{ic}), curves{ic}, '-', ...
            'Color', [kappa_colors{ik}, 0.35], 'LineWidth', 0.75, ...
            'HandleVisibility', 'off');
    end

    % best seed on top
    [~, ib] = max(finals);
    h_kappa(ik) = plot(1:numel(curves{ib}), curves{ib}, '-', ...
        'Color', kappa_colors{ik}, 'LineWidth', 2);
    legend_labels{ik} = sprintf('$\\kappa = %g$ (best: rng %d)', kappa, seeds(ib));
    fprintf(['  -> kappa = %g: best seed = rng %d, best <S> = %.4f, ' ...
        'seed spread at gen %d = %.4f\n'], ...
        kappa, seeds(ib), finals(ib), genC, hi(end) - lo(end));
end

xlabel('generation', 'FontSize', 18, 'Interpreter', 'latex');
ylabel('best $\langle S\rangle$', 'FontSize', 18, 'Interpreter', 'latex');
title(sprintf('$M = %d$, island GA on link weights, $K_{\\mathrm{tot}} = %g\\,K_{0}$', ...
    M, bfrac), 'FontSize', 16, 'Interpreter', 'latex');
set(gca, 'FontSize', 16, 'TickLabelInterpreter', 'latex', ...
    'Box', 'on', 'LineWidth', 1);
grid on; set(gca, 'GridAlpha', 0.15);

h_bin = plot(nan, nan, 'k--', 'LineWidth', 1.25);   % legend proxy
keep = isgraphics(h_kappa);
legend([h_kappa(keep); h_bin], [legend_labels(keep); {'binary best'}], ...
    'Location', 'southeast', 'Interpreter', 'latex');

out_png = sprintf('piga_weighted_convergence_M_%d_bfrac_%g%s.png', M, bfrac, out_suffix);
exportgraphics(gcf, out_png);
fprintf('saved %s\n', out_png);

% ---- Figures 2-4: best <S> versus coupling budget, one figure per kappa --
% Solid line: BEST of the three GA seeds at each budget fraction; shaded
% area: min-max over the three seeds; dashed line: binary best at K_0.
bfrac_list = [0.5, 0.6, 0.7, 0.8, 0.9, 1];

for ik = 1:numel(kappa_list)
    kappa = kappa_list(ik);
    chi_idx = chi_idx_list(ik);

    S_best = nan(1, numel(bfrac_list));
    S_lo = nan(1, numel(bfrac_list));
    S_hi = nan(1, numel(bfrac_list));
    for ib = 1:numel(bfrac_list)
        vals = [];
        for ir = 1:numel(rng_list)
            data_file = sprintf([weighted_dir '/piga_sparse_weighted_M_%d_rngw_%d' ...
                '_kappa_%g_chi_idx_%d_rng_%d_bfrac_%g.mat'], ...
                M, rngw, kappa, chi_idx, rng_list(ir), bfrac_list(ib));
            if exist(data_file, 'file') ~= 2
                warning('missing: %s', data_file);
                continue;
            end
            D = load(data_file, 'best_fitness');
            bf = D.best_fitness(:);
            bf = bf(bf > 0);                 % drop unwritten checkpoint tail
            if isempty(bf), warning('empty run: %s', data_file); continue; end
            vals(end+1) = max(bf); %#ok<SAGROW>
        end
        if isempty(vals)
            warning('no data for kappa = %g, bfrac = %g', kappa, bfrac_list(ib));
            continue;
        end
        S_best(ib) = max(vals);
        S_lo(ib) = min(vals);
        S_hi(ib) = max(vals);
        fprintf('kappa = %g, bfrac = %g: best <S> = %.4f (min %.4f, %d seeds)\n', ...
            kappa, bfrac_list(ib), S_best(ib), S_lo(ib), numel(vals));
    end

    figure(1 + ik); clf;
    set(gcf, 'Position', [100 + 40*ik, 100, 480, 440], 'Color', 'w');
    hold on;

    ok = ~isnan(S_best);
    fill([bfrac_list(ok), fliplr(bfrac_list(ok))], ...
        [S_lo(ok), fliplr(S_hi(ok))], kappa_colors{ik}, ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    h_w = plot(bfrac_list(ok), S_best(ok), '-o', ...
        'Color', kappa_colors{ik}, 'LineWidth', 2, ...
        'MarkerFaceColor', kappa_colors{ik}, 'MarkerSize', 6);
    h_b = yline(S_binary_list(ik), '--', 'Color', kappa_colors{ik}, ...
        'LineWidth', 1.25);

    xlabel('$\rho = K_{\mathrm{tot}}/K_0$', 'FontSize', 26, 'Interpreter', 'latex');
    ylabel('Best $\langle S\rangle$', 'FontSize', 26, 'Interpreter', 'latex');
    title(sprintf('$\\kappa = %.1f$', kappa), 'FontSize', 26, 'Interpreter', 'latex');
    set(gca, 'FontSize', 24, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
    grid on; set(gca, 'GridAlpha', 0.15);
    xlim([min(bfrac_list) - 0.02, max(bfrac_list) + 0.02]);
    ylim([0.5, 1]);
    legend([h_w, h_b], {'Weighted best', 'Binary best at $K_0$'}, ...
        'Location', 'southeast', 'Interpreter', 'latex', 'FontSize', 22);

    out_png = sprintf('piga_weighted_budget_M_%d_kappa_%g%s.png', M, kappa, out_suffix);
    exportgraphics(gcf, out_png);
    fprintf('saved %s\n', out_png);
end

% ---- Figure 5: best weighted coupling matrix at bfrac_adj per kappa ------
% For each kappa the best_of_run.adj of the BEST of the three GA seeds
% (highest best <S>), plotted as the full symmetric weight matrix with a
% white -> kappa-color colormap (weights are continuous here).
bfrac_adj = 0.6;

figure(5); clf;
set(gcf, 'Position', [100, 560, 1200, 380], 'Color', 'w');
tl5 = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for ik = 1:numel(kappa_list)
    kappa = kappa_list(ik);
    chi_idx = chi_idx_list(ik);

    % load the three seeds, keep the best run
    best_val = -inf; best_run = []; best_seed = NaN;
    for ir = 1:numel(rng_list)
        data_file = sprintf([weighted_dir '/piga_sparse_weighted_M_%d_rngw_%d' ...
            '_kappa_%g_chi_idx_%d_rng_%d_bfrac_%g.mat'], ...
            M, rngw, kappa, chi_idx, rng_list(ir), bfrac_adj);
        if exist(data_file, 'file') ~= 2
            warning('missing: %s', data_file);
            continue;
        end
        D = load(data_file, 'best_of_run');
        if D.best_of_run.val > best_val
            best_val = D.best_of_run.val;
            best_run = D.best_of_run;
            best_seed = rng_list(ir);
        end
    end

    nexttile;
    if isempty(best_run)
        axis off;
        text(0.5, 0.5, 'no GA data', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'Interpreter', 'latex');
        continue;
    end

    W = best_run.adj;
    W = full(W + W.');                    % strict upper sparse -> full symmetric
    n_active = nnz(triu(W, 1) > 1e-8);
    fprintf(['bfrac = %g, kappa = %g: best seed = rng %d, <S> = %.4f at gen %d, ' ...
        '%d active links, max w = %.4f\n'], ...
        bfrac_adj, kappa, best_seed, best_val, best_run.gen, n_active, max(W(:)));

    imagesc(W);
    cmap = [linspace(1, kappa_colors{ik}(1), 256).', ...
            linspace(1, kappa_colors{ik}(2), 256).', ...
            linspace(1, kappa_colors{ik}(3), 256).'];
    colormap(gca, cmap);                  % 0 = white, max weight = kappa color
    clim([0, max(W(:))]);
    cb = colorbar;
    cb.TickLabelInterpreter = 'latex';
    cb.Label.String = '$K_{pq}$';
    cb.Label.Interpreter = 'latex';
    cb.Label.FontSize = 20;
    cb.FontSize = 16;
    axis square; axis ij;
    xlim([0.5, M+0.5]); ylim([0.5, M+0.5]);

    title(sprintf('$\\kappa = %.1f$, $\\langle S\\rangle = %.2f$', kappa, best_val), ...
        'FontSize', 20, 'Interpreter', 'latex');
    xlabel('Laser No.', 'FontSize', 20, 'Interpreter', 'latex');
    ylabel('Laser No.', 'FontSize', 20, 'Interpreter', 'latex');
    set(gca, 'FontSize', 16, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
end

title(tl5, sprintf('Weighted GA best coupling matrices, $M = %d$, $K_{\\mathrm{tot}} = %g\\,K_0$', ...
    M, bfrac_adj), 'FontSize', 22, 'Interpreter', 'latex');
out_adj = sprintf('piga_weighted_best_adj_M_%d_bfrac_%g%s.png', M, bfrac_adj, out_suffix);
exportgraphics(gcf, out_adj);
fprintf('saved %s\n', out_adj);
