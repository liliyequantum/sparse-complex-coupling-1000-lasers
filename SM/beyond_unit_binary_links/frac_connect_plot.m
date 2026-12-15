% Stage 2 figure: panels (a), (b), (c) for kappa = 0.5, 1.0, 1.5.
% Each panel overlaps
%   Stage 1: hub-structure connect_scan  <S> vs chi   (blue)
%   Stage 2: best <S> over random rewiring (all fractions, 1000 samples
%            per fraction) at each chi <= chi*        (orange)
% A blue dashed vertical line marks the Stage 1 (hub) optimum chi*; the
% orange star and <S>_max annotation mark the Stage 2 optimum. Run
% frac_scan_pro first to build the data_frac_scan_pro files (panels fall
% back to hub-only if missing).
% Figure 2: the best coupling matrix at each orange star, reconstructed
% deterministically from the winning (chi_idx, repeat, fraction) sample
% via flip_random_sparse (same recipe as the frac_scan / GA seeding).
clear; clc; close all;
addpath('../../')   % flip_random_sparse

M = 100;
rngw = 201;
kappa_values = [0.5, 1, 1.5];
panel_labels = {'(a)', '(b)', '(c)'};

Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;

useSparse = (M > 64);
best_adj = cell(1, numel(kappa_values));    % best coupling matrix per panel
best_info = cell(1, numel(kappa_values));   % chi_real, frac, S for titles

figure(1); clf;
set(gcf, 'Position', [100, 100, 1000, 320], 'Color', 'w');
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for p = 1:numel(kappa_values)
    kappa = kappa_values(p);

    % ---- Stage 1: hub structure --------------------------------------
    scan_file = sprintf('../hub_scan/data_connect_scan/connect_scan_M_%d_rngw_%d_kappa_%g.mat', ...
        M, rngw, kappa);
    data = load(scan_file, 'S_array', 'chi_real_array');
    S_array = data.S_array;
    chi_real_array = data.chi_real_array;
    clear data
    [S_hub_best, chi_star_idx] = max(S_array);
    chi_star = chi_real_array(chi_star_idx);

    nexttile; hold on;
    h1 = plot(chi_real_array, S_array, '-o', ...
        'LineWidth', 1.5, ...
        'Color', Deep_sky_blue, ...
        'MarkerSize', 5, ...
        'MarkerEdgeColor', Deep_sky_blue, ...
        'MarkerFaceColor', [0.8 0.9 1]);

    % ---- Stage 2: best <S> from random rewiring ----------------------
    pro_file = fullfile('data_frac_scan_pro', ...
        sprintf('M_%d_rngw_%d_kappa_%g.mat', M, rngw, kappa));
    h2 = [];
    if exist(pro_file, 'file')
        data = load(pro_file, 'chi_sel_values', 'S_max_array', ...
            'S_cell', 'chi_idx_values', 'frac_array');
        h2 = plot(data.chi_sel_values, data.S_max_array, '-s', ...
            'LineWidth', 2, ...
            'Color', Vermilion_orange, ...
            'MarkerSize', 6, ...
            'MarkerEdgeColor', Vermilion_orange, ...
            'MarkerFaceColor', [1 0.9 0.8]);
        [S2_best, chi2_star_idx] = max(data.S_max_array);
        chi2_star = data.chi_sel_values(chi2_star_idx);

        % ---- reconstruct the best coupling matrix (the orange star) --
        % winning sample within the winning chi: S_cell{i}(j, f), where j
        % is the flip_random_sparse seed and f the fraction index (exact
        % recipe of frac_scan / the GA seeding)
        [~, lin] = max(data.S_cell{chi2_star_idx}(:));
        [j_best, f_best] = ind2sub(size(data.S_cell{chi2_star_idx}), lin);
        frac_best = data.frac_array(f_best);
        chi_idx_best = data.chi_idx_values(chi2_star_idx);

        Dadj = load(scan_file, 'A_list');
        A_hub = Dadj.A_list{chi_idx_best};
        if useSparse
            A_hub = triu(sparse(double(A_hub)), 1);
        else
            A_hub = double(A_hub);
        end
        clear Dadj
        A_best = flip_random_sparse(A_hub, frac_best, j_best, useSparse);
        if useSparse
            A_best = full(A_best + A_best.');    % full symmetric 0/1
        else
            A_best = double(A_best ~= 0);
        end
        best_adj{p} = kappa * A_best;
        best_info{p} = struct('kappa', kappa, 'chi_real', chi2_star, ...
            'frac', frac_best, 'S', S2_best);
        clear data
    else
        warning('missing %s -> panel %s shows Stage 1 only', pro_file, panel_labels{p});
    end

    % ---- Stage 1 optimum: vertical blue dashed line ------------------
    xline(chi_star, '--', 'Color', Deep_sky_blue, 'LineWidth', 1.5);

    % ---- Stage 2 optimum marker + annotation -------------------------
    if ~isempty(h2)
        plot(chi2_star, S2_best, 'p', ...
            'MarkerSize', 14, ...
            'MarkerEdgeColor', Vermilion_orange, ...
            'MarkerFaceColor', Vermilion_orange);
        text(0.95, 0.15, sprintf('$\\langle S\\rangle_{\\max} = %.2f$', S2_best), ...
            'Units', 'normalized', 'HorizontalAlignment', 'right', ...
            'FontSize', 17, 'Interpreter', 'latex', 'Color', Vermilion_orange);
    end

    title(sprintf('$\\kappa = %.1f$, $\\kappa\\,\\chi^* = %.2f$', ...
        kappa, kappa*chi_star), 'FontSize', 18, 'Interpreter', 'latex');
    xlabel('$\chi$', 'FontSize', 20, 'Interpreter', 'latex');
    if p == 1
        ylabel('$\langle S\rangle$', 'FontSize', 20, 'Interpreter', 'latex');
    end
    xlim([0, 0.5]); ylim([0, 1]);
    xticks(0:0.1:0.5); yticks(0:0.2:1);
    xtickangle(0);
    set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
    grid on; set(gca, 'GridAlpha', 0.15);

    if p == 2
        if isempty(h2)
            legend(h1, {'Stage 1'}, 'Location', 'northeast', ...
                'Interpreter', 'latex', 'FontSize', 16);
        else
            legend([h1, h2], {'Stage 1', 'Stage 2'}, 'Location', 'northeast', ...
                'Interpreter', 'latex', 'FontSize', 16);
        end
    end
end

exportgraphics(gcf, 'frac_connect_M_100.png');

% ---- Figure 2: best coupling matrix at each orange star ----------------
figure(2); clf;
set(gcf, 'Position', [100, 480, 1200, 380], 'Color', 'w');
tl2 = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for p = 1:numel(kappa_values)
    nexttile;
    if isempty(best_adj{p})
        axis off;
        text(0.5, 0.5, 'no Stage 2 data', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'Interpreter', 'latex');
        continue;
    end
    info = best_info{p};

    imagesc(best_adj{p});
    colormap(gca, [1 1 1; Vermilion_orange]);   % 0 = white, kappa = orange
    axis square; axis ij;
    xlim([0.5, M+0.5]); ylim([0.5, M+0.5]);

    text(0.04, 0.94, panel_labels{p}, 'Units', 'normalized', ...
        'FontSize', 16, 'Interpreter', 'latex', ...
        'BackgroundColor', 'w', 'Margin', 1);
    title(sprintf('$\\kappa = %.1f$, $\\chi = %.2f$, $%g\\%%$ rewired, $\\langle S\\rangle = %.2f$', ...
        info.kappa, info.chi_real, 100*info.frac, info.S), ...
        'FontSize', 14, 'Interpreter', 'latex');
    xlabel('laser index $j$', 'FontSize', 16, 'Interpreter', 'latex');
    if p == 1
        ylabel('laser index $i$', 'FontSize', 16, 'Interpreter', 'latex');
    end
    set(gca, 'FontSize', 14, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
end

title(tl2, sprintf('best coupling matrices, $M = %d$', M), ...
    'FontSize', 16, 'Interpreter', 'latex');
exportgraphics(gcf, 'frac_connect_best_adj_M_100.png');
