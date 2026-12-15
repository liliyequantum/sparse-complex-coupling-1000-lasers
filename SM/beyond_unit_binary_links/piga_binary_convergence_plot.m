% Best <S> per generation versus generation for the Stage-3 binary GA,
% from the data in data_piga_gen_500/piga_sparse_binary_M_..._rng_....mat
% (best_fitness: numGenerations x 1 per-generation best coherence).
% For each kappa the BEST of the three GA rng seeds (highest final best
% <S>) is plotted as a solid curve; the seed-to-seed robustness is shown
% by a shaded min-max envelope over ALL three seeds (computed on the
% generations completed by every seed).
% Runs saved mid-checkpoint (trailing zeros in best_fitness) are truncated
% to the last completed generation.
% Figure 2: the final best coupling matrix (best_of_run.adj of the best
% seed, links weighted by kappa) for each kappa.
clear; clc; close all;
addpath('../../')   % flip_legacy (connectivity check)

M = 100;
rngw = 201;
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
best_adj = cell(1, numel(kappa_list));    % best coupling matrix per kappa
best_info = cell(1, numel(kappa_list));   % kappa, seed, gen, <S> for titles
for ik = 1:numel(kappa_list)
    kappa = kappa_list(ik);
    chi_idx = chi_idx_list(ik);

    % load all seeds; keep every curve for the robustness envelope
    curves = {}; seeds = []; finals = []; bests = {};
    for ir = 1:numel(rng_list)
        data_file = sprintf(['./data_piga_gen_500/piga_sparse_binary_M_%d_rngw_%d' ...
            '_kappa_%g_chi_idx_%d_rng_%d.mat'], ...
            M, rngw, kappa, chi_idx, rng_list(ir));
        if exist(data_file, 'file') ~= 2
            warning('missing: %s', data_file);
            continue;
        end
        D = load(data_file, 'best_fitness', 'best_of_run');
        bf = D.best_fitness(:);

        % truncate an unfinished run (checkpointed): keep up to last nonzero
        last = find(bf > 0, 1, 'last');
        if isempty(last), warning('empty run: %s', data_file); continue; end
        bf = bf(1:last);

        fprintf('kappa = %g, rng = %d: %d generations, final best = %.4f\n', ...
            kappa, rng_list(ir), last, bf(end));

        curves{end+1} = bf; seeds(end+1) = rng_list(ir); finals(end+1) = bf(end); %#ok<SAGROW>
        bests{end+1} = D.best_of_run; %#ok<SAGROW>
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

    % final best coupling matrix of the best seed (strict upper 0/1 sparse)
    A = bests{ib}.adj;
    A = double(full(A + A.') ~= 0);           % full symmetric 0/1

    % --- connectivity check vs the Stage-2 orange star ------------------
    % Nominally the GA preserves edge count, so its best matrix should
    % match the connectivity of the hub structure A_list{chi_idx} it was
    % seeded from. HOWEVER the Stage-2 frac_scan samples and these GA runs
    % were generated with the pre-fix flip_random_sparse (buggy k2upper,
    % kept as flip_legacy.m), which silently ADDS edges: the actual star
    % sample and the GA populations carry a few percent more links than
    % the nominal chi. Report all three numbers.
    L = M*(M-1)/2;
    n_edges_ga = nnz(triu(A, 1));
    chi_ga = n_edges_ga / L;
    scan_file = sprintf(['../hub_scan/data_connect_scan/' ...
        'connect_scan_M_%d_rngw_%d_kappa_%g.mat'], M, rngw, kappa);
    frac_file = sprintf(['./data_frac_scan/frac_scan_M_%d_rngw_%d' ...
        '_kappa_%g_chi_idx_%d.mat'], M, rngw, kappa, chi_idx);
    if exist(scan_file, 'file') == 2 && exist(frac_file, 'file') == 2
        Dscan = load(scan_file, 'A_list', 'chi_real_array');
        A_star = triu(sparse(double(Dscan.A_list{chi_idx})), 1);
        n_edges_hub = nnz(A_star);

        % the ACTUAL Stage-2 star sample, reconstructed with the same
        % (legacy) flip that generated the frac_scan data
        Dfs = load(frac_file, 'S_mat', 'frac_array');
        [nr, nf] = size(Dfs.S_mat);
        [Jg, Fg] = ndgrid(1:nr, 1:nf);
        kp = (Fg > 1) | (Jg == 1);
        Sc = Dfs.S_mat(kp); Jk = Jg(kp); Fk = Fg(kp);
        [~, imax] = max(Sc);
        A_star2 = flip_legacy(A_star, Dfs.frac_array(Fk(imax)), Jk(imax));
        n_edges_star2 = nnz(A_star2);
        clear Dscan Dfs

        fprintf(['  connectivity check kappa = %g: GA best = %d edges ' ...
            '(chi = %.4f) | Stage-2 star sample = %d (chi = %.4f) | ' ...
            'nominal hub chi_idx %d = %d (chi = %.4f)\n'], ...
            kappa, n_edges_ga, chi_ga, n_edges_star2, n_edges_star2/L, ...
            chi_idx, n_edges_hub, n_edges_hub/L);
        if n_edges_ga ~= n_edges_star2
            warning(['kappa = %g: GA edge count (%d) drifted from the ' ...
                'Stage-2 star sample (%d) by %+d (legacy-flip bug in ' ...
                'the running GA)'], kappa, n_edges_ga, n_edges_star2, ...
                n_edges_ga - n_edges_star2);
        end
    else
        warning('hub_scan / frac_scan data not found, chi check skipped');
    end

    best_adj{ik} = kappa * A;
    best_info{ik} = struct('kappa', kappa, 'seed', seeds(ib), ...
        'gen', bests{ib}.gen, 'S', bests{ib}.val, 'chi', chi_ga);
end

xlabel('generation', 'FontSize', 18, 'Interpreter', 'latex');
ylabel('best $\langle S\rangle$', 'FontSize', 18, 'Interpreter', 'latex');
title(sprintf('$M = %d$, island GA on binary couplings', M), ...
    'FontSize', 16, 'Interpreter', 'latex');
set(gca, 'FontSize', 16, 'TickLabelInterpreter', 'latex', ...
    'Box', 'on', 'LineWidth', 1);
grid on; set(gca, 'GridAlpha', 0.15);

keep = isgraphics(h_kappa);
legend(h_kappa(keep), legend_labels(keep), ...
    'Location', 'southeast', 'Interpreter', 'latex');

out_pdf = sprintf('piga_convergence_M_%d.png', M);
exportgraphics(gcf, out_pdf);
fprintf('saved %s\n', out_pdf);

% ---- Figure 2: final best coupling matrix for each kappa ---------------
figure(2); clf;
set(gcf, 'Position', [100, 560, 1200, 380], 'Color', 'w');
tl2 = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for ik = 1:numel(kappa_list)
    nexttile;
    if isempty(best_adj{ik})
        axis off;
        text(0.5, 0.5, 'no GA data', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'Interpreter', 'latex');
        continue;
    end
    info = best_info{ik};

    imagesc(best_adj{ik});
    colormap(gca, [1 1 1; kappa_colors{ik}]);   % 0 = white, kappa = color
    axis square; axis ij;
    xlim([0.5, M+0.5]); ylim([0.5, M+0.5]);

    title(sprintf('$\\kappa = %.1f$, $\\chi = %.2f$, $\\langle S\\rangle = %.2f$', ...
        info.kappa, info.chi, info.S), ...
        'FontSize', 18, 'Interpreter', 'latex');
    xlabel('Laser No.', 'FontSize', 20, 'Interpreter', 'latex');
    if ik == 1
        ylabel('Laser No.', 'FontSize', 20, 'Interpreter', 'latex');
    end
    set(gca, 'FontSize', 18, 'TickLabelInterpreter', 'latex', ...
        'Box', 'on', 'LineWidth', 1);
end

out_adj = sprintf('piga_best_adj_M_%d.png', M);
exportgraphics(gcf, out_adj);
fprintf('saved %s\n', out_adj);
