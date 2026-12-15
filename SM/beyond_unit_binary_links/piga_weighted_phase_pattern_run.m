%% piga_weighted_phase_pattern_run.m
% Tailored-coupling-phase computation for the Stage-4 WEIGHTED GA optima of
% beyond_unit_binary_links (M = 100, rngw = 201), one run per (budget, kappa) over the
% coupling-budget scan bfrac * K_0, bfrac = 0.5 ... 1.0 (K_0 = kappa * L of
% the binary optimum). Recipe identical to piga_binary_phase_pattern_run.m
% (run 1 + Laplacian solve + run 2), repeated for every budget:
%
%   1. LK integration with the physical WEIGHTED coupling K = W, where W is
%      best_of_run.adj of the BEST GA seed for that kappa at this budget
%      (same selection as figure 5 of piga_weighted_convergence_plot:
%      highest best_of_run.val over the three seeds). The weights ARE the
%      physical coupling (no kappa factor, unlike the binary stage).
%   2. Link mismatches delta_pq = varphi_q(t) - varphi_p(t) (equal-time
%      circular mean over the locked window [t_lock, 100] ns) on the
%      support of W.
%   3. WEIGHTED graph-Laplacian least squares L psi = b, L = D_K - K,
%      b_p = -sum_q K_pq delta_pq, for the per-laser tailored phases psi_p
%      (minimises sum_pq K_pq (delta_pq - (psi_q - psi_p))^2, so strong
%      links are matched preferentially; reduces to the binary recipe for
%      uniform weights). The tailored coupling is
%      Kc(p,q) = K(p,q) e^{i(psi_q - psi_p)}.
%   4. Run 2: LK with the tailored Kc (both triangles, Hermitian) and the
%      initial history rotated by e^{-i psi_p}; its <S> should approach 1.
%
% Output, ONE file per budget:
%   ./data_phase_pattern/piga_weighted_phase_pattern_M_..._rngw_..._bfrac_....mat
% (psi, link lists + weights, mismatches, fit quality, measured <S>, GA <S>
% per kappa); plotting lives in piga_weighted_phase_pattern_plot.m.
clear; clc; close all;
addpath('../../')   % lk_dde23_sparse_phase_opt

M = 100;
rngw = 201;
bfrac_list = [0.5, 0.6, 0.7, 0.8, 0.9, 1];   % coupling budget scan (x K_0)
weighted_dir = './data_piga_gen_1000';
kappa_list = [0.5, 1, 1.5];
chi_idx_list = [23, 11, 8];      % Stage-2 rewiring optimum per kappa
rng_list = 1:3;                  % GA seeds
t_lock = 50;                     % ns, start of the locked analysis window
w_tol = 1e-8;                    % weights below this count as absent links

outdir = './data_phase_pattern';
if ~exist(outdir, 'dir'), mkdir(outdir); end

t_fine = linspace(t_lock, 100, 50000);   % locked window, fine (delta stats)

n_k = numel(kappa_list);
for bfrac = bfrac_list
fprintf('\n===== budget = %g K_0 =====\n', bfrac);
psi_cell = cell(1, n_k);      lp_cell = cell(1, n_k);
lq_cell = cell(1, n_k);       dm_cell = cell(1, n_k);
dpsi_cell = cell(1, n_k);     res_rms_arr = zeros(1, n_k);
frac_arr = zeros(1, n_k);     aveS_run_arr = zeros(1, n_k);
S_ga_arr = zeros(1, n_k);     seed_arr = zeros(1, n_k);
adj_cell = cell(1, n_k);      aveS_tailored_arr = zeros(1, n_k);
wlink_cell = cell(1, n_k);    phibar_cell = cell(1, n_k);
gen_arr = zeros(1, n_k);

for ik = 1:n_k
    kappa = kappa_list(ik);
    chi_idx = chi_idx_list(ik);

    % ---- best weighted seed for this kappa (as in convergence fig 5) ----
    best_val = -inf; best_seed = NaN; best_run = [];
    for ir = 1:numel(rng_list)
        f = sprintf([weighted_dir '/piga_sparse_weighted_M_%d_rngw_%d' ...
            '_kappa_%g_chi_idx_%d_rng_%d_bfrac_%g.mat'], ...
            M, rngw, kappa, chi_idx, rng_list(ir), bfrac);
        if exist(f, 'file') ~= 2, warning('missing: %s', f); continue; end
        D = load(f, 'best_of_run');
        if D.best_of_run.val > best_val
            best_val = D.best_of_run.val;
            best_seed = rng_list(ir);
            best_run = D.best_of_run;
        end
    end
    if isempty(best_run), error('no weighted GA data for kappa = %g', kappa); end
    S_ga = best_run.val;
    K = best_run.adj;
    if nnz(tril(K, -1)) == 0, K = K + K.'; end     % strict upper -> symmetric
    K = sparse(double(K));
    K(abs(K) < w_tol) = 0;                         % drop numerically dead links
    A = spones(K);                                 % support
    links = logical(A);
    [lq, lp] = find(links.');                      % directed links, grouped by lp
    wlink = full(K(sub2ind([M M], lp, lq)));  wlink = wlink(:);
    fprintf(['kappa = %g, bfrac = %g: best seed = rng %d (gen %d), %d links, ' ...
        'sum_upper(w) = %.4f, GA <S> = %.4f\n'], kappa, bfrac, best_seed, ...
        best_run.gen, nnz(triu(links, 1)), full(sum(sum(triu(K, 1)))), S_ga);

    % ---- detuning -------------------------------------------------------
    std_w = 14;
    F = load(['../../freq_disorders/M_', num2str(M), '/freq_disorder_M_', num2str(M), ...
        '_num_rng_w_', num2str(rngw), '_std_w_', num2str(std_w), '.mat']);
    W = F.sorted_W;
    clear F

    % ---- run 1: LK with the weighted K ----------------------------------
    fprintf('  LK run (weighted K) ...\n'); tic
    sol = lk_run(W, K);
    toc
    E = eval_fields(sol, t_fine, M);  clear sol
    S = abs(sum(E, 1)).^2 ./ sum(abs(E).^2, 1) ./ M;
    aveS_run = mean(S);
    [dm, wbar] = delta_stats_links(E, t_fine, lp, lq);
    phibar = laser_mean_phase(E, t_fine);   % locked mean phase per laser
    clear E

    % antisymmetry safeguard (delta_qp = -delta_pq by construction)
    Dm = sparse(lp, lq, dm, M, M);
    Dm = (Dm - Dm.')/2;
    dm = full(Dm(sub2ind([M M], lp, lq)));  dm = dm(:);

    % ---- per-laser tailored phases: weighted solve L psi = b ------------
    degK = full(sum(K, 2));
    L = spdiags(degK, 0, M, M) - K;
    b = -accumarray(lp, wlink .* dm, [M 1]);
    psi = zeros(M, 1);
    psi(2:end) = L(2:end, 2:end) \ b(2:end);   % pin psi(1) = 0
    psi = psi - mean(psi);                     % center for plotting

    dpsi = psi(lq) - psi(lp);
    eps_link = dm - dpsi;
    res_rms = sqrt(mean(eps_link.^2));
    frac = 1 - sum(wlink .* eps_link.^2)/sum(wlink .* dm.^2);   % weighted fit
    fprintf(['  <S> run = %.4f (GA %.4f), wbar = %.4f rad/ns, psi fit: ' ...
        '%.4f%% of K-weighted |delta|^2, rms eps = %.2e rad\n'], ...
        aveS_run, S_ga, wbar, 100*frac, res_rms);

    % ---- run 2: tailored coupling Kc = K e^{i(psi_q - psi_p)} ----------
    % NOTE: Kc must carry BOTH triangles (Hermitian); strict upper would be
    % rebuilt by the integrator as complex symmetric, not Hermitian.
    Kc = K .* exp(1i*full(sparse(lp, lq, dpsi, M, M)));
    fprintf('  LK run (tailored Kc, init rotated by e^{-i psi}) ...\n'); tic
    sol = lk_run(W, Kc, -psi);
    toc
    E = eval_fields(sol, t_fine, M);  clear sol
    S = abs(sum(E, 1)).^2 ./ sum(abs(E).^2, 1) ./ M;
    aveS_tailored = mean(S);
    clear E
    fprintf('  <S> tailored = %.4f (weighted run %.4f)\n', aveS_tailored, aveS_run);
    aveS_tailored_arr(ik) = aveS_tailored;

    psi_cell{ik} = psi;  lp_cell{ik} = lp;  lq_cell{ik} = lq;
    dm_cell{ik} = dm;    dpsi_cell{ik} = dpsi;  wlink_cell{ik} = wlink;
    res_rms_arr(ik) = res_rms;  frac_arr(ik) = frac;
    aveS_run_arr(ik) = aveS_run;  S_ga_arr(ik) = S_ga;
    seed_arr(ik) = best_seed;  gen_arr(ik) = best_run.gen;  adj_cell{ik} = K;
    phibar_cell{ik} = phibar;
end

out_mat = fullfile(outdir, sprintf('piga_weighted_phase_pattern_M_%d_rngw_%d_bfrac_%g.mat', ...
    M, rngw, bfrac));
save(out_mat, 'M', 'rngw', 'bfrac', 'kappa_list', 'chi_idx_list', 't_lock', ...
    'psi_cell', 'lp_cell', 'lq_cell', 'dm_cell', 'dpsi_cell', 'wlink_cell', ...
    'res_rms_arr', 'frac_arr', 'aveS_run_arr', 'S_ga_arr', 'seed_arr', 'gen_arr', ...
    'adj_cell', 'aveS_tailored_arr', 'phibar_cell');
fprintf('saved %s\n', out_mat);
end   % bfrac loop

%% ================= local functions (from piga_binary_phase_pattern_run.m) =========

function sol = lk_run(W, adjMatrix, init_phase)
    % LK integration (wrapper around lk_dde23_sparse_phase_opt); same
    % parameter set as calculateSpatialCoherence_sparse / time_evolution.
    max_step = 1e-2;                 % for dde23

    params.detuning = W;
    params.M = length(W);
    params.coupling_matrix = adjMatrix;
    init_state_noise_switch = 0;
    init_noise_var = 1;

    N_bar = 1;
    I_bar = 1;
    tau = 3;                         % ns, diode
    params.freq_ref = 2*pi/tau;
    params.tau_const = tau;
    params.alpha = 5;                % linewidth enhancement factor
    params.N0 = 1.5e8/N_bar;         % carriers at transparency
    params.s = 2e-7*I_bar;           % gain saturation coefficient
    params.g = 1.5e-5;               % gain coefficient, ns^-1
    params.g_E = params.g*N_bar;
    params.g_N = params.g*I_bar;
    params.gamma = 500;              % cavity loss, ns^-1
    params.gamma_n = 0.5;            % carrier loss, ns^-1
    params.gamma_n_noise = params.gamma_n/N_bar;
    params.j0 = 1/N_bar * 4 * params.gamma_n * (params.N0 * N_bar + params.gamma / params.g);
    params.sigma_init = init_noise_var;
    params.usetriu = nnz(tril(adjMatrix,-1)) == 0;
    if nargin > 2 && ~isempty(init_phase)
        params.init_phase = init_phase;
    end

    sol = lk_dde23_sparse_phase_opt(max_step, params, init_state_noise_switch);
end

function E = eval_fields(sol, t, M)
    % deval in column blocks (keeps peak memory bounded), fields only
    E = complex(zeros(M, numel(t)));
    blk = 10000;
    for a = 1:blk:numel(t)
        b = min(a+blk-1, numel(t));
        Y = deval(sol, t(a:b));
        E(:,a:b) = Y(1:M,:) + 1i*Y(M+1:2*M,:);
    end
end

function phibar = laser_mean_phase(E, t)
    % Circular-mean locked phase per laser, varphi = Omega - wbar*t, with
    % the population circular mean subtracted (values centered on 0).
    Omega = unwrap(angle(E), [], 2);
    tc = t - mean(t);
    Oc = Omega - mean(Omega, 2);
    slopes = (Oc * tc.') / (tc * tc.');
    wbar = mean(slopes);
    clear Oc
    varphi = Omega - wbar .* t;
    phibar = angle(mean(exp(1i*varphi), 2));
    phibar = angle(exp(1i*(phibar - angle(mean(exp(1i*phibar))))));
end

function [d_mean, wbar] = delta_stats_links(E, t, lp, lq)
    % Equal-time circular-mean link mismatch delta_pq = varphi_q(t) -
    % varphi_p(t), varphi = Omega - wbar*t, evaluated only on the directed
    % link list (lp,lq), which must be grouped by lp (as from
    % [lq,lp] = find(links.')).
    Omega = unwrap(angle(E), [], 2);

    % common locked frequency: least-squares slope of every laser, averaged
    tc = t - mean(t);
    Oc = Omega - mean(Omega, 2);
    slopes = (Oc * tc.') / (tc * tc.');
    wbar = mean(slopes);
    clear Oc
    varphi = Omega - wbar .* t;
    clear Omega

    nL = numel(lp);
    d_mean = zeros(nL,1);
    ends = [find(diff(lp) ~= 0); nL];   % last link index of each laser p
    k0 = 1;
    for b = 1:numel(ends)
        kk = k0:ends(b);
        p  = lp(k0);
        dphi = varphi(lq(kk), :) - varphi(p, :);
        d_mean(kk) = angle(mean(exp(1i*dphi), 2));
        k0 = ends(b) + 1;
    end
end
