%% piga_binary_phase_pattern_run.m
% Tailored-coupling-phase computation for the Stage-3 binary GA optima of
% beyond_unit_binary_links (M = 100, rngw = 201), one run per kappa. Recipe identical
% to stage_4_phase_transfer/phase_transfer_run.m (run 1 + Laplacian solve):
%
%   1. LK integration with the physical binary coupling kappa*A, where A is
%      best_of_run.adj of the BEST GA seed for that kappa (same selection
%      as piga_binary_convergence_plot: highest final best_fitness).
%   2. Link mismatches delta_pq = varphi_q(t) - varphi_p(t) (equal-time
%      circular mean over the locked window [t_lock, 100] ns).
%   3. Graph-Laplacian least squares L psi = b, L = D - A,
%      b_p = -sum_q delta_pq, for the per-laser tailored phases psi_p.
%      The tailored coupling is Kc(p,q) = K(p,q) e^{i(psi_q - psi_p)}.
%   4. Run 2: LK with the tailored Kc (both triangles, Hermitian) and the
%      initial history rotated by e^{-i psi_p}; its <S> should approach 1.
%
% Output ./data_phase_pattern/piga_binary_phase_pattern_M_..._rngw_....mat
% (psi, link lists, mismatches, fit quality, measured <S>, GA <S> per
% kappa); plotting lives in piga_binary_phase_pattern_plot.m.
clear; clc; close all;
addpath('../../')   % lk_dde23_sparse_phase_opt

M = 100;
rngw = 201;
kappa_list = [0.5, 1, 1.5];
chi_idx_list = [23, 11, 8];      % Stage-2 rewiring optimum per kappa
rng_list = 1:3;                  % GA seeds
t_lock = 50;                     % ns, start of the locked analysis window

outdir = './data_phase_pattern';
if ~exist(outdir, 'dir'), mkdir(outdir); end

t_fine = linspace(t_lock, 100, 50000);   % locked window, fine (delta stats)

n_k = numel(kappa_list);
psi_cell = cell(1, n_k);      lp_cell = cell(1, n_k);
lq_cell = cell(1, n_k);       dm_cell = cell(1, n_k);
dpsi_cell = cell(1, n_k);     res_rms_arr = zeros(1, n_k);
frac_arr = zeros(1, n_k);     aveS_run_arr = zeros(1, n_k);
S_ga_arr = zeros(1, n_k);     seed_arr = zeros(1, n_k);
adj_cell = cell(1, n_k);      aveS_tailored_arr = zeros(1, n_k);

for ik = 1:n_k
    kappa = kappa_list(ik);
    chi_idx = chi_idx_list(ik);

    % ---- best binary seed for this kappa (as in the convergence plot) ---
    best_final = -inf; best_seed = NaN;
    for ir = 1:numel(rng_list)
        f = sprintf(['./data_piga_gen_500/piga_sparse_binary_M_%d_rngw_%d' ...
            '_kappa_%g_chi_idx_%d_rng_%d.mat'], M, rngw, kappa, chi_idx, rng_list(ir));
        D = load(f, 'best_fitness');
        bf = D.best_fitness(D.best_fitness > 0);
        if bf(end) > best_final, best_final = bf(end); best_seed = rng_list(ir); end
    end
    f = sprintf(['./data_piga_gen_500/piga_sparse_binary_M_%d_rngw_%d' ...
        '_kappa_%g_chi_idx_%d_rng_%d.mat'], M, rngw, kappa, chi_idx, best_seed);
    D = load(f, 'best_of_run');
    S_ga = D.best_of_run.val;
    A = D.best_of_run.adj;
    if nnz(tril(A, -1)) == 0, A = A + A.'; end     % strict upper -> symmetric
    A = sparse(double(A ~= 0));
    K = kappa * A;                                 % physical coupling
    links = logical(A);
    [lq, lp] = find(links.');                      % directed links, grouped by lp
    fprintf('kappa = %g: best seed = rng %d, %d links, GA <S> = %.4f\n', ...
        kappa, best_seed, nnz(triu(links, 1)), S_ga);

    % ---- detuning -------------------------------------------------------
    std_w = 14;
    F = load(['../../freq_disorders/M_', num2str(M), '/freq_disorder_M_', num2str(M), ...
        '_num_rng_w_', num2str(rngw), '_std_w_', num2str(std_w), '.mat']);
    W = F.sorted_W;
    clear F

    % ---- run 1: LK with binary kappa*A ---------------------------------
    fprintf('  LK run (binary K) ...\n'); tic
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

    % ---- per-laser tailored phases: solve L psi = b --------------------
    deg = accumarray(lp, 1, [M 1]);
    L = spdiags(deg, 0, M, M) - A;
    b = -accumarray(lp, dm, [M 1]);
    psi = zeros(M, 1);
    psi(2:end) = L(2:end, 2:end) \ b(2:end);   % pin psi(1) = 0
    psi = psi - mean(psi);                     % center for plotting

    dpsi = psi(lq) - psi(lp);
    eps_link = dm - dpsi;
    res_rms = sqrt(mean(eps_link.^2));
    frac = 1 - sum(eps_link.^2)/sum(dm.^2);
    fprintf(['  <S> run = %.4f (GA %.4f), wbar = %.4f rad/ns, psi fit: ' ...
        '%.4f%% of |delta|^2, rms eps = %.2e rad\n'], ...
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
    fprintf('  <S> tailored = %.4f (binary run %.4f)\n', aveS_tailored, aveS_run);
    aveS_tailored_arr(ik) = aveS_tailored;

    psi_cell{ik} = psi;  lp_cell{ik} = lp;  lq_cell{ik} = lq;
    dm_cell{ik} = dm;    dpsi_cell{ik} = dpsi;
    res_rms_arr(ik) = res_rms;  frac_arr(ik) = frac;
    aveS_run_arr(ik) = aveS_run;  S_ga_arr(ik) = S_ga;
    seed_arr(ik) = best_seed;  adj_cell{ik} = A;
    phibar_cell{ik} = phibar; %#ok<SAGROW>
end

save(fullfile(outdir, sprintf('piga_binary_phase_pattern_M_%d_rngw_%d.mat', M, rngw)), ...
    'M', 'rngw', 'kappa_list', 'chi_idx_list', 't_lock', ...
    'psi_cell', 'lp_cell', 'lq_cell', 'dm_cell', 'dpsi_cell', ...
    'res_rms_arr', 'frac_arr', 'aveS_run_arr', 'S_ga_arr', 'seed_arr', ...
    'adj_cell', 'aveS_tailored_arr', 'phibar_cell');
fprintf('saved %s\n', fullfile(outdir, ...
    sprintf('piga_binary_phase_pattern_M_%d_rngw_%d.mat', M, rngw)));

%% ================= local functions (from phase_transfer_run.m) =========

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
