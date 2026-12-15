%% predicted_phase_random_init_long_wt20.m
% Robustness of the tailored coupling phases to UNCONTROLLED INITIAL PHASES,
% mimicking the experimental sequence: switch on the real coupling with the
% lasers at random phases, let the array lock, read the locked frequency,
% then apply the output phases. Used in the SI:
%   Sec. S6-C (Fig. S15): weighted Stage-3 optima at M = 100, kappa = 1 ns^-1
%   (weights tuned on the link support of the binary optimum) at the budgets
%   rho = K_tot/K_0 = 1, 0.8, 0.7, 0.6, and 0.5; 20 realizations of random initial
%   phases each (same seeds for all rho), integration to 400 ns. See the log
%   for the external-cavity modes reached and <S> before/after the correction
%   (predicted and measured phases agree to within 0.001). The binary test
%   with a 100 ns horizon is predicted_phase_random_init_bin3_T100.m (Fig. S5).
%
% For each case: W from ../freq_disorders (rngw 201), K = weighted optimum of
% ../SM/beyond_unit_binary_links/data_phase_pattern/piga_weighted_phase_pattern_M_100_rngw_201_
% bfrac_<rho>.mat (adj_cell{ik} with kappa_list(ik) = kappa; the weights ARE
% the coupling), and one equal-phase run (the initial history of all
% optimizations) to 100 ns gives the locked frequency wbar_dflt of the default
% mode, evaluated in [50,100] ns as in predicted_phase_run.m.
% Then for each of n_seed random initial phase vectors (rng(1000 + seed)):
%   1. LK run with the REAL weighted coupling K from the random initial
%      history, integrated to max_t = 400 ns (optional params.max_t of
%      ../lk_dde23_sparse_phase_opt.m); S(t) and the per-laser frequency
%      spread are evaluated in three windows ([50,100], [150,200],
%      [350,400] ns) to separate transients from the final locked state;
%   2. in the last window: locked frequency wbar (mean of the per-laser
%      least-squares phase slopes), external-cavity mode index n, locked
%      mean phases phibar_p (circular mean in the co-rotating frame);
%   3. output phases of configuration (B) of SI Sec. S7-C applied to the
%      fields of the same run,  S_B = < |sum_p E_p e^{-i psi_p}|^2 / (M sum_p |E_p|^2) >,
%      for four phase patterns:
%        meas : phibar_p measured in this run                     (third level)
%        full : SI Eq. (poisson_detuning) with the wbar of this run (second level)
%        lead : detunings only, s_p = W_p - mean(W)               (first level)
%        dflt : second level evaluated with wbar_dflt of the equal-phase run
%               (phases of the default mode).
%        psi1 : phases measured in realization 1 of the same case, applied
%               to every other realization (for seed 1 identical to meas).
%      The measured phases of every realization are saved in out(k).psi_meas.
%
% Output: ./phase_transfer_results/predicted_phase_random_init_long_wt20.mat
%   (struct array out over both rho: per seed tag, Sw, dsw, wbw, n_mode,
%   SB = [meas full lead dflt psi1], psi_meas; plus dflt with the equal-phase
%   <S> and wbar of each case); console table in
%   predicted_phase_random_init_long_wt20.log. Figure: predicted_phase_random_init_plot.m.
% Reads: ../freq_disorders/M_100/freq_disorder_M_100_num_rng_w_201_std_w_14.mat,
%   ../SM/beyond_unit_binary_links/data_phase_pattern/piga_weighted_phase_pattern_M_100_rngw_201_bfrac_{1,0.8,0.7,0.6,0.5}.mat,
%   ../lk_dde23_sparse_phase_opt.m.
clear; close all;
addpath('../');
alpha_lk = 5;  tau_lk = 3;  phi_lk = atan(alpha_lk);
max_t = 400;  wins = [50 100; 150 200; 350 400];
M = 100;  rngw = 201;  std_w = 14;
cfg = {1, 1, 20; 0.8, 1, 20; 0.7, 1, 20; 0.6, 1, 20; 0.5, 1, 20};   % {rho, kappa, n_seed}: weighted optima at rho = 1, 0.8, 0.7, 0.6, 0.5
F = load(sprintf('../freq_disorders/M_%d/freq_disorder_M_%d_num_rng_w_%d_std_w_%d.mat', M, M, rngw, std_w));
W = F.sorted_W(:);
out = struct([]);  dflt = struct([]);
for it = 1:size(cfg,1)
    rho = cfg{it,1};  kappa = cfg{it,2};  n_seed = cfg{it,3};
    tag = sprintf('wt_M%d_bfrac_%g_kappa_%g', M, rho, kappa);
    D = load(sprintf('../SM/beyond_unit_binary_links/data_phase_pattern/piga_weighted_phase_pattern_M_%d_rngw_%d_bfrac_%g.mat', M, rngw, rho));
    ik = find(D.kappa_list == kappa, 1);  K = sparse(double(D.adj_cell{ik}));   % weights ARE the coupling
    if nnz(tril(K,-1)) == 0, K = K + K.'; end
    kin = full(sum(K,2));  Lw = spdiags(kin,0,M,M) - K;
    pred = @(s, beta) center(solveL(Lw, s - mean(s)) / (sqrt(1+alpha_lk^2)*cos(beta)));
    % ---- equal-phase run: default mode ----
    sol = lk_run(W, K, [], 100);  t = linspace(50, 100, 50000);  E = eval_fields(sol, t, M);
    S_dflt = mean(abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M);
    Omega = unwrap(angle(E), [], 2);  tc = t - mean(t);  Oc = Omega - mean(Omega,2);
    wbar_dflt = mean((Oc*tc.')/(tc*tc.'));  clear sol E Omega Oc
    r = struct('tag', tag, 'wbar', wbar_dflt);
    fprintf('\n===== %s (M = %d), max_t = %d ns =====\n', tag, M, max_t);
    fprintf('equal-phase run: <S>[50,100] = %.4f (saved %.4f), wbar = %.3f rad/ns, n = %d\n', S_dflt, D.aveS_run_arr(ik), wbar_dflt, round((wbar_dflt*tau_lk+phi_lk)/(2*pi)));
    fprintf('%4s | %7s %7s %7s | %7s %7s %7s | %8s %3s | %7s %7s %7s %7s %7s\n', 'seed', 'S_w1','S_w2','S_w3', 'dsl_w1','dsl_w2','dsl_w3', 'wbar_w3','n', 'B_meas','B_full','B_lead','B_dflt','B_psi1');
    psi1 = [];
    for k = 1:n_seed
        rng(1000 + k);                                  % same seeds as the 100-ns run
        sol = lk_run(W, K, 2*pi*rand(M,1), max_t);
        Sw = zeros(1,3);  dsw = zeros(1,3);  wbw = zeros(1,3);
        for w = 1:3
            t = linspace(wins(w,1), wins(w,2), 20000);
            E = eval_fields(sol, t, M);
            Sw(w) = mean(abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M);
            Omega = unwrap(angle(E), [], 2);  tc = t - mean(t);  Oc = Omega - mean(Omega,2);
            slopes = (Oc*tc.')/(tc*tc.');  wbw(w) = mean(slopes);  dsw(w) = max(abs(slopes - wbw(w)));
            if w == 3
                varphi = Omega - wbw(w).*t;  phibar = angle(mean(exp(1i*varphi),2));
                wbar = wbw(w);  beta = wbar*tau_lk + phi_lk;  n_mode = round(beta/(2*pi));
                ps.meas = center(phibar);
                ps.full = pred(W - wbar - sqrt(1+alpha_lk^2)*kin*sin(beta), beta);
                ps.lead = pred(W - mean(W), beta);
                beta_d = r.wbar*tau_lk + phi_lk;
                ps.dflt = pred(W - r.wbar - sqrt(1+alpha_lk^2)*kin*sin(beta_d), beta_d);
                if isempty(psi1), psi1 = ps.meas; end          % phases of realization 1
                ps.psi1 = psi1;
                f = fieldnames(ps);  SB = zeros(1,5);
                for j = 1:5, Ew = exp(-1i*ps.(f{j})) .* E;  SB(j) = mean(abs(sum(Ew,1)).^2 ./ sum(abs(Ew).^2,1) ./ M); end
            end
            clear E Omega Oc varphi
        end
        clear sol
        fprintf('%4d | %7.4f %7.4f %7.4f | %7.3f %7.3f %7.3f | %8.3f %3d | %7.4f %7.4f %7.4f %7.4f %7.4f\n', k, Sw, dsw, wbar, n_mode, SB);
        o = struct('tag', r.tag, 'seed', k, 'Sw', Sw, 'dsw', dsw, 'wbw', wbw, 'n_mode', n_mode, 'SB', SB, 'psi_meas', ps.meas);
        if isempty(out), out = o; else, out(end+1) = o; end %#ok<SAGROW>
    end
    d = struct('tag', tag, 'rho', rho, 'kappa', kappa, 'S_dflt', S_dflt, 'wbar_dflt', wbar_dflt);
    if isempty(dflt), dflt = d; else, dflt(end+1) = d; end %#ok<SAGROW>
    save('./phase_transfer_results/predicted_phase_random_init_long_wt20.mat', 'out', 'dflt', 'max_t', 'wins');
end

function x = solveL(L, s), M = size(L,1);  x = zeros(M,1);  x(2:end) = L(2:end,2:end) \ s(2:end); end
function x = center(x), x = x - mean(x); end
function sol = lk_run(W, adjMatrix, init_phase, max_t)
    max_step = 1e-2;
    params.detuning = W;  params.M = length(W);  params.coupling_matrix = adjMatrix;
    N_bar = 1;  I_bar = 1;  tau = 3;
    params.freq_ref = 2*pi/tau;  params.tau_const = tau;  params.alpha = 5;
    params.N0 = 1.5e8/N_bar;  params.s = 2e-7*I_bar;  params.g = 1.5e-5;
    params.g_E = params.g*N_bar;  params.g_N = params.g*I_bar;
    params.gamma = 500;  params.gamma_n = 0.5;  params.gamma_n_noise = params.gamma_n/N_bar;
    params.j0 = 1/N_bar * 4 * params.gamma_n * (params.N0 * N_bar + params.gamma / params.g);
    params.sigma_init = 1;
    params.usetriu = nnz(tril(adjMatrix,-1)) == 0;
    if ~isempty(init_phase), params.init_phase = init_phase; end
    params.max_t = max_t;
    sol = lk_dde23_sparse_phase_opt(max_step, params, 0);
end
function E = eval_fields(sol, t, M)
    E = complex(zeros(M, numel(t)));  blk = 10000;
    for a = 1:blk:numel(t)
        b = min(a+blk-1, numel(t));  Y = deval(sol, t(a:b));
        E(:,a:b) = Y(1:M,:) + 1i*Y(M+1:2*M,:);
    end
end
