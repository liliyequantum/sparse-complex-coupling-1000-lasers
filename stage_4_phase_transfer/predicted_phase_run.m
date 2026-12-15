%% predicted_phase_run.m
% Stage-4 tailored coupling phases PREDICTED from the detunings, without any
% measurement on the coupled array. Used in the SI:
%   Sec. S7-D "Predicting the phase corrections from the detunings":
%       correlation coefficients (0.96-0.998 / 0.994-0.9995), relative rms
%       errors (5-12%), coupling angles beta (0.04-0.17 rad), tau*sqrt(1+alpha^2)*kbar
%       (90-180), offsets rms (0.2-0.25 rad), 1-Var(psi) vs simulated <S> (within 0.002).
%   Sec. S7-E, Table S1 row 4 (M = 100 and 1000): LK with the predicted phases
%       in the coupling matrix (this script's "run 3", level 'full'); the
%       level 'lead' values 0.994 / 0.992 quoted in the text of S7-E.
%   Sec. S6-D: the ceiling 1-<S> ~ 0.04-0.06 quoted from the same numbers.
%
% For every case listed below (Stage-3 optima: binary M = 24, 100, 1000 of
% phase_transfer_run.m; binary M = 100 at kappa = 0.5, 1, 1.5 and weighted
% M = 100 at rho = 0.6 and 1 of ../beyond_unit_binary_links):
%   1. load the detunings W, the physical coupling matrix K, and the MEASURED
%      tailored phases psi from the saved Stage-4 results (phase_transfer_run.m
%      or ../SM/beyond_unit_binary_links/piga_*_phase_pattern_run.m);
%   2. take the locked frequency wbar of the real-coupling run from the saved
%      file, or re-run LK run 1 (real K) when it was not saved;
%   3. predict the phases from SI Eq. (poisson_detuning),
%        sqrt(1+alpha^2) cos(beta) (L psi)_p = s_p,
%        L_pq = delta_pq k_p^in - K_pq,   k_p^in = sum_q K_pq,
%        level 'lead': s_p = W_p - mean(W)                        (detunings + K only)
%        level 'full': s_p = W_p - wbar - sqrt(1+alpha^2) k_p^in sin(beta),
%                      beta = wbar*tau + atan(alpha)              (+ locked frequency)
%      and compare them with the measured psi (correlation, rms error,
%      1 - Var(psi - psi_pred));
%   4. "run 3": integrate the LK equations with Kc = K e^{i(psi_pred_q - psi_pred_p)}
%      (both triangles, Hermitian) and the initial history rotated by
%      e^{-i psi_pred}, exactly as run 2 of phase_transfer_run.m does with the
%      measured phases, and record mean and median of S(t) over [50,100] ns.
%
% Initial history of every LK run: free-running steady state of each laser
% with equal phases at t = 0 (as in all simulations of the paper), rotated
% by the applied phases. Parameters as in phase_transfer_run.m (tau = 3 ns,
% alpha = 5, sigma_Delta = 14 rad/ns).
%
% Output: ./phase_transfer_results/predicted_phase_results.mat, struct array R
%   with, per case, psi_meas, psi_pred_lead/full, corr_*, relerr_*, S_est_*,
%   aveS_pred_*/medS_pred_* (run 3), aveS_run/aveS_tail (saved runs 1/2),
%   wbar, beta, n_mode, kbar, Kbar. Console summary in predicted_phase_run.log.
% Reads only: ../lk_dde23_sparse_phase_opt.m, ../freq_disorders/, ../stage_3_piga_sparse/data_piga/,
%   ../SM/beyond_unit_binary_links/data_phase_pattern/, ./phase_transfer_results/phase_transfer_run_M*.mat
clear; close all;
addpath('../');            % lk_dde23_sparse_phase_opt
alpha_lk = 5;  tau_lk = 3;  phi_lk = atan(alpha_lk);  std_w = 14;  t_lock = 50;
t_fine = linspace(t_lock, 100, 50000);
outdir = './phase_transfer_results';

cases = {};
% --- phase_transfer_run.m optima (piga_sparse), saved psi + wbar1 ---
cases{end+1} = struct('tag','bin_M24_rng1',    'type','pt', 'M',24,   'rng',1,   'cores',1);
cases{end+1} = struct('tag','bin_M100_rng201', 'type','pt', 'M',100,  'rng',201, 'cores',2);
% --- beyond_unit_binary_links binary optima, M=100, kappa = 0.5, 1, 1.5 (no wbar saved) ---
kl = [0.5 1 1.5];
for ik = 1:3
    cases{end+1} = struct('tag',sprintf('bin_M100_kappa_%g',kl(ik)), 'type','rr_bin', 'M',100, 'rngw',201, 'ik',ik);
end
% --- beyond_unit_binary_links weighted optima, M=100, bfrac = 0.6 and 1, kappa = 0.5, 1, 1.5 ---
for bf = [0.6 1]
    for ik = 1:3
        cases{end+1} = struct('tag',sprintf('wt_M100_bfrac_%g_kappa_%g',bf,kl(ik)), 'type','rr_wt', 'M',100, 'rngw',201, 'ik',ik, 'bfrac',bf);
    end
end
% --- M = 1000 last (slow) ---
cases{end+1} = struct('tag','bin_M1000_rng701', 'type','pt', 'M',1000, 'rng',701, 'cores',32);

R = struct([]);
for ic = 1:numel(cases)
    c = cases{ic};  M = c.M;
    fprintf('\n===== case %d/%d: %s =====\n', ic, numel(cases), c.tag);
    switch c.type
        case 'pt'
            F = load(sprintf('../freq_disorders/M_%d/freq_disorder_M_%d_num_rng_w_%d_std_w_%d.mat', M, M, c.rng, std_w));
            W = F.sorted_W(:);
            D = load(sprintf('../stage_3_piga_sparse/data_piga/piga_sparse_M_%d_rng_%d_n_cores%d.mat', M, c.rng, c.cores));
            K = D.best_of_run.adj;  if nnz(tril(K,-1)) == 0, K = K + K.'; end
            K = sparse(double(K ~= 0));                       % kappa = 1
            S = load(sprintf('./phase_transfer_results/phase_transfer_run_M%d_rng%d.mat', M, c.rng), ...
                     'psi','wbar1','aveS1','aveS3','lp','lq');
            psi_meas = S.psi(:);  wbar = S.wbar1;  aveS_run = S.aveS1;  aveS_tail = S.aveS3;
            lp = S.lp;  lq = S.lq;  kappa = 1;
        case 'rr_bin'
            F = load(sprintf('../freq_disorders/M_%d/freq_disorder_M_%d_num_rng_w_%d_std_w_%d.mat', M, M, c.rngw, std_w));
            W = F.sorted_W(:);
            S = load(sprintf('../SM/beyond_unit_binary_links/data_phase_pattern/piga_binary_phase_pattern_M_%d_rngw_%d.mat', M, c.rngw));
            kappa = S.kappa_list(c.ik);
            K = kappa * sparse(double(S.adj_cell{c.ik} ~= 0));
            psi_meas = S.psi_cell{c.ik}(:);  lp = S.lp_cell{c.ik};  lq = S.lq_cell{c.ik};
            aveS_run = S.aveS_run_arr(c.ik);  aveS_tail = S.aveS_tailored_arr(c.ik);
            wbar = [];
        case 'rr_wt'
            F = load(sprintf('../freq_disorders/M_%d/freq_disorder_M_%d_num_rng_w_%d_std_w_%d.mat', M, M, c.rngw, std_w));
            W = F.sorted_W(:);
            S = load(sprintf('../SM/beyond_unit_binary_links/data_phase_pattern/piga_weighted_phase_pattern_M_%d_rngw_%d_bfrac_%g.mat', M, c.rngw, c.bfrac));
            kappa = S.kappa_list(c.ik);
            K = sparse(double(S.adj_cell{c.ik}));              % weights ARE the coupling
            psi_meas = S.psi_cell{c.ik}(:);  lp = S.lp_cell{c.ik};  lq = S.lq_cell{c.ik};
            aveS_run = S.aveS_run_arr(c.ik);  aveS_tail = S.aveS_tailored_arr(c.ik);
            wbar = [];
    end
    psi_meas = psi_meas - mean(psi_meas);

    % ---- locked frequency: re-run run 1 if not saved ----
    if isempty(wbar)
        fprintf('  run 1 (real K) for wbar ...\n'); tic
        sol = lk_run(W, K);  toc
        E = eval_fields(sol, t_fine, M);  clear sol
        Sx = abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M;  aveS_run_chk = mean(Sx);
        wbar = locked_freq(E, t_fine);  clear E
        fprintf('  <S> run 1 = %.4f (saved %.4f), wbar = %.4f rad/ns\n', aveS_run_chk, aveS_run, wbar);
    end

    % ---- prediction ----
    kin  = full(sum(K, 2));
    Lw   = spdiags(kin, 0, M, M) - K;
    beta = wbar*tau_lk + phi_lk;  beta_w = angle(exp(1i*beta));
    n_mode = round((wbar*tau_lk + phi_lk)/(2*pi));
    w_mode = (2*pi*n_mode - phi_lk)/tau_lk;
    kbar = mean(kin);  Kbar = tau_lk*sqrt(1+alpha_lk^2)*kbar;
    fprintf('  wbar = %.4f rad/ns, nearest ECM n = %d at %.4f rad/ns; beta = %.4f rad; kbar = %.3f, Kbar = %.1f\n', ...
        wbar, n_mode, w_mode, beta_w, kbar, Kbar);

    src.lead = W - mean(W);
    src.full = W - wbar - sqrt(1+alpha_lk^2)*kin*sin(beta);
    lev = {'lead','full'};
    r = struct('tag',c.tag,'type',c.type,'M',M,'kappa',kappa,'wbar',wbar,'beta',beta_w,'n_mode',n_mode, ...
               'kbar',kbar,'Kbar',Kbar,'aveS_run',aveS_run,'aveS_tail',aveS_tail, ...
               'rms_psi_meas',sqrt(mean(psi_meas.^2)),'var_psi_meas',var(psi_meas), ...
               'S_est_meas',1-var(psi_meas),'psi_meas',psi_meas,'W',W);
    if isfield(c,'bfrac'), r.bfrac = c.bfrac; else, r.bfrac = NaN; end
    for il = 1:2
        s = src.(lev{il});  s = s - mean(s);
        pp = zeros(M,1);  pp(2:end) = Lw(2:end,2:end) \ s(2:end);
        pp = pp / (sqrt(1+alpha_lk^2)*cos(beta));  pp = pp - mean(pp);
        cc = corrcoef(pp, psi_meas);
        relerr = norm(pp - psi_meas)/norm(psi_meas);
        S_est = 1 - var(psi_meas - pp);
        r.(['psi_pred_' lev{il}]) = pp;
        r.(['corr_' lev{il}]) = cc(1,2);
        r.(['relerr_' lev{il}]) = relerr;
        r.(['S_est_' lev{il}]) = S_est;
        fprintf('  level %-4s: corr = %.4f, rel rms err = %.3f, 1-Var(psi-pred) = %.4f\n', lev{il}, cc(1,2), relerr, S_est);

        % ---- run 3: LK with predicted phases ----
        dpp = pp(lq) - pp(lp);
        Kc = K .* exp(1i*full(sparse(lp, lq, dpp, M, M)));   % Hermitian, both triangles
        fprintf('  run 3 (%s): LK with predicted Kc ...\n', lev{il}); tic
        sol = lk_run(W, Kc, -pp);  toc
        E = eval_fields(sol, t_fine, M);  clear sol
        Sx = abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M;
        r.(['aveS_pred_' lev{il}]) = mean(Sx);
        r.(['medS_pred_' lev{il}]) = median(Sx);
        clear E
        fprintf('  <S> predicted(%s) = %.4f   [measured phases %.4f, real K %.4f]\n', ...
            lev{il}, mean(Sx), aveS_tail, aveS_run);
    end
    if isempty(R), R = r; else, R(end+1) = r; end %#ok<SAGROW>
    save(fullfile(outdir, 'predicted_phase_results.mat'), 'R', 'alpha_lk', 'tau_lk', 'phi_lk', 't_lock');
end

fprintf('\n================= SUMMARY =================\n');
fprintf('%-28s %5s %6s %8s %8s | %7s %7s %7s | %7s %7s %7s | %8s %8s\n', 'case','M','kappa','wbar','beta', ...
    'S_real','S_meas','S_est', 'c_lead','c_full','err_ful', 'S_pLead','S_pFull');
for i = 1:numel(R)
    fprintf('%-28s %5d %6.2f %8.3f %8.3f | %7.4f %7.4f %7.4f | %7.4f %7.4f %7.3f | %8.4f %8.4f\n', ...
        R(i).tag, R(i).M, R(i).kappa, R(i).wbar, R(i).beta, R(i).aveS_run, R(i).aveS_tail, R(i).S_est_meas, ...
        R(i).corr_lead, R(i).corr_full, R(i).relerr_full, R(i).aveS_pred_lead, R(i).aveS_pred_full);
end

%% ================= local functions =================
function sol = lk_run(W, adjMatrix, init_phase)
    max_step = 1e-2;
    params.detuning = W;  params.M = length(W);  params.coupling_matrix = adjMatrix;
    init_state_noise_switch = 0;  init_noise_var = 1;
    N_bar = 1;  I_bar = 1;  tau = 3;
    params.freq_ref = 2*pi/tau;  params.tau_const = tau;  params.alpha = 5;
    params.N0 = 1.5e8/N_bar;  params.s = 2e-7*I_bar;  params.g = 1.5e-5;
    params.g_E = params.g*N_bar;  params.g_N = params.g*I_bar;
    params.gamma = 500;  params.gamma_n = 0.5;  params.gamma_n_noise = params.gamma_n/N_bar;
    params.j0 = 1/N_bar * 4 * params.gamma_n * (params.N0 * N_bar + params.gamma / params.g);
    params.sigma_init = init_noise_var;
    params.usetriu = nnz(tril(adjMatrix,-1)) == 0;
    if nargin > 2 && ~isempty(init_phase), params.init_phase = init_phase; end
    sol = lk_dde23_sparse_phase_opt(max_step, params, init_state_noise_switch);
end

function E = eval_fields(sol, t, M)
    E = complex(zeros(M, numel(t)));  blk = 10000;
    for a = 1:blk:numel(t)
        b = min(a+blk-1, numel(t));  Y = deval(sol, t(a:b));
        E(:,a:b) = Y(1:M,:) + 1i*Y(M+1:2*M,:);
    end
end

function wbar = locked_freq(E, t)
    % mean of per-laser least-squares slopes of the unwrapped phase (as in
    % delta_stats_links of phase_transfer_run.m)
    Omega = unwrap(angle(E), [], 2);
    tc = t - mean(t);  Oc = Omega - mean(Omega, 2);
    slopes = (Oc * tc.') / (tc * tc.');
    wbar = mean(slopes);
end
