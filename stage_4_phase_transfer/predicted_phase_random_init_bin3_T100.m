%% predicted_phase_random_init_bin3_T100.m
% Random-initial-phase protocol for ALL THREE binary Stage-3 optima of the
% main text at M = 100 (piga_sparse, disorder rng 201, 202, 203; kappa = 1 ns^-1).
% Used in SI Sec. S2 (robustness to the initial phases, binary case).
% For each network and each of n_seed random initial phase vectors (rng(1000+seed)):
%   1. LK run with the real binary coupling K to max_t = 100 ns; S(t) and the
%      per-laser frequency spread in the window [50,100] ns (as in Table S1);
%   2. in the last window: locked frequency wbar, mode index n, locked mean
%      phases phibar_p;
%   3. output phases e^{-i psi_p} applied to the fields of the same run for
%        meas : phibar_p measured in this run
%        full : predicted from the detunings and wbar of this run (SI Eq. poisson_detuning)
%        lead : predicted from the detunings only
%        one  : phibar_p measured in realization 1 of the SAME network, applied
%               to every realization (a single calibration transferred).
% Output: ./phase_transfer_results/predicted_phase_random_init_bin3_T100.mat
%   (struct array out with fields rng, seed, Sw, dsw, wbw, n_mode, SB = [meas full lead one])
% Reads: ../freq_disorders/M_100/, ../stage_3_piga_sparse/data_piga/piga_sparse_M_100_rng_*_n_cores2.mat,
%   ../lk_dde23_sparse_phase_opt.m (optional params.max_t).
clear; close all;
addpath('../');
alpha_lk = 5;  tau_lk = 3;  phi_lk = atan(alpha_lk);  M = 100;  std_w = 14;
max_t = 100;  wins = [50 100];  n_seed = 20;   % same horizon and window as Table S1
rng_list = [201 202 203];
out = struct([]);
for rr = rng_list
    F = load(sprintf('../freq_disorders/M_%d/freq_disorder_M_%d_num_rng_w_%d_std_w_%d.mat', M, M, rr, std_w));
    W = F.sorted_W(:);
    D = load(sprintf('../stage_3_piga_sparse/data_piga/piga_sparse_M_%d_rng_%d_n_cores2.mat', M, rr));
    K = D.best_of_run.adj;  if nnz(tril(K,-1)) == 0, K = K + K.'; end;  K = sparse(double(K ~= 0));
    kin = full(sum(K,2));  Lw = spdiags(kin,0,M,M) - K;
    pred = @(s, beta) center(solveL(Lw, s - mean(s)) / (sqrt(1+alpha_lk^2)*cos(beta)));
    fprintf('\n===== M = %d, disorder rng %d, GA <S> = %.4f, %d links =====\n', M, rr, D.best_of_run.val, nnz(triu(K,1)));
    fprintf('%4s | %7s | %7s | %8s %3s | %7s %7s %7s %7s\n', 'seed', 'S_real', 'dslope', 'wbar','n', 'B_meas','B_full','B_lead','B_one');
    ps_one = [];
    for k = 1:n_seed
        rng(1000 + k);
        sol = lk_run(W, K, 2*pi*rand(M,1), max_t);
        nw = size(wins,1);  Sw = zeros(1,nw);  dsw = zeros(1,nw);  wbw = zeros(1,nw);
        for w = 1:nw
            t = linspace(wins(w,1), wins(w,2), 20000);
            E = eval_fields(sol, t, M);
            Sw(w) = mean(abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M);
            Omega = unwrap(angle(E), [], 2);  tc = t - mean(t);  Oc = Omega - mean(Omega,2);
            slopes = (Oc*tc.')/(tc*tc.');  wbw(w) = mean(slopes);  dsw(w) = max(abs(slopes - wbw(w)));
            if w == nw
                varphi = Omega - wbw(w).*t;  phibar = angle(mean(exp(1i*varphi),2));
                wbar = wbw(w);  beta = wbar*tau_lk + phi_lk;  n_mode = round(beta/(2*pi));
                ps.meas = center(phibar);
                ps.full = pred(W - wbar - sqrt(1+alpha_lk^2)*kin*sin(beta), beta);
                ps.lead = pred(W - mean(W), beta);
                if k == 1, ps_one = ps.meas; end
                ps.one = ps_one;
                f = fieldnames(ps);  SB = zeros(1,4);
                for j = 1:4, Ew = exp(-1i*ps.(f{j})) .* E;  SB(j) = mean(abs(sum(Ew,1)).^2 ./ sum(abs(Ew).^2,1) ./ M); end
            end
            clear E Omega Oc varphi
        end
        clear sol
        fprintf('%4d | %7.4f | %7.3f | %8.3f %3d | %7.4f %7.4f %7.4f %7.4f\n', k, Sw(nw), dsw(nw), wbar, n_mode, SB);
        o = struct('rng', rr, 'seed', k, 'Sw', Sw, 'dsw', dsw, 'wbw', wbw, 'n_mode', n_mode, 'SB', SB);
        if isempty(out), out = o; else, out(end+1) = o; end %#ok<SAGROW>
    end
    sel = [out.rng] == rr;  S3 = arrayfun(@(o) o.Sw(end), out(sel));  SBall = cell2mat(arrayfun(@(o) o.SB(:).', out(sel)', 'UniformOutput', false));
    fprintf('rng %d summary: modes %s | S_real %.3f-%.3f | meas %.3f-%.3f (mean %.4f) | full %.3f-%.3f | lead %.3f-%.3f | one %.3f-%.3f (mean %.4f)\n', ...
        rr, mat2str(unique([out(sel).n_mode])), min(S3), max(S3), min(SBall(:,1)), max(SBall(:,1)), mean(SBall(:,1)), ...
        min(SBall(:,2)), max(SBall(:,2)), min(SBall(:,3)), max(SBall(:,3)), min(SBall(:,4)), max(SBall(:,4)), mean(SBall(:,4)));
    save('./phase_transfer_results/predicted_phase_random_init_bin3_T100.mat', 'out', 'max_t', 'wins', 'rng_list');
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
    params.sigma_init = 1;  params.usetriu = nnz(tril(adjMatrix,-1)) == 0;
    if ~isempty(init_phase), params.init_phase = init_phase; end
    params.max_t = max_t;
    sol = lk_dde23_sparse_phase_opt(max_step, params, 0);
end
function E = eval_fields(sol, t, M)
    E = complex(zeros(M, numel(t)));  blk = 10000;
    for a = 1:blk:numel(t), b = min(a+blk-1, numel(t));  Y = deval(sol, t(a:b));  E(:,a:b) = Y(1:M,:) + 1i*Y(M+1:2*M,:); end
end
