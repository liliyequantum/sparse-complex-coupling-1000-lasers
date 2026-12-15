%% predicted_phase_random_init_M1000.m
% Robustness of the tailored coupling phases to UNCONTROLLED INITIAL PHASES
% at M = 1000: the exact analogue of
% ../stage_4_phase_transfer/predicted_phase_random_init_long_wt20.m (M = 100,
% Fig. S15, supp_initial_phase) for the weight-tuned optima of the M = 1000
% budget scan (single GA seed per budget, rngw = 701, parent binary optimum
% at kappa = 1).
%
% For each budget rho = K_tot/K_0 (0.7 first -- panels (a,b) of the SI
% figure -- then 1, 0.9, 0.8, 0.6, 0.5):
%   - equal-phase run to 100 ns: locked frequency wbar_dflt of the default
%     mode (the initial history of all optimizations), window [50,100] ns;
%   - 20 realizations of random initial phases (rng(1000 + seed), the same
%     seeds as the M = 100 test), integrated to max_t = 400 ns; S(t) and the
%     per-laser frequency spread evaluated in [50,100], [150,200], and
%     [350,400] ns; in the last window: locked frequency wbar, external-
%     cavity mode index n = round((wbar tau + phi)/(2 pi)), locked mean
%     phases phibar_p, and the order parameter with output phases e^{-i psi}
%     applied to the fields of the same run for five phase patterns:
%       meas : phibar_p measured in this run
%       full : SI Eq. (poisson_detuning) with the wbar of this run
%       lead : detunings only, s_p = W_p - mean(W)
%       dflt : full level with wbar_dflt of the equal-phase run
%       psi1 : phases measured in realization 1 of the same budget.
%
% Output: ./phase_transfer_weighted_results/predicted_phase_random_init_M1000.mat
%   (struct arrays out/dflt as in the M = 100 script; saved after every
%   seed, so an interrupted run keeps its finished realizations).
% Console table: predicted_phase_random_init_M1000.log.
% Figure: supp_initial_phase_M1000_plot.m.
% Reads: ../freq_disorders/M_1000/..., ./data_piga_weighted_M1000/,
%        ../lk_dde23_sparse_phase_opt.m.
clear; close all;
addpath('../');
% NTHREADS (env): cap this process's computational threads (BLAS etc.)
% WITHOUT pinning cores, so the OS scheduler places the jobs on free cores
% and they never collide with core-pinned jobs such as the weight GA.
nt = str2double(getenv('NTHREADS'));
if isfinite(nt) && nt >= 1, maxNumCompThreads(nt); end
alpha_lk = 5;  tau_lk = 3;  phi_lk = atan(alpha_lk);
max_t = 400;  wins = [50 100; 150 200; 350 400];
M = 1000;  rngw = 701;  std_w = 14;  kappa = 1;
rho_list = [0.7, 1, 0.9, 0.8];   % 0.7 first: panels (a,b). No 0.5/0.6: at those
                                 % budgets the M = 1000 best <S> is too low for
                                 % reliable frequency locking, so the initial-
                                 % phase robustness test is not meaningful there.
n_seed = 20;

% RHO_ONLY (env): run a single budget and write its own result file, so
% that the server driver can run the six budgets as six concurrent jobs
% without colliding on one .mat. Unset: all budgets serially, one file.
ro = str2double(getenv('RHO_ONLY'));
outdir = './phase_transfer_weighted_results';
if ~exist(outdir,'dir'); mkdir(outdir); end
if isfinite(ro)
    rho_list = ro;
    outfile = fullfile(outdir, sprintf('predicted_phase_random_init_M1000_bfrac_%g.mat', ro));
else
    outfile = fullfile(outdir, 'predicted_phase_random_init_M1000.mat');
end

F = load(sprintf('../freq_disorders/M_%d/freq_disorder_M_%d_num_rng_w_%d_std_w_%d.mat', M, M, rngw, std_w));
W = F.sorted_W(:);

% ---- resume + per-process budget: MATLAB's allocator keeps the ~2 GB sol
% of every finished run in its pool, so a single process doing all 120 runs
% balloons past the 16 GB of this machine and thrashes. The wrapper
% run_predicted_phase_random_init_M1000.sh therefore launches a fresh
% process every MAX_SEEDS new runs; completed (tag, seed) pairs are read
% back from the checkpoint file and skipped.
out = struct([]);  dflt = struct([]);
if exist(outfile, 'file') == 2
    R0 = load(outfile, 'out', 'dflt');
    if isfield(R0,'out'),  out  = R0.out;  end
    if isfield(R0,'dflt'), dflt = R0.dflt; end
    fprintf('Resuming: %d seed(s) done, %d budget default(s) recorded\n', numel(out), numel(dflt));
end
% in single-budget mode, also absorb this budget's entries of the combined
% file (e.g. seeds finished before switching to per-budget jobs)
combined = fullfile(outdir, 'predicted_phase_random_init_M1000.mat');
if isfinite(ro) && exist(combined, 'file') == 2
    tag0 = sprintf('wt_M%d_bfrac_%g_kappa_%g', M, ro, kappa);
    R0 = load(combined, 'out', 'dflt');
    if isfield(R0,'out') && ~isempty(R0.out)
        for oo = R0.out(strcmp({R0.out.tag}, tag0))
            if isempty(out) || ~any(strcmp({out.tag}, oo.tag) & [out.seed] == oo.seed)
                if isempty(out), out = oo; else, out(end+1) = oo; end %#ok<SAGROW>
            end
        end
    end
    if isfield(R0,'dflt') && ~isempty(R0.dflt)
        for dd = R0.dflt(strcmp({R0.dflt.tag}, tag0))
            if isempty(dflt) || ~any(strcmp({dflt.tag}, dd.tag))
                if isempty(dflt), dflt = dd; else, dflt(end+1) = dd; end %#ok<SAGROW>
            end
        end
    end
    fprintf('Absorbed combined-file entries for %s: now %d seed(s)\n', tag0, numel(out));
end
max_new = str2double(getenv('MAX_SEEDS'));
if isnan(max_new) || max_new <= 0, max_new = inf; end
n_new = 0;

for it = 1:numel(rho_list)
    rho = rho_list(it);
    tag = sprintf('wt_M%d_bfrac_%g_kappa_%g', M, rho, kappa);
    done = [];
    if ~isempty(out), done = [out(strcmp({out.tag}, tag)).seed]; end
    if numel(done) >= n_seed
        fprintf('===== %s: all %d seeds done, skipping =====\n', tag, n_seed);
        continue
    end
    ga_base = sprintf('./data_piga_weighted_M1000/piga_weighted_M_%d_rngw_%d_kappa_%g_bfrac_%g', M, rngw, kappa, rho);
    ga_file = [ga_base '_final.mat'];
    if exist(ga_file,'file') ~= 2, ga_file = [ga_base '_ckpt.mat']; end
    % Fig. S16 of the paper was computed from the earlier checkpoints of
    % the weight GA (the optima of Fig. 3): rho = 0.7, 0.8, 0.9, 1 after
    % 1550, 1450, 500, 450 generations, kept as <ga_base>_ckpt_gen<N>.mat.
    % The GA was continued afterwards (Fig. 2(c)); set use_paper_ckpt =
    % false to use the continued optima.
    use_paper_ckpt = true;
    paper_gen = containers.Map({'0.7','0.8','0.9','1'}, {1550, 1450, 500, 450});
    if use_paper_ckpt && isKey(paper_gen, sprintf('%g', rho))
        f = sprintf('%s_ckpt_gen%d.mat', ga_base, paper_gen(sprintf('%g', rho)));
        if exist(f,'file') == 2, ga_file = f; end
    end
    D = load(ga_file, 'best_of_run', 'link_r', 'link_c');
    K = sparse(D.link_r(:), D.link_c(:), D.best_of_run.w(:), M, M);
    K = K + K.';                                   % weights ARE the coupling
    kin = full(sum(K,2));  Lw = spdiags(kin,0,M,M) - K;
    pred = @(s, beta) center(solveL(Lw, s - mean(s)) / (sqrt(1+alpha_lk^2)*cos(beta)));
    % ---- equal-phase run: default mode (reused from the checkpoint on resume) ----
    id = [];
    if ~isempty(dflt), id = find(strcmp({dflt.tag}, tag), 1); end
    if ~isempty(id)
        S_dflt = dflt(id).S_dflt;  wbar_dflt = dflt(id).wbar_dflt;
    else
        sol = lk_run(W, K, [], 100);  t = linspace(50, 100, 20000);  E = eval_fields(sol, t, M);
        S_dflt = mean(abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M);
        Omega = unwrap(angle(E), [], 2);  tc = t - mean(t);  Oc = Omega - mean(Omega,2);
        wbar_dflt = mean((Oc*tc.')/(tc*tc.'));  clear sol E Omega Oc
        d = struct('tag', tag, 'rho', rho, 'kappa', kappa, 'S_dflt', S_dflt, 'wbar_dflt', wbar_dflt);
        if isempty(dflt), dflt = d; else, dflt(end+1) = d; end %#ok<SAGROW>
        save(outfile, 'out', 'dflt', 'max_t', 'wins');
    end
    r = struct('tag', tag, 'wbar', wbar_dflt);
    fprintf('\n===== %s (M = %d, %s), max_t = %d ns =====\n', tag, M, ga_file, max_t);
    fprintf('equal-phase run: <S>[50,100] = %.4f (GA %.4f), wbar = %.3f rad/ns, n = %d\n', ...
        S_dflt, D.best_of_run.val, wbar_dflt, round((wbar_dflt*tau_lk+phi_lk)/(2*pi)));
    fprintf('%4s | %7s %7s %7s | %7s %7s %7s | %8s %3s | %7s %7s %7s %7s %7s\n', 'seed', 'S_w1','S_w2','S_w3', 'dsl_w1','dsl_w2','dsl_w3', 'wbar_w3','n', 'B_meas','B_full','B_lead','B_dflt','B_psi1');
    psi1 = [];
    if ismember(1, done)
        o1 = out(strcmp({out.tag}, tag));  psi1 = o1([o1.seed] == 1).psi_meas;
    end
    for k = 1:n_seed
        if ismember(k, done), continue; end
        if n_new >= max_new
            fprintf('MAX_SEEDS = %d new runs reached; restart to continue.\n', max_new);
            return
        end
        rng(1000 + k);                                  % same seeds as the M = 100 test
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
        n_new = n_new + 1;
        save(outfile, 'out', 'dflt', 'max_t', 'wins');       % per-seed checkpoint
    end
end
fprintf('\nAll budgets done; results in %s\n', outfile);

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
