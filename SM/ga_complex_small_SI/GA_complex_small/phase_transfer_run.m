%% phase_transfer_run.m
% Data-generation half of the phase-transfer experiment (plotting lives in
% phase_transfer_plot.m). For every GA seed rng = 1..5 of the two laser
% types
%       diode : alpha = 5, tau = 3 ns, K_budget = 7
%       vcsel : alpha = 2, tau = 1 ns, K_budget = 10
% the GA-optimized REAL coupling matrix K (best_of_run.K from
% ./<type>_balanced/ga_real_alpha_*_tau_*/ga_M_20_K_*_rng_*_warm.mat) is
% loaded and two LK integrations are run:
%
%   run 1  real K (theta = 0). Record the link/pair phase differences
%              varphi_q(t) - varphi_p(t)
%          and their equal-time circular means over the locked window
%              Delta_pq = < varphi_q(t) - varphi_p(t) >   (M x M matrix).
%          The per-laser phases are the complete-graph least-squares
%          solution of  psi_q - psi_p = Delta_pq :
%              psi_q = (1/M) sum_p Delta_pq        (mean-zero gauge).
%   run 2  psi-transfer: theta(p,q) = psi_q - psi_p,
%              Kc(p,q) = K(p,q) * e^{i theta(p,q)}   (Hermitian since K real
%          symmetric), initial history rotated by e^{-i psi_p}; <S> of this
%          run is the transferred-coupling order parameter.
%
% Saved per (laser_type, seed) in ./phase_transfer_results/:
%   t_show, dvphi_real, dvphi_cplx  pair traces varphi_q(t)-varphi_p(t)
%   Delta, R_lock, psi, theta       average matrix, lock quality, phases
%   dm, dpsi, eps_link, res_rms     fit of Delta on links vs psi_q-psi_p
%   S1, S3, aveS1, aveS3, best_S_ga order parameters (run 1 / run 2 / GA)
%   cosOm_real, cosOm_cplx          cos(Omega_p(t)), all M lasers, [0,t_end] ns
%
% The LK model, laser/cavity parameters, solver settings, and the <S>
% evaluation window are copied verbatim from
% diode_calculateSpatialCoherence_complex.m /
% vcsel_calculateSpatialCoherence_complex.m and
% ../lk_dde23_noise_specified.m (read-only). The local solver clone below
% only adds the optional per-laser phase rotation of the initial history.
clear; close all;

%% ---------------- configuration ----------------
M          = 20;
rng_seeds  = 1:5;
case_type  = 'balanced';
init_mode  = 'warm';
n_show     = 150;      % max number of undirected pairs traced in the figure
thr_sparse = 0.02;     % SPARSITY_THRESHOLD of ga_complex_small.m (fitness repair)

% laser-type presets: {name, alpha, tau [ns], K_budget}
cases = struct( ...
    'laser_type', {'diode', 'vcsel'}, ...
    'alpha',      {5,       2}, ...
    'tau',        {3,       1}, ...
    'K_budget',   {7,       10});

outdir = './phase_transfer_results';
if ~exist(outdir,'dir'); mkdir(outdir); end

% evaluation grids: integrate to t_end, measure <S> and Delta in the
% second half (same convention as the GA fitness, which used [100,200])
t_end  = 200;                            % ns, integration horizon
t_lock = 100;                            % ns, start of the locked window
t_fine = linspace(t_lock, t_end, 20001); % locked window, fine (Delta, <S>)
t_show = linspace(0, t_end, 4001);       % full horizon, coarse (figures)

summary = struct('laser_type',{},'seed',{},'best_S_ga',{},'aveS1',{},'aveS3',{});

for c = 1:numel(cases)
    lt    = cases(c).laser_type;
    alpha = cases(c).alpha;
    tau   = cases(c).tau;
    Kb    = cases(c).K_budget;
    data_dir = sprintf('./%s_%s/ga_real_alpha_%.1f_tau_%.1f', lt, case_type, alpha, tau);

    for seed = rng_seeds
        fprintf('\n########## %s  alpha=%g  tau=%g  rng=%d ##########\n', lt, alpha, tau, seed);

        %% ---------------- load optimized real matrix + detuning ----------------
        fname = sprintf('ga_M_%d_K_%.3f_rng_%d_%s.mat', M, Kb, seed, init_mode);
        data  = load(fullfile(data_dir, fname), 'best_of_run', 'detuning');
        best_S_ga = data.best_of_run.val;
        W         = data.detuning(:);
        assert(numel(W) == M, 'detuning length mismatch in %s', fname);

        % same repair the GA fitness applied before every DDE evaluation:
        % zero amplitudes below thr*K_budget/(M-1), renormalize the budget
        K = sparsify_budget(real(data.best_of_run.K), Kb, thr_sparse, M);
        links = K ~= 0;
        [lq, lp] = find(links.');          % directed pair list grouped by lp
        fprintf('Loaded %s: %d links, GA-recorded <S> = %.4f\n', ...
            fname, nnz(triu(links,1)), best_S_ga);

        % fixed subset of undirected coupled pairs traced in the figure
        iu_all = find(lp < lq);
        rng(7);
        pick = sort(iu_all(randperm(numel(iu_all), min(n_show, numel(iu_all)))));

        params = laser_params(lt, alpha, tau, W);

        %% ---------------- run 1: real K ----------------
        fprintf('Run 1: LK evolution with real K ...\n'); tic
        sol = lk_solve(params, K, [], t_end);
        toc
        E1 = eval_fields(sol, t_fine, M);
        S1 = abs(sum(E1,1)).^2 ./ sum(abs(E1).^2,1) ./ M;
        aveS1 = mean(S1);
        r1 = mean(abs(E1),2);  Smax1 = sum(r1)^2/(M*sum(r1.^2));   % amplitude ceiling

        % average matrix: Delta(p,q) = circular mean of varphi_q(t)-varphi_p(t)
        % (equal-time; the common frequency wbar*t cancels in the difference,
        % so no unwrap/detrend is needed). R_lock(p,q) = |<e^{i dphi}>| in
        % [0,1] measures how well pair (p,q) is phase locked.
        [Delta, R_lock] = pair_mean_diff(E1, M);
        clear E1

        Es = eval_fields(sol, t_show, M);  clear sol
        cosOm_real = single(real(Es)./abs(Es));          % cos(Omega_p(t))
        Om = unwrap(angle(Es), [], 2);  clear Es
        dvphi_real = link_diff_traces(Om, lp(pick), lq(pick), t_show, t_lock);
        clear Om

        %% ---------------- transfer: psi from the average matrix ----------------
        % complete-graph least squares of psi_q - psi_p = Delta_pq
        % (mean-zero gauge); exact solution is the column mean of Delta.
        psi = mean(Delta, 1).';
        theta = psi.' - psi;               % theta(p,q) = psi_q - psi_p

        dm   = Delta(sub2ind([M M], lp, lq));   % measured, coupled pairs only
        dpsi = psi(lq) - psi(lp);               % theta on the same pairs
        eps_link = angle(exp(1i*(dm - dpsi)));  % loop residual per link
        res_rms  = sqrt(mean(eps_link.^2));
        frac     = 1 - sum(eps_link.^2)/sum(dm.^2);
        fprintf('psi fit on links: %.4f%% of |Delta|^2 explained, rms residual %.2e rad\n', ...
            100*frac, res_rms);

        %% ---------------- run 2: Kc = K.*e^{i theta}, rotated initial history ----------------
        Kc = K .* exp(1i*theta);           % Hermitian (K real symmetric)
        fprintf('Run 2: K.*exp(i(psi_q-psi_p)), init rotated by e^{-i psi_p} ...\n'); tic
        sol = lk_solve(params, Kc, -psi, t_end);
        toc
        E3 = eval_fields(sol, t_fine, M);
        S3 = abs(sum(E3,1)).^2 ./ sum(abs(E3).^2,1) ./ M;
        aveS3 = mean(S3);
        Delta_cplx = pair_mean_diff(E3, M);           % should be ~0 if in-phase
        Delta_cplx_rms = sqrt(mean(Delta_cplx(links).^2));
        clear E3

        Es = eval_fields(sol, t_show, M);  clear sol
        cosOm_cplx = single(real(Es)./abs(Es));
        Om = unwrap(angle(Es), [], 2);  clear Es
        dvphi_cplx = link_diff_traces(Om, lp(pick), lq(pick), t_show, t_lock);
        clear Om

        %% ---------------- summary + save ----------------
        fprintf('---------------- %s rng=%d ----------------\n', lt, seed);
        fprintf('<S> GA-recorded (real K)          : %.4f\n', best_S_ga);
        fprintf('<S> real K (re-run)               : %.4f   (ceiling %.4f)\n', aveS1, Smax1);
        fprintf('<S> K.*e^{i(psi_q-psi_p)}, rot init: %.4f\n', aveS3);
        fprintf('rms Delta on links (real run)     : %.4f rad, after transfer %.4f rad\n', ...
            sqrt(mean(dm.^2)), Delta_cplx_rms);

        laser_type = lt;                   % saved below
        save(fullfile(outdir, sprintf('phase_transfer_run_%s_M%d_rng%d.mat', lt, M, seed)), ...
            'laser_type','M','seed','alpha','tau','Kb','t_lock','t_end','best_S_ga', ...
            'K','Kc','links','Delta','R_lock','psi','theta','Delta_cplx_rms', ...
            'lp','lq','pick','dm','dpsi','eps_link','res_rms','frac', ...
            'S1','S3','aveS1','aveS3','Smax1','t_fine', ...
            't_show','dvphi_real','dvphi_cplx','cosOm_real','cosOm_cplx');

        summary(end+1) = struct('laser_type',lt,'seed',seed, ...
            'best_S_ga',best_S_ga,'aveS1',aveS1,'aveS3',aveS3); %#ok<SAGROW>
    end
end

%% ---------------- cross-seed summary ----------------
fprintf('\n===================== SUMMARY over seeds =====================\n');
for c = 1:numel(cases)
    lt = cases(c).laser_type;
    sel = strcmp({summary.laser_type}, lt);
    ga = [summary(sel).best_S_ga];  s1 = [summary(sel).aveS1];  s3 = [summary(sel).aveS3];
    fprintf('%-6s (alpha=%g, tau=%g):\n', lt, cases(c).alpha, cases(c).tau);
    fprintf('   <S> GA-recorded : %.4f +/- %.4f\n', mean(ga), std(ga));
    fprintf('   <S> real K      : %.4f +/- %.4f\n', mean(s1), std(s1));
    fprintf('   <S> transferred : %.4f +/- %.4f\n', mean(s3), std(s3));
end
fprintf('==============================================================\n');
fprintf('Data written to %s\n', outdir);

%% ================= local functions =================

function K = sparsify_budget(K, K_budget, thr, M)
    % Same repair operator as enforceSparsity/enforceBudget in
    % ga_complex_small.m: zero upper-triangular amplitudes below
    % thr * K_budget/(M-1), then rescale so sum_{i<j}|K_ij| = K_budget*M/2.
    iu = triu(true(M), 1);
    v  = K(iu);
    v(abs(v) < thr * K_budget/(M-1)) = 0;
    v = v * (K_budget*M/2 / sum(abs(v)));
    K = zeros(M);
    K(iu) = v;
    K = K + K.';
end

function P = laser_params(laser_type, alpha, tau, W)
    % Laser/cavity parameter sets copied verbatim from
    % diode_calculateSpatialCoherence_complex.m and
    % vcsel_calculateSpatialCoherence_complex.m.
    N_bar = 1;
    I_bar = 1;
    P.detuning  = W;
    P.M         = numel(W);
    P.alpha     = alpha;
    P.tau_const = tau;
    P.freq_ref  = 2*pi/tau;
    switch laser_type
        case 'diode'
            P.N0      = 1.5e8 / N_bar;    % carriers at transparency
            P.s       = 2e-7 * I_bar;     % gain saturation coefficient
            P.g       = 1.5e-5;           % gain coefficient, ns^-1
            P.gamma   = 500;              % cavity loss, ns^-1
            P.gamma_n = 0.5;              % carrier loss, ns^-1
            pump_fac  = 4;
        case 'vcsel'
            P.N0      = 2.86e5 / N_bar;
            P.s       = 4e-6 * I_bar;
            P.g       = 8.75e-4;
            P.gamma   = 1/5.4e-3;
            P.gamma_n = 1/0.25;
            pump_fac  = 3;
        otherwise
            error('Unknown laser_type: %s (use diode | vcsel)', laser_type);
    end
    P.g_E = P.g * N_bar;
    P.g_N = P.g * I_bar;
    P.gamma_n_noise = P.gamma_n / N_bar;
    P.j0 = 1/N_bar * pump_fac * P.gamma_n * (P.N0*N_bar + P.gamma/P.g);
    P.sigma_init = 1;
end

function sol = lk_solve(P, Kmat, init_phase, max_t)
    % Local clone of ../lk_dde23_noise_specified.m (deterministic branch,
    % default steady-state history), extended with an optional per-laser
    % phase rotation of the WHOLE initial history:
    %   E_p(t<=0) = |E0| * e^{i (W_p t + init_phase_p)}
    % and an explicit integration horizon max_t (the shared solver fixes 200).
    max_step = 1e-2;  rel_tol = 1e-3;  abs_tol = 1e-6;

    P.coupling_matrix = Kmat;
    P.W = P.detuning;
    P.sigma = 1;                          % unit of frequency, GHz = ns^-1
    if nargin < 3 || isempty(init_phase); init_phase = zeros(P.M,1); end

    % free-running steady state (identical formulas to the shared solver)
    abs2_E0 = (P.j0 - P.gamma_n * (P.gamma/P.g_E + P.N0)) / ...
              (P.gamma * (P.g_N/P.g_E + P.gamma_n * P.s / P.g_E));
    abs_E0    = sqrt(abs2_E0);
    steady_N0 = P.gamma / P.g_E * (1 + P.s * abs2_E0) + P.N0;

    history = @(t) [abs_E0 * cos(P.W * t + init_phase);
                    abs_E0 * sin(P.W * t + init_phase);
                    steady_N0 * ones(P.M,1)];

    options = ddeset('MaxStep', max_step, 'RelTol', rel_tol, 'AbsTol', abs_tol);
    sol = dde23(@(t,y,y_tau) lg_system(t, y, y_tau, P), P.tau_const, ...
                history, [0, max_t], options);
end

function dydt = lg_system(~, y, y_tau, params)
    % LK right-hand side, identical to lg_system in lk_dde23_noise_specified.m
    M = params.M;
    E         = y(1:M)      + 1i * y(M+1:2*M);
    E_delayed = y_tau(1:M)  + 1i * y_tau(M+1:2*M);
    N         = y(2*M+1:end);

    interaction = params.coupling_matrix * E_delayed;

    gain_E = params.g_E .* (N - params.N0) ./ (1 + params.s .* abs(E).^2);
    gain_N = params.g_N .* (N - params.N0) ./ (1 + params.s .* abs(E).^2);

    dEdt = (1 + 1i .* params.alpha) .* 0.5 .* (gain_E - params.gamma) .* E + ...
           1i * params.sigma .* params.W .* E + interaction;
    dNdt = params.j0 - params.gamma_n .* N - gain_N .* abs(E).^2;

    dydt = [real(dEdt); imag(dEdt); dNdt];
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

function [Delta, R] = pair_mean_diff(E, M)
    % Equal-time circular-mean phase-difference matrix over ALL pairs:
    %   Delta(p,q) = angle( <e^{i(varphi_q(t)-varphi_p(t))}>_t )
    %   R(p,q)     = |<e^{i(varphi_q-varphi_p)}>_t|  (pairwise lock quality)
    % Uses phase-only fields, so amplitudes do not weight the mean. The
    % Gram matrix G = U*U'/T is Hermitian, hence Delta is exactly
    % antisymmetric (up to the branch point at pi).
    U = E ./ abs(E);                       % e^{i varphi_p(t)}, M x T
    G = (U * U') / size(U, 2);             % G(p,q) = <e^{i(varphi_p-varphi_q)}>
    Delta = angle(G.');                    % Delta(p,q) = angle(G(q,p))
    R     = abs(G);
    Delta(1:M+1:end) = 0;
end

function D = link_diff_traces(Om, li, lj, t, t_lock)
    % varphi_j(t) - varphi_i(t) = Omega_j(t) - Omega_i(t) (wbar*t cancels).
    % Each trace is shifted by its own multiple of 2*pi (fixed from the
    % locked-window mean) so locked values land in (-pi, pi].
    D = Om(lj,:) - Om(li,:);
    m = mean(D(:, t >= t_lock), 2);
    D = D - 2*pi*round(m/(2*pi));
end
