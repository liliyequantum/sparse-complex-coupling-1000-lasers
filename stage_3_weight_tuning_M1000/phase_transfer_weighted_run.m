%% phase_transfer_weighted_run.m
% Data-generation half of the WEIGHTED phase-transfer experiment (plotting
% lives in phase_transfer_weighted_plot.m). Same protocol as
% ../stage_4_phase_transfer/phase_transfer_run.m, but on the weight-tuned
% coupling matrix of the M = 1000 budget scan (Fig. 2(c)) at rho = 0.7,
% and integrated to 400 ns so the transferred run is deep in the
% frequency-locked regime (panel (c) shows the 350-400 ns window).
%
%   run 1  weighted real K (theta = 0), weights = best_of_run.w of the
%          weight GA (physical couplings, kappa already folded in).
%          Measure the link mismatches delta_pq = varphi_q(t)-varphi_p(t)
%          (equal-time circular mean over the locked window), then solve
%          the graph-Laplacian least squares L psi = b on the link support
%          for the per-laser phases psi_p.
%          The measured psi serve only as a diagnostic here: the DEPLOYED
%          phases are PREDICTED from the detunings (SI Sec. S7-D),
%              sqrt(1+alpha^2) cos(beta) (L psi)_p = s_p,
%              L = diag(k_in) - K (weighted Laplacian), k_in = sum_q K_pq,
%              beta = wbar*tau + arctan(alpha),
%          level 'lead': s_p = Delta_p - mean(Delta) (detunings + K only),
%          level 'full': s_p = Delta_p - wbar - sqrt(1+alpha^2) k_in sin(beta).
%   run 2  psi-difference transfer with the predicted phases, applied
%          DIRECTLY IN THE COUPLING MATRIX: Kc(p,q) = K(p,q) e^{i(psi_q - psi_p)}
%          (p = receiving laser / row, q = neighbor / column). The initial
%          history is rotated by e^{-i psi_p} (initial condition only, no
%          output-phase correction; <S> is computed on the raw fields).
%
% Saved for the plot script (./phase_transfer_weighted_results/):
%   w_link, link_r, link_c         tuned weights on the undirected links
%   t_show, dvphi_wt, dvphi_cplx   link traces varphi_q(t)-varphi_p(t)
%   cosOm_wt, cosOm_cplx           cos(Omega_p(t)), all M lasers, [0,400] ns
%   psi, lp, lq, pick, dm1, ...    phases, link lists, mismatch statistics
%
% NOTE: complex Kc must be passed with BOTH triangles stored (never strict
% upper triangle: that branch of the integrator rebuilds the lower triangle
% as a transpose without conjugation -- complex symmetric, not Hermitian).
%
% Uses (read-only): ../lk_dde23_sparse_phase_opt.m, ../freq_disorders/,
%                   ./data_piga_weighted_M1000/
clear; close all;
addpath('../');

%% ---------------- configuration ----------------
M         = 1000;
num_rng_w = 701;      % frequency-disorder realization index
kappa     = 1;        % binary-stage coupling of the parent optimum
bfrac     = 0.7;      % rho = K_tot/K_0, budget fraction of the weight GA
std_w     = 14;
tau       = 3;        % ns, must match lk_dde23_sparse_phase_opt
max_t     = 400;      % ns, long horizon: locked well before the shown window
n_show    = 150;      % number of links traced (diagnostics)
t_lock    = 350;      % ns, start of the locked analysis window
alpha_lk  = 5;        % linewidth enhancement factor (must match lk_run)
pred_level = 'lead';  % deployed psi: 'lead' (detunings + K only) or 'full'

outdir = './phase_transfer_weighted_results';
if ~exist(outdir,'dir'); mkdir(outdir); end

%% ---------------- load disorder + weight-tuned matrix ----------------
data = load(['../freq_disorders/M_',num2str(M),'/freq_disorder_M_',num2str(M),...
    '_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);
W = data.sorted_W;

ga_dir = './data_piga_weighted_M1000';
ga_base = sprintf('piga_weighted_M_%d_rngw_%d_kappa_%g_bfrac_%g', ...
    M, num_rng_w, kappa, bfrac);
ga_file = fullfile(ga_dir, [ga_base '_final.mat']);
if exist(ga_file,'file') ~= 2
    ga_file = fullfile(ga_dir, [ga_base '_ckpt.mat']);
end
% Fig. 3 of the paper was computed from the rho = 0.7 optimum after 1550
% generations (GA <S> = 0.9126), kept as <ga_base>_ckpt_gen1550.mat. The
% weight GA was continued afterwards to 2000 generations (_final, <S> =
% 0.9204, the point of Fig. 2(c)). Set use_paper_ckpt = false to use it.
use_paper_ckpt = true;
paper_file = fullfile(ga_dir, [ga_base '_ckpt_gen1550.mat']);
if use_paper_ckpt && exist(paper_file,'file') == 2, ga_file = paper_file; end
D = load(ga_file, 'best_of_run', 'link_r', 'link_c', 'binary_best_S', 'budget');
w_link = D.best_of_run.w(:);            % physical couplings (no kappa factor)
link_r = D.link_r(:);  link_c = D.link_c(:);
assert(all(link_r < link_c), 'link list expected strictly upper triangular');
best_S_ga = D.best_of_run.val;

Kw = sparse(link_r, link_c, w_link, M, M);
Kw = Kw + Kw.';                          % full symmetric weighted matrix
links = logical(Kw ~= 0);
[lq, lp] = find(links.');                % directed link list grouped by lp
fprintf(['Loaded %s\nM=%d, rho=%g: %d links, sum w = %.4f (budget %.4f), ' ...
    'GA-recorded <S> = %.4f (binary parent %.4f)\n'], ga_file, M, bfrac, ...
    numel(w_link), sum(w_link), D.budget, best_S_ga, D.binary_best_S);

% evaluation grids
t_fine = linspace(t_lock, max_t, 50000);  % locked window, fine (delta stats)
t_show = linspace(0, max_t, 20001);       % full horizon, coarse (figures)

% fixed subset of undirected links traced (diagnostics)
iu_all = find(lp < lq);
rng(7);
pick = sort(iu_all(randperm(numel(iu_all), min(n_show, numel(iu_all)))));

%% ---------------- run 1: weighted real K ----------------
fprintf('Run 1: LK evolution with weighted real K, %g ns ...\n', max_t); tic
sol = lk_run(W, Kw, max_t);
toc
E1 = eval_fields(sol, t_fine, M);
S1 = abs(sum(E1,1)).^2 ./ sum(abs(E1).^2,1) ./ M;
aveS1 = mean(S1);
lock1 = lock_check(E1, S1, t_fine, 'run 1 (weighted real K)');
[dm1, wbar1] = delta_stats_links(E1, t_fine, lp, lq);
r1 = mean(abs(E1),2);  Smax1 = sum(r1)^2/(M*sum(r1.^2));   % amplitude ceiling
phibar_wt = laser_mean_phase(E1, t_fine);   % locked mean phase per laser
clear E1

Es = eval_fields(sol, t_show, M);  clear sol
cosOm_wt = single(real(Es)./abs(Es));            % cos(Omega_p(t))
Om = unwrap(angle(Es), [], 2);  clear Es
dvphi_wt = link_diff_traces(Om, lp(pick), lq(pick), t_show, t_lock);
clear Om

% Equal-time deltas are antisymmetric by construction (delta_qp = -delta_pq
% exactly); the symmetrization below is kept as a numerical safeguard only:
Dm  = sparse(lp, lq, dm1, M, M);
asym = max(abs(nonzeros(Dm + Dm.')));
Dm  = (Dm - Dm.')/2;
dm1 = full(Dm(sub2ind([M M], lp, lq)));  dm1 = dm1(:);
fprintf('antisymmetry defect max|d_pq + d_qp| = %.2e rad (removed)\n', full(asym));

%% ---------------- measured phases (diagnostic): solve L psi = b ----------------
% Unweighted least squares on the link support, as in the binary Stage-4
% run (the loop residuals are tiny, so weighting by K_pq changes nothing).
% These MEASURED phases are only a reference to grade the prediction below.
deg = accumarray(lp, 1, [M 1]);
L   = spdiags(deg, 0, M, M) - double(links);   % graph Laplacian, L = D - A
b   = -accumarray(lp, dm1, [M 1]);             % b_p = -sum_{q in N(p)} delta_pq
psi_meas = zeros(M,1);
psi_meas(2:end) = L(2:end,2:end) \ b(2:end);   % pin psi(1) = 0 (connected graph)
psi_meas = psi_meas - mean(psi_meas);

dpsi_meas = psi_meas(lq) - psi_meas(lp);  % measured theta_pq on every directed link
eps_link = dm1 - dpsi_meas;               % loop residual on each link
res_rms  = sqrt(mean(eps_link.^2));
frac     = 1 - sum(eps_link.^2)/sum(dm1.^2);
fprintf('measured psi fit: %.6f%% of |delta|^2 explained by psi_q - psi_p, rms residual %.2e rad\n', ...
    100*frac, res_rms);

%% ---------------- predicted phases from the detunings (SI Sec. S7-D) ----------------
% sqrt(1+alpha^2) cos(beta) (L psi)_p = s_p on the WEIGHTED Laplacian
% L = diag(k_in) - K, beta = wbar*tau + arctan(alpha); as predicted_phase_run.m.
phi_lk = atan(alpha_lk);
kin  = full(sum(Kw, 2));
Lw   = spdiags(kin, 0, M, M) - Kw;
beta = wbar1*tau + phi_lk;
fprintf('prediction: wbar = %.4f rad/ns, beta = %.4f rad (wrapped %.4f)\n', ...
    wbar1, beta, angle(exp(1i*beta)));

src.lead = W(:) - mean(W);                                   % detunings + K only
src.full = W(:) - wbar1 - sqrt(1+alpha_lk^2)*kin*sin(beta);  % + locked frequency
lev = {'lead','full'};
for il = 1:2
    s = src.(lev{il});  s = s - mean(s);
    pp = zeros(M,1);  pp(2:end) = Lw(2:end,2:end) \ s(2:end);
    pp = pp / (sqrt(1+alpha_lk^2)*cos(beta));  pp = pp - mean(pp);
    cc = corrcoef(pp, psi_meas);
    fprintf('  level %-4s: corr(pred, meas) = %.4f, rel rms err = %.3f, 1-Var(psi-pred) = %.4f\n', ...
        lev{il}, cc(1,2), norm(pp - psi_meas)/norm(psi_meas), 1 - var(psi_meas - pp));
    pred.(lev{il}) = pp;
    corr_pred.(lev{il}) = cc(1,2);
end
psi = pred.(pred_level);                  % DEPLOYED phases: predicted from detunings
dpsi = psi(lq) - psi(lp);                 % deployed theta_pq on every directed link

%% ---------------- run 2: predicted theta_pq in the coupling matrix ----------------
Kc = Kw .* exp(1i*full(sparse(lp, lq, dpsi, M, M)));   % Hermitian, both triangles
fprintf('Run 2: K.*exp(i(psi_q-psi_p)), psi PREDICTED (%s), init rotated by e^{-i psi_p}, %g ns ...\n', ...
    pred_level, max_t); tic
sol = lk_run(W, Kc, max_t, -psi);
toc
E3 = eval_fields(sol, t_fine, M);
S3 = abs(sum(E3,1)).^2 ./ sum(abs(E3).^2,1) ./ M;
aveS3 = mean(S3);
lock3 = lock_check(E3, S3, t_fine, 'run 2 (predicted coupling phases)');
phibar_cplx = laser_mean_phase(E3, t_fine);
clear E3

Es = eval_fields(sol, t_show, M);  clear sol
cosOm_cplx = single(real(Es)./abs(Es));
Om = unwrap(angle(Es), [], 2);  clear Es
dvphi_cplx = link_diff_traces(Om, lp(pick), lq(pick), t_show, t_lock);
clear Om

%% ---------------- summary + save ----------------
fprintf('\n================= SUMMARY =================\n');
fprintf('M = %d, rngw = %d, rho = %g, locked window [%g,%g] ns\n', ...
    M, num_rng_w, bfrac, t_fine(1), t_fine(end));
fprintf('<S> weighted K                     : %.4f   (ceiling %.4f, GA %.4f)\n', ...
    aveS1, Smax1, best_S_ga);
fprintf('<S> K.*e^{i(psi_q-psi_p)} PREDICTED: %.4f   (psi level ''%s'', corr with measured %.4f)\n', ...
    aveS3, pred_level, corr_pred.(pred_level));
fprintf('rms delta on links (weighted run)  : %.4f rad, rms eps (measured fit) = %.2e rad\n', ...
    sqrt(mean(dm1.^2)), res_rms);
fprintf('wbar (weighted run)                : %.4f rad/ns\n', wbar1);
fprintf('lock (run 1): freq spread max %.2e rad/ns [%s]; (run 2): max %.2e rad/ns [%s]\n', ...
    lock1.dw_max, ternary(lock1.locked,'LOCKED','NOT LOCKED'), ...
    lock3.dw_max, ternary(lock3.locked,'LOCKED','NOT LOCKED'));
fprintf('===========================================\n');

save(fullfile(outdir, sprintf('phase_transfer_weighted_M%d_rng%d_bfrac_%g.mat', ...
    M, num_rng_w, bfrac)), ...
    'M','num_rng_w','kappa','bfrac','std_w','tau','max_t','t_lock','best_S_ga', ...
    'w_link','link_r','link_c', ...
    'psi','pred_level','pred','corr_pred','beta','psi_meas','dpsi_meas', ...
    'lock1','lock3', ...
    'lp','lq','pick','dm1','dpsi','eps_link','res_rms','frac','wbar1', ...
    't_fine','S1','S3','aveS1','aveS3','Smax1','phibar_wt','phibar_cplx', ...
    't_show','dvphi_wt','dvphi_cplx','cosOm_wt','cosOm_cplx', '-v7.3');
fprintf('Data written to %s\n', outdir);

%% ================= local functions =================

function sol = lk_run(W, adjMatrix, max_t, init_phase)
    % LK integration (wrapper around lk_dde23_sparse_phase_opt); same
    % parameter set as time_evolution_sparse.m. Optional init_phase (rad)
    % rotates the whole initial history of laser p by exp(i*init_phase(p)).
    max_step = 1e-2;                 % for dde23

    params.detuning = W;
    params.M = length(W);
    params.coupling_matrix = adjMatrix;
    params.max_t = max_t;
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
    if nargin > 3 && ~isempty(init_phase)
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

function lock = lock_check(E, S, t, name)
    % Frequency-locking check over the analysis window: per-laser locked
    % frequency = least-squares slope of the unwrapped phase; locked means
    % all slopes agree with the common wbar (spread << detuning spread),
    % and S(t) is stationary (first vs second half of the window).
    Omega = unwrap(angle(E), [], 2);
    tc = t - mean(t);
    Oc = Omega - mean(Omega, 2);
    slopes = (Oc * tc.') / (tc * tc.');
    lock.wbar   = mean(slopes);
    dw          = slopes - lock.wbar;
    lock.dw_rms = sqrt(mean(dw.^2));
    lock.dw_max = max(abs(dw));
    h1 = t < mean(t);
    lock.S_half = [mean(S(h1)), mean(S(~h1))];
    lock.locked = lock.dw_max < 1e-2;    % rad/ns, vs detuning spread ~14
    fprintf(['%s lock check [%g,%g] ns: wbar = %.4f rad/ns, per-laser freq ' ...
        'spread rms = %.2e, max = %.2e rad/ns; <S> halves = %.4f / %.4f -> %s\n'], ...
        name, t(1), t(end), lock.wbar, lock.dw_rms, lock.dw_max, ...
        lock.S_half(1), lock.S_half(2), ternary(lock.locked, 'LOCKED', 'NOT LOCKED'));
    if ~lock.locked
        warning('%s: NOT frequency locked in [%g,%g] ns (max freq spread %.2e rad/ns)', ...
            name, t(1), t(end), lock.dw_max);
    end
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end

function D = link_diff_traces(Om, li, lj, t, t_lock)
    % varphi_j(t) - varphi_i(t) = Omega_j(t) - Omega_i(t) (wbar*t cancels).
    % Each trace is shifted by its own multiple of 2*pi (fixed from the
    % locked-window mean) so locked values land in (-pi, pi].
    D = Om(lj,:) - Om(li,:);
    m = mean(D(:, t >= t_lock), 2);
    D = D - 2*pi*round(m/(2*pi));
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
