%% phase_transfer_run.m
% Data-generation half of the phase-transfer experiment (plotting lives in
% phase_transfer_plot.m). Two LK integrations on the GA-optimized binary
% coupling matrix:
%
%   run 1  binary K (theta = 0). Measure the link mismatches
%              delta_pq = varphi_q(t) - varphi_p(t)  (equal-time circular
%          mean; phase_transfer_delay_check.m verifies it matches the
%          delayed version varphi_q(t-tau) - varphi_p(t) to < 1e-2 rad),
%          then solve the graph-Laplacian least squares
%              L psi = b,  L = D - A,  b_p = -sum_q delta_pq,
%          for the per-laser phases psi_p.
%   run 2  psi-difference transfer: Kc(p,q) = K(p,q) e^{i(psi_q - psi_p)}
%          (p = receiving laser / row, q = neighbor / column), initial
%          history rotated by e^{-i psi_p}.
%
% Saved for the plot script (./phase_transfer_results/):
%   t_show, dvphi_bin, dvphi_cplx  link traces varphi_q(t)-varphi_p(t)
%   cosOm_bin, cosOm_cplx          cos(Omega_p(t)), all M lasers, [0,100] ns
%   psi, lp, lq, pick, dm1, ...    phases, link lists, mismatch statistics
%
% NOTE: complex Kc must be passed with BOTH triangles stored (never strict
% upper triangle: that branch of the integrator rebuilds the lower triangle
% as a transpose without conjugation -- complex symmetric, not Hermitian).
%
% Uses (read-only): ../lk_dde23_sparse_phase_opt.m, ../freq_disorders/,
%                   ../stage_3_piga_sparse/data_piga/
clear; close all;
addpath('../');

%% ---------------- configuration ----------------
M         = 24;
cores     = 1;       % core count in the piga_sparse filename
std_w     = 14;
num_rng_w = 1;      % frequency-disorder realization index
tau       = 3;        % ns, must match lk_dde23_sparse_phase_opt
n_show    = 150;      % number of links traced in panels (a)/(b)
t_lock    = 50;       % ns, start of the locked analysis window

outdir = './phase_transfer_results';
if ~exist(outdir,'dir'); mkdir(outdir); end

%% ---------------- load disorder + optimized binary matrix ----------------
data = load(['../freq_disorders/M_',num2str(M),'/freq_disorder_M_',num2str(M),...
    '_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);
W = data.sorted_W;

data = load(['../stage_3_piga_sparse/data_piga/piga_sparse_M_',num2str(M),'_rng_',num2str(num_rng_w),...
    '_n_cores',num2str(cores),'.mat']);
best_S_ga = data.best_of_run.val;
K = data.best_of_run.adj;
if nnz(tril(K,-1)) == 0            % stored as strict upper triangular
    K = K + K.';                   % -> full symmetric binary
end
K = sparse(double(K ~= 0));
links = logical(K);
[lq, lp] = find(links.');          % directed link list grouped by lp
fprintf('Loaded M=%d, rng=%d: %d links, GA-recorded <S> = %.4f\n', ...
    M, num_rng_w, nnz(triu(links,1)), best_S_ga);

% evaluation grids
t_fine = linspace(t_lock, 100, 50000);   % locked window, fine (delta stats)
t_show = linspace(0, 100, 5001);         % full horizon, coarse (figures)

% fixed subset of undirected links traced in the figure
iu_all = find(lp < lq);
rng(7);
pick = sort(iu_all(randperm(numel(iu_all), min(n_show, numel(iu_all)))));

%% ---------------- run 1: binary K ----------------
fprintf('Run 1: LK evolution with binary K ...\n'); tic
sol = lk_run(W, K);
toc
E1 = eval_fields(sol, t_fine, M);
S1 = abs(sum(E1,1)).^2 ./ sum(abs(E1).^2,1) ./ M;
aveS1 = mean(S1);
[dm1, wbar1] = delta_stats_links(E1, t_fine, lp, lq);
r1 = mean(abs(E1),2);  Smax1 = sum(r1)^2/(M*sum(r1.^2));   % amplitude ceiling
phibar_bin = laser_mean_phase(E1, t_fine);   % locked mean phase per laser
clear E1

Es = eval_fields(sol, t_show, M);  clear sol
cosOm_bin = single(real(Es)./abs(Es));           % cos(Omega_p(t)), panel (e)
Om = unwrap(angle(Es), [], 2);  clear Es
dvphi_bin = link_diff_traces(Om, lp(pick), lq(pick), t_show, t_lock);
clear Om

% Equal-time deltas are antisymmetric by construction (delta_qp = -delta_pq
% exactly); the symmetrization below is kept as a numerical safeguard only:
Dm  = sparse(lp, lq, dm1, M, M);
asym = max(abs(nonzeros(Dm + Dm.')));
Dm  = (Dm - Dm.')/2;
dm1 = full(Dm(sub2ind([M M], lp, lq)));  dm1 = dm1(:);
fprintf('antisymmetry defect max|d_pq + d_qp| = %.2e rad (removed)\n', full(asym));

%% ---------------- per-laser phases: solve L psi = b ----------------
deg = accumarray(lp, 1, [M 1]);
L   = spdiags(deg, 0, M, M) - K;          % graph Laplacian, L = D - A
b   = -accumarray(lp, dm1, [M 1]);        % b_p = -sum_{q in N(p)} delta_pq
psi = zeros(M,1);
psi(2:end) = L(2:end,2:end) \ b(2:end);   % pin psi(1) = 0 (connected graph)

dpsi = psi(lq) - psi(lp);                 % theta_pq on every directed link
eps_link = dm1 - dpsi;                    % loop residual on each link
res_rms  = sqrt(mean(eps_link.^2));
frac     = 1 - sum(eps_link.^2)/sum(dm1.^2);
fprintf('psi fit: %.6f%% of |delta|^2 explained by psi_q - psi_p, rms residual %.2e rad\n', ...
    100*frac, res_rms);

%% ---------------- run 2: theta_pq = psi_q - psi_p, rotated initial history ----------------
Kc = K .* exp(1i*full(sparse(lp, lq, dpsi, M, M)));   % Hermitian, both triangles
fprintf('Run 2: K.*exp(i(psi_q-psi_p)), init rotated by e^{-i psi_p} ...\n'); tic
sol = lk_run(W, Kc, -psi);
toc
E3 = eval_fields(sol, t_fine, M);
S3 = abs(sum(E3,1)).^2 ./ sum(abs(E3).^2,1) ./ M;
aveS3 = mean(S3);
phibar_cplx = laser_mean_phase(E3, t_fine);
clear E3

Es = eval_fields(sol, t_show, M);  clear sol
cosOm_cplx = single(real(Es)./abs(Es));
Om = unwrap(angle(Es), [], 2);  clear Es
dvphi_cplx = link_diff_traces(Om, lp(pick), lq(pick), t_show, t_lock);
clear Om

%% ---------------- summary + save ----------------
fprintf('\n================= SUMMARY =================\n');
fprintf('M = %d, rng = %d, locked window [%g,%g] ns\n', M, num_rng_w, t_fine(1), t_fine(end));
fprintf('<S> binary K                      : %.4f   (ceiling %.4f)\n', aveS1, Smax1);
fprintf('<S> K.*e^{i(psi_q-psi_p)}, rot init: %.4f\n', aveS3);
fprintf('rms delta on links (binary run)   : %.4f rad, rms eps = %.2e rad\n', ...
    sqrt(mean(dm1.^2)), res_rms);
fprintf('wbar (binary run)                 : %.4f rad/ns\n', wbar1);
fprintf('===========================================\n');

save(fullfile(outdir, sprintf('phase_transfer_run_M%d_rng%d.mat',M,num_rng_w)), ...
    'M','num_rng_w','std_w','tau','t_lock','best_S_ga', ...
    'psi','lp','lq','pick','dm1','dpsi','eps_link','res_rms','frac','wbar1', ...
    't_fine','S1','S3','aveS1','aveS3','Smax1','phibar_bin','phibar_cplx', ...
    't_show','dvphi_bin','dvphi_cplx','cosOm_bin','cosOm_cplx');
fprintf('Data written to %s\n', outdir);

%% ================= local functions =================

function sol = lk_run(W, adjMatrix, init_phase)
    % LK integration (wrapper around lk_dde23_sparse_phase_opt); same
    % parameter set as time_evolution_sparse.m. Optional init_phase (rad)
    % rotates the whole initial history of laser p by exp(i*init_phase(p)).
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
    % [lq,lp] = find(links.')). The delayed variant varphi_j(t-tau) -
    % varphi_i(t) agrees to <1e-2 rad (see phase_transfer_delay_check.m).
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
