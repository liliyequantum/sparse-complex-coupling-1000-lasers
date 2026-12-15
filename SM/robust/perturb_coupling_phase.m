function perturb_coupling_phase(M, rngw, cores, num_sample)
% Robustness of the TAILORED COUPLING PHASE against phase perturbations.
%
% The tailored coupling from stage_4_phase_transfer is
%     Kc(p,q) = K(p,q) e^{i theta_pq},  theta_pq = psi_q - psi_p,
% with psi, the directed link list (lp,lq) and the link phases dpsi loaded
% from ../../stage_4_phase_transfer/phase_transfer_results/. Here every
% undirected link phase is perturbed independently,
%     theta_pq -> theta_pq + xi_pq,  xi_pq ~ N(0, sigma_perb^2),  p < q,
%     xi_qp = -xi_pq                 (keeps Kc Hermitian),
% and the LK system is integrated with the designed initial-history
% rotation e^{-i psi_p} (as in phase_transfer_run.m, run 2).
%
% Perturbation-degree indicator (dimensionless):
%     eta = sigma_xi / sigma_theta = sigma_perb / std(theta_pq, p<q)
% i.e. the perturbation standard deviation in units of the standard
% deviation of the tailored coupling phases themselves;
% sigma_perb = eta * std_theta. eta = 1 would mean the injected phase noise
% is as broad as the tailored phase pattern it is corrupting.
%
% Saved (./data_perb_phase/): ave_S_sample/std_S_sample (num_sample x
% num_eta), eta_array, sigma_perb_array, std_theta, the unperturbed
% baseline aveS0/stdS0, and the reference <S> values of the phase-transfer
% run (aveS1 binary, aveS3 tailored, Smax1 amplitude ceiling).

    maxNumCompThreads(1);
    addpath('../../'); % lk_dde23_sparse_phase_opt.m (supports init_phase)

    std_w = 14;
    F = load(['../../freq_disorders/M_',num2str(M),'/freq_disorder_M_',num2str(M), ...
              '_num_rng_w_',num2str(rngw),'_std_w_',num2str(std_w),'.mat']);
    detuning = F.sorted_W;
    clear F

    data = load(['../../stage_3_piga_sparse/data_piga/piga_sparse_M_',num2str(M),'_rng_',num2str(rngw),'_n_cores',num2str(cores),'.mat']);
    adjMatrix_star = data.best_of_run.adj;
    S_best = data.best_of_run.val;

    K = double(adjMatrix_star ~= 0);
    if nnz(tril(K,-1)) == 0; K = K + K.'; end   % strict upper -> full symmetric
    K = sparse(K);

    % ---- tailored phases from the phase-transfer run ----
    PT = load(['../../stage_4_phase_transfer/phase_transfer_results/phase_transfer_run_M',num2str(M), ...
               '_rng',num2str(rngw),'.mat'], 'psi','lp','lq','dpsi','aveS1','aveS3','Smax1','res_rms');
    psi = PT.psi(:);
    assert(nnz(spones(sparse(PT.lp, PT.lq, 1, M, M)) - spones(K)) == 0, ...
        'phase-transfer link list does not match the GA coupling matrix');

    iu  = find(PT.lp < PT.lq);          % one entry per undirected link
    lpu = PT.lp(iu);
    lqu = PT.lq(iu);
    theta_u = PT.dpsi(iu);              % tailored phase theta_pq, p < q
    nLu = numel(iu);

    % ---- perturbation degree ----
    std_theta = std(theta_u);           % std of the tailored coupling phase
    eta_array = [0.01, 0.03, 0.05, 0.1, 0.15, 0.2];   % sigma(xi)/sigma(theta)
    sigma_perb_array = eta_array * std_theta;         % rad
    num_eta = length(eta_array);
    fprintf('M = %d, rng = %d: %d links, std(theta) = %.4f rad\n', ...
        M, rngw, nLu, std_theta);

    rng('shuffle');
    xi = randn(nLu, num_sample, num_eta);
    for eidx = 1:num_eta
        xi(:,:,eidx) = sigma_perb_array(eidx) * xi(:,:,eidx);
    end

    % ---- baseline: unperturbed tailored coupling (eta = 0) ----
    tic
    S = run_S(detuning, build_Kc(lpu, lqu, theta_u, M), -psi, M);
    aveS0 = mean(S);
    stdS0 = std(S);
    fprintf('baseline tailored coupling: <S> = %.4f (phase-transfer run: %.4f, binary: %.4f)\n', ...
        aveS0, PT.aveS3, PT.aveS1);

    ave_S_sample = zeros(num_sample,num_eta);
    std_S_sample = zeros(num_sample,num_eta);
    for eidx = 1:num_eta
        for i = 1:num_sample
            theta_perb = theta_u + xi(:,i,eidx);
            S = run_S(detuning, build_Kc(lpu, lqu, theta_perb, M), -psi, M);

            ave_S_sample(i,eidx) = mean(S);
            std_S_sample(i,eidx) = std(S);
        end
        disp(['progress: ',num2str(eidx/num_eta)])
    end
    toc
    aveS1_ref = PT.aveS1;   % binary-K reference
    aveS3_ref = PT.aveS3;   % unperturbed tailored-coupling reference
    Smax1_ref = PT.Smax1;   % amplitude ceiling
    if ~exist('data_perb_phase','dir'); mkdir('data_perb_phase'); end
    save(['./data_perb_phase/data_perb_phase_M_',num2str(M),'_rng_',num2str(rngw),'_n_cores',num2str(cores),'.mat'],'-v7.3')

end

function Kc = build_Kc(lpu, lqu, theta_u, M)
    % Full Hermitian complex coupling with BOTH triangles stored explicitly
    % (never strict upper: the usetriu branch of the integrator rebuilds the
    % lower triangle as a transpose without conjugation).
    Kc = sparse([lpu; lqu], [lqu; lpu], [exp(1i*theta_u); exp(-1i*theta_u)], M, M);
end

function S = run_S(detuning, Kc, init_phase, M)
    % LK integration via lk_dde23_sparse_phase_opt (same parameter set as
    % time_evolution_sparse.m, plus the initial-history rotation
    % e^{i init_phase(p)}), then S(t) on the locked half-window [50,100] ns.
    max_step = 1e-2;                 % for dde23

    params.detuning = detuning;
    params.M = M;
    params.coupling_matrix = Kc;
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
    params.usetriu = nnz(tril(Kc,-1)) == 0;   % false here: both triangles stored
    params.init_phase = init_phase;

    sol = lk_dde23_sparse_phase_opt(max_step, params, init_state_noise_switch);

    max_t = sol.x(end);
    t_eval = linspace(max_t/2, max_t, 50000);
    S = zeros(1, numel(t_eval));
    blk = 10000;                     % deval in blocks to bound peak memory
    for a = 1:blk:numel(t_eval)
        b = min(a+blk-1, numel(t_eval));
        Y = deval(sol, t_eval(a:b));
        E = Y(1:M,:) + 1i*Y(M+1:2*M,:);
        S(a:b) = abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M;
    end
end
