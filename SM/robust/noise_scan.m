function noise_scan(M, rngw, cores, num_sample)
    maxNumCompThreads(1);
    addpath('../../'); % to include two functions, lk_dde23.m, lk_abm4milshtein.m, Diode_Lang_Kobayashi_Eq

    init_state_noise_switch = 0;
    init_noise_var = 0;
    dynamic_noise_switch = 1;
    % dynamic_noise_var = 1;

    % M = 1000;
    % rngw = 702;
    % cores = 32;

    std_w = 14;
    F = load(['../../freq_disorders/M_',num2str(M),'/freq_disorder_M_',num2str(M), ...
              '_num_rng_w_',num2str(rngw),'_std_w_',num2str(std_w),'.mat']);
    detuning = F.sorted_W;
    clear F

    data = load(['../../stage_3_piga_sparse/data_piga/piga_sparse_M_',num2str(M),'_rng_',num2str(rngw),'_n_cores',num2str(cores),'.mat']);
    adjMatrix_star = data.best_of_run.adj;
    S_best = data.best_of_run.val;

    % ---- tailored phase coupling (from stage_4_phase_transfer) ----
    % Kc(p,q) = K(p,q) e^{i(psi_q - psi_p)}, rebuilt from the saved directed
    % link list (lp,lq) and link phases dpsi = psi(lq) - psi(lp). Both
    % triangles are stored explicitly: the usetriu branch of the integrators
    % rebuilds the lower triangle as a transpose WITHOUT conjugation, so
    % strict-upper storage is wrong for complex coupling (with the full
    % Hermitian matrix, usetriu evaluates to false inside the wrapper).
    PT = load(['../../stage_4_phase_transfer/phase_transfer_results/phase_transfer_run_M',num2str(M), ...
               '_rng',num2str(rngw),'.mat'], 'psi','lp','lq','dpsi','aveS1','aveS3');
    adjMatrix = sparse(PT.lp, PT.lq, exp(1i*PT.dpsi), M, M);   % full Hermitian

    K = double(adjMatrix_star ~= 0);
    if nnz(tril(K,-1)) == 0; K = K + K.'; end                  % strict upper -> full symmetric
    assert(nnz(spones(adjMatrix) - spones(sparse(K))) == 0, ...
        'phase-transfer link list does not match the GA coupling matrix');
    clear K

    Rsps = [1, 5, 10, 30, 50, 100];
    % num_sample = 10;
    num_Rsps = length(Rsps);

    ave_S_sample = zeros(num_sample,num_Rsps);
    std_S_sample = zeros(num_sample,num_Rsps);
    tic
    for ridx = 1:num_Rsps
        dynamic_noise_var = Rsps(ridx);
        for i = 1:num_sample
            [~, ~, ~, S] = time_evolution_sparse_abm(detuning, adjMatrix, ...
   init_state_noise_switch, dynamic_noise_switch, init_noise_var, dynamic_noise_var);

            ave_S_sample(i,ridx) = mean(S);
            std_S_sample(i,ridx) = std(S);
        end
        disp(['progress: ',num2str(ridx/num_Rsps)])
    end
    toc
    mkdir('data_noise_phase')
    save(['./data_noise_phase/data_noise_phase_M_',num2str(M),'_rng_',num2str(rngw),'_n_cores',num2str(cores),'.mat'],'-v7.3')

end
