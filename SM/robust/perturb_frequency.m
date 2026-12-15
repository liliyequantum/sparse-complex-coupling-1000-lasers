function perturb_frequency(M, rngw, cores, num_sample)
    maxNumCompThreads(1);
    addpath('../../'); % to include two functions, lk_dde23.m, lk_abm4milshtein.m, Diode_Lang_Kobayashi_Eq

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

    sigma_f_perb_array = [0.1, 0.5, 1, 3, 5, 10]; % rand/ns
    % num_sample = 10;
    num_sigma = length(sigma_f_perb_array);
    rng('shuffle');
    w_perb = randn(M,num_sample,num_sigma);
    for sidx = 1:num_sigma
        w_perb(:,:,sidx) = sigma_f_perb_array(sidx) * w_perb(:,:,sidx);
    end

    ave_S_sample = zeros(num_sample,num_sigma);
    std_S_sample = zeros(num_sample,num_sigma);
    tic
    for sidx = 1:num_sigma
        for i = 1:num_sample
            detuning_perb = detuning + w_perb(:,i,sidx);
            % init_logic = 1: S evaluated on the locked half-window
            [~, ~, ~, S] = time_evolution_sparse(detuning_perb, adjMatrix, 1);

            ave_S_sample(i,sidx) = mean(S);
            std_S_sample(i,sidx) = std(S);
        end
        disp(['progress: ',num2str(sidx/num_sigma)])
    end
    toc
    mkdir('data_perbw_phase')
    save(['./data_perbw_phase/data_perbw_phase_M_',num2str(M),'_rng_',num2str(rngw),'_n_cores',num2str(cores),'.mat'],'-v7.3')

end
