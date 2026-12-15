function flip_coupling_matrix(M, rngw, cores, num_sample)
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
    % The link flips change the topology, so the tailored phases are carried
    % by the per-laser potentials psi: every link (p,q) of the flipped
    % matrix, including the newly added ones, gets
    %     Kc(p,q) = e^{i(psi_q - psi_p)}
    % which reduces to the saved dpsi on the surviving original links.
    PT = load(['../../stage_4_phase_transfer/phase_transfer_results/phase_transfer_run_M',num2str(M), ...
               '_rng',num2str(rngw),'.mat'], 'psi','aveS1','aveS3');
    psi = PT.psi(:);

    frac_array = [0.01,0.03,0.05,0.1,0.15,0.2];
    % num_sample = 10;
    num_frac = length(frac_array);
    rng('shuffle');

    useSparse = (M > 64);
    if useSparse
        adjMatrix_star = triu(sparse(double(adjMatrix_star)),1);
    else
        adjMatrix_star = double(adjMatrix_star ~= 0);
        if nnz(tril(adjMatrix_star,-1)) == 0
            adjMatrix_star = adjMatrix_star + adjMatrix_star.'; % full symmetric, as flip_random_sparse expects
        end
    end

    ave_S_sample = zeros(num_sample,num_frac);
    std_S_sample = zeros(num_sample,num_frac);
    seed = 0;
    tic
    for fidx = 1:num_frac
        frac = frac_array(fidx);
        for i = 1:num_sample
            seed = seed + 1;
            [adjFlip, ~, ~] = flip_random_sparse(adjMatrix_star, frac, seed, useSparse);
            if useSparse
                adjFlip = adjFlip + adjFlip.';   % strict upper -> full symmetric
            end
            % tailored phases on the flipped topology; both triangles stored
            % explicitly so the matrix is Hermitian (the usetriu branch of
            % the integrators does not conjugate the lower triangle)
            [ii, jj] = find(adjFlip);
            adjMatrix = sparse(ii, jj, exp(1i*(psi(jj)-psi(ii))), M, M);
            % init_logic = 1: S evaluated on the locked half-window
            [~, ~, ~, S] = time_evolution_sparse(detuning, adjMatrix, 1);

            ave_S_sample(i,fidx) = mean(S);
            std_S_sample(i,fidx) = std(S);
        end
        disp(['progress: ',num2str(fidx/num_frac)])
    end
    toc
    mkdir('data_flip_coupling_phase')
    save(['./data_flip_coupling_phase/data_flip_phase_M_',num2str(M),'_rng_',num2str(rngw),'_n_cores',num2str(cores),'.mat'],'-v7.3')

end
