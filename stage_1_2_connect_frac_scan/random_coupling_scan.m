function random_coupling_scan(M,num_rng_w,chi_start,chi_step,chi_end)
% totally random coupling benchmark
    maxNumCompThreads(1);
    addpath('../')
    useSparse = (M > 64);
    num_repeat = 100;
    % M = 24;
    % num_rng_w = 1;
    % chi_start = 0.2;
    % chi_step = 0.1;
    % chi_end = 0.3;
    
    std_w = 14;
    data = load(['../freq_disorders/M_',num2str(M),'/freq_disorder_M_',...
                num2str(M),'_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);
    detuning = data.sorted_W;

    chis = chi_start:chi_step:chi_end;  % or 0.05:0.05:0.95
    [A_list, chi_real_array] = random_coupling(M, num_rng_w, chis, num_repeat);

    S_array = zeros(length(chis),num_repeat);
    tic
    for chi_idx = 1:length(chis)
        for repeat_idx = 1:num_repeat
            if useSparse
                adjMatrix = triu(sparse(double(A_list{chi_idx, repeat_idx})),1);
            else
                adjMatrix = double(A_list{chi_idx, repeat_idx});
            end

            ave_S = calculateSpatialCoherence_sparse(detuning, adjMatrix);
            S_array(chi_idx, repeat_idx) = ave_S;
        end
        disp(['progress: ',num2str(chi_idx/length(chis))])
    end
    toc
    
    output_path = './data_random_coupling_scan/';
    if ~exist(output_path, 'dir')
        mkdir(output_path);
    end
    fname = sprintf('random_coupling_scan_M_%d_rngw_%d.mat', M,num_rng_w);
    save(fullfile(output_path, fname),'chis','chi_real_array','S_array','-v7.3')

end

