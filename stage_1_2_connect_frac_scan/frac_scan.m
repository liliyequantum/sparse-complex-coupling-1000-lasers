function frac_scan(M,rngw,chi_shift_idx,frac)
    % clear;
    maxNumCompThreads(1);
    addpath("../")
    useSparse = (M > 64);
    output_path = './data_frac_scan/';
    mkdir(output_path);

    % Construct a consistent filename base
    file_name = sprintf('frac_scan_M_%d_frac_%.4f_rngw_%d_chi_shift_idx_%d.mat', ...
                        M, frac, rngw, chi_shift_idx);
    full_save_path = fullfile(output_path, file_name);

    num_repeat = 1000;
    data = load(['./data_connect_scan/connect_scan_M_',num2str(M),...
        '_rngw_',num2str(rngw),'.mat']);
    [~, idx] = max(data.S_array);
    adjMatrix_star = data.A_list{int32(idx*0.5)+int32(chi_shift_idx)};
    clear data
    
    std_w = 14;
    data = load(['../freq_disorders/M_',num2str(M),'/freq_disorder_M_',...
            num2str(M),'_num_rng_w_',num2str(rngw),'_std_w_',num2str(std_w),'.mat']);
    detuning = data.sorted_W;
    clear data
    
    S_array = zeros(1,num_repeat);
    tic
    for j = 1:num_repeat
        if useSparse
            adjMatrix_star = triu(sparse(double(adjMatrix_star)),1);
        else
            adjMatrix_star = double(adjMatrix_star);
        end
        [adjMatrix, ~, ~] = flip_random_sparse(adjMatrix_star, frac, j, useSparse);
  
        S_array(1,j) = calculateSpatialCoherence_sparse(detuning, adjMatrix);

        if mod(j, 10) == 0
            fprintf('Progress: %.1f%% (M=%d, frac=%.2f)\n', (j/num_repeat)*100, M, frac);
        end
        if mod(j, 100) == 0
             save(full_save_path, "S_array");
        end 
    end
    toc
    save(full_save_path, "S_array");
    fprintf('Saved final data to: %s\n', full_save_path);
end
