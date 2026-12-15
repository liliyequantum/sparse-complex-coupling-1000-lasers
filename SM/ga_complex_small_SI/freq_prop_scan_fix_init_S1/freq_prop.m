function freq_prop(M, alpha, tau, max_K_budget, freq_fit_logic, laser_type, num_rng_w, std_w)
    maxNumCompThreads(1);
    addpath("../")
    
    % M = 24;
    % alpha = 5;
    % tau = 3;
    
    % num_rng_w = 1;
    % std_w = 14;
    coupling_name = 'freq_prop';
   
    
    data = load(['../freq_disorders/M_',num2str(M),'/freq_disorder_M_',...
            num2str(M),'_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);
    detuning = data.sorted_W;
    clear data
    
    adjMatrix_mask = abs(detuning - detuning');
    
    exp_sync(coupling_name, adjMatrix_mask, max_K_budget, ...
        M, num_rng_w, std_w, alpha, tau, freq_fit_logic, laser_type)

end