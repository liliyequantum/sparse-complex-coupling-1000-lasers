function exp_sync(coupling_name, adjMatrix_mask, max_K_budget, ...
    M, num_rng_w, std_w, alpha, tau, freq_fit_logic, laser_type)

maxNumCompThreads(1);

data = load(['../freq_disorders/M_',num2str(M),'/freq_disorder_M_',...
        num2str(M),'_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);
detuning = data.sorted_W;
clear data

max_k = max_K_budget * M / sum(sum(adjMatrix_mask));
dk = max_k/200;
kappa_global_array = 0:dk:max_k;   % forward only -- fixed init makes the backward half redundant

init_state_noise_switch = 0;
init_noise_var = 1;
dynamic_noise_switch = 0;
dynamic_noise_var = 1;
method = 'dde23';
S_array = zeros(1,length(kappa_global_array));
% fixed init: every kappa integrates from the SAME initial state (no
% continuation/warm-start across K) -- diode/vcsel always pass
% E_init=N_init=[]=prev_sol (default free-laser history), kuramoto always
% passes theta_init=[] (default initial phases), instead of carrying the
% previous step's end state forward.

if freq_fit_logic == 1
    freq_means = zeros(M,length(kappa_global_array));
    freq_stds = zeros(M,length(kappa_global_array));
end

tic
for i = 1:length(kappa_global_array)
    kappa_global = kappa_global_array(i);
    adjMatrix = kappa_global * adjMatrix_mask;
    
    if strcmpi(laser_type, 'diode')
        [sol, t_sol, ~, ~, ~, ~, ~, S_array(1,i), ~, ~] = ...
        Diode_Lang_Kobayashi_Eq_noise(method, detuning, adjMatrix,...
        init_state_noise_switch, init_noise_var, dynamic_noise_switch, dynamic_noise_var,alpha,tau, [], [], []);
        if freq_fit_logic == 1
            [freq_means(:,i), freq_stds(:,i)] = fitted_freq(sol, t_sol, tau, M);
        end
    elseif strcmpi(laser_type, 'vcsel')
        [sol, t_sol, ~, ~, ~, ~, ~, S_array(1,i), ~, ~] = ...
        Vcsel_Lang_Kobayashi_Eq_noise(method, detuning, adjMatrix,...
        init_state_noise_switch, init_noise_var, dynamic_noise_switch, dynamic_noise_var,alpha,tau, [], [], []);
        if freq_fit_logic == 1
            [freq_means(:,i), freq_stds(:,i)] = fitted_freq(sol, t_sol, tau, M);
        end
    elseif strcmpi(laser_type, 'kuramoto')
    [~, ~, ~, S_array(1,i), ~] = ...
        kuramoto_orderParameter(detuning, adjMatrix, []);
    end
    
    disp(['progress: ',num2str(i/length(kappa_global_array))])

end
toc

data_dir = [char(laser_type),'_data'];
mkdir(data_dir)

if strcmpi(laser_type, 'kuramoto')
        save(['./',data_dir,'/',coupling_name,'_scan_M_',num2str(M),...
            '_rng_w_', num2str(num_rng_w), '_std_w_', num2str(std_w),...
            '_maxKbudget_',num2str(max_K_budget),'.mat'],...
            "kappa_global_array", "adjMatrix_mask", "M", "S_array",'-v7.3')
else
    if freq_fit_logic == 1
       
             save(['./',data_dir,'/',coupling_name,'_scan_M_',num2str(M),...
                '_alpha_',num2str(alpha),'_tau_',num2str(tau), ...
                '_rng_w_', num2str(num_rng_w), '_std_w_', num2str(std_w),...
                '_maxKbudget_',num2str(max_K_budget),'_freqs.mat'],...
                "kappa_global_array", "adjMatrix_mask", "M", "S_array","freq_means","freq_stds",'-v7.3')
    else
        save(['./',data_dir,'/',coupling_name,'_scan_M_',num2str(M),...
            '_alpha_',num2str(alpha),'_tau_',num2str(tau), ...
            '_rng_w_', num2str(num_rng_w), '_std_w_', num2str(std_w),...
            '_maxKbudget_',num2str(max_K_budget),'.mat'],...
            "kappa_global_array", "adjMatrix_mask", "M", "S_array",'-v7.3')
    
    end

end

end