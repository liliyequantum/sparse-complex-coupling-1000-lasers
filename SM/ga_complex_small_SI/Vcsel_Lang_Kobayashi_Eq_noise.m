function [sol, t_sol, E_sol, N_sol, Iss, Nss, S, ave_S, E_end, N_end] = ...
    Vcsel_Lang_Kobayashi_Eq_noise(method, detuning, adjMatrix,...
    init_state_noise_switch, init_noise_var, dynamic_noise_switch, dynamic_noise_var,alpha,tau, E_init, N_init, prev_sol)
 % clear;clc;
    maxNumCompThreads(1);
    if nargin < 12, prev_sol = []; end
    % prev_sol (optional, 12th arg, dde23 method only): the sol struct
    % returned by a PREVIOUS call, for continuation/hysteresis scans where
    % the history for t in [-tau,0] should be the previous run's own
    % trajectory (via deval) rather than a constant E_init/N_init snapshot
    % or the default free-running history. See lk_dde23_noise_specified.m.
   
    % diode laser parameters
    % rng('shuffle');

    % method = 'dde23';

    params.detuning = detuning;
    params.M = length(params.detuning);
    params.coupling_matrix = adjMatrix;
    
    % initial_state_noise_switch = 0; %with noise: 1, without: 0
    % 'abm4milshtein' for dde when noise_switch = 0; 
    % for time delay stochastic delay differential equation (sdde) when noise_switch = 1
    if strcmp(method, 'dde23')
        max_step = 1e-2; % for dde23
    elseif strcmp(method,  'abm4milshtein')
        h_abm = 0.5e-3; % for abm_noise
        % noise_switch = 0; % for abm4milshtein, with noise: 1, without: 0
    end
    
    N_bar = 1;%2e8;
    I_bar = 1;%5.5e5;
    % tau = 3; % 3 ns for diode; 1 ns for vcsel
    % rescale diode parameters
    params.freq_ref = 2*pi/tau; % tau 
    params.tau_const = tau;%1; % time delay, ns
    params.alpha = alpha;% linewidth enhancement factor
    params.N0 = 2.86e5/N_bar; %  number of carriers at transparency
    params.s = 4e-6*I_bar; % gain saturation coefficient
    params.g = 8.75e-4; % gain coefficient, ns^-1 with efficiency \eta_i = 90%
    params.g_E = params.g*N_bar;
    params.g_N = params.g*I_bar;
    params.gamma = 1/5.4e-3;%500; % cavity loss, ns^-1
    params.gamma_n = 1/0.25;%0.5; % carrier loss, ns^-1
    params.gamma_n_noise = params.gamma_n/N_bar;
    params.j0 = 1/N_bar * 3 * params.gamma_n * (params.N0 * N_bar + params.gamma / params.g); % pump current, ns^-1
    params.Rsp = dynamic_noise_var/I_bar; % GHz  spontaneous emission noise radius
    params.sigma_init = init_noise_var;

    if strcmp(method, 'dde23')
        % dde23
        [sol,  t_cell, E_cell, N_cell, Iss_cell, Nss_cell] = lk_dde23_noise_specified(max_step, ...
            params, init_state_noise_switch, E_init, N_init, prev_sol);
    elseif strcmp(method,  'abm4milshtein')
        % abm
        [t_cell, E_cell, N_cell, Iss_cell, Nss_cell] = lk_abm4milshtein_noise_specified(params, h_abm,...
               init_state_noise_switch, dynamic_noise_switch);
        sol = 1;
    end
    
    t_sol = t_cell{1};
    E_sol = E_cell{1};
    N_sol = N_cell{1};
    Iss = Iss_cell{1};
    Nss = Nss_cell{1};

    S = abs(sum(E_sol,1)).^2./sum(abs(E_sol).^2,1)./params.M;
    index = find(t_sol > round(t_sol(end)/2), 1);
    ave_S = sum(S(index:end))./length(t_sol(index:end));

    E_end = transpose(E_sol(:,end));
    N_end = transpose(N_sol(:,end));


end

