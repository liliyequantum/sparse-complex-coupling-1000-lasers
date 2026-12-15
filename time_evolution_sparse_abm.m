function [t, E, N, S] = time_evolution_sparse_abm(detuning, adjMatrix, ...
   init_state_noise_switch, dynamic_noise_switch, init_noise_var, dynamic_noise_var)

    %%% method = 'abm4milshtein';%%%%%%%%%
    h_abm = 1e-3;% for abm4milshtein

    params.detuning = detuning;
    params.M = length(params.detuning);
    params.coupling_matrix = adjMatrix;
    % init_state_noise_switch = 0;
    % init_noise_var = 1;
    % dynamic_noise_switch = 0;
    % dynamic_noise_var = 1;

    N_bar = 1;%2e8;
    I_bar = 1;%5.5e5;
    tau = 3; % 3 ns for diode; 1 ns for vcsel
    % rescale diode parameters
    params.freq_ref = 2*pi/tau; % tau 
    params.tau_const = tau;%1; % time delay, ns
    params.alpha = 5;% linewidth enhancement factor
    params.N0 = 1.5e8/N_bar; %  number of carriers at transparency
    params.s = 2e-7*I_bar; % gain saturation coefficient
    params.g = 1.5e-5; % gain coefficient, ns^-1 with efficiency \eta_i = 90%
    params.g_E = params.g*N_bar;
    params.g_N = params.g*I_bar;
    params.gamma = 500;%500; % cavity loss, ns^-1
    params.gamma_n = 0.5;%0.5; % carrier loss, ns^-1
    params.gamma_n_noise = params.gamma_n/N_bar;
    params.j0 = 1/N_bar * 4 * params.gamma_n * (params.N0 * N_bar + params.gamma / params.g); % pump current, ns^-1
    params.Rsp = dynamic_noise_var/I_bar; % GHz  spontaneous emission noise radius
    params.sigma_init = init_noise_var;
    params.usetriu = nnz(tril(adjMatrix,-1))==0;

    [t, E, N] = lk_abm4milshtein_sparse(params, h_abm,...
    init_state_noise_switch, dynamic_noise_switch);

    t = t(round(end/2):end);
    E = E(:,round(end/2):end);
    N = N(:,round(end/2):end);
    M = params.M;
    S = abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M;
    % ave_S = mean(S);
   
end

