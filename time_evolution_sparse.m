function [t_eval, E, N, S] = time_evolution_sparse(detuning, adjMatrix, init_logic)

    %%% method = 'dde23';%%%%%%%%%
    max_step = 1e-2; % for dde23  

    params.detuning = detuning;
    params.M = length(params.detuning);
    params.coupling_matrix = adjMatrix;
    init_state_noise_switch = 0;
    init_noise_var = 1;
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
    % params.Rsp = dynamic_noise_var/I_bar; % GHz  spontaneous emission noise radius
    params.sigma_init = init_noise_var;
    params.usetriu = nnz(tril(adjMatrix,-1))==0;

    sol = lk_dde23_sparse(max_step, params,init_state_noise_switch);

    max_t = sol.x(end);
    if init_logic == 0
        t_eval = linspace(0, max_t, 100000);
    elseif init_logic == 1
        t_eval = linspace(round(max_t/2), max_t, 50000);
    end
    Y = deval(sol, t_eval);                     % (3M) x 300
    
    M = params.M;
    E = Y(1:M,:) + 1i*Y(M+1:2*M,:);
    N = Y(2*M+1:end,:);
    S = abs(sum(E,1)).^2 ./ sum(abs(E).^2,1) ./ M;
    % ave_S = mean(S);
   
end

