function ave_S = vcsel_calculateSpatialCoherence_complex(detuning, K_complex, alpha, tau)
% calculateSpatialCoherence_complex
%
% Fitness function for the complex coupling matrix GA optimizer.
% Solves the Lang-Kobayashi DDE and returns the time-averaged order
% parameter <S> as the fitness score.
%
% Inputs:
%   detuning  : M x 1 real vector, frequency disorder [rad/ns]
%   K_complex : M x M complex matrix, coupling matrix
%               Properties enforced by piga_complex_small:
%                 - Zero diagonal:       K_ii = 0
%                 - Complex-symmetric:   K_ij = K_ji  (same value, NOT conj)
%                 - Fixed budget:        sum_{i<j}|K_ij|^2 = K_budget
%
% Output:
%   ave_S : scalar in [0,1], time-averaged synchronization order parameter
%           ave_S = 1 means perfect synchronization
%
% Internal DDE solver: lk_dde23_noise_specified
%   The coupling term inside the solver is:
%       interaction = params.coupling_matrix * E_delayed
%   which directly accepts a complex matrix. No additional kappa scaling.

    max_step = 1e-2;

    params.detuning        = detuning;
    params.M               = length(detuning);
    params.coupling_matrix = K_complex;     % Complex M x M matrix, used directly

    init_state_noise_switch = 0;            % Deterministic initial condition
    init_noise_var          = 1;

    % --- Laser / cavity parameters (same as original) ---
    N_bar = 1;
    I_bar = 1;
    % tau   = 3;                              % Time delay [ns], diode laser

    params.freq_ref      = 2*pi/tau;
    params.tau_const     = tau;
    params.alpha         = alpha;               % Linewidth enhancement factor
    params.N0            = 2.86e5 / N_bar;      % Carrier number at transparency
    params.s             = 4e-6 * I_bar;        % Gain saturation coefficient
    params.g             = 8.75e-4;             % Gain coefficient [ns^-1]
    params.g_E           = params.g * N_bar;
    params.g_N           = params.g * I_bar;
    params.gamma         = 1/5.4e-3;            % Cavity loss [ns^-1]
    params.gamma_n       = 1/0.25;              % Carrier loss [ns^-1]
    params.gamma_n_noise = params.gamma_n / N_bar;
    params.j0            = 1/N_bar * 3 * params.gamma_n * (params.N0 * N_bar + params.gamma / params.g); % pump current, ns^-1
    % params.Rsp           = dynamic_noise_var/I_bar; % GHz  spontaneous emission noise radius
    params.sigma_init    = init_noise_var;

    % E_init = [], N_init = [] -> use default steady-state initial condition
    sol = lk_dde23_noise_specified(max_step, params, init_state_noise_switch, [], []);

    % Evaluate S in the second half of the simulation (after transients)
    max_t  = sol.x(end);
    t_eval = linspace(max_t/2, max_t, 300);
    Y      = deval(sol, t_eval);            % (3M) x 300

    M = params.M;
    E = Y(1:M,:) + 1i*Y(M+1:2*M,:);       % Complex field amplitudes, M x 300

    % Order parameter S(t) = |sum_i E_i|^2 / (M * sum_i |E_i|^2)
    % S = 1: perfect sync;  S = 1/M: incoherent (random phases)
    S     = abs(sum(E,1)).^2 ./ sum(abs(E).^2, 1) ./ M;
    ave_S = mean(S);
end
