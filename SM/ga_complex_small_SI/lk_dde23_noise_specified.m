function [sol, t_cell, E_cell, N_cell, Iss_cell, Nss_cell] = lk_dde23_noise_specified(max_step, ...
    params,init_state_noise_switch, E_init, N_init, prev_sol, init_phase)
% E_init, N_init: RESERVED, must be passed as [] -- kept only so every
% existing positional call site (which all already pass [], []) stays
% valid. The constant-snapshot history they used to build (freezing
% history_p(t) = E_init_p across the whole [-tau,0] window, with no W_p*t
% rotation) is removed: it had no remaining caller once prev_sol/init_phase
% below covered every real use case, and it was a strictly worse
% approximation than either of them for a warm start. Passing non-empty
% E_init/N_init now errors -- use prev_sol for continuation (reuses the
% actual previous trajectory) or init_phase for a random-phase initial
% condition (keeps each laser's own W_p*t rotation).
%
% prev_sol (optional, 6th arg): a dde23 solution struct from a PREVIOUS
% call (e.g. the last K step of a continuation/hysteresis scan). When
% given (non-empty), the history for t in [-tau, 0] is taken from
% prev_sol's own continuous interpolant (deval), i.e. the actual tail of
% the previous run's trajectory. This avoids the artificial transient that
% a constant-snapshot warm start introduces, which matters for explosive-
% synchronization/hysteresis scans where the current attractor must be
% preserved across small coupling steps. Omit (or pass []) for the
% original (default free-running) behavior.
%
% init_phase (optional, 7th arg, (M,1) or (1,M)): only used when prev_sol
% is empty. Rotates each laser's free-running history by a per-laser
% constant phase phi0_p, i.e. history_p(t) = abs_E0*exp(i*(W_p*t+phi0_p)),
% matching the random-initial-phase convention of lk_dde23_sparse_phase_opt.m
% (used for the M = 1000 Fig. S16 test): the delay window still rotates at
% each laser's own detuning W_p, only the phase offset is randomized. Omit
% (or pass []) for phi0 = 0 (original behavior).

% clear; clc; close all;
maxNumCompThreads(1);
if nargin < 6, prev_sol = []; end
if nargin < 7 || isempty(init_phase), init_phase = zeros(params.M, 1); end
init_phase = init_phase(:);
if ~isempty(E_init) || ~isempty(N_init)
    error(['lk_dde23_noise_specified: constant-snapshot E_init/N_init history was removed. ', ...
           'Use prev_sol for continuation, or init_phase for a random-phase initial condition.']);
end

params.W = params.detuning;%3 * sqrt(2 * pi) * randn(params.M, 1);  % Disorder for each laser
params.sigma = 1; % unit of frequency, GHz = ns^-1

% time config.
max_t = 200;
rel_tol = 1e-3;
abs_tol = 1e-6;

% Initial free laser steady state condition
if ~isempty(prev_sol)
    % ---- continuation: reuse the previous run's own trajectory as history ----
    t_end = prev_sol.x(end);
    y_end = prev_sol.y(:, end);
    E_end = y_end(1:params.M) + 1i*y_end(params.M+1:2*params.M);
    N_end = y_end(2*params.M+1:end);
    Iss_cell = {abs(E_end).^2};
    Nss_cell = {N_end};

    if init_state_noise_switch == 0
        history = @(t) deval(prev_sol, t + t_end);
    else
        rng('shuffle');
        noise_E_r = (1 + params.sigma_init .* randn(params.M, 1));
        noise_E_i = (1 + params.sigma_init .* randn(params.M, 1));
        noise_N   = (1 + params.sigma_init .* randn(params.M, 1));
        history = @(t) history_with_noise(prev_sol, t + t_end, params.M, noise_E_r, noise_E_i, noise_N);
    end
else
    abs2_E0_1 = (params.j0 - params.gamma_n * (params.gamma/params.g_E + params.N0));
    abs2_E0_2 = params.gamma * (params.g_N/params.g_E + params.gamma_n * params.s / params.g_E);
    abs2_E0 = abs2_E0_1/abs2_E0_2; % corresponds to Nathan Iss
    abs_E0 = sqrt(abs2_E0);
    steady_N0 = params.gamma / params.g_E * (1 + params.s * abs2_E0) + params.N0;
    
    Iss_cell = {abs2_E0};
    Nss_cell = {steady_N0};

    % Define the history function (init_phase = 0 unless given: see header)
    if init_state_noise_switch == 0
        history = @(t) [abs_E0 * cos(params.W * t + init_phase);
                               abs_E0 * sin(params.W * t + init_phase);
                               steady_N0*ones(params.M,1)];
    else
        rng('shuffle');
        noise_E_r = (1 + params.sigma_init .* randn(params.M, 1));
        noise_E_i = (1 + params.sigma_init .* randn(params.M, 1));
        noise_N   = (1 + params.sigma_init .* randn(params.M, 1));
        history = @(t) [abs_E0 * cos(params.W * t + init_phase).*noise_E_r;
                               abs_E0 * sin(params.W * t + init_phase).*noise_E_i;
                               max(steady_N0*ones(params.M,1).*noise_N,0)];
    end
end
% Set solver options with tighter tolerances 
options = ddeset('MaxStep', max_step, 'RelTol', rel_tol ,'AbsTol', abs_tol);

% Call dde23 to solve the system with delay
tspan = [0, max_t];  % Time span
% tic
sol = dde23(@(t,y,y_tau) lg_system(t, y, y_tau, params), params.tau_const, history, tspan, options);
% toc
% Extract the solutions for E and N from the solution
t_sol = sol.x;
y_sol = sol.y;

% Reshape solutions back to original form
E_real_sol= y_sol(1:params.M,:);
E_imag_sol = y_sol(params.M+1:2*params.M,:);
E_sol = E_real_sol + 1i * E_imag_sol;
N_sol = y_sol(2*params.M+1:end,:);

t_cell = {t_sol};
E_cell = {E_sol};
N_cell = {N_sol};

%% Apply a fixed per-DOF multiplicative noise factor to a continuation history point
function y = history_with_noise(prev_sol, t_abs, M, noise_E_r, noise_E_i, noise_N)
    y0 = deval(prev_sol, t_abs);
    y = [y0(1:M) .* noise_E_r;
         y0(M+1:2*M) .* noise_E_i;
         max(y0(2*M+1:end) .* noise_N, 0)];
end

%% Define the DDE System with matrix-based parallel computation (optimized to avoid for loops)
function dydt = lg_system(t, y, y_tau, params)
    % t     - current time
    % y     - current value of x(t)
    % y_tau - delayed value x(t-tau)
    % gainfun - gain function
    % params - parameters for the LK equation
    % disp(['t: ',num2str(t)])
 
    M = params.M;

    % Reshape delayed variables (x_tau) into real and imaginary parts
    E_real_delayed = y_tau(1:M);
    E_imag_delayed = y_tau(M+1:2*M);

    % Reshape current variables
    E_real = y(1:M);
    E_imag = y(M+1:2*M);
    N = y(2*M+1:end); 
    
    % Recombine real and imaginary parts to form complex E fields
    E = E_real + 1i * E_imag; 
    E_delayed = E_real_delayed + 1i * E_imag_delayed; 
    interaction =  params.coupling_matrix * E_delayed;

    % Gain calculation
    gain_E = params.g_E .* (N - params.N0) ./ (1 + params.s .* abs(E).^2);
    gain_N = params.g_N .* (N - params.N0) ./ (1 + params.s .* abs(E).^2);
    % Compute dE/dt for real and imaginary parts
    dEdt = (1 + 1i .* params.alpha) .* 0.5 .* (gain_E - params.gamma) .* E + ...
         1i * params.sigma .* params.W .* E + ...
          interaction;

    % Compute dN/dt (population inversion)
    dNdt = params.j0 - params.gamma_n .* N - gain_N .* abs(E).^2;

    % Reshape the derivatives back into a vector for dde23
    dydt = [real(dEdt); imag(dEdt); dNdt];
end

end

