function [tgrid, r, thetadot_max, ave_r, theta_end] = kuramoto_orderParameter(detuning, K, theta_init)
    omega = detuning(:); omega = omega - mean(omega);
    M = numel(omega);
    A = abs(K); A = (A+A.')/2; A(1:M+1:end) = 0;

    wscale = max(std(omega), eps);
    T = max(40/wscale, 8);
    t_avg0 = 0.5 * T; 
    if isempty(theta_init)
        theta0 = zeros(M,1);
    else
        theta0 = theta_init;
    end

    odefun = @(t,th) kuramoto_rhs(th, omega, A);
    opts = odeset('RelTol',1e-4,'AbsTol',1e-6,'MaxStep',T/200);

    Nt = 400; tgrid = linspace(0, T, Nt);
    [~, TH] = ode45(odefun, tgrid, theta0, opts);   % Nt x M
    TH = TH.';                                       % M x Nt

    % r(t) over the WHOLE run (not just the second half) so you can see it settle
    r = abs(mean(exp(1i*TH), 1));                    % 1 x Nt

    % max node velocity at each time -> the clean convergence signal
    thetadot_max = zeros(1, Nt);
    for k = 1:Nt
        thetadot_max(k) = max(abs(kuramoto_rhs(TH(:,k), omega, A)));
    end

    theta_end = TH(:,end);
    
    keep = tgrid >= t_avg0;                           % average over 2nd half
    z = mean(exp(1i*TH(:,keep)), 1);                  % 1 x Nkeep mean field
    ave_r = mean(abs(z));
end


function dth = kuramoto_rhs(theta, omega, A)
% Vectorized Sakaguchi-Kuramoto right-hand side:
%   dtheta_i/dt = omega_i + sum_j A_ij sin(theta_j - theta_i + phi)
    phi = 0;
    D = theta.' - theta;                   % D(i,j) = theta_j - theta_i
    dth = omega + sum(A .* sin(D + phi), 2);
end
