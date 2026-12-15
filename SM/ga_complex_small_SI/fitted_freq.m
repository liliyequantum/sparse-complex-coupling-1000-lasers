function [freq_fit_mean, freq_fit_std] = fitted_freq(sol, t_sol, tau, M)

    maxNumCompThreads(1);
    
    t_end = round(t_sol(end));
    t_start = round(t_end/2); % ns
    L = 50001; % Number of time points
    t = linspace(t_start,t_end,L); %
    dt = t(2)-t(1);
    % tau = 3; % num_tau = tau/dt;
    y = deval(t,sol); % interpolation check, compare with abm and dde23
    phase_sol_deval = zeros(M,L);
    for Midx = 1:M
        E_sol_deval = y(Midx,:)+1i*y(Midx+M,:);
        phase_sol_deval(Midx,:) = unwrap(angle(E_sol_deval));
    end
    
    %% short-term 
    window_size = round(3*tau*1/dt);     % Number of points in each window, window size is 3 tau with 3 tau /dx points
    step_size   = round(window_size/10);      % Slide window by this many points each time
    num_windows = floor((L - window_size) / step_size) + 1;

    time_center = zeros(M, num_windows);  % Time center of each window
    freq_fit_time = zeros(M,num_windows);

    freq_fit_mean = zeros(M,1);
    freq_fit_std = zeros(M,1);
    
    for Midx=1:M
        phi = phase_sol_deval(Midx,:);  % Unwrapped phase
        % Loop over sliding windows
        for i = 1:num_windows
            idx_start = round((i-1)*step_size + 1);
            idx_end   = round(idx_start + window_size - 1);
            t_win   = t(idx_start:idx_end);
            time_center(Midx,i) = mean(t_win);
     
            phi_win = phi(idx_start:idx_end);
            p = polyfit(t_win, phi_win, 1);   % Linear fit to the unwrapped phase           
            freq_fit_time(Midx,i) = p(1);  % Angular frequency % GHz, depending on t units) 
        end
        freq_fit_mean(Midx) = mean(freq_fit_time(Midx,:));  
        freq_fit_std(Midx) = std(freq_fit_time(Midx,:));
    end
end