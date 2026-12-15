function coupling_topology(coup_type, M, alpha, tau, max_K_budget, freq_fit_logic, laser_type, num_rng_w, std_w)
     if strcmpi(coup_type, 'freq_prop')
         freq_prop(M, alpha, tau, max_K_budget, freq_fit_logic, laser_type, num_rng_w, std_w)
     % elseif strcmpi(coup_type, 'freq_prop_quadratic')
     %     freq_prop_quadratic(M, alpha, tau, max_K_budget, freq_fit_logic, laser_type, num_rng_w, std_w)
     % elseif strcmpi(coup_type, 'homo')
     %     homo(M, alpha, tau, max_K_budget, freq_fit_logic, laser_type, num_rng_w, std_w)
     % elseif strcmpi(coup_type, 'hub')
     %     hub(M, alpha, tau, max_K_budget, freq_fit_logic, laser_type, num_rng_w, std_w)
     % elseif strcmpi(coup_type, 'hub_freq_prop')
     %     hub_freq_prop(M, alpha, tau, max_K_budget, freq_fit_logic, laser_type, num_rng_w, std_w)
     end

end

