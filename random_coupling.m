function [A_list, chi_real_array] = random_coupling(M, num_rng_w, chis, num_repeat)
% Erdős-Rényi (ER) random graph.
    A_list = cell(numel(chis), num_repeat);
    chi_real_array = zeros(numel(chis), 1);
    
    for k = 1:numel(chis)
        for repeat_idx = 1:num_repeat
            % Create a unique seed for EACH chi by combining M, rng_w, and chi_index
            unique_chi_seed = uint32(M * 1e6 + num_rng_w * 1e4 + k * 100 + repeat_idx);
            s = RandStream('mt19937ar', 'Seed', unique_chi_seed);
            
            A_list{k, repeat_idx} = rand_fun(M, chis(k), s);
            chi_real_array(k, 1) = nnz(triu(A_list{k, repeat_idx},1)) / (M*(M-1)/2);
        end
    end
end


function A = rand_fun(M, chi, s)
    total_possible_edges = M * (M - 1) / 2;
    num_edges_to_set = round(chi * total_possible_edges);
    
    [rows, cols] = find(triu(ones(M), 1));
    
    idx = randperm(s, total_possible_edges);
    
    selected_idx = idx(1:num_edges_to_set);
    A = zeros(M, M);
    
    linear_indices = sub2ind([M, M], rows(selected_idx), cols(selected_idx));
    A(linear_indices) = 1;
    
    A = A + A';
    A(1:M+1:end) = 0; 
end