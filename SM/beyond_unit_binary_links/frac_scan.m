function frac_scan(M, rngw, kappa, chi_idx, num_repeat)
% Stage 2: random rewiring of the hub structure at ONE fixed chi (<= chi*).
%
% Loads the hub adjacency A_list{chi_idx} from the connect_scan data at
% (M, rngw, kappa), then rewires a fraction of its links at random with
% flip_random_sparse (edge count preserved), scanning
%     frac = 0 : 0.05 : 1
% with num_repeat independent random samples per fraction.
%
% NOTE: A_list entries are 0/kappa, but flip_random_sparse binarizes to
% 0/1, so the rewired matrix is multiplied back by kappa before the
% coherence evaluation. At frac = 0 this reproduces the hub value
% S_array(chi_idx) of the connect_scan exactly.
%
% INPUTS
%   M           number of lasers (100 here)
%   rngw        detuning realization (201 for M = 100)
%   kappa       coupling strength of the hub_scan data (0.5 | 1 | 1.5)
%   chi_idx     1-based index into the connect_scan chi grid (chis = 0:0.01:0.6);
%               scan chi_idx = 2 ... chi_star_idx (chi at/below the optimum)
%   num_repeat  random samples per fraction (default 200; they double as the
%               GA init population of piga_rand.m, popSize = 200)
%
% OUTPUT ./data_frac_scan/frac_scan_M_<M>_rngw_<rngw>_kappa_<kappa>_chi_idx_<chi_idx>.mat
%   S_mat       num_repeat x numel(frac_array) coherence values
%   frac_array, chi, chi_real, S_hub_chi, chi_star_idx, S_hub_best, ...
%
% EXAMPLE
%   frac_scan(100, 201, 0.5, 10)

    maxNumCompThreads(1);
    addpath("../../")
    if nargin < 5
        num_repeat = 200;
    end
    useSparse = (M > 64);
    output_path = './data_frac_scan/';
    if ~exist(output_path, 'dir'), mkdir(output_path); end

    file_name = sprintf('frac_scan_M_%d_rngw_%d_kappa_%g_chi_idx_%d.mat', ...
                        M, rngw, kappa, chi_idx);
    full_save_path = fullfile(output_path, file_name);

    frac_array = 0:0.05:1;
    num_frac = numel(frac_array);

    % ---- hub structure at the selected chi -----------------------------
    scan_file = sprintf('../hub_scan/data_connect_scan/connect_scan_M_%d_rngw_%d_kappa_%g.mat', ...
        M, rngw, kappa);
    assert(exist(scan_file,'file')==2, 'hub_scan data not found:\n  %s', scan_file);
    data = load(scan_file, 'A_list', 'S_array', 'chis', 'chi_real_array');
    [S_hub_best, chi_star_idx] = max(data.S_array);
    assert(chi_idx >= 1 && chi_idx <= numel(data.chis), 'chi_idx out of range');
    chi = data.chis(chi_idx);
    chi_real = data.chi_real_array(chi_idx);
    S_hub_chi = data.S_array(chi_idx);
    adjMatrix_star = data.A_list{chi_idx};
    clear data

    if useSparse
        adjMatrix_star = triu(sparse(double(adjMatrix_star)), 1);
    else
        adjMatrix_star = double(adjMatrix_star);
    end

    % ---- detuning ------------------------------------------------------
    std_w = 14;
    data = load(['../../freq_disorders/M_',num2str(M),'/freq_disorder_M_',...
            num2str(M),'_num_rng_w_',num2str(rngw),'_std_w_',num2str(std_w),'.mat']);
    detuning = data.sorted_W;
    clear data

    fprintf('M=%d rngw=%d kappa=%g: chi_idx=%d (chi=%.4f, chi_real=%.4f, S_hub=%.4f); chi*_idx=%d (S*=%.4f)\n', ...
        M, rngw, kappa, chi_idx, chi, chi_real, S_hub_chi, chi_star_idx, S_hub_best);

    % ---- fraction scan -------------------------------------------------
    S_mat = zeros(num_repeat, num_frac);
    tic
    for f = 1:num_frac
        frac = frac_array(f);
        for j = 1:num_repeat
            % flip_random_sparse returns a 0/1 matrix -> restore weight kappa
            [adjMatrix, ~, ~] = flip_random_sparse(adjMatrix_star, frac, j, useSparse);
            S_mat(j,f) = calculateSpatialCoherence_sparse(detuning, kappa*adjMatrix);
            if mod(j, 20) == 0
                fprintf('Progress: %.1f%% (frac %d/%d = %.2f, sample %d/%d, kappa=%g, chi_idx=%d)\n', ...
                    100*((f-1)*num_repeat + j)/(num_frac*num_repeat), ...
                    f, num_frac, frac, j, num_repeat, kappa, chi_idx);
            end
        end
        fprintf('frac %d/%d done (frac=%.2f, kappa=%g, chi_idx=%d, max S=%.4f)\n', ...
            f, num_frac, frac, kappa, chi_idx, max(S_mat(:,f)));
        save(full_save_path, 'S_mat', 'frac_array', 'chi', 'chi_real', ...
            'S_hub_chi', 'chi_star_idx', 'S_hub_best', 'kappa', 'M', ...
            'rngw', 'chi_idx', 'num_repeat');
    end
    toc
    save(full_save_path, 'S_mat', 'frac_array', 'chi', 'chi_real', ...
        'S_hub_chi', 'chi_star_idx', 'S_hub_best', 'kappa', 'M', ...
        'rngw', 'chi_idx', 'num_repeat');
    fprintf('Saved final data to: %s\n', full_save_path);
end
