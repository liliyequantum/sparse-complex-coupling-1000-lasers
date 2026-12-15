function frac_scan_pro(M, rngw, kappa_values)
% Aggregate the per-chi frac_scan outputs into one processed file per kappa,
% in the same format as the reference data_frac_scan_pro/M_100_rngw_201.mat:
%
%   S_cell{i}        num_repeat x num_frac coherence samples at chi i
%   S_max_array(i)   best <S> over ALL fractions and samples at chi i
%   frac_star_array(i) fraction where that best value occurs
%   chi_sel_values(i)  actual (real) chi of point i
%   frac_array         the fraction grid (0:0.05:1)
%
% plus chi_idx_values, S_hub_array (hub baseline at each chi) and the
% hub reference (chi_star_idx, S_hub_best).
%
% OUTPUT ./data_frac_scan_pro/M_<M>_rngw_<rngw>_kappa_<kappa>.mat
%
% EXAMPLE
%   frac_scan_pro                      % M=100, rngw=201, kappa = [0.5 1 1.5]
%   frac_scan_pro(100, 201, 0.5)

    if nargin < 1, M = 100; end
    if nargin < 2, rngw = 201; end
    if nargin < 3, kappa_values = [0.5, 1, 1.5]; end

    input_path = './data_frac_scan/';
    output_path = './data_frac_scan_pro/';
    if ~exist(output_path, 'dir'), mkdir(output_path); end

    for kappa = kappa_values(:).'
        % chi* from the hub scan defines the range chi_idx = 2 ... chi_star_idx
        scan_file = sprintf('../hub_scan/data_connect_scan/connect_scan_M_%d_rngw_%d_kappa_%g.mat', ...
            M, rngw, kappa);
        assert(exist(scan_file,'file')==2, 'hub_scan data not found:\n  %s', scan_file);
        Dscan = load(scan_file, 'S_array', 'chi_real_array');
        [S_hub_best, chi_star_idx] = max(Dscan.S_array);

        chi_idx_values = 2:chi_star_idx;
        n_chi = numel(chi_idx_values);

        S_cell = cell(n_chi, 1);
        S_max_array = nan(n_chi, 1);
        frac_star_array = nan(n_chi, 1);
        chi_sel_values = nan(1, n_chi);
        S_hub_array = nan(n_chi, 1);
        frac_array = [];

        for i = 1:n_chi
            chi_idx = chi_idx_values(i);
            fname = fullfile(input_path, sprintf('frac_scan_M_%d_rngw_%d_kappa_%g_chi_idx_%d.mat', ...
                M, rngw, kappa, chi_idx));
            if ~exist(fname, 'file')
                warning('missing: %s (skipped)', fname);
                chi_sel_values(i) = Dscan.chi_real_array(chi_idx);
                S_hub_array(i) = Dscan.S_array(chi_idx);
                continue
            end
            D = load(fname, 'S_mat', 'frac_array', 'chi_real', 'S_hub_chi');
            frac_array = D.frac_array;
            S_cell{i} = D.S_mat;
            [S_max_array(i), lin] = max(D.S_mat(:));
            [~, col] = ind2sub(size(D.S_mat), lin);
            frac_star_array(i) = D.frac_array(col);
            chi_sel_values(i) = D.chi_real;
            S_hub_array(i) = D.S_hub_chi;
        end

        out_file = fullfile(output_path, sprintf('M_%d_rngw_%d_kappa_%g.mat', M, rngw, kappa));
        save(out_file, 'S_cell', 'S_max_array', 'frac_star_array', ...
            'chi_sel_values', 'chi_idx_values', 'frac_array', ...
            'S_hub_array', 'chi_star_idx', 'S_hub_best', ...
            'M', 'rngw', 'kappa', '-v7.3');
        fprintf('kappa = %g: %d/%d chi points aggregated -> %s\n', ...
            kappa, nnz(~isnan(S_max_array)), n_chi, out_file);

        % rewiring optimum: the starting connectivity of the Stage-3 GA
        % (piga_rand.m); scan chi_idx from here DOWN to 2
        [S_rw_best, ibest] = max(S_max_array, [], 'omitnan');
        if ~isnan(S_rw_best)
            fprintf(['kappa = %g: rewiring optimum chi_idx = %d (chi_real = %.4f), ' ...
                'S = %.4f, frac* = %.2f  (hub: chi*_idx = %d, S* = %.4f)\n'], ...
                kappa, chi_idx_values(ibest), chi_sel_values(ibest), ...
                S_rw_best, frac_star_array(ibest), chi_star_idx, S_hub_best);
        end
    end
end
