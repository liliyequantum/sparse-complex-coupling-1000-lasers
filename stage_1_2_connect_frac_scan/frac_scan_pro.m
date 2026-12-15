function frac_scan_pro(M, rngw)
% Aggregate the Stage-2 random-rewiring scans of frac_scan.m, which writes
% one file per (chi_shift_idx, frac),
%     ./data_frac_scan/frac_scan_M_<M>_frac_<frac>_rngw_<rngw>_chi_shift_idx_<s>.mat
% into the single processed file per (M, rngw) that all plot scripts read:
%     ./data_frac_scan_pro/M_<M>_rngw_<rngw>.mat
%
% Contents of the processed file (same layout as the released data):
%   chi_shift_values (1 x n_chi) : chi_shift_idx values found in ./data_frac_scan
%                                  (sorted ascending)
%   chi_sel_values   (n_chi x 1) : actual connectivity of each point, i.e.
%                                  chi_real_array(int32(idx_star*0.5) + chi_shift_idx)
%                                  of the Stage-1 connect_scan file, where
%                                  idx_star = argmax of the Stage-1 <S> curve
%                                  (the same indexing rule as frac_scan.m)
%   frac_array       (1 x 21)    : rewiring fractions 0:0.05:1
%   S_cell{1,i}      (21 x 1000) : <S> of every sample at chi i,
%                                  rows = fractions, columns = flip seeds j
%   S_max_array      (1 x n_chi) : best <S> over all fractions and samples at chi i
%   frac_star_array  (1 x n_chi) : fraction at which that best value occurs
%
% NOTE: the aggregation script used for the released data files was not
% archived; this function was written afterwards and reproduces the
% released files exactly from the raw frac_scan output and the Stage-1
% connect_scan file (verified for M = 24 and M = 1000). The released
% data_frac_scan_pro files contain the complete Stage-2 sample sets
% (S_cell), so the raw per-file output is not needed to reproduce the
% figures.
%
% EXAMPLE
%   frac_scan_pro(1000, 701)

    input_path  = './data_frac_scan/';
    output_path = './data_frac_scan_pro/';
    if ~exist(output_path, 'dir'), mkdir(output_path); end

    % ---- Stage-1 reference: chi grid and optimum --------------------------
    scan_file = sprintf('./data_connect_scan/connect_scan_M_%d_rngw_%d.mat', M, rngw);
    assert(exist(scan_file, 'file') == 2, 'connect_scan data not found:\n  %s', scan_file);
    D = load(scan_file, 'S_array', 'chi_real_array');
    [~, idx_star] = max(D.S_array);
    base_idx = int32(idx_star * 0.5);          % rounding rule of frac_scan.m

    % ---- discover the (chi_shift_idx, frac) files -------------------------
    files = dir(fullfile(input_path, sprintf('frac_scan_M_%d_frac_*_rngw_%d_chi_shift_idx_*.mat', M, rngw)));
    assert(~isempty(files), 'no frac_scan files for M = %d, rngw = %d in %s', M, rngw, input_path);
    pat = sprintf('frac_scan_M_%d_frac_([0-9.]+)_rngw_%d_chi_shift_idx_(-?\\d+)\\.mat', M, rngw);
    shifts = []; fracs = [];
    for k = 1:numel(files)
        tok = regexp(files(k).name, pat, 'tokens', 'once');
        if isempty(tok), continue; end
        fracs(end+1)  = str2double(tok{1}); %#ok<AGROW>
        shifts(end+1) = str2double(tok{2}); %#ok<AGROW>
    end
    chi_shift_values = unique(shifts(:)).';       % ascending, row vector
    n_chi = numel(chi_shift_values);
    frac_array = 0:0.05:1;
    n_frac = numel(frac_array);

    S_cell          = cell(1, n_chi);
    S_max_array     = nan(1, n_chi);
    frac_star_array = nan(1, n_chi);
    chi_sel_values  = nan(n_chi, 1);

    for i = 1:n_chi
        s = chi_shift_values(i);
        A_idx = base_idx + int32(s);
        assert(A_idx >= 1 && A_idx <= numel(D.chi_real_array), ...
            'chi_shift_idx = %d points outside the Stage-1 chi grid', s);
        chi_sel_values(i) = D.chi_real_array(A_idx);

        S_mat = nan(n_frac, 1000);
        for f = 1:n_frac
            fname = fullfile(input_path, sprintf('frac_scan_M_%d_frac_%.4f_rngw_%d_chi_shift_idx_%d.mat', ...
                M, frac_array(f), rngw, s));
            if exist(fname, 'file') ~= 2
                warning('missing: %s', fname);
                continue
            end
            R = load(fname, 'S_array');
            S_mat(f, 1:numel(R.S_array)) = R.S_array(:).';
        end
        S_cell{i} = S_mat;
        [S_max_array(i), lin] = max(S_mat(:), [], 'omitnan');
        [f_best, ~] = ind2sub(size(S_mat), lin);
        frac_star_array(i) = frac_array(f_best);
        fprintf('chi_shift_idx = %3d (chi = %.5f): best <S> = %.4f at frac = %.2f\n', ...
            s, chi_sel_values(i), S_max_array(i), frac_star_array(i));
    end

    out_file = fullfile(output_path, sprintf('M_%d_rngw_%d.mat', M, rngw));
    save(out_file, 'chi_shift_values', 'chi_sel_values', 'frac_array', ...
        'S_cell', 'S_max_array', 'frac_star_array', '-v7.3');
    [S_best, ib] = max(S_max_array);
    fprintf('saved %s\n  Stage-2 optimum: chi = %.5f (chi_shift_idx = %d), <S> = %.4f, frac* = %.2f\n', ...
        out_file, chi_sel_values(ib), chi_shift_values(ib), S_best, frac_star_array(ib));
end
