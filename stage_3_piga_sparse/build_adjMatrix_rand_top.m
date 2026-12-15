function build_adjMatrix_rand_top(M, rngw, n_top)
% Seed population of the Stage-3 ring-island GA (piga_sparse.m): the n_top
% best Stage-2 samples at the Stage-2 optimal connectivity, rebuilt as
% coupling matrices and sorted by <S>.
%
% Reads
%   ../stage_1_2_connect_frac_scan/data_connect_scan/connect_scan_M_<M>_rngw_<rngw>.mat
%       (A_list, S_array: Stage-1 hub matrices and their <S>)
%   ../stage_1_2_connect_frac_scan/data_frac_scan_pro/M_<M>_rngw_<rngw>.mat
%       (S_cell, chi_shift_values, frac_array, S_max_array: Stage-2 scan)
% Writes
%   ./adjMatrix_rand_top/adjMatrix_rand_top_M_<M>_rngw_<rngw>.mat
%       adjMatrix_rand_top (n_top x 1 cell) : 0/1 coupling matrices, sorted by
%                                             <S> descending (full symmetric
%                                             for M <= 64, strict-upper sparse
%                                             otherwise, as piga_sparse expects)
%       S_sorted           (n_top x 1)      : matching Stage-2 <S> values
%
% The Stage-2 scan stores only the <S> of every sample (S_cell{i}(f, j) for
% fraction f and flip seed j); the matrices are reconstructed exactly by
% flip_random_sparse(A_hub, frac_array(f), j), the same call frac_scan.m
% used to generate them. Samples at frac = 0 are all copies of the hub
% matrix, so only one of them is kept. This is the same recipe as the
% initial-population block of ../SM/beyond_unit_binary_links/piga_sparse_binary.m.
%
% NOTE: the released adjMatrix_rand_top files were produced by an earlier,
% unarchived version of this step (with the pre-fix flip_random_sparse kept
% as ../flip_legacy.m) that collected the 1000 samples at and around the
% optimal rewiring fraction frac* of the optimal chi rather than the 1000
% best samples over all fractions. A regenerated population therefore has
% the same best matrix and the same connectivity but a different tail
% (about 2/3 of the top-200 seeds coincide for M = 24, 1/3 for M = 1000);
% the released files are the populations the Stage-3 runs of the paper
% started from.
%
% EXAMPLE
%   build_adjMatrix_rand_top(1000, 701)          % n_top = 1000 (default)

    addpath('../');                              % flip_random_sparse
    if nargin < 3 || isempty(n_top), n_top = 1000; end
    useSparse = (M > 64);
    out_dir = './adjMatrix_rand_top';
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    % ---- Stage-1 hub matrices and the indexing rule of frac_scan.m --------
    D1 = load(sprintf('../stage_1_2_connect_frac_scan/data_connect_scan/connect_scan_M_%d_rngw_%d.mat', M, rngw), ...
        'A_list', 'S_array', 'chi_real_array');
    [~, idx_star] = max(D1.S_array);
    base_idx = int32(idx_star * 0.5);

    % ---- Stage-2 optimum: connectivity with the best rewired sample -------
    D2 = load(sprintf('../stage_1_2_connect_frac_scan/data_frac_scan_pro/M_%d_rngw_%d.mat', M, rngw), ...
        'S_cell', 'chi_shift_values', 'frac_array', 'S_max_array');
    [S_best, ib] = max(D2.S_max_array);
    shift = D2.chi_shift_values(ib);
    A_idx = base_idx + int32(shift);
    A_hub = D1.A_list{A_idx};
    if useSparse
        A_hub = triu(sparse(double(A_hub)), 1);
    else
        A_hub = double(A_hub);
    end
    S_mat = D2.S_cell{ib};                       % n_frac x n_repeat
    frac_array = D2.frac_array(:);
    [n_frac, n_repeat] = size(S_mat);
    fprintf('M = %d, rngw = %d: Stage-2 optimum chi = %.5f (A_list index %d), best <S> = %.4f\n', ...
        M, rngw, D1.chi_real_array(A_idx), A_idx, S_best);

    % ---- rank the samples; keep a single copy of the frac = 0 hub ---------
    [Fs, Js] = ndgrid(1:n_frac, 1:n_repeat);
    keep = (Fs > 1) | (Js == 1);
    S_cand = S_mat(keep);  Fs = Fs(keep);  Js = Js(keep);
    n_top = min(n_top, numel(S_cand));
    [S_sorted, ord] = sort(S_cand, 'descend');
    S_sorted = S_sorted(1:n_top);  S_sorted = S_sorted(:);

    % ---- rebuild the matrices ---------------------------------------------
    adjMatrix_rand_top = cell(n_top, 1);
    for k = 1:n_top
        A = flip_random_sparse(A_hub, frac_array(Fs(ord(k))), Js(ord(k)), useSparse);
        if useSparse
            adjMatrix_rand_top{k} = spones(triu(sparse(A), 1));
        else
            adjMatrix_rand_top{k} = double(A ~= 0);
        end
    end
    fprintf('kept top %d of %d samples, <S> in [%.4f, %.4f]\n', ...
        n_top, numel(S_cand), S_sorted(end), S_sorted(1));

    out_file = fullfile(out_dir, sprintf('adjMatrix_rand_top_M_%d_rngw_%d.mat', M, rngw));
    save(out_file, 'adjMatrix_rand_top', 'S_sorted', '-v7.3');
    fprintf('saved %s\n', out_file);
end
