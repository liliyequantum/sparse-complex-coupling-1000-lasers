function AU2 = flip_legacy(AU, frac, seed)
% EXACT copy of the pre-fix flip_random_sparse sparse branch (buggy k2upper)
% for quantifying the connectivity drift of already-published runs.
    s = RandStream('twister','Seed',seed);
    n  = size(AU,1);
    AU = spones(triu(sparse(AU), 1));
    L = n*(n-1)/2;
    [ei, ej] = find(AU);
    edge_k = double(upper2k(ei, ej, n));
    mEdges = numel(edge_k);
    nb = min(mEdges, round(frac*mEdges));
    if nb == 0, AU2 = AU; return; end
    mask = false(L,1);
    mask(edge_k) = true;
    white_k = find(~mask);
    nb = min(nb, numel(white_k));
    if nb == 0, AU2 = AU; return; end
    rem_k = edge_k(randperm(s, mEdges, nb));
    add_k = white_k(randperm(s, numel(white_k), nb));
    [rem_i, rem_j] = k2upper_legacy(rem_k, n);
    [add_i, add_j] = k2upper_legacy(add_k, n);
    AU2 = AU ...
        - sparse(rem_i, rem_j, 1, n, n) ...
        + sparse(add_i, add_j, 1, n, n);
    AU2 = spones(triu(AU2, 1));
end

function k = upper2k(i, j, n)
    k = (i-1).*(2*n - i)./2 + (j - i);
    k = uint32(k);
end

function [i,j] = k2upper_legacy(k, n)
    k = k(:);
    endk = cumsum(n-1:-1:1);
    edges = [0; endk(:)];
    i = discretize(k, edges);     % <-- the buggy line (no -0.5 shift)
    off = k - edges(i);
    j = i + off;
end
