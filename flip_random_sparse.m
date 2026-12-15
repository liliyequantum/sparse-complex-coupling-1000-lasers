function [AU2, changed_black2white, changed_white2black] = flip_random_sparse(AU, frac, seed, useSparse)
% If useSparse: treat AU as strict upper-tri, return strict upper sparse (0/1).
% Else: treat AU as full symmetric, return full symmetric double (0/1).
% Preserves edge count exactly (as long as there are enough non-edges).

    s = RandStream('twister','Seed',seed);

    if useSparse
        % AU is strict upper sparse 0/1
        n  = size(AU,1);
        AU = spones(triu(sparse(AU), 1));
        
        L = n*(n-1)/2;
        
        % --- existing edges as 1D indices ---
        [ei, ej] = find(AU);
        edge_k = double(upper2k(ei, ej, n));   % 1D indices of black edges
        
        mEdges = numel(edge_k);
        nb = min(mEdges, round(frac*mEdges));
        if nb == 0
            AU2 = AU; changed_black2white=zeros(0,2); changed_white2black=zeros(0,2); return;
        end
        
        % --- non-edges as 1D indices ---
        mask = false(L,1);
        mask(edge_k) = true;
        white_k = find(~mask);
        
        nb = min(nb, numel(white_k));
        if nb == 0
            AU2 = AU; changed_black2white=zeros(0,2); changed_white2black=zeros(0,2); return;
        end
        
        % --- sample removals/additions in SAME 1D space ---
        rem_k = edge_k(randperm(s, mEdges, nb));                 % remove these k's
        add_k = white_k(randperm(s, numel(white_k), nb));        % add these k's
        
        % --- convert 1D k -> (i,j) for both ---
        [rem_i, rem_j] = k2upper(rem_k, n);
        [add_i, add_j] = k2upper(add_k, n);
        
        % --- apply updates ---
        AU2 = AU ...
            - sparse(rem_i, rem_j, 1, n, n) ...
            + sparse(add_i, add_j, 1, n, n);
        AU2 = spones(triu(AU2, 1));

        changed_black2white = [rem_i(:), rem_j(:)];
        changed_white2black = [add_i(:), add_j(:)];

        if nnz(AU2) ~= mEdges
            error('flip_random_sparse: edge count changed (%d -> %d)', mEdges, nnz(AU2));
        end

    else
        A = double(AU ~= 0);
        n = size(A,1);
        if ~isequal(A, A.') || any(diag(A) ~= 0)
                error('Bad adjacency: not symmetric and/or diagonal not zero.');
        end

        Umask = triu(true(n),1);
        vals  = logical(A(Umask));
        idx_black = find(vals);
        idx_white = find(~vals);

        nb = min(numel(idx_black), round(frac * numel(idx_black)));
        nb = min(nb, numel(idx_white));
        if nb == 0
            AU2 = A;  % already symmetric double 0/1
            changed_black2white = zeros(0,2);
            changed_white2black = zeros(0,2);
            return;
        end

        pick_b = idx_black(randperm(s, numel(idx_black), nb));
        pick_w = idx_white(randperm(s, numel(idx_white), nb));

        vals(pick_b) = false;
        vals(pick_w) = true;

        A2 = zeros(n,n);
        A2(Umask) = vals;
        A2 = A2 + A2.';
        A2(1:n+1:end) = 0;

        [Ui, Uj] = find(Umask);
        changed_black2white = [Ui(pick_b) Uj(pick_b)];
        changed_white2black = [Ui(pick_w) Uj(pick_w)];

        AU2 = A2;

        M = length(AU);
        connectivity = sum(sum(AU))./M./(M-1);
        conn_err = sum(sum(AU2))./M./(M-1) - connectivity;
        if abs(conn_err) > 1e-5
            error('adjMatrix_rand does not keep the fixed connectivity');
        end
        
    end
end

function k = upper2k(i, j, n)
    k = (i-1).*(2*n - i)./2 + (j - i);
    k = uint32(k);
end

function [i,j] = k2upper(k, n)
    k = k(:);
    endk = cumsum(n-1:-1:1);      % length n-1
    edges = [0; endk(:)];         % length n

    % row i satisfies edges(i) < k <= edges(i+1); shift by 0.5 so that k
    % exactly on a bin boundary (last column, j = n) stays in row i instead
    % of being pushed into bin i+1 (which mapped it onto the diagonal and
    % silently changed the edge count)
    i = discretize(k - 0.5, edges);   % i in 1..n-1
    off = k - edges(i);               % 1..(n-i)
    j = i + off;
end
