function piga_sparse_weighted_M1000(M, num_rng_w, kappa, num_rng_ga, n_cores, case_type, ...
        budget_frac, numGenerations, ckpt_interval, popSize, binary_file, resume_file)
% Weight GA on the FIXED link support of the Stage-3 binary optimum at
% M = 1000 (Fig. S7(d); budget scan of main-text Fig. 2(c)). Adapter of piga_sparse_weighted.m:
% same GA operators, same fitness (calculateSpatialCoherence_sparse, <S>
% over the second half of the 100-ns dde23 run), but
%   * the support is best_of_run.adj of the piga_sparse output file
%     (stored strict-upper; symmetrized A + A.' before extracting links),
%   * numGenerations, checkpoint interval and popSize are arguments,
%   * every ckpt_interval generations ONE checkpoint file per rho is
%     OVERWRITTEN with the full population and rng state (so a killed run
%     can be resumed bit-exactly without accumulating files), and a small
%     per-generation file keeps the best individual's weights.
%
% ALL individuals share the support: individual 1 starts exactly uniform
% (weight budget/L per link), individuals 2..popSize are weight-jittered.
% Constraints after every GA operation: no new links (weights can only be
% clipped to 0), sum of strict-upper weights == budget exactly, weights >= 0.
%
% INPUTS
%   M              number of lasers (1000)
%   num_rng_w      detuning realization (701 for every M = 1000 main-text panel)
%   kappa          coupling strength of the binary stage (1 ns^-1) -> baseline
%                  total coupling K0 = kappa * L
%   num_rng_ga     GA rng seed of THIS run
%   n_cores        parpool workers for fitness evaluation (40 on the server)
%   case_type      'fast' | 'balanced' | 'slow' | 'local_minima' | 'test'
%                  ('balanced' = the M = 100 runs of SI Sec. S6-B; 'test'
%                  only switches to 2 islands for tiny smoke-test populations)
%   budget_frac    rho in (0, 1]: total coupling budget = rho * kappa * L
%   numGenerations number of generations (1000 for the production run)
%   ckpt_interval  checkpoint every this many generations (50)
%   popSize        population size (200 -> 5 parfor rounds of 40 workers);
%                  must be divisible by numIslands with an even quotient
%   binary_file    (optional) piga_sparse output with best_of_run.adj
%                  default ../stage_3_piga_sparse/data_piga/piga_sparse_M_1000_rng_701_n_cores32.mat
%   resume_file    (optional) checkpoint written by this function; the run
%                  continues from its saved population and rng state up to
%                  numGenerations. numGenerations may be LARGER than in the
%                  original run: pass the _ckpt (or _final) file of a
%                  finished 1000-generation run with numGenerations = 2000
%                  to evolve it for 1000 more (histories are concatenated)
%
% OUTPUT  ./data_piga_weighted_M1000/
%   piga_weighted_M_<M>_rngw_<w>_kappa_<k>_bfrac_<rho>_ckpt.mat      (checkpoint,
%       OVERWRITTEN every ckpt_interval generations, ~10 MB at M = 1000)
%   piga_weighted_M_<M>_rngw_<w>_kappa_<k>_bfrac_<rho>_gen_<g>_best.mat (small,
%       one per checkpoint: gen, best_fitness(1:gen), island_best, best_of_run)
%   piga_weighted_M_<M>_rngw_<w>_kappa_<k>_bfrac_<rho>_final.mat     (end of run,
%       same content as the checkpoint)
% Checkpoint contents: gen, best_fitness(1:gen), best_of_run (val, gen,
% w = weights on the link list), island_best (numIslands x gen), the link
% list (idx_top, link_r, link_c), pop_w (L x popSize), pop_fit, pop_island,
% rng_state, gen_time, budget, budget_frac, L_top, S_init_uniform, ...
%
% EXAMPLES
%   production (server, one rho per MATLAB process):
%     piga_sparse_weighted_M1000(1000, 701, 1, 1, 40, 'balanced', 0.7, 1000, 50, 200)
%   smoke test (2 generations, 8 individuals, checkpoint every generation):
%     piga_sparse_weighted_M1000(1000, 701, 1, 1, 4, 'test', 0.7, 2, 1, 8)
%   continue a finished 1000-generation run to 2000 generations:
%     piga_sparse_weighted_M1000(1000, 701, 1, 1, 32, 'balanced', 0.7, 2000, 50, 200, [], ...
%         './data_piga_weighted_M1000/piga_weighted_M_1000_rngw_701_kappa_1_bfrac_0.7_ckpt.mat')
addpath('../')
    useSparse = (M > 64);
    maxNumCompThreads(1);

    if nargin < 11 || isempty(binary_file)
        binary_file = '../stage_3_piga_sparse/data_piga/piga_sparse_M_1000_rng_701_n_cores32.mat';
    end
    if nargin < 12, resume_file = ''; end
    assert(budget_frac > 0 && budget_frac <= 1, 'budget_frac must lie in (0, 1]');
    assert(numGenerations >= 1 && ckpt_interval >= 1, 'numGenerations and ckpt_interval must be >= 1');

    rng(num_rng_ga, 'twister');

    % --- GA params (identical to piga_sparse_weighted.m) -----------------
    numIslands = 4;          % popSize/numIslands must be even
    init_spread = 0.1;       % relative spread of the initial weights around
                             % uniform (individual 1 stays exactly uniform)

    switch case_type
        case 'fast'
            eliteCount = 2; mutationRate = 0.20;
            fracMax = 0.30; sigma_mut = 0.30;
            migrationInterval = 15; migrationFraction = 0.20; mig_maxfrac = 0.30;
        case 'balanced'
            eliteCount = 4; mutationRate = 0.15;
            fracMax = 0.30; sigma_mut = 0.15;
            migrationInterval = 10; migrationFraction = 0.15; mig_maxfrac = 0.20;
        case 'slow'
            eliteCount = 8; mutationRate = 0.05;
            fracMax = 0.20; sigma_mut = 0.08;
            migrationInterval = 5;  migrationFraction = 0.10; mig_maxfrac = 0.10;
        case 'local_minima'
            eliteCount = 4; mutationRate = 0.25;
            fracMax = 0.40; sigma_mut = 0.35;
            migrationInterval = 20; migrationFraction = 0.30; mig_maxfrac = 0.35;
        case 'test'
            % smoke test: 'balanced' operators, 2 islands, migration every
            % generation so that every code path is exercised
            numIslands = 2;
            eliteCount = 1; mutationRate = 1.00;
            fracMax = 0.30; sigma_mut = 0.30;
            migrationInterval = 1; migrationFraction = 0.50; mig_maxfrac = 0.50;
        otherwise
            error('Unknown case_type: %s\nChoose: fast | balanced | slow | local_minima | test', case_type);
    end
    assert(mod(popSize, numIslands) == 0, 'popSize must be divisible by numIslands');
    islandPopSize = popSize / numIslands;
    assert(mod(islandPopSize, 2) == 0, 'popSize/numIslands must be even (pairwise crossover)');
    assert(eliteCount < islandPopSize, 'eliteCount must be smaller than the island population');

    % --- seed: the Stage-3 binary optimum (best_of_run.adj) ---------------
    assert(exist(binary_file, 'file') == 2, 'piga_sparse data not found:\n  %s', binary_file);
    D = load(binary_file, 'best_of_run', 'M');
    assert(isfield(D, 'best_of_run') && isfield(D.best_of_run, 'adj'), ...
        'best_of_run.adj missing in %s', binary_file);
    assert(D.M == M, 'M = %d requested but the binary file has M = %d', M, D.M);
    A = sparse(double(D.best_of_run.adj ~= 0));
    A = A + A.';                          % stored strict-upper -> symmetric
    assert(nnz(diag(A)) == 0, 'binary optimum has self-couplings');
    assert(all(nonzeros(A) == 1), 'binary optimum is not 0/1 after symmetrization (overlapping upper and lower entries)');
    binary_best = spones(triu(A, 1));     % strict-upper support, as in makeW
    binary_best_S = D.best_of_run.val;
    binary_best_gen = D.best_of_run.gen;
    clear D A

    [idx_top, ~] = getLinks(binary_best, M, useSparse);
    L_top = numel(idx_top);
    [link_r, link_c] = ind2sub([M M], idx_top);
    budget = budget_frac * kappa * L_top;       % rho * K0, K0 = kappa * L
    budget_tag = sprintf('bfrac_%g', budget_frac);
    fprintf(['support of binary best: L = %d links (chi = %.4f %%, mean degree %.2f); ' ...
        'budget = %.4f = %.2f x kappa*L (mean w = %.4f, binary w = %g, per-laser 2B/M = %.4f)\n'], ...
        L_top, 100*L_top/(M*(M-1)/2), 2*L_top/M, budget, budget_frac, budget/L_top, kappa, 2*budget/M);

    % --- detuning ---------------------------------------------------------
    std_w = 14;
    F = load(['../freq_disorders/M_',num2str(M),'/freq_disorder_M_',num2str(M), ...
              '_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);
    detuning = F.sorted_W;
    clear F

    % --- data I/O ---------------------------------------------------------
    data_dir = './data_piga_weighted_M1000';
    if ~exist(data_dir, 'dir'), mkdir(data_dir); end
    base_tag = sprintf('piga_weighted_M_%d_rngw_%d_kappa_%g_%s', M, num_rng_w, kappa, budget_tag);
    ckpt_path = fullfile(data_dir, sprintf('%s_ckpt.mat', base_tag));       % overwritten
    best_path = @(g) fullfile(data_dir, sprintf('%s_gen_%d_best.mat', base_tag, g));
    final_path = fullfile(data_dir, sprintf('%s_final.mat', base_tag));

    % ---- parallel pool (same policy as piga_sparse_binary) --------------
    phys = feature('numcores');
    hasPCT = exist('gcp', 'file') == 2;

    if ~hasPCT || M <= 64
        wantN = 0;
    elseif M < 500
        wantN = min([n_cores, phys, 50]);
    elseif M < 800
        wantN = min([n_cores, phys, 80]);
    else
        wantN = min([n_cores, phys, 100]);     % M = 1000: n_cores = 40 passes
    end
    fprintf('parpool: n_cores = %d, physical cores = %d, PCT = %d -> %d workers\n', ...
        n_cores, phys, hasPCT, wantN);

    pool = [];
    if hasPCT, pool = gcp('nocreate'); end

    if wantN == 0
        if ~isempty(pool), delete(pool); end
    else
        if isempty(pool) || pool.NumWorkers ~= wantN
            if ~isempty(pool), delete(pool); end
            c = parcluster('local');
            if c.NumWorkers < wantN, c.NumWorkers = wantN; end
            js = [tempname '_local_cluster_jobs'];
            mkdir(js);
            c.JobStorageLocation = js;
            parpool(c, wantN);
            pctRunOnAll('maxNumCompThreads(1);');
        end
    end

    % --- initial population or resume -------------------------------------
    islands = cell(numIslands, 1);
    fitnessScores = cell(numIslands, 1);
    best_fitness = zeros(numGenerations, 1);
    island_best = zeros(numIslands, numGenerations);
    gen_time = zeros(numGenerations, 1);

    if ~isempty(resume_file)
        assert(exist(resume_file, 'file') == 2, 'resume file not found:\n  %s', resume_file);
        R = load(resume_file);
        assert(R.M == M && R.num_rng_w == num_rng_w && R.kappa == kappa && ...
            abs(R.budget_frac - budget_frac) < 1e-12 && R.L_top == L_top && ...
            isequal(R.idx_top, idx_top) && R.popSize == popSize && ...
            R.numIslands == numIslands && strcmp(R.case_type, case_type), ...
            'resume file does not match this run (M, rngw, kappa, budget_frac, support, popSize, islands, case_type)');
        gen_start = R.gen;
        assert(gen_start < numGenerations, 'resume file is already at generation %d >= %d', gen_start, numGenerations);
        for i = 1:numIslands
            sel = find(R.pop_island == i);
            islands{i} = cell(numel(sel), 1);
            for k = 1:numel(sel)
                islands{i}{k} = makeW(idx_top, R.pop_w(:, sel(k)), M, useSparse);
            end
            fitnessScores{i} = R.pop_fit(sel);
        end
        best_fitness(1:gen_start) = R.best_fitness(1:gen_start);
        island_best(:, 1:gen_start) = R.island_best(:, 1:gen_start);
        gen_time(1:gen_start) = R.gen_time(1:gen_start);
        best_of_run = R.best_of_run;
        best_of_run.adj = makeW(idx_top, best_of_run.w, M, useSparse);
        S_init_uniform = R.S_init_uniform;
        rng(R.rng_state);
        clear R
        fprintf('Resumed from %s at generation %d (best so far %.6f)\n', resume_file, gen_start, best_of_run.val);
    else
        gen_start = 0;
        % ALL individuals on the SAME support (the binary optimum):
        % k = 1 exactly uniform, k > 1 jittered around uniform (no new links
        % ever -- makeW only places weights on idx_top)
        w_uniform = (budget/L_top) * ones(L_top, 1);
        initPop = cell(popSize, 1);
        initPop{1} = makeW(idx_top, w_uniform, M, useSparse);
        for k = 2:popSize
            w = enforceBudget(w_uniform .* max(1 + init_spread*randn(L_top,1), 0), budget);
            initPop{k} = makeW(idx_top, w, M, useSparse);
        end

        % --- initial fitness (weights are physical -> no kappa factor) ---
        t0 = tic;
        initFitness = evaluateFitness(initPop, detuning);   % parfor inside
        S_init_uniform = initFitness(1);   % binary support, uniform weights
        fprintf(['Generation 0: uniform-on-best-support S = %.4f, best init S = %.4f ' ...
            '(binary stored best = %.4f at gen %d, rho = %g), %d evaluations in %.1f s\n'], ...
            S_init_uniform, max(initFitness), binary_best_S, binary_best_gen, budget_frac, popSize, toc(t0));

        % --- island partitioning -----------------------------------------
        perm = randperm(popSize);
        for i = 1:numIslands
            idxs = perm((i-1)*islandPopSize + (1:islandPopSize));
            islands{i} = initPop(idxs);
            fitnessScores{i} = initFitness(idxs);
        end
        clear initPop initFitness

        [~, bI] = max(cellfun(@max, fitnessScores));
        [~, bJ] = max(fitnessScores{bI});
        best_of_run.val = fitnessScores{bI}(bJ);
        best_of_run.gen = 0;
        best_of_run.adj = islands{bI}{bJ};
        [~, best_of_run.w] = getLinks(best_of_run.adj, M, useSparse);
    end

    % --- GA loop ----------------------------------------------------------
    tic
    totalPop = numIslands * islandPopSize;

    for gen = gen_start+1:numGenerations
        tGen = tic;
        allOffspring = cell(totalPop, 1);
        sizes = zeros(numIslands, 1);
        ptr = 1;

        for i = 1:numIslands
            parents = selectParents(islands{i}, fitnessScores{i}, islandPopSize);
            offspring_i = performCrossover(parents, budget, M, useSparse);
            offspring_i = performMutation(offspring_i, mutationRate, fracMax, ...
                sigma_mut, budget, M, useSparse);
            ni = numel(offspring_i);
            sizes(i) = ni;
            allOffspring(ptr:ptr+ni-1) = offspring_i;
            ptr = ptr + ni;
        end

        fitness_all = evaluateFitness(allOffspring, detuning);  % parfor inside

        ptr = 1;
        for i = 1:numIslands
            ni = sizes(i);
            off_i = allOffspring(ptr:ptr+ni-1);
            fit_i = fitness_all(ptr:ptr+ni-1);
            ptr = ptr + ni;
            [islands{i}, fitnessScores{i}] = retainElite( ...
                islands{i}, off_i, fitnessScores{i}, fit_i, eliteCount);
        end

        if mod(gen, migrationInterval) == 0
            [islands, fitnessScores] = performMigrationPerturbBest(islands, ...
                fitnessScores, migrationFraction, mig_maxfrac, sigma_mut, ...
                budget, detuning, M, useSparse);
        end

        island_best(:, gen) = cellfun(@max, fitnessScores);
        best_fitness(gen) = max(island_best(:, gen));
        if best_fitness(gen) > best_of_run.val
            best_of_run.val = best_fitness(gen);
            best_of_run.gen = gen;
            [~, bI] = max(island_best(:, gen));
            [~, bJ] = max(fitnessScores{bI});
            best_of_run.adj = islands{bI}{bJ};
            [~, best_of_run.w] = getLinks(best_of_run.adj, M, useSparse);
        end

        gen_time(gen) = toc(tGen);
        fprintf('Generation %d: Best Fitness = %.4f (islands %s), GenTime = %.3f s\n', ...
            gen, best_fitness(gen), mat2str(island_best(:, gen).', 4), gen_time(gen));

        if mod(gen, ckpt_interval) == 0 || gen == numGenerations
            saveCheckpoint(ckpt_path, gen);     % full state, overwritten (resumable)
            % saveBest(best_path(gen), gen);    % (disabled) small per-checkpoint file with the best weights
        end
    end
    toc

    % final save (same content as a checkpoint, fixed file name)
    saveCheckpoint(final_path, numGenerations);

    w_best = best_of_run.w;
    fprintf('\n============================================================\n');
    fprintf('Weighted optimization complete. M = %d, rngw = %d, kappa = %g, rho = %g\n', M, num_rng_w, kappa, budget_frac);
    fprintf('Best <S>          = %.6f  at generation %d\n', best_of_run.val, best_of_run.gen);
    fprintf('Uniform baseline  = %.6f  (binary support, equal weights rho*kappa)\n', S_init_uniform);
    fprintf('Binary stored best= %.6f  (uniform weights kappa, Stage 3)\n', binary_best_S);
    fprintf('Budget check      : sum_upper(w) = %.6f  (target = %.6f = %.2f x kappa*L)\n', ...
        sum(w_best), budget, budget_frac);
    fprintf('Active links      : %d / %d  (w > 1e-8)\n', nnz(w_best > 1e-8), L_top);
    fprintf('Mean GenTime      : %.1f s over %d generations\n', mean(gen_time(gen_start+1:end)), numGenerations - gen_start);
    fprintf('============================================================\n');
    fprintf('Saved to: %s\n', final_path);

    % ---- nested: checkpoint writer (shares the workspace above) ---------
    function saveCheckpoint(path, g)
        % full population as an L x popSize weight matrix (link order idx_top)
        pop_w = zeros(L_top, popSize);
        pop_fit = zeros(popSize, 1);
        pop_island = zeros(popSize, 1);
        q = 0;
        for ii = 1:numIslands
            for kk = 1:numel(islands{ii})
                q = q + 1;
                pop_w(:, q) = getLinksOn(islands{ii}{kk}, idx_top);
                pop_fit(q) = fitnessScores{ii}(kk);
                pop_island(q) = ii;
            end
        end
        rng_state = rng;
        bor = struct('val', best_of_run.val, 'gen', best_of_run.gen, 'w', best_of_run.w);
        bf = best_fitness; ib = island_best; gt = gen_time;
        S = struct('gen', g, 'best_fitness', bf(1:g), 'island_best', ib(:, 1:g), ...
            'gen_time', gt(1:g), 'best_of_run', bor, ...
            'idx_top', idx_top, 'link_r', link_r, 'link_c', link_c, 'L_top', L_top, ...
            'pop_w', pop_w, 'pop_fit', pop_fit, 'pop_island', pop_island, 'rng_state', rng_state, ...
            'S_init_uniform', S_init_uniform, 'binary_best_S', binary_best_S, ...
            'budget', budget, 'budget_frac', budget_frac, 'M', M, 'num_rng_w', num_rng_w, ...
            'kappa', kappa, 'num_rng_ga', num_rng_ga, 'case_type', case_type, ...
            'popSize', popSize, 'numIslands', numIslands, 'numGenerations', numGenerations, ...
            'ckpt_interval', ckpt_interval, 'binary_file', binary_file, 'n_cores', n_cores, ...
            'saved_at', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
        tmp = [path '.tmp'];
        save(tmp, '-struct', 'S', '-v7.3');
        movefile(tmp, path, 'f');                 % atomic replace
        fprintf('  checkpoint gen %d -> %s (best %.6f at gen %d)\n', g, path, bor.val, bor.gen);
    end

    % ---- nested: small per-checkpoint file with the best individual ------
    function saveBest(path, g)
        bor = struct('val', best_of_run.val, 'gen', best_of_run.gen, 'w', best_of_run.w);
        bf = best_fitness; ib = island_best; gt = gen_time;
        B = struct('gen', g, 'best_fitness', bf(1:g), 'island_best', ib(:, 1:g), ...
            'gen_time', gt(1:g), 'best_of_run', bor, 'idx_top', idx_top, 'L_top', L_top, ...
            'S_init_uniform', S_init_uniform, 'binary_best_S', binary_best_S, ...
            'budget', budget, 'budget_frac', budget_frac, 'M', M, 'num_rng_w', num_rng_w, ...
            'kappa', kappa, 'num_rng_ga', num_rng_ga, 'case_type', case_type, 'popSize', popSize);
        save(path, '-struct', 'B');
    end
end

% ================= helpers (identical to piga_sparse_weighted.m) =================

function [idx, w] = getLinks(W, M, useSparse)
% Strict-upper links of W as linear indices + weights (column vectors).
    if useSparse
        [r, c, w] = find(W);            % W is strict upper sparse
    else
        [r, c, w] = find(triu(W, 1));   % W is full symmetric
    end
    idx = sub2ind([M M], r, c);
    w = full(w(:));
end

function w = getLinksOn(W, idx_top)
% Weights of W on the FIXED link list idx_top (0 where a link was clipped).
    w = full(W(idx_top));
    w = w(:);
end

function W = makeW(idx, w, M, useSparse)
% Rebuild the coupling matrix from strict-upper links (zeros are dropped,
% i.e. a link whose weight was clipped to 0 disappears -- never added).
    [r, c] = ind2sub([M M], idx);
    if useSparse
        W = sparse(r, c, w, M, M);      % strict upper
    else
        W = zeros(M, M);
        W(idx) = w;
        W = W + W.';                    % full symmetric
    end
end

function w = enforceBudget(w, budget)
% Rescale w >= 0 so that sum(w) = budget exactly (same as ga_hub.m).
    w = max(w, 0);
    cur = sum(w);
    if cur < 1e-15
        w = ones(numel(w), 1);          % degenerate individual -> uniform
        cur = numel(w);
    end
    w = w * (budget / cur);
end

function fitnessScores = evaluateFitness(population, detuning)
% Weights are the physical couplings -> evaluate W directly (no kappa).
    n = numel(population);
    fitnessScores = zeros(n,1);

    hasPool = exist('gcp','file') == 2 && ~isempty(gcp('nocreate'));
    if hasPool
       detC = parallel.pool.Constant(detuning);
       parfor i = 1:n
            det = detC.Value;
            fitnessScores(i) = calculateSpatialCoherence_sparse(det, population{i});
       end
    else
        for i = 1:n
            fitnessScores(i) = calculateSpatialCoherence_sparse(detuning, population{i});
        end
    end
end

function parents = selectParents(population, fitnessScores, popSize)
    % Robust roulette wheel selection (handles sum=0)
    s = sum(fitnessScores);
    if s <= 0 || any(~isfinite(fitnessScores))
        probs = ones(size(fitnessScores)) / numel(fitnessScores);
    else
        probs = fitnessScores / s;
    end
    cumProbs = cumsum(probs);
    r = rand(popSize,1);
    idx = arrayfun(@(x) find(cumProbs >= x, 1, 'first'), r);
    parents = population(idx);
end

function offspring = performCrossover(parents, budget, M, useSparse)
% Blend weights on the links SHARED by the two parents; every other link
% keeps its own weight. Each child inherits its parent's support, so no
% link is ever added. Budget repaired afterwards.
    np = numel(parents);
    offspring = cell(np, 1);
    for i = 1:2:np-1
        [idx1, w1] = getLinks(parents{i},   M, useSparse);
        [idx2, w2] = getLinks(parents{i+1}, M, useSparse);
        [~, a1, a2] = intersect(idx1, idx2);
        u = rand(numel(a1), 1);
        v1 = w1;  v2 = w2;
        v1(a1) = u .* w1(a1) + (1-u) .* w2(a2);
        v2(a2) = (1-u) .* w1(a1) + u .* w2(a2);
        offspring{i}   = makeW(idx1, enforceBudget(v1, budget), M, useSparse);
        offspring{i+1} = makeW(idx2, enforceBudget(v2, budget), M, useSparse);
    end
    if mod(np, 2) == 1
        offspring{np} = parents{np};
    end
end

function offspring = performMutation(offspring, mutationRate, fracMax, sigma_mut, budget, M, useSparse)
    for i = 1:numel(offspring)
        if rand >= mutationRate, continue; end
        frac = fracMax * rand;               % in [0, fracMax]
        offspring{i} = perturbWeights(offspring{i}, frac, sigma_mut, budget, M, useSparse);
    end
end

function W = perturbWeights(W, frac, sigma_mut, budget, M, useSparse)
% Relative Gaussian perturbation of a random subset of the EXISTING links,
% clipped at 0 and budget-repaired. Support can only shrink.
    [idx, w] = getLinks(W, M, useSparse);
    L = numel(w);
    nMut = max(1, round(L * frac));
    sel = randperm(L, nMut);
    w(sel) = w(sel) .* (1 + sigma_mut*randn(nMut, 1));
    W = makeW(idx, enforceBudget(w, budget), M, useSparse);
end

function [newPopulation, newFitnessScores] = retainElite(population, offspring, ...
        fitnessScores, fitnessScores_offspring, eliteCount)
    [~, sortedIdx] = sort(fitnessScores, 'descend');
    elite = population(sortedIdx(1:eliteCount));
    elite_fitness = fitnessScores(sortedIdx(1:eliteCount));
    [~, sortedIdx] = sort(fitnessScores_offspring, 'descend');
    offspring = offspring(sortedIdx(1:end-eliteCount));
    offspring_fitness = fitnessScores_offspring(sortedIdx(1:end-eliteCount));
    newPopulation = [elite; offspring];
    newFitnessScores = [elite_fitness; offspring_fitness];
end

function [islands, fitnessScores] = performMigrationPerturbBest(islands, ...
        fitnessScores, migrationFraction, mig_maxfrac, sigma_mut, ...
        budget, detuning, M, useSparse)
% Ring migration: perturbed copies of island i's best replace the worst
% individuals of island i+1 (weight analogue of performMigrationFlipBest).
    numIslands = numel(islands);
    for i = 1:numIslands
        nextIsland = mod(i, numIslands) + 1;
        popN = numel(islands{i});
        numMigrants = max(1, floor(popN * migrationFraction));

        [~, bestIdx] = max(fitnessScores{i});
        bestW = islands{i}{bestIdx};

        migrants = cell(numMigrants, 1);
        for m = 1:numMigrants
            frac = mig_maxfrac * rand;
            migrants{m} = perturbWeights(bestW, frac, sigma_mut, budget, M, useSparse);
        end
        migrants_fit = evaluateFitness(migrants, detuning);   % parfor inside

        [~, worstIdx] = sort(fitnessScores{nextIsland}, 'ascend');
        replace_idx = worstIdx(1:numMigrants);
        islands{nextIsland}(replace_idx) = migrants;
        fitnessScores{nextIsland}(replace_idx) = migrants_fit;
    end
end
