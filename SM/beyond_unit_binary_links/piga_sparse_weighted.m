function piga_sparse_weighted(M, num_rng_w, kappa, chi_idx, num_rng_ga, n_cores, case_type, budget, rng_binary)
% Stage 4: island-model GA on the link WEIGHTS, seeded from the BEST
% binary matrix (final_pop{1}) of piga_sparse_binary at ONE (kappa, chi_idx).
%
% ALL individuals share the support of that single best binary matrix:
% individual 1 starts exactly uniform on it (weight budget/L per link),
% individuals 2..popSize are weight perturbations around it. Constraints,
% enforced after EVERY GA operation (crossover, mutation, migration):
%   * no new links: an individual can lose links (weight clipped to 0)
%     but never gain one -- crossover blends weights only on the links
%     SHARED with the partner, all other links keep their own weight;
%   * constant coupling budget: sum of upper-triangular weights == budget
%     exactly (weights >= 0, rescaled by enforceBudget as in ga_hub.m).
%
% INPUTS
%   M           number of lasers (100 here)
%   num_rng_w   detuning realization / hub_scan rngw (201 for M = 100)
%   kappa       coupling strength of the binary stage (0.5 | 1 | 1.5)
%   chi_idx     chi index of the binary stage (kappa 0.5 -> 23, 1 -> 11, 1.5 -> 8)
%   num_rng_ga  GA rng seed of THIS run
%   n_cores     parpool workers for fitness evaluation
%   case_type   'fast' | 'balanced' | 'slow' | 'local_minima' | 'test'
%   budget      total coupling budget = sum of upper-tri weights, held
%               constant during the run. Three forms:
%                 []          -> kappa*L of the binary optimum (same total
%                                coupling as the binary stage)
%                 0 < b <= 1  -> FRACTION of that baseline: budget =
%                                b * kappa * L (budget-scan mode; resolved
%                                against the seed data at run time, output
%                                tagged bfrac_<b>)
%                 b > 1       -> absolute budget (output tagged budget_<b>)
%               Per-laser budget = 2*budget/M (both coupling directions).
%   rng_binary  rng seed of the piga_sparse_binary run to seed from
%               (default: num_rng_ga). Use the BEST binary run per kappa:
%               kappa 0.5 -> rng 1, kappa 1 -> rng 3, kappa 1.5 -> rng 3.
%
% OUTPUT ./data_piga_gen_500/piga_sparse_weighted_M_..._budget_....mat
%
% EXAMPLE
%   piga_sparse_weighted(100, 201, 0.5, 23, 1, 16, 'balanced')
addpath('../../')
    useSparse = (M > 64);
    maxNumCompThreads(1);

    if nargin < 8, budget = []; end
    if nargin < 9, rng_binary = num_rng_ga; end

    rng(num_rng_ga, 'twister');

    % --- GA params ---
    popSize = 200;
    numGenerations = 500;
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
            popSize = 4; numGenerations = 2; numIslands = 2;
            eliteCount = 1; mutationRate = 1.00;
            fracMax = 0.30; sigma_mut = 0.30;
            migrationInterval = 1; migrationFraction = 0.50; mig_maxfrac = 0.50;
        otherwise
            error('Unknown case_type: %s\nChoose: fast | balanced | slow | local_minima | test', case_type);
    end
    assert(mod(popSize, numIslands) == 0, 'popSize must be divisible by numIslands');
    islandPopSize = popSize / numIslands;

    % --- seed: the single BEST binary matrix of piga_sparse_binary -------
    binary_file = sprintf('./data_piga_gen_500/piga_sparse_binary_M_%d_rngw_%d_kappa_%g_chi_idx_%d_rng_%d.mat', ...
        M, num_rng_w, kappa, chi_idx, rng_binary);
    assert(exist(binary_file,'file')==2, 'piga_sparse_binary data not found:\n  %s', binary_file);
    D = load(binary_file, 'final_pop', 'final_fitness');
    assert(isfield(D, 'final_pop') && isfield(D, 'final_fitness'), ...
        'final_pop/final_fitness missing in %s (re-run piga_sparse_binary)', binary_file);
    binary_best = D.final_pop{1};               % already sorted by fitness desc
    binary_best_S = D.final_fitness(1);
    clear D

    % budget resolution: [] -> baseline kappa*L; (0,1] -> fraction of the
    % baseline (budget scan); > 1 -> absolute value
    [idx_top, ~] = getLinks(binary_best, M, useSparse);
    L_top = numel(idx_top);
    if isempty(budget)
        budget_frac = 1;
        budget = kappa * L_top;
        budget_tag = sprintf('budget_%g', budget);
    elseif budget > 0 && budget <= 1
        budget_frac = budget;
        budget = budget_frac * kappa * L_top;
        budget_tag = sprintf('bfrac_%g', budget_frac);
    else
        budget_frac = budget / (kappa * L_top);
        budget_tag = sprintf('budget_%g', budget);
    end
    fprintf(['support of binary best: L = %d links; budget = %.4f = %.2f x baseline ' ...
        '(mean w = %.4f, binary w = %g, per-laser 2B/M = %.4f)\n'], ...
        L_top, budget, budget_frac, budget/L_top, kappa, 2*budget/M);

    % ALL individuals on the SAME support (the best binary matrix):
    % k = 1 exactly uniform, k > 1 jittered around uniform (no new links
    % ever -- makeW only places weights on idx_top)
    w_uniform = (budget/L_top) * ones(L_top, 1);
    initPop = cell(popSize, 1);
    initPop{1} = makeW(idx_top, w_uniform, M, useSparse);
    for k = 2:popSize
        w = enforceBudget(w_uniform .* max(1 + init_spread*randn(L_top,1), 0), budget);
        initPop{k} = makeW(idx_top, w, M, useSparse);
    end

    % --- detuning ---------------------------------------------------------
    std_w = 14;
    F = load(['../../freq_disorders/M_',num2str(M),'/freq_disorder_M_',num2str(M), ...
              '_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);
    detuning = F.sorted_W;
    clear F

    % --- data I/O ---------------------------------------------------------
    save_path = sprintf('./data_piga_gen_500/piga_sparse_weighted_M_%d_rngw_%d_kappa_%g_chi_idx_%d_rng_%d_%s.mat', ...
        M, num_rng_w, kappa, chi_idx, num_rng_ga, budget_tag);
    if ~exist('./data_piga_gen_500','dir'), mkdir('./data_piga_gen_500'); end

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
        wantN = min([n_cores, phys, 100]);
    end

    pool = [];
    if hasPCT, pool = gcp('nocreate'); end

    if wantN == 0
        if ~isempty(pool), delete(pool); end
    else
        if isempty(pool) || pool.NumWorkers ~= wantN
            if ~isempty(pool), delete(pool); end
            c = parcluster('local');
            js = [tempname '_local_cluster_jobs'];
            mkdir(js);
            c.JobStorageLocation = js;
            parpool(c, wantN);
            pctRunOnAll('maxNumCompThreads(1);');
        end
    end

    % --- initial fitness (weights are physical -> no kappa factor) -------
    initFitness = evaluateFitness(initPop, detuning);   % parfor inside
    S_init_uniform = initFitness(1);   % binary best support, uniform weights
    fprintf('Generation 0: uniform-on-best-support S = %.4f, best init S = %.4f (binary stored best = %.4f)\n', ...
        S_init_uniform, max(initFitness), binary_best_S);

    % --- island partitioning ---------------------------------------------
    perm = randperm(popSize);
    islands = cell(numIslands, 1);
    fitnessScores = cell(numIslands, 1);
    for i = 1:numIslands
        idxs = perm((i-1)*islandPopSize + (1:islandPopSize));
        islands{i} = initPop(idxs);
        fitnessScores{i} = initFitness(idxs);
    end
    clear initPop initFitness

    best_fitness = zeros(numGenerations, 1);
    [~, bI] = max(cellfun(@max, fitnessScores));
    [~, bJ] = max(fitnessScores{bI});
    best_of_run.val = fitnessScores{bI}(bJ);
    best_of_run.gen = 0;
    best_of_run.adj = islands{bI}{bJ};

    % --- GA loop ----------------------------------------------------------
    tic
    totalPop = numIslands * islandPopSize;

    for gen = 1:numGenerations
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

        best_fitness(gen) = max(cellfun(@max, fitnessScores));
        if best_fitness(gen) > best_of_run.val
            best_of_run.val = best_fitness(gen);
            best_of_run.gen = gen;
            [~, bI] = max(cellfun(@max, fitnessScores));
            [~, bJ] = max(fitnessScores{bI});
            best_of_run.adj = islands{bI}{bJ};
        end

        dt = toc(tGen);
        fprintf('Generation %d: Best Fitness = %.4f, GenTime = %.3f s\n', ...
            gen, best_fitness(gen), dt);

        if mod(gen, 10) == 0
            save(save_path, 'gen','best_fitness','best_of_run','S_init_uniform', ...
                'budget','budget_frac','L_top','M','num_rng_w','kappa','chi_idx', ...
                'num_rng_ga','rng_binary','case_type','-v7.3');
        end
    end
    toc

    % final save (population included for possible later stages)
    allPop = vertcat(islands{:});
    allFit = vertcat(fitnessScores{:});
    [final_fitness, ord] = sort(allFit, 'descend');
    final_pop = allPop(ord);
    save(save_path, 'best_fitness','best_of_run','S_init_uniform', ...
        'budget','budget_frac','L_top','M','num_rng_w','kappa','chi_idx', ...
        'num_rng_ga','rng_binary','case_type','final_pop','final_fitness','-v7.3');

    [~, w_best] = getLinks(best_of_run.adj, M, useSparse);
    fprintf('\n============================================================\n');
    fprintf('Weighted optimization complete. kappa = %g, chi_idx = %d\n', kappa, chi_idx);
    fprintf('Best <S>          = %.6f  at generation %d\n', best_of_run.val, best_of_run.gen);
    fprintf('Uniform baseline  = %.6f  (binary best support, equal weights)\n', S_init_uniform);
    fprintf('Binary stored best= %.6f\n', binary_best_S);
    fprintf('Budget check      : sum_upper(w) = %.6f  (target = %.6f = %.2f x kappa*L)\n', ...
        sum(w_best), budget, budget_frac);
    fprintf('Active links      : %d / %d  (w > 1e-8)\n', nnz(w_best > 1e-8), L_top);
    fprintf('============================================================\n');
    fprintf('Saved to: %s\n', save_path);
end

% ================= helpers =================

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
