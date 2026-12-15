function piga_sparse(M, num_rng_w, num_rng_ga, n_cores, case_type)
% include num_rng_w
addpath('../')
    useSparse = (M > 64); % useSparse means sparse double upper triangular matrix; o.w. full double matrix for small M.
    % --- perf & determinism ---
    maxNumCompThreads(1);
                       
    rng(num_rng_ga, 'twister');                     
    
    % --- GA params ---
    popSize = 200;                                   
    numGenerations = 500;                            
    numIslands = 4;          % popSize/numIsland must be even  
    % if M < 300
    %     popSize = 200;                                   
    %     numGenerations = 500;                            
    %     numIslands = 4;          % popSize/numIsland must be even  
    % else
    %     popSize = 400;                                   
    %     numGenerations = 1000;                            
    %     numIslands = 4;          % popSize/numIsland must be even  
    % end
    % case_type = "local_minima";                              

    switch case_type                                
        case 'fast'
            mutationRate = 0.1;  eliteCount = 2;  migrationInterval = 15; migrationFraction = 0.2;
            fracMax = 0.30;  % <-- tune: e.g. 0.01 (gentle) to 0.3 (strong)
        case 'slow'
            mutationRate = 0.03; eliteCount = 8;  migrationInterval = 5;  migrationFraction = 0.05;
            fracMax = 0.30;  % <-- tune: e.g. 0.01 (gentle) to 0.3 (strong)
        case 'balanced'
            mutationRate = 0.05; eliteCount = 4;  migrationInterval = 10; migrationFraction = 0.1;
            fracMax = 0.30;  % <-- tune: e.g. 0.01 (gentle) to 0.3 (strong)
        case 'local_minima'
            eliteCount = 4;  
            mutationRate = 0.1;  fracMax = 0.10;  % <-- tune: e.g. 0.01 (gentle) to 0.3 (strong) in performMutation
            migrationInterval = 20;  migrationFraction = 0.3; mig_maxfrac = 0.2; % performMigrationFlipBest
        case 'large_lasers'
            eliteCount = 4;  %each island
            mutationRate = 0.05;  fracMax = 0.05;  % <-- tune: e.g. 0.01 (gentle) to 0.3 (strong) in performMutation
            migrationInterval = 20;  migrationFraction = 0.1; mig_maxfrac = 0.05; % performMigrationFlipBest
           
        case 'test'
            popSize = 4;                                   
            numGenerations = 2;                            
            numIslands = 2;          % popSize/numIsland must be even     
            eliteCount = 1;  
            mutationRate = 1;  fracMax = 0.30;  % <-- tune: e.g. 0.01 (gentle) to 0.3 (strong) in performMutation
            migrationInterval = 1;  migrationFraction = 0.5; mig_maxfrac = 0.5; % performMigrationFlipBest
    end

    % --- data I/O ---
                     
    save_path = ['./data_piga/piga_sparse_M_',num2str(M),'_rng_',num2str(num_rng_ga),'_n_cores',num2str(n_cores),'.mat'];  
    if ~exist('./data_piga','dir'), mkdir('./data_piga'); end                            

    % --- initial population from your top list ---
    src = fullfile('.','adjMatrix_rand_top',['adjMatrix_rand_top_M_',num2str(M),'_rngw_',num2str(num_rng_w),'.mat']);
    tmp = [tempname, '.mat'];
    copyfile(src, tmp);  % per-process local copy
    D = load(tmp, 'adjMatrix_rand_top','S_sorted');                 
    adjMatrix_rand_top = D.adjMatrix_rand_top(1:popSize);
    S_sorted = D.S_sorted(1:popSize);
    clear D
    delete(tmp);
    
    % --- detuning ---
    % num_rng_w = 1; 
    std_w = 14;     
    F = load(['../freq_disorders/M_',num2str(M),'/freq_disorder_M_',num2str(M), ...
              '_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);        
    detuning = F.sorted_W;
    clear F

    % --- island init ---
    assert(mod(popSize,numIslands)==0,'popSize must be divisible by numIslands');
    islandPopSize = popSize / numIslands;
    perm = randperm(popSize);   % shuffle indices 1..popSize
    islands = cell(numIslands,1);
    fitnessScores = cell(numIslands,1);
    for i = 1:numIslands
        idxs = perm( (i-1)*islandPopSize + (1:islandPopSize) );
    
        islands{i} = cell(islandPopSize,1);
        for k = 1:islandPopSize
            A = adjMatrix_rand_top{idxs(k)};
            if useSparse
                A = spones(triu(sparse(A),1));
            else
                A = double(A~=0);
            end
            islands{i}{k} = A;
        end
        fitnessScores{i} = S_sorted(idxs).';   % keep matched fitness
    end
    clear adjMatrix_rand_top S_sorted

    best_fitness = zeros(numGenerations, 1);                                             
    best_of_run.val = max(cellfun(@max, fitnessScores));                                  
    best_of_run.gen = 0;                                                                  
    [~, bI] = max(cellfun(@max, fitnessScores));                                          
    [~, bJ] = max(fitnessScores{bI});                                                     
    best_of_run.adj = islands{bI}{bJ};                                                    

    fprintf('Generation %d: Best Fitness = %.4f\n', 0, best_of_run.val);                     
    % ---- parallel pool (robust, no saveProfile) ----
    
    phys = feature('numcores');
    
    if M <= 64
        wantN = 0;
    elseif M < 500
        wantN = min([n_cores, phys, 50]);
    elseif M < 800
        wantN = min([n_cores, phys, 80]);
    else
        wantN = min([n_cores, phys, 100]);
    end
    
    pool = gcp('nocreate');
    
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

    % cOn = onCleanup(@() delete(gcp('nocreate')));                                   
 
    % --- GA loop ---
    tic
    totalPop = numIslands * islandPopSize;  % should equal popSize

    for gen = 1:numGenerations
        tGen = tic; 
        newIslands       = cell(numIslands, 1);
        newFitnessScores = cell(numIslands, 1);

        % --- selection / crossover / mutation per island (no fitness yet) ---
        allOffspring = cell(totalPop, 1);   % concatenated offspring of all islands
        sizes        = zeros(numIslands, 1);
        idx          = 1;

        for i = 1:numIslands
            % Selection
            parents = selectParents(islands{i}, fitnessScores{i}, islandPopSize);

            % Crossover
            offspring_i = performCrossover(parents, M, useSparse);      % cell

            % Weak Mutation
            offspring_i = performMutation(offspring_i, mutationRate, fracMax, useSparse);

            % Store for global evaluation
            ni = numel(offspring_i);
            sizes(i) = ni;
            allOffspring(idx:idx+ni-1) = offspring_i;
            idx = idx + ni;
        end

        fitness_all = evaluateFitness(allOffspring, detuning);  % parfor inside

        % --- split fitness back to islands and apply elitism ---
        idx = 1;
        for i = 1:numIslands
            ni = sizes(i);
            offspring_i        = allOffspring(idx:idx+ni-1);
            fitness_offspring_i = fitness_all(idx:idx+ni-1);
            idx = idx + ni;

            [newIslands{i}, newFitnessScores{i}] = retainElite( ...
                islands{i}, offspring_i, fitnessScores{i}, ...
                fitness_offspring_i, eliteCount);
        end

        % Synchronize
        islands       = newIslands;
        fitnessScores = newFitnessScores;

        % Migration (now will also update fitnessScores)
        if mod(gen, migrationInterval) == 0
            [islands, fitnessScores] = performMigrationFlipBest(islands, ...
                fitnessScores, migrationFraction, mig_maxfrac, detuning, useSparse); % parfor inside
        end

        % Track best
        best_fitness(gen) = max(cellfun(@max, fitnessScores));
        if best_fitness(gen) > best_of_run.val
            best_of_run.val = best_fitness(gen);
            best_of_run.gen = gen;
            [~, bI] = max(cellfun(@max, fitnessScores));
            [~, bJ] = max(fitnessScores{bI});
            best_of_run.adj = islands{bI}{bJ};
        end

        dt = toc(tGen);  % <--- time cost for this generation

        fprintf('Generation %d: Best Fitness = %.4f, GenTime = %.3f s\n', ...
                gen, best_fitness(gen), dt);

        % lightweight checkpoint (no history blobs)
        if mod(gen, 10) == 0
            save(save_path, 'gen','best_fitness','best_of_run','M','num_rng_ga','-v7.3');
        end
    end
    toc

    % final save
    save(save_path, 'best_fitness','best_of_run','M','num_rng_ga','-v7.3');              
end

% ================= helpers =================
function fitnessScores = evaluateFitness(population, detuning)
    n = numel(population);
    fitnessScores = zeros(n,1);

    hasPool = ~isempty(gcp('nocreate'));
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
        % fallback to uniform if invalid
        probs = ones(size(fitnessScores)) / numel(fitnessScores);
    else
        probs = fitnessScores / s;
    end
    cumProbs = cumsum(probs);
    r = rand(popSize,1);
    idx = arrayfun(@(x) find(cumProbs >= x, 1, 'first'), r);
    parents = population(idx);
end

function offspring = performCrossover(parents, M, useSparse)
    offspring = cell(numel(parents), 1);

    for i = 1:2:numel(parents)-1
        p1 = parents{i};
        p2 = parents{i+1};

        if useSparse
            shared  = find((p1~=0) & (p2~=0));          % already upper-tri
            p1_only = setdiff(find(p1), shared);
            p2_only = setdiff(find(p2), shared);

            pool = [p1_only; p2_only];
            if i==1
                fprintf("nnz(p1)=%d, nnz(p2)=%d, shared=%d, p1_only=%d, p2_only=%d\n", ...
                nnz(p1), nnz(p2), numel(shared), numel(p1_only), numel(p2_only));
                % assert(mod(numel(pool),2)==0,'p1_only No. must be equal to p2_only No.');
            end
            num_remaining = floor(numel(pool)/2);
            perm = randperm(numel(pool));
            add1 = pool(perm(1:num_remaining));
            add2 = pool(perm(num_remaining+1:2*num_remaining));

            idx1 = [shared; add1];
            [r1,c1] = ind2sub([M M], idx1);
            child1 = spones(sparse(r1,c1,1,M,M));       % strict upper by construction

            idx2 = [shared; add2];
            [r2,c2] = ind2sub([M M], idx2);
            child2 = spones(sparse(r2,c2,1,M,M));

        else
            % full symmetric
            shared  = find(triu((p1~=0) & (p2~=0), 1));
            p1_only = setdiff(find(triu(p1~=0,1)), shared);
            p2_only = setdiff(find(triu(p2~=0,1)), shared);

            pool = [p1_only; p2_only];
            num_remaining = floor(numel(pool)/2);
            perm = randperm(numel(pool));
            add1 = pool(perm(1:num_remaining));
            add2 = pool(perm(num_remaining+1:2*num_remaining));

            child1 = zeros(M,M);
            child2 = zeros(M,M);
            child1(shared) = 1; child2(shared) = 1;
            child1(add1)   = 1; child2(add2)   = 1;
            child1 = triu(child1,1); child1 = child1 + child1.';
            child2 = triu(child2,1); child2 = child2 + child2.';
     
        end

        offspring{i}   = child1;
        offspring{i+1} = child2;
    end
end

function offspring = performMutation(offspring, mutationRate, fracMax, useSparse)
    for i = 1:numel(offspring)
        if rand >= mutationRate, continue; end
        A = offspring{i};
        frac = fracMax * rand;                       % in [0, fracMax]
        seed = double(randi(intmax('uint32'), 1));   % deterministic w.r.t. global rng
        A2 = flip_random_sparse(A, frac, seed, useSparse);
        offspring{i} = A2;
    end
end

function [newPopulation,newFitnessScores] = retainElite(population, offspring, fitnessScores,...
     fitnessScores_offspring, eliteCount)
        % Retain the top elite individuals
        [~, sortedIdx] = sort(fitnessScores, 'descend');
        elite = population(sortedIdx(1:eliteCount));
        elite_fitness = fitnessScores(sortedIdx(1:eliteCount));
        [~, sortedIdx] = sort(fitnessScores_offspring, 'descend');
        offspring = offspring(sortedIdx(1:end-eliteCount));
        offspring_fitness = fitnessScores_offspring(sortedIdx(1:end-eliteCount));
        newPopulation = [elite; offspring];
        newFitnessScores =  [elite_fitness; offspring_fitness];
end

function [islands, fitnessScores] = performMigrationFlipBest(islands, ...
    fitnessScores, migrationFraction, mig_maxfrac, detuning, useSparse)
    numIslands = numel(islands);

    for i = 1:numIslands
        nextIsland = mod(i, numIslands) + 1;  % ring

        popN = numel(islands{i});
        numMigrants = max(1, floor(popN*migrationFraction));  % partial population

        % ---- pick BEST individual in current island ----
        [~, bestIdx] = max(fitnessScores{i});
        bestAdj = islands{i}{bestIdx};  % strict upper-tri sparse double

        % ---- generate random flip fractions (serial, deterministic w.r.t. rng state) ----
        fracs = mig_maxfrac*rand(numMigrants, 1);         % each in [0,1]
        seeds = randi(intmax('uint32'), numMigrants, 1, 'uint32');   % 每次调用会不同（随 RNG 状态推进）

        migrants = cell(numMigrants, 1);
        migrants_fit = zeros(numMigrants, 1);

        % ---- parallel evaluation of flipped variants ----
        hasPool = ~isempty(gcp('nocreate'));
        if hasPool
            wC = parallel.pool.Constant(detuning);
            adjC = parallel.pool.Constant(bestAdj);
            parfor m = 1:numMigrants
                A2 = flip_random_sparse(adjC.Value, fracs(m), double(seeds(m)), useSparse);
                migrants{m} = A2;
                migrants_fit(m) = calculateSpatialCoherence_sparse(wC.Value, A2);
            end
        else
            for m = 1:numMigrants
                A2 = flip_random_sparse(bestAdj, fracs(m), double(seeds(m)), useSparse);
                migrants{m} = A2;
                migrants_fit(m) = calculateSpatialCoherence_sparse(detuning, A2);
            end
        end

        % ---- replace WORST half in next island ----
        [~, worstIdx] = sort(fitnessScores{nextIsland}, 'ascend');
        replace_idx = worstIdx(1:numMigrants);

        islands{nextIsland}(replace_idx)       = migrants;
        fitnessScores{nextIsland}(replace_idx) = migrants_fit;
    end
end
