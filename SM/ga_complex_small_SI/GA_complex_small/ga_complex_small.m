function ga_complex_small(alpha, tau, M, K_budget, num_rng_ga, case_type, ...
                            detuning_mode, detuning_input, ...
                            init_mode, n_warm, coupling_type,laser_type, ...
                            phase_symmetry)
% alpha = 2, tau = 1, M = 3, K_budget = 2, num_rng_ga = 1, case_type =
% 'test', dutuning_mode = 'manual', detuning_input = [-1.5, -0.5, 1.5],
% init_mode = 'random', n_warm = [], coupling_type = 'real' 
% piga_complex_small
%
% Island-model Genetic Algorithm to optimize a small complex laser coupling
% matrix K that maximizes the time-averaged synchronization order parameter <S>.
%
% =========================================================================
%  PHYSICS CONSTRAINTS ON K
%    - Zero diagonal:       K_ii = 0          (no self-coupling)
%    - Amplitude symmetry:  |K_ij| = |K_ji|
%    - Phase symmetry (phase_symmetry argument):
%        'symmetric'      K_ji = K_ij         (same complex value, NOT conj;
%                                              phase_ji = +phase_ij) [default]
%        'antisymmetric'  K_ji = conj(K_ij)   (Hermitian matrix;
%                                              phase_ji = -phase_ij)
%    - Fixed budget:        K = 1/(M*(M-1)) * sum_{i,j}|K_ij| = K_budget
%                           (normalized by total number of links)
%    - Sparsity emerges naturally as small amplitudes decay toward zero
%
%  COUPLING TYPE  (coupling_type argument)
%    'complex'  Complex-valued K_ij with independent amplitude and phase  [default]
%    'real'     Real non-negative K_ij; phase is fixed to zero
%
%  CHROMOSOME ENCODING
%    v  :  complex vector of length N = M*(M-1)/2  (upper-triangle of K)
%    K  :  reconstructed via  K(i,j) = K(j,i) = v(k)    [vec2mat]
%    Budget is enforced as a repair operator after every GA operation.
%
% =========================================================================
%  INPUTS
%   M              Number of lasers  (must be <= 10)
%   K_budget       Coupling budget (normalized):
%                    K = 1/(M*(M-1)) * sum_{i,j}|K_ij| = K_budget
%                  i.e. the mean absolute coupling over all directed links.
%   num_rng_ga     RNG seed for the GA  (reproducibility)
%   case_type      GA hyperparameter preset:
%                    'fast'          quick exploration, less precise
%                    'balanced'      default recommended choice
%                    'slow'          fine convergence, slow
%                    'local_minima'  high mutation to escape local optima
%                    'test'          tiny run to check code works
%
%   detuning_mode  How to obtain the frequency disorder vector:
%                    'manual'    detuning_input is an M x 1 real vector
%                    [rad/ns], in the ascending order (e.g. measured experimentally)
%                    'generate'  detuning_input is an integer rng seed;
%                                generates std_w=14 rad/ns Gaussian disorder
%                                (same method as freq_disorder_gen.m)
%                    'file'      detuning_input is the integer num_rng_w;
%                                loads from pre-generated file
%   detuning_input  See detuning_mode above. physical unit GHz, like [-1.5, -0.5, 1.5] GHz
%
%   init_mode      Initial population strategy:
%                    'random'  popSize random complex vectors on budget sphere.
%                              Fast setup; GA starts from scratch.
%                    'warm'    Evaluate n_warm random candidates first,
%                              keep top popSize by fitness as initial pop.
%                              GA starts from pre-screened solutions;
%                              costs n_warm DDE evaluations upfront.
%   n_warm         Number of candidates to pre-evaluate for warm start.
%                  Ignored when init_mode='random'.
%                  Recommended: 3*popSize to 5*popSize.
%   coupling_type  'complex' (default) : complex K_ij, GA evolves amplitude+phase
%                  'real'              : real K_ij >= 0, GA evolves amplitude only
%   phase_symmetry How the lower triangle is rebuilt from the chromosome
%                  (upper triangle); only meaningful for coupling_type='complex'
%                  (for 'real' both choices are identical):
%                  'symmetric' (default) : K_ji = K_ij       (complex-symmetric)
%                  'antisymmetric'       : K_ji = conj(K_ij) (Hermitian)
%                  Antisymmetric results are saved in a separate
%                  ga_<coupling>_antisym_alpha_*_tau_* directory so the two
%                  conventions never overwrite each other.
%
% =========================================================================
%  EXAMPLE CALLS
%   % 3 lasers, manual detuning, random init
%   piga_complex_small(2, 1.0, 3, 2, 1, 'balanced', 'manual', [0;-5.2;8.7], 'random', [], 'real')
%
%   % 5 lasers, generate detuning with seed 1, warm start (600 candidates)
%   piga_complex_small(2, 1.0, 5, 2, 1, 'balanced', 'generate', 1, 'warm', 600, 'complex')
%
%   % 5 lasers, load detuning from file num_rng_w=1, random init
%   piga_complex_small(2, 1.0, 5, 2, 1, 'fast', 'file', 1, 'random', [], 'complex')
%
% =========================================================================
%  REQUIRED FILES (all in same folder or on MATLAB path)
%   vcsel_calculateSpatialCoherence_complex.m
%   diode_calculateSpatialCoherence_complex.m
%   lk_dde23_noise_specified.m
% =========================================================================

    addpath('../')
    maxNumCompThreads(1); 
    assert(M <= 20,      'This code is designed for M <= 20.');
    assert(K_budget >= 0, 'K_budget must be positive.');

    assert(ismember(coupling_type, {'complex','real'}), ...
        'coupling_type must be ''complex'' or ''real''.');
    use_complex = strcmp(coupling_type, 'complex');
    fprintf('[Coupling] type = %s\n', coupling_type);

    if nargin < 13 || isempty(phase_symmetry); phase_symmetry = 'symmetric'; end
    assert(ismember(phase_symmetry, {'symmetric','antisymmetric'}), ...
        'phase_symmetry must be ''symmetric'' or ''antisymmetric''.');
    use_herm = strcmp(phase_symmetry, 'antisymmetric');
    if use_herm
        fprintf('[Phase] antisymmetric: K_ji = conj(K_ij)  (Hermitian)\n');
    else
        fprintf('[Phase] symmetric: K_ji = K_ij  (complex-symmetric)\n');
    end

    N = M*(M-1)/2;    % number of independent upper-triangular elements

    % --- Fixed tuning knob ---
    SPARSITY_THRESHOLD = 0.02;   % amplitudes < thr*RMS are zeroed before fitness eval

    % =====================================================================
    %  GA HYPERPARAMETERS
    % =====================================================================
    switch case_type
    case 'fast'
        numIslands = 4;
        if M <= 4
            popSize = 40;  numGenerations = 100;
            eliteCount = 1; mutationRate = 0.20;
            migrationInterval = 10; migrationFraction = 0.25; mig_maxfrac = 0.35;
            ampPerturbScale = 0.30; phasePerturbScale = pi/3;
        elseif M <= 7
            popSize = 80;  numGenerations = 200;
            eliteCount = 2; mutationRate = 0.15;
            migrationInterval = 12; migrationFraction = 0.20; mig_maxfrac = 0.30;
            ampPerturbScale = 0.20; phasePerturbScale = pi/4;
        else  % M=8~10
            popSize = 160; numGenerations = 400;
            eliteCount = 2; mutationRate = 0.15;
            migrationInterval = 15; migrationFraction = 0.20; mig_maxfrac = 0.30;
            ampPerturbScale = 0.20; phasePerturbScale = pi/4;
        end

    case 'balanced'
        numIslands = 4;
        if M <= 4
            popSize = 80;  numGenerations = 200;
            eliteCount = 2; mutationRate = 0.10;
            migrationInterval = 10; migrationFraction = 0.15; mig_maxfrac = 0.20;
            ampPerturbScale = 0.15; phasePerturbScale = pi/5;
        elseif M <= 7
            popSize = 120; numGenerations = 350;
            eliteCount = 3; mutationRate = 0.08;
            migrationInterval = 10; migrationFraction = 0.15; mig_maxfrac = 0.20;
            ampPerturbScale = 0.10; phasePerturbScale = pi/6;
        else  % M=8~10
            popSize = 200; numGenerations = 600;
            eliteCount = 4; mutationRate = 0.08;
            migrationInterval = 10; migrationFraction = 0.15; mig_maxfrac = 0.20;
            ampPerturbScale = 0.10; phasePerturbScale = pi/6;
        end

    case 'slow'
        numIslands = 4;
        if M <= 4
            popSize = 80;  numGenerations = 400;
            eliteCount = 3; mutationRate = 0.05;
            migrationInterval = 8;  migrationFraction = 0.10; mig_maxfrac = 0.12;
            ampPerturbScale = 0.08; phasePerturbScale = pi/8;
        elseif M <= 7
            popSize = 160; numGenerations = 600;
            eliteCount = 5; mutationRate = 0.04;
            migrationInterval = 6;  migrationFraction = 0.10; mig_maxfrac = 0.10;
            ampPerturbScale = 0.06; phasePerturbScale = pi/8;
        else  % M=8~10
            popSize = 200; numGenerations = 1000;
            eliteCount = 6; mutationRate = 0.04;
            migrationInterval = 5;  migrationFraction = 0.10; mig_maxfrac = 0.10;
            ampPerturbScale = 0.05; phasePerturbScale = pi/8;
        end

    case 'local_minima'
        numIslands = 4;
        if M <= 4
            popSize = 80;  numGenerations = 300;
            eliteCount = 2; mutationRate = 0.25;
            migrationInterval = 20; migrationFraction = 0.30; mig_maxfrac = 0.35;
            ampPerturbScale = 0.40; phasePerturbScale = pi/2;
        elseif M <= 7
            popSize = 160; numGenerations = 500;
            eliteCount = 3; mutationRate = 0.20;
            migrationInterval = 20; migrationFraction = 0.30; mig_maxfrac = 0.30;
            ampPerturbScale = 0.30; phasePerturbScale = pi/2;
        else  % M=8~10
            popSize = 200; numGenerations = 700;
            eliteCount = 4; mutationRate = 0.20;
            migrationInterval = 20; migrationFraction = 0.30; mig_maxfrac = 0.30;
            ampPerturbScale = 0.30; phasePerturbScale = pi/2;
        end

    case 'test'
        numIslands = 2;
        popSize = 8; numGenerations = 3;
        eliteCount = 1; mutationRate = 1.00;
        migrationInterval = 1; migrationFraction = 0.50; mig_maxfrac = 0.50;
        ampPerturbScale = 0.20; phasePerturbScale = pi/4;

    otherwise
        error('Unknown case_type: %s\nChoose: fast | balanced | slow | local_minima | test', case_type);
    end

    assert(mod(popSize, numIslands) == 0, 'popSize must be divisible by numIslands');
    islandPopSize = popSize / numIslands;

    % =====================================================================
    %  DETUNING  (frequency disorder vector, M x 1, unit: rad/ns)
    % =====================================================================
    rng(num_rng_ga, 'twister');    % set GA seed BEFORE detuning generation

    switch detuning_mode

        case 'manual'
            % User provides the detuning vector directly.
            detuning = 2*pi*detuning_input(:);
            assert(numel(detuning) == M, ...
                'detuning_input must have %d elements for M=%d', M, M);
            fprintf('[Detuning] manual input  |  mean=%.2f  std=%.2f rad/ns\n', ...
                    mean(detuning), std(detuning));

        case 'generate'
            % Generate Gaussian disorder on-the-fly (same as freq_disorder_gen.m).
            % detuning_input = integer rng seed, independent of GA seed.
            std_w    = 14;
            rng_save = rng;
            rng(detuning_input, 'twister');
            W        = std_w * randn(M, 1);
            [~, si]  = sort(W);
            detuning = W(si);
            rng(rng_save);
            fprintf('[Detuning] generated (seed=%d, std_w=%.1f rad/ns)\n', ...
                    detuning_input, std_w);

        case 'file'
            % Load from pre-generated file (freq_disorder_gen.m convention).
            std_w     = 14;
            num_rng_w = detuning_input;
            fpath = ['../freq_disorders/M_', num2str(M), ...
                     '/freq_disorder_M_', num2str(M), ...
                     '_num_rng_w_', num2str(num_rng_w), ...
                     '_std_w_', num2str(std_w), '.mat'];
            assert(exist(fpath,'file')==2, ...
                '[Detuning] File not found:\n  %s\nRun freq_disorder_gen.m first.', fpath);
            F        = load(fpath, 'sorted_W');
            detuning = F.sorted_W;
            clear F
            fprintf('[Detuning] loaded from file (num_rng_w=%d)\n', num_rng_w);

        otherwise
            error('Unknown detuning_mode: %s\nChoose: manual | generate | file', detuning_mode);
    end

    % =====================================================================
    %  OUTPUT PATH
    % =====================================================================
    
    if use_herm; sym_tag = '_antisym'; else; sym_tag = ''; end
    save_dir = sprintf('./%s_%s/ga_%s%s_alpha_%.1f_tau_%.1f',...
        laser_type, case_type, coupling_type, sym_tag, alpha, tau);

    if ~exist(save_dir,'dir'), mkdir(save_dir); end
    save_path = fullfile(save_dir, ...
        sprintf('ga_M_%d_K_%.3f_rng_%d_%s.mat', ...
        M, K_budget, num_rng_ga, init_mode));

    % =====================================================================
    %  INITIAL POPULATION
    %
    %  'random' : Sample popSize complex vectors uniformly on the budget
    %             sphere (amplitude Rayleigh, phase uniform [0,2pi)).
    %             No upfront DDE cost. GA explores from scratch.
    %
    %  'warm'   : Sample n_warm random candidates, evaluate all with the
    %             DDE solver, sort by <S>, and seed the GA with the top
    %             popSize individuals. GA starts near good solutions.
    %             Upfront cost: n_warm DDE evaluations (one-time).
    %             Recommended n_warm: 3*popSize to 5*popSize.
    % =====================================================================

    fprintf('\n[Init] mode = %s\n', init_mode);

    if strcmp(init_mode, 'random')

        initPop = cell(popSize, 1);
        for k = 1:popSize
            initPop{k} = randomChromosome(N, K_budget, use_complex);
        end
        fprintf('[Init] Generated %d random chromosomes.\n', popSize);
        initFitness = evaluateFitness(initPop, detuning, M, K_budget, SPARSITY_THRESHOLD, alpha, tau, use_complex, laser_type, use_herm);

    elseif strcmp(init_mode, 'warm')

        if isempty(n_warm) || n_warm <= popSize
            n_warm = 3 * popSize;
            fprintf('[Init] n_warm not specified or too small; set to 3*popSize = %d\n', n_warm);
        end
        fprintf('[Init] Evaluating %d random candidates for warm start...\n', n_warm);

        warmPool = cell(n_warm, 1);
        for k = 1:n_warm
            warmPool{k} = randomChromosome(N, K_budget, use_complex);
        end
        warmFitness = evaluateFitness(warmPool, detuning, M, K_budget, SPARSITY_THRESHOLD, alpha, tau, use_complex, laser_type, use_herm);

        [~, si]     = sort(warmFitness, 'descend');
        initPop     = warmPool(si(1:popSize));
        initFitness = warmFitness(si(1:popSize));

        fprintf('[Init] Warm start done.  Top <S>=%.4f  |  Bottom <S>=%.4f  (from %d candidates)\n', ...
                initFitness(1), initFitness(popSize), n_warm);
        clear warmPool warmFitness

    else
        error('Unknown init_mode: %s\nChoose: random | warm', init_mode);
    end

    % =====================================================================
    %  ISLAND PARTITIONING
    % =====================================================================
    perm = randperm(popSize);
    islands       = cell(numIslands, 1);
    fitnessScores = cell(numIslands, 1);
    for i = 1:numIslands
        idxs             = perm((i-1)*islandPopSize + (1:islandPopSize));
        islands{i}       = initPop(idxs);
        fitnessScores{i} = initFitness(idxs);
    end
    clear initPop initFitness

    % =====================================================================
    %  TRACK GLOBAL BEST
    % =====================================================================
    best_fitness     = zeros(numGenerations, 1);
    [~, bI]          = max(cellfun(@max, fitnessScores));
    [~, bJ]          = max(fitnessScores{bI});
    best_of_run.val  = fitnessScores{bI}(bJ);
    best_of_run.gen  = 0;
    best_of_run.vec  = islands{bI}{bJ};
    best_of_run.K    = vec2mat(islands{bI}{bJ}, M, use_herm);

    fprintf('\nGeneration 0 : Best <S> = %.6f\n', best_of_run.val);
    fprintf('Budget check  : 1/(M(M-1))*sum|K_ij| = %.6f  (target = %.6f)\n', ...
            sum(abs(best_of_run.K(:))) / (M*(M-1)), K_budget);

    % =====================================================================
    %  GA MAIN LOOP
    % =====================================================================
    tic
    totalPop = numIslands * islandPopSize;

    for gen = 1:numGenerations
        tGen = tic;

        allOffspring = cell(totalPop, 1);
        sizes        = zeros(numIslands, 1);
        ptr          = 1;

        for i = 1:numIslands

            % --- 1. Selection (fitness-proportionate / roulette wheel) ---
            parents = selectParents(islands{i}, fitnessScores{i}, islandPopSize);

            % --- 2. Crossover (amplitude-phase blend on complex vectors) ---
            offspring_i = performCrossover(parents, N, K_budget, use_complex);

            % --- 3. Mutation (amplitude + phase Gaussian perturbation) ---
            offspring_i = performMutation(offspring_i, mutationRate, ...
                ampPerturbScale, phasePerturbScale, K_budget, use_complex);

            ni                         = numel(offspring_i);
            sizes(i)                   = ni;
            allOffspring(ptr:ptr+ni-1) = offspring_i;
            ptr                        = ptr + ni;
        end

        % --- 4. Fitness evaluation ---
        fitness_all = evaluateFitness(allOffspring, detuning, M, K_budget, SPARSITY_THRESHOLD, alpha, tau, use_complex, laser_type, use_herm);

        % --- 5. Elitism: merge elite from previous generation with offspring ---
        ptr = 1;
        for i = 1:numIslands
            ni    = sizes(i);
            off_i = allOffspring(ptr:ptr+ni-1);
            fit_i = fitness_all(ptr:ptr+ni-1);
            ptr   = ptr + ni;
            [islands{i}, fitnessScores{i}] = retainElite( ...
                islands{i}, off_i, fitnessScores{i}, fit_i, eliteCount);
        end

        % --- 6. Migration (ring: island i -> island i+1) ---
        if mod(gen, migrationInterval) == 0
            [islands, fitnessScores] = performMigration( ...
                islands, fitnessScores, migrationFraction, mig_maxfrac, ...
                detuning, M, K_budget, SPARSITY_THRESHOLD, ...
                ampPerturbScale, phasePerturbScale, alpha, tau, use_complex, laser_type, use_herm);
        end

        % --- Track global best ---
        best_fitness(gen) = max(cellfun(@max, fitnessScores));
        if best_fitness(gen) > best_of_run.val
            best_of_run.val = best_fitness(gen);
            best_of_run.gen = gen;
            [~, bI] = max(cellfun(@max, fitnessScores));
            [~, bJ] = max(fitnessScores{bI});
            best_of_run.vec = islands{bI}{bJ};
            best_of_run.K   = vec2mat(islands{bI}{bJ}, M, use_herm);
        end

        dt = toc(tGen);
        fprintf('Generation %3d/%d : Best <S> = %.6f  (%.2f s)\n', ...
                gen, numGenerations, best_fitness(gen), dt);

        if mod(gen, 10) == 0
            save(save_path, 'gen','best_fitness','best_of_run', ...
                 'M','K_budget','num_rng_ga','case_type','phase_symmetry', ...
                 'detuning','-v7.3');
        end
    end
    toc

    % =====================================================================
    %  FINAL SUMMARY
    % =====================================================================
    K_opt = best_of_run.K;
    fprintf('\n============================================================\n');
    fprintf('Optimization complete.\n');
    fprintf('Phase symmetry: %s\n', phase_symmetry);
    fprintf('Best <S>      = %.6f  at generation %d\n', best_of_run.val, best_of_run.gen);
    fprintf('Budget check  : 1/(M(M-1))*sum|K_ij| = %.6f  (target = %.6f)\n', ...
            sum(abs(K_opt(:))) / (M*(M-1)), K_budget);
    fprintf('Non-zero couplings : %d / %d\n', nnz(abs(K_opt) > 1e-8)/2, N);
    fprintf('\nAmplitude |K_ij| :\n');         disp(abs(K_opt));
    fprintf('Phase angle(K_ij)/(pi/2) :\n');  disp(angle(K_opt)/(pi/2));
    fprintf('============================================================\n');

    save(save_path, 'best_fitness','best_of_run', ...
         'M','K_budget','num_rng_ga','case_type','detuning','phase_symmetry','-v7.3');
    fprintf('Saved to: %s\n', save_path);
end


% =========================================================================
%  HELPER: CHROMOSOME ENCODING / DECODING
% =========================================================================

function v = randomChromosome(N, K_budget, use_complex)
% Random chromosome on the budget sphere.
% Complex: amplitude Rayleigh, phase uniform [0, 2*pi)
% Real:    amplitude Rayleigh, phase fixed to zero (non-negative reals)
    amps = abs(randn(N,1) + 1i*randn(N,1));
    if use_complex
        phases = 2*pi*rand(N,1);
        v      = enforceBudget(amps .* exp(1i*phases), K_budget, use_complex);
    else
        v = enforceBudget(amps, K_budget, use_complex);
    end
end

function v = enforceBudget(v, K_budget, use_complex)
% Rescale v so that 1/(M*(M-1)) * sum_{i,j}|K_ij| = K_budget.
% Since K is symmetric with zero diagonal, sum_{i,j}|K_ij| = 2*sum(|v|),
% so the constraint becomes: 2*sum(|v|) / (M*(M-1)) = K_budget
% => sum(|v|) = K_budget * M*(M-1) / 2
% We infer M from N = M*(M-1)/2  =>  M*(M-1) = 2*N.
% Therefore the target L1 norm of v is:  K_budget * N.
    N      = numel(v);
    M=(1+sqrt(1+8*N))/2;        % recover M from N = M(M-1)/2
    target=K_budget*M/2;        % => Σ_ij K_ij = K_budget*M, i.e. (1/M)Σ_ij K_ij = K_budget
    cur    = sum(abs(v));
    if cur < 1e-15
        if use_complex
            v = randn(N,1) + 1i*randn(N,1);
        else
            v = abs(randn(N,1));
        end
        cur = sum(abs(v));
    end
    v = v * (target / cur);
    if ~use_complex
        v = abs(v);
    end
end

function v = enforceSparsity(v, K_budget, thr_frac, use_complex)
% Zero amplitudes below thr_frac * mean_amplitude, then renormalize.
% Elements the GA drives small get cleanly zeroed before DDE evaluation.
    M=(1+sqrt(1+8*numel(v)))/2;
    mean_amp = K_budget./(M-1);   % budget = mean |k_ij|, so threshold relative to it
    v(abs(v) < thr_frac * mean_amp) = 0;
    if any(v ~= 0)
        v = enforceBudget(v, K_budget, use_complex);
    else
        v = randomChromosome(numel(v), K_budget, use_complex);
    end
end


function K = vec2mat(v, M, use_herm)
% Upper-triangular complex vector -> full M x M matrix.
% Phase symmetry of the lower triangle (phase_symmetry argument):
%   use_herm = false : K(j,i) = v(idx)        complex-symmetric ('symmetric')
%   use_herm = true  : K(j,i) = conj(v(idx))  Hermitian        ('antisymmetric')
    K   = zeros(M, M);
    idx = 0;
    for i = 1:M
        for j = i+1:M
            idx    = idx + 1;
            K(i,j) = v(idx);
            if use_herm
                K(j,i) = conj(v(idx));
            else
                K(j,i) = v(idx);
            end
        end
    end
end


function v = mat2vec(K, M)
% Extract upper-triangular elements from M x M matrix into complex vector.
    N   = M*(M-1)/2;
    v   = zeros(N, 1, 'like', 1+1i);
    idx = 0;
    for i = 1:M
        for j = i+1:M
            idx    = idx + 1;
            v(idx) = K(i,j);
        end
    end
end


% =========================================================================
%  HELPER: FITNESS EVALUATION
% =========================================================================
function scores = evaluateFitness(population, detuning, M, K_budget, thr, alpha, tau, use_complex, laser_type, use_herm)
    n      = numel(population);
    scores = zeros(n, 1);
    for i = 1:n
        v         = enforceSparsity(population{i}, K_budget, thr, use_complex);
        Kf        = vec2mat(v, M, use_herm);
        if strcmpi(laser_type, 'diode')
            scores(i) = diode_calculateSpatialCoherence_complex(detuning, Kf, alpha, tau);
        elseif strcmpi(laser_type, 'vcsel')
            scores(i) = vcsel_calculateSpatialCoherence_complex(detuning, Kf, alpha, tau);
        elseif strcmpi(laser_type, 'kuramoto')                                      % <-- ADD
            scores(i) = kuramoto_calculateSpatialCoherence_complex(detuning, Kf, alpha, tau);  % <-- ADD
        else                                                                        % <-- ADD
            error('Unknown laser_type: %s (use diode | vcsel | kuramoto)', laser_type); % <-- ADD
        end
    end
end


% =========================================================================
%  HELPER: SELECTION  (fitness-proportionate roulette wheel)
% =========================================================================

function parents = selectParents(population, fitnessScores, popSize)
    s = sum(fitnessScores);
    if s <= 0 || any(~isfinite(fitnessScores))
        probs = ones(size(fitnessScores)) / numel(fitnessScores);
    else
        probs = fitnessScores / s;
    end
    cumP    = cumsum(probs);
    r       = rand(popSize, 1);
    idx     = arrayfun(@(x) find(cumP >= x, 1, 'first'), r);
    parents = population(idx);
end


% =========================================================================
%  HELPER: CROSSOVER  (amplitude-phase arithmetic blend)
% =========================================================================

function offspring = performCrossover(parents, N, K_budget, use_complex)
% Pair parents -> two children by blending amplitude and phase separately.
%
% Complex mode:
%   Amplitude: amp_c = alpha*amp1 + (1-alpha)*amp2
%   Phase:     phi_c = phi1 + alpha * shortest_arc(phi1->phi2)
%   Shortest-arc interpolation avoids the 0/2pi wrapping discontinuity:
%     dphi = angle(exp(i*(phi2-phi1))) is always in (-pi, pi].
%
% Real mode:
%   Amplitude: same blend as above; phase is always zero.

    np        = numel(parents);
    offspring = cell(np, 1);

    for i = 1:2:np-1
        p1  = parents{i};
        p2  = parents{i+1};
        a   = rand(N, 1);

        amp1 = abs(p1);   amp2 = abs(p2);

        amp_c1 = a .* amp1 + (1-a) .* amp2;
        amp_c2 = (1-a) .* amp1 + a .* amp2;

        if use_complex
            phi1 = angle(p1); phi2 = angle(p2);
            dphi   = angle(exp(1i*(phi2 - phi1)));
            phi_c1 = phi1 + a .* dphi;
            phi_c2 = phi1 + (1-a) .* dphi;
            offspring{i}   = enforceBudget(amp_c1 .* exp(1i*phi_c1), K_budget, use_complex);
            offspring{i+1} = enforceBudget(amp_c2 .* exp(1i*phi_c2), K_budget, use_complex);
        else
            offspring{i}   = enforceBudget(amp_c1, K_budget, use_complex);
            offspring{i+1} = enforceBudget(amp_c2, K_budget, use_complex);
        end
    end

    if mod(np, 2) == 1
        offspring{np} = parents{np};
    end
end


% =========================================================================
%  HELPER: MUTATION  (amplitude + phase Gaussian perturbation)
% =========================================================================

function offspring = performMutation(offspring, mutRate, ampScale, phiScale, K_budget, use_complex)
% Each individual is mutated with probability mutRate.
% A random fraction (10%-60%) of its elements are perturbed:
%   Amplitude: relative Gaussian perturbation, clamped to >= 0
%   Phase:     additive Gaussian perturbation (complex mode only; skipped for real)
% Additionally, one random element is zeroed with prob 0.10
% (sparsity-inducing; budget renormalized afterward).

    for i = 1:numel(offspring)
        if rand >= mutRate, continue; end

        v    = offspring{i};
        N    = numel(v);
        frac = 0.1 + 0.5*rand;
        mask = rand(N,1) < frac;
        nM   = sum(mask);
        if nM == 0, continue; end

        amp = abs(v);

        % Amplitude: relative Gaussian, clamp to >= 0
        amp(mask) = max(0, amp(mask) .* (1 + ampScale * randn(nM,1)));

        if use_complex
            phi = angle(v);
            % Phase: additive Gaussian, fully unconstrained
            phi(mask) = phi(mask) + phiScale * randn(nM,1);
        end

        % Sparsity-inducing: zero out one random element with prob 0.10
        if rand < 0.10
            amp(randi(N)) = 0;
        end

        if use_complex
            offspring{i} = enforceBudget(amp .* exp(1i*phi), K_budget, use_complex);
        else
            offspring{i} = enforceBudget(amp, K_budget, use_complex);
        end
    end
end


% =========================================================================
%  HELPER: ELITISM
% =========================================================================

function [newPop, newFit] = retainElite(population, offspring, fitPop, fitOff, eliteCount)
    [~, si]  = sort(fitPop, 'descend');
    elite    = population(si(1:eliteCount));
    eliteFit = fitPop(si(1:eliteCount));

    [~, so]  = sort(fitOff, 'descend');
    rest     = offspring(so(1:end-eliteCount));
    restFit  = fitOff(so(1:end-eliteCount));

    newPop = [elite; rest];
    newFit = [eliteFit; restFit];
end


% =========================================================================
%  HELPER: MIGRATION  (ring topology, mutate-best strategy)
% =========================================================================

function [islands, fitnessScores] = performMigration( ...
    islands, fitnessScores, migFrac, mig_maxfrac, ...
    detuning, M, K_budget, thr, ampScale, phiScale, alpha, tau, use_complex, laser_type, use_herm)
% Every migrationInterval generations:
%   - Take the best individual from island i
%   - Generate numMigrants perturbed copies (Gaussian amp + phase)
%   - Evaluate each with DDE solver
%   - Replace the worst numMigrants individuals in island i+1
% Ring: island 1->2->3->4->1

    numIslands = numel(islands);

    for i = 1:numIslands
        nextIsland  = mod(i, numIslands) + 1;
        popN        = numel(islands{i});
        numMigrants = max(1, floor(popN * migFrac));

        [~, bestIdx] = max(fitnessScores{i});
        bestVec      = islands{i}{bestIdx};
        N            = numel(bestVec);

        migrants     = cell(numMigrants, 1);
        migrants_fit = zeros(numMigrants, 1);

        for m = 1:numMigrants
            frac = mig_maxfrac * rand;
            v    = bestVec;
            mask = rand(N,1) < frac;
            nM   = sum(mask);
            if nM > 0
                amp       = abs(v);
                amp(mask) = max(0, amp(mask) .* (1 + ampScale*randn(nM,1)));
                if use_complex
                    phi       = angle(v);
                    phi(mask) = phi(mask) + phiScale*randn(nM,1);
                    v         = amp .* exp(1i*phi);
                else
                    v         = amp;
                end
            end
            v               = enforceBudget(v, K_budget, use_complex);
            Kf              = vec2mat(enforceSparsity(v, K_budget, thr, use_complex), M, use_herm);
            migrants{m}     = v;
            if strcmpi(laser_type, 'diode')
                migrants_fit(m) = diode_calculateSpatialCoherence_complex(detuning, Kf, alpha, tau);
            elseif strcmpi(laser_type, 'vcsel')
                migrants_fit(m) = vcsel_calculateSpatialCoherence_complex(detuning, Kf, alpha, tau);
            elseif strcmpi(laser_type, 'kuramoto')                                  % <-- ADD
                migrants_fit(m) = kuramoto_calculateSpatialCoherence_complex(detuning, Kf, alpha, tau); % <-- ADD
            else                                                                    % <-- ADD
                error('Unknown laser_type: %s (use diode | vcsel | kuramoto)', laser_type); % <-- ADD
            end
        end

        [~, worstIdx]                         = sort(fitnessScores{nextIsland}, 'ascend');
        replaceIdx                            = worstIdx(1:numMigrants);
        islands{nextIsland}(replaceIdx)       = migrants;
        fitnessScores{nextIsland}(replaceIdx) = migrants_fit;
    end
end