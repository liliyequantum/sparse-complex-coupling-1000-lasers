%% table_rows_M100_M1000.m
% All four rows of SI Table S1 (Sec. S7-E) for the optimized binary networks
% at M = 100 (disorder rng 201) and M = 1000 (rng 701): mean and median of
% S(t) over the steady-state window [50,100] ns for
%   1. binary K                                  (run 1, from phase_transfer_run.m)
%   2. K e^{i(psi_q-psi_p)}, measured psi        (run 2, from phase_transfer_run.m)
%   3. binary K + output phases e^{-i psi_p}     (configuration B: run 1 re-integrated
%                                                 here and the saved psi applied to its fields)
%   4. K e^{i(psi_q-psi_p)}, psi predicted from  (run 3 'full' of predicted_phase_run.m)
%      the detunings and wbar
% plus, for the text of S7-E, the first-level prediction (detunings only) and
% the output-phase variants of rows 4 and 5.
% Reads: ./phase_transfer_results/phase_transfer_run_M{100,1000}_rng{201,701}.mat,
%   ./phase_transfer_results/predicted_phase_results.mat, ../freq_disorders/,
%   ../stage_3_piga_sparse/data_piga/, ../lk_dde23_sparse_phase_opt.m.  Prints only.
clear; addpath('../');
load('./phase_transfer_results/predicted_phase_results.mat','R');
cfg = {100, 201, 2, 'bin_M100_rng201'; 1000, 701, 32, 'bin_M1000_rng701'};
for ic = 1:2
    M = cfg{ic,1}; rng_ = cfg{ic,2}; cores = cfg{ic,3}; r = R(strcmp({R.tag}, cfg{ic,4}));
    S = load(sprintf('./phase_transfer_results/phase_transfer_run_M%d_rng%d.mat', M, rng_), 'S1','S3','psi','aveS1','aveS3','t_fine');
    F = load(sprintf('../freq_disorders/M_%d/freq_disorder_M_%d_num_rng_w_%d_std_w_14.mat', M, M, rng_)); W = F.sorted_W(:);
    D = load(sprintf('../stage_3_piga_sparse/data_piga/piga_sparse_M_%d_rng_%d_n_cores%d.mat', M, rng_, cores)); K = D.best_of_run.adj;
    if nnz(tril(K,-1)) == 0, K = K + K.'; end;  K = sparse(double(K ~= 0));
    sol = lk_run(W, K, []);  E = eval_fields(sol, S.t_fine, M); clear sol
    psi = S.psi(:);
    SB = @(p) abs(sum(exp(-1i*p).*E,1)).^2 ./ sum(abs(E).^2,1) ./ M;
    s3 = SB(psi); s4B = SB(r.psi_pred_full); s5B = SB(r.psi_pred_lead);
    fprintf('\nM = %d (rng %d)\n', M, rng_);
    fprintf('  1 binary K              : mean %.4f  median %.4f\n', S.aveS1, median(S.S1));
    fprintf('  2 K e^{i(psi_q-psi_p)}  : mean %.4f  median %.4f\n', S.aveS3, median(S.S3));
    fprintf('  3 binary + output psi   : mean %.4f  median %.4f\n', mean(s3), median(s3));
    fprintf('  4 predicted (Dp+wbar), in-cavity (run 3): mean %.4f  median %.4f\n', r.aveS_pred_full, r.medS_pred_full);
    fprintf('  4B predicted (Dp+wbar), output phases    : mean %.4f  median %.4f\n', mean(s4B), median(s4B));
    fprintf('  5 predicted (Dp only), in-cavity (run 3) : mean %.4f  median %.4f\n', r.aveS_pred_lead, r.medS_pred_lead);
    fprintf('  5B predicted (Dp only), output phases    : mean %.4f  median %.4f\n', mean(s5B), median(s5B));
end
function sol = lk_run(W, adjMatrix, init_phase)
    max_step = 1e-2;
    params.detuning = W;  params.M = length(W);  params.coupling_matrix = adjMatrix;
    N_bar = 1;  I_bar = 1;  tau = 3;
    params.freq_ref = 2*pi/tau;  params.tau_const = tau;  params.alpha = 5;
    params.N0 = 1.5e8/N_bar;  params.s = 2e-7*I_bar;  params.g = 1.5e-5;
    params.g_E = params.g*N_bar;  params.g_N = params.g*I_bar;
    params.gamma = 500;  params.gamma_n = 0.5;  params.gamma_n_noise = params.gamma_n/N_bar;
    params.j0 = 1/N_bar * 4 * params.gamma_n * (params.N0 * N_bar + params.gamma / params.g);
    params.sigma_init = 1;  params.usetriu = nnz(tril(adjMatrix,-1)) == 0;
    if ~isempty(init_phase), params.init_phase = init_phase; end
    sol = lk_dde23_sparse_phase_opt(max_step, params, 0);
end
function E = eval_fields(sol, t, M)
    E = complex(zeros(M, numel(t)));  blk = 10000;
    for a = 1:blk:numel(t), b = min(a+blk-1, numel(t));  Y = deval(sol, t(a:b));  E(:,a:b) = Y(1:M,:) + 1i*Y(M+1:2*M,:); end
end
