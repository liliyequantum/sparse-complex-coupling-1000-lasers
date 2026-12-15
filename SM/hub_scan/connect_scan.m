function connect_scan(M,num_rng_w,chi_start,chi_step,chi_end,kappa)
maxNumCompThreads(1);
addpath('../../')
useSparse = (M > 64);
% M = 24;
% num_rng_w = 1;
% chi_start = 0.2;
% chi_step = 0.1;
% chi_end = 0.3;
% kappa: coupling strength; adjacency entries are 0 or kappa
if nargin < 6
    kappa = 1;
end

std_w = 14;
chis = chi_start:chi_step:chi_end;  % or 0.05:0.05:0.95

[A_list, chi_real_array] = physics_informed_coupling_kappa(M, chis, kappa);

S_array = zeros(1,length(chis));
tic
for chi_idx = 1:length(chis)
    if useSparse
        adjMatrix = triu(sparse(double(A_list{chi_idx})),1);
    else
        adjMatrix = double(A_list{chi_idx});
    end

    data = load(['../../freq_disorders/M_',num2str(M),'/freq_disorder_M_',...
        num2str(M),'_num_rng_w_',num2str(num_rng_w),'_std_w_',num2str(std_w),'.mat']);
    detuning = data.sorted_W;

    ave_S = calculateSpatialCoherence_sparse(detuning, adjMatrix);
    S_array(chi_idx) = ave_S;
    disp(['progress: ',num2str(chi_idx/length(chis))])
end
toc

output_path = './data_connect_scan/';
if ~exist(output_path, 'dir')
    mkdir(output_path);
end
fname = sprintf('connect_scan_M_%d_rngw_%d_kappa_%g.mat', M,num_rng_w,kappa);
save(fullfile(output_path, fname),'chis','chi_real_array','A_list','S_array','kappa')

end

