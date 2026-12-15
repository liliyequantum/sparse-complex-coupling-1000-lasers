% function freq_disorder_gen(M)
clear;
M_array = [24 50 100 200 300 500 800 1000]; % M Number of lasers in 1D array
rngwidx = 1;
freq_num_seeds = 100;
std_w = 14; % rad/ns
for i = 1:length(M_array)
    M = M_array(i);
    mkdir(['./M_',num2str(M)])
    
    for idx = 1:1:freq_num_seeds
        num_rng_w = rngwidx;    
        rngwidx = rngwidx + 1;
        rng(num_rng_w);

        W =  std_w* randn(M, 1);  % Disorder for each laser
        [~, sortIdx] = sort(W); % Get the sorted indices based on abs(W)
        sorted_W = W(sortIdx);       % Reorder W using the sorted indices
        save(['./M_',num2str(M),'/freq_disorder_M_',num2str(M),'_num_rng_w_',num2str(num_rng_w),...
            '_std_w_',num2str(std_w),'.mat'], 'sorted_W')
    end
   
 end
