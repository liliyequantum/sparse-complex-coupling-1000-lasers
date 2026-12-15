clear; close all;
addpath('../')
%% --- Configuration & Parameters ---
% M_array = [500];
% rngw_array = [501];
M_array = [500, 800, 1000];
rngw_array = [501, 502, 503; 
              601, 602, 603; 
              701, 702, 703];
num_stage = 4; % benchmark, Stage 1, Stage 2, Stage 3
[num_M, num_rngw] = size(rngw_array);

% Define Requirement Colors
Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;
Bluish_green = [0 158 15]./255;
Deep_royal_purple = [123 102 179]./255;
colors = [Deep_royal_purple;Deep_sky_blue; Vermilion_orange; Bluish_green];

% Marker types to distinguish Network Size (M)
% marker_types = {'o', 's'};
marker_types = {'o', 's', 'd'};

%% --- Pre-allocate Data Storage ---
ks_cell = cell(num_M, num_rngw, num_stage); 
p_k_cell = cell(num_M, num_rngw, num_stage); 

%% --- Data Loading & Processing ---
fprintf('Loading and processing degree distributions...\n');
tic
for Midx = 1:num_M
    M = M_array(Midx); 
    disp(['M = ',num2str(M)])
    for widx = 1:num_rngw
        
        rngw = rngw_array(Midx,widx);
        
        % Dynamic core count logic based on M
        if M >= 1000; cores = 32; elseif M >= 800; cores = 20; else; cores = 16; end
        
        % Benchmark data Data
        % if M == 1000
        %     ks_cell{Midx,widx,1} = NaN;
        %     p_k_cell{Midx,widx,1} = NaN;
        % else
            d1 = load(sprintf('../stage_1_2_connect_frac_scan/data_random_coupling_scan/random_coupling_scan_M_%d_rngw_%d.mat',M,rngw));
            [S_rand_max, S_max_idx_col] = max(d1.S_array, [], 2);
            [~,S_max_idx_row] = max(S_rand_max);
            [A_list, ~] = random_coupling(M, rngw, d1.chis, 100);
            A = A_list{S_max_idx_row,S_max_idx_col(S_max_idx_row)};
            [ks_cell{Midx,widx,1}, p_k_cell{Midx,widx,1}] = degree_distribution(A);
        % end

        % Stage 1 Data
        d2 = load(['../stage_1_2_connect_frac_scan/data_connect_scan/connect_scan_M_',num2str(M),'_rngw_',num2str(rngw),'.mat']);
        [~,midx] = max(d2.S_array);
        [ks_cell{Midx,widx,2}, p_k_cell{Midx,widx,2}] = degree_distribution(d2.A_list{midx,1});
        
        % Stage 2 Data
        d3 = load(sprintf('./adjMatrix_rand_top/adjMatrix_rand_top_M_%d_rngw_%d.mat',M,rngw));
        [ks_cell{Midx,widx,3}, p_k_cell{Midx,widx,3}] = degree_distribution(d3.adjMatrix_rand_top{1,1});
        
        % Stage 3 Data
        d4 = load(sprintf('./data_piga/piga_sparse_M_%d_rng_%d_n_cores%d.mat',M,rngw,cores));
        [ks_cell{Midx,widx,4}, p_k_cell{Midx,widx,4}] = degree_distribution(d4.best_of_run.adj);

       disp(['rngw = ',num2str(rngw)])
    end
end
toc

clear A_list
save('network_plot.mat','-v7.3')
%% --- Publication Quality Plotting ---
stage_labels = {'Benchmark', 'Stage 1', 'Stage 2', 'Stage 3'};
h = figure('Color', 'w', 'Position', [100, 100, 500, 600]); 
t = tiledlayout(num_stage, 1, 'TileSpacing', 'none', 'Padding', 'loose');

k_master = (1:1000)'; % Common degree vector for averaging

for sidx = 1:num_stage
    ax = nexttile;
    hold on;
    
    current_color = colors(sidx, :); 
    legend_handles = [];
    
    for Midx = 1:num_M
        % --- Averaging across the 3 seeds (rngw) ---
        pk_collector = zeros(length(k_master), num_rngw);
        for widx = 1:num_rngw
            % Check if data exists and has at least 2 points
            ks_data = ks_cell{Midx,widx,sidx};
            pk_data = p_k_cell{Midx,widx,sidx};
            
            if ~any(isnan(ks_data)) && length(ks_data) > 1
                % Interpolate to align raw degree counts to the master k-vector
                pk_collector(:, widx) = interp1(ks_data, pk_data, k_master, 'nearest', 0);
            else
                % If data is missing (like M=1000 Benchmark), fill with NaN to ignore in mean
                pk_collector(:, widx) = NaN;
            end
        end
        
        avg_pk = mean(pk_collector, 2);
        std_pk = std(pk_collector, 0, 2);
        
        % Filter for log-log compatibility
        idx = (avg_pk > 1e-6); 
        x = k_master(idx);
        y = avg_pk(idx);
        err = std_pk(idx);
        
        % 1. Plot Shaded Error Cloud (Mean +/- 1 Std Dev)
        x_fill = [x; flipud(x)];
        y_fill = [y + err; flipud(max(1e-7, y - err))]; 
        fill(x_fill, y_fill, current_color, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        
        % 2. Plot Average Distribution with distinct markers for M
        % logspace used for MarkerIndices to keep spacing clean on log-scale
        m_indices = round(logspace(0, log10(length(x)), 25)); 
        
        p = loglog(x, y, 'LineStyle', 'none', 'Marker', marker_types{Midx}, ...
            'Color', current_color, 'LineWidth', 2, 'MarkerSize', 8, ...
            'MarkerFaceColor', 'none', 'MarkerEdgeColor', current_color, ...
            'MarkerIndices', m_indices, ...
            'DisplayName', sprintf('$M = %d$', M_array(Midx)));
            
        legend_handles = [legend_handles p];
    end
    
    % --- Axis Aesthetics ---
    set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 18, ...
             'TickLabelInterpreter', 'latex', 'LineWidth', 1.2, ...
             'TickDir', 'in', 'Box', 'on', 'XMinorGrid', 'on', 'YMinorGrid', 'on');
    grid on; 
    ax.GridColor = [0.85 0.85 0.85]; % Light grey color
    ax.GridAlpha = 0.4;             % Higher transparency
    ax.LineWidth = 0.5;             % Thinner axis lines (optional)
    
    ylabel('$P(k)$', 'Interpreter', 'latex', 'FontSize', 18);
    yticks([1e-3,1e-2,1e-1])
    xticks([1e0, 1e1,1e2,1e3])
    xlim([1e0, 1e3]); ylim([1e-4, 1e0]);
    
    % --- Legend with Stage-Specific Coloring ---
    lgd = legend(legend_handles, 'Location', 'northeast', 'Interpreter', 'latex', 'FontSize', 10);
    title(lgd, stage_labels{sidx});
    
    % Force legend text and title to match the Stage color
    lgd.TextColor = current_color;
    lgd.Title.Color = current_color;
    
    % Hide X-labels for top panels to share the axis
    if sidx < num_stage
        xticklabels([]);
    else
        xlabel('$k$', 'Interpreter', 'latex', 'FontSize', 18);
    end
end

% Export High-Resolution Figure
fprintf('Saving figure to Averaged_Degree_Distributions.png...\n');
% exportgraphics(h, 'my_plot.png', 'Resolution', 800);
exportgraphics(h, 'my_plot.emf'); % For Windows/Office

%% --- Helper Function ---
function [ks, p_k] = degree_distribution(A)
    % Ensure binary symmetric matrix with zero diagonal
    A = double(A ~= 0); 
    A(1:size(A,1)+1:end) = 0; 
    if ~isequal(A, A.'); A = double((A + A.') > 0); end 
    
    % Calculate degree P(k)
    k = sum(A, 2);
    max_k = max(k);
    counts = accumarray(k + 1, 1, [max_k + 1, 1]);
    p_k = counts / numel(k);
    ks = (0:max_k).';
end