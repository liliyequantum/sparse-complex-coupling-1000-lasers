% MATLAB script to plot optimal coupling matrices, Mean, and Std (K_budget = 3)
clear; clc; close all;

% 1. Define target parameters
M = 20;
alpha = 5;
tau = 3;
laser_type = 'diode';
case_type = 'balanced';
init_mode = 'warm';
target_K = 7;
rng_seeds = 1:5;

% Choose which coupling type to investigate ('real' or 'complex')
coupling_type = 'real'; 
data_dir = sprintf('./%s_%s/ga_%s_alpha_%.1f_tau_%.1f', laser_type, case_type,...
    coupling_type, alpha, tau);

fprintf('======================================================\n');
fprintf('   K = %.2f | %s COUPLING | EXACT <S> SCORES   \n', target_K, upper(coupling_type));
fprintf('======================================================\n');

% Matrices to store all data for calculating mean and std later
all_K = NaN(M, M, length(rng_seeds));
all_S = NaN(1, length(rng_seeds));

% 2. Loop over the 5 RNG seeds and plot each individual matrix
for j = 1:length(rng_seeds)
    seed = rng_seeds(j);
    
    % Reconstruct filename
    filename = sprintf('ga_M_%d_K_%.3f_rng_%d_%s.mat', ...
                        M, target_K, seed, init_mode);
    filepath = fullfile(data_dir, filename);
    
    if ~exist(filepath, 'file')
        warning('File not found: %s', filepath);
        continue;
    end
    
    % Load the optimal matrix K and best fitness <S>
    data = load(filepath, 'best_of_run');
    K_opt = data.best_of_run.K;
    S_val = data.best_of_run.val;
    
    % Store absolute values for mean/std calculations
    all_K(:, :, j) = abs(K_opt);
    all_S(j) = S_val;
    
    % PRINT <S> to the command window
    fprintf('Seed %d : <S> = %.6f\n', seed, S_val);
    
    % 3. Plotting Individual Seeds
    f = figure(j);
    set(f, 'Color', 'w'); clf;
    set(f, 'Units', 'pixels', 'Position', [100 + (j-1)*50, 100 + (j-1)*50, 550, 500]);
    
    % Plot the original matrix directly
    imagesc(K_opt);
    
    % Colormap setup
    colormap(parula);
    
    % Colorbar setup
    cb = colorbar;
    cb.FontSize = 15;
    
    % Formatting
    xlabel('Laser No.', 'FontSize', 18);
    ylabel('Laser No.', 'FontSize', 18);
    
    % Title with LaTeX interpreter
    title_str = sprintf('Seed %d: $K_{pq}$ ($\\langle S \\rangle = %.4f$)', seed, S_val);
    title(title_str, 'Interpreter', 'latex', 'FontSize', 18);
    
    % Force axes to show integers
    xticks(1:M);
    yticks(1:M);
    set(gca, 'FontSize', 18, 'TickDir', 'out');
end
fprintf('======================================================\n');

% -------------------------------------------------------------------------
% 4. Calculate and Plot MEAN and STD Matrices
% -------------------------------------------------------------------------
% Calculate statistics across the 3rd dimension (ignoring missing NaN files)
mean_K = mean(all_K, 3, 'omitnan');
std_K  = std(all_K, 0, 3, 'omitnan');
mean_S = mean(all_S, 'omitnan');
std_S  = std(all_S, 'omitnan');

% Print overall stats
fprintf('Overall <S>  = %.6f +/- %.6f\n', mean_S, std_S);
fprintf('======================================================\n');

% === Plot Figure 6: MEAN Matrix ===
f6 = figure(6);
set(f6, 'Color', 'w'); clf;
set(f6, 'Units', 'pixels', 'Position', [700, 100, 350, 300]);

% Plot the mean matrix directly
imagesc(mean_K);
colormap(parula);
cb = colorbar;
cb.FontSize = 18;

xlabel('Laser No.', 'FontSize', 18);
ylabel('Laser No.', 'FontSize', 18);
title_str_mean = sprintf('Mean $|K_{pq}|$ ($\\langle S \\rangle = %.4f \\pm %.4f$)', mean_S, std_S);
% title('$\langle K_{pq}\rangle$', 'Interpreter', 'latex', 'FontSize', 3);
% xticks(1:M);
% yticks(1:M);
% set(gca, 'FontSize', 18, 'TickDir', 'out');
set(gca, ...
    'FontSize', 18, ...
    'FontName', 'Times New Roman', ... % Force academic font
    'TickLabelInterpreter', 'latex', ...
    'Box', 'on', ...                 % Clean border frame
    'LineWidth', 1, ...            % Thicker frame lines
    'Layer', 'top', ...
    'TickDir', 'out');  
exportgraphics(gca, 'my_plot.png', 'Resolution', 600); 

% === Plot Figure 7: STD Matrix ===
f7 = figure(7);
set(f7, 'Color', 'w'); clf;
set(f7, 'Units', 'pixels', 'Position', [700, 650, 550, 500]);

% Plot the std matrix directly
imagesc(std_K);
colormap(parula);
cb = colorbar;
cb.FontSize = 14;

xlabel('Laser No.', 'FontSize', 18);
ylabel('Laser No.', 'FontSize', 18);
title_str_std = sprintf('Std $|K_{pq}|$ ($\\langle S \\rangle = %.4f \\pm %.4f$)', mean_S, std_S);
title(title_str_std, 'Interpreter', 'latex', 'FontSize', 18);
xticks(1:M);
yticks(1:M);
set(gca, 'FontSize', 18, 'TickDir', 'out');