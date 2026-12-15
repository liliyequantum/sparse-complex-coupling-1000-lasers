%% 1. Setup and Data Loading
clear; clc; close all;

red_base = [0.85, 0.1, 0.1];
Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;
Bluish_green = [0 158 15]./255;
Deep_royal_purple = [123 102 179]./255;
red_base = [0.85, 0.1, 0.1];

M = 1000;
rngw = 703;
input_path = 'data_frac_scan_pro';
file_name = ['M_',num2str(M),'_rngw_',num2str(rngw),'.mat'];
full_path = fullfile(input_path, file_name);

% Load your data
if exist(full_path, 'file')
    data = load(full_path);
    chi_sel_values = data.chi_sel_values;
    frac_array = data.frac_array;
    S_cell = data.S_cell;
    S_max_array = data.S_max_array;
    frac_star_array = data.frac_star_array;
    [~,chi_sel_idx] = max(S_max_array);
    
    S_mat = S_cell{1,chi_sel_idx};
    frac_star = frac_star_array(1,chi_sel_idx);
    S_max = S_max_array(1,chi_sel_idx);
    S_orig = S_mat(1,1);
else
    error('Data file not found. Please check your paths.');
end

%% 2. Figure Creation and Beautiful Plotting
h = figure(1); clf;
set(h, 'Position', [100, 100, 800, 300], 'Color', 'w'); % Pure white background
hold on;

% Loop through each fraction to plot the 1000 scattered points
for fidx = 1:length(frac_array)
    frac_val = frac_array(fidx) * 100; % Convert to %
    S_data = S_mat(fidx, :);

    x_jitter = frac_val + (rand(size(S_data)) - 0.5) * 1.6;
    scatter(x_jitter, S_data, 14, Vermilion_orange, ...
        'filled', 'MarkerEdgeColor', 'none', ...
        'MarkerFaceAlpha', 0.013); 
end 

% Plot Baseline (Dashed Blue Line)
plot([0, 100], [S_orig, S_orig], '--', 'LineWidth', 2.5, 'Color', Deep_sky_blue); 
plot([0, 100], [0.8, 0.8], '--', 'LineWidth', 1, 'Color', [128 128 128]./256);
plot([0, 100], [0.9, 0.9], '--', 'LineWidth', 1, 'Color', [128 128 128]./256);
% Plot Optimal Point (Red X)
plot(frac_star*100, S_max, 'x', 'MarkerSize', 12, 'Color', red_base, 'LineWidth', 2);
%% 3. Professional Formatting (Matching Figure 2)
grid on;
ax = gca;
ax.GridAlpha = 0.05; % Subtle grid lines
xlabel('Frac. ($\%$)', 'Interpreter', 'latex');
ylabel('$\langle S \rangle$', 'Interpreter', 'latex');
xticks(0:20:100);
yticks(0:0.2:1);
xlim([0, 100]); 
ylim([0, 1]);

set(ax, ...
    'FontSize', 18, ...
    'FontName', 'Times New Roman', ... % Force academic font
    'TickLabelInterpreter', 'latex', ...
    'Box', 'on', ...                 % Clean border frame
    'LineWidth', 1, ...            % Thicker frame lines
    'Layer', 'top');                 % Ensures ticks stay visible above data


%% 4. High-Resolution Save
png_output_path = 'frac_scan_pro_plot';
if ~exist(png_output_path, 'dir'), mkdir(png_output_path); end

file_out = sprintf('frac_scan_M_%d_rngw_%d_chi_%g.png', M, rngw, chi_sel_values(chi_sel_idx));
full_save_path = fullfile(png_output_path, file_out);
% 
% % exportgraphics is superior to print/saveas for journals
exportgraphics(ax, full_save_path, 'Resolution', 600); 
% exportgraphics(ax, 'my_plot.emf'); 
% % fprintf('Figure saved beautifully to: %s\n', full_save_path);