clear;close all;
% --- Configuration ---
Ms = [100, 200, 300, 500, 800, 1000];
cores = [2, 11, 16, 16, 20, 32];
std_w = 14;

% --- Polished Color Palette (Multistage Gradient) ---
% Defining a professional sequence: Deep Blue -> Emerald -> Orange -> Purple
Deep_sky_blue    = [0, 114, 178]./255;
Bluish_green      = [0, 158, 115]./255; 
Vermilion_orange  = [213, 94, 0]./255;
Deep_royal_purple = [123, 102, 179]./255;

custom_colors = [Deep_sky_blue; Bluish_green; Vermilion_orange; Deep_royal_purple];
n_steps = length(Ms);
xq = linspace(1, size(custom_colors,1), n_steps);
color_map = interp1(1:size(custom_colors,1), custom_colors, xq);

% --- Figure Initialization ---
figure(1); clf; hold on;
set(gcf, 'Color', 'w', 'Position', [100, 100, 350, 300]); 

% --- Loop through each M ---
for i = 1:length(Ms)
    M = Ms(i);
    core_val = cores(i);
    
    % Adjust base_rng as needed for your file naming convention
    base_rng = (i-1)*100 + 201; 
    current_rng_list = [base_rng, base_rng+1, base_rng+2];
    
    temp_ave_S = []; 
    temp_std_S = [];
    x_axis = [];
    
    % --- Inner loop: Load and save each rng individually ---
    for r = 1:length(current_rng_list)
        rng_val = current_rng_list(r);
        try
            data_path = ['./data_noise_phase/data_noise_phase_M_', num2str(M), ...
                         '_rng_', num2str(rng_val), '_n_cores', num2str(core_val), '.mat'];
            data = load(data_path);
            
            % Averaging samples within the file if necessary
            temp_ave_S(r, :) = mean(data.ave_S_sample, 1);
            temp_std_S(r, :) = mean(data.std_S_sample, 1);
            x_axis = data.Rsps;
        catch ME
            fprintf('Could not load M=%d, rng=%d\n', M, rng_val);
        end
    end
    
    % --- Process and Plot Averaged Results ---
    if ~isempty(temp_ave_S)
        final_mean_S = mean(temp_ave_S, 1);
        final_std_S = mean(temp_std_S, 1); % Or std(temp_ave_S, 0, 1) for variation between seeds
        
        % 1. Plot Shaded Error Area (Ribbon)
        % This replaces the standard error bar to handle overlapping curves beautifully.
        x_conf = [x_axis, fliplr(x_axis)];
        y_conf = [(final_mean_S + final_std_S), fliplr(final_mean_S - final_std_S)];
        
        fill(x_conf, y_conf, color_map(i,:), ...
             'FaceAlpha', 0.12, ... % High transparency for overlap
             'EdgeColor', 'none', ...
             'HandleVisibility', 'off'); % Don't show the shade in the legend
        
        % 2. Plot Central Line and Markers
        plot(x_axis, final_mean_S, '-o', ...
             'Color', color_map(i,:), ...
             'MarkerFaceColor', color_map(i,:), ...
             'MarkerEdgeColor', 'w', ...
             'LineWidth', 1.5, ...
             'MarkerSize', 8, ...
             'DisplayName', ['$M = ', num2str(M), '$']);
    end
end

% --- Final Polished Formatting ---
xlabel('$R_{sp}\,(ns^{-1})$', 'Interpreter', 'latex');
ylabel('$\langle S \rangle$','Interpreter','latex');

% Zooming the Y-axis significantly reduces the "clumped" look of the curves
ylim([0.8, 1]); 
% xlim([min(x_axis), max(x_axis)]);
yticks([0.3,0.5,0.7,0.9,1])
grid on;
set(gca, 'GridAlpha', 0.15, 'MinorGridAlpha', 0.05, 'Layer', 'top');

set(gca, 'FontSize', 14, ...
         'TickLabelInterpreter', 'latex', ...
         'Box', 'on', ...
         'LineWidth', 1, ...
         'XMinorTick', 'on', ...
         'YMinorTick', 'on');

% Legend with title and multi-column layout
lgd = legend('show', 'Location', 'best', 'Interpreter', 'latex', 'NumColumns', 2);
title(lgd, 'System Size $M$', 'Interpreter', 'latex');
lgd.Box = 'off';
% axis tight
% Save the final high-resolution result
exportgraphics(gcf, 'myfigure.svg')