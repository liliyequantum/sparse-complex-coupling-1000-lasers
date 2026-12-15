clear; close all;
% SM figure: optimal connectivity chi* versus 1/(M-1) for Stages 1-2 and
% the ER benchmark, with linear fits. This is the former panel (b) of
% main-text Fig. 2 (fig2_scaling.m), moved to the SM (Sec. S3) when the
% weight-tuning budget panels took its place; the plotting is unchanged
% except that the figure is standalone and carries its own legend.

%% --- Configuration & Data Loading ---
Ms = [24, 50, 100, 200, 300, 500, 800, 1000];
num_w = 20;
num_w_frac = 3;
num_w_rand = 3;

chis_critical = zeros(length(Ms), num_w);
chis_critical_frac = zeros(length(Ms), num_w_frac);
chis_critical_rand = zeros(length(Ms), num_w_rand);

% 1. Connection Scan Data (Stage 1)
for Midx = 1:length(Ms)
    M = Ms(Midx);
    for widx = 1:num_w
        nrngw = (Midx-1)*100 + widx;
        data = load(['../../stage_1_2_connect_frac_scan/data_connect_scan/connect_scan_M_',num2str(M),'_rngw_',num2str(nrngw),'.mat']);
        [~, idx_max] = max(data.S_array);
        chis_critical(Midx,widx) = data.chi_real_array(idx_max);
    end
end

% 2. Fraction Scan Data (Stage 2)
for Midx = 1:length(Ms)
    M = Ms(Midx);
    for widx = 1:num_w_frac
        nrngw = (Midx-1)*100 + widx;
        data = load(['../../stage_1_2_connect_frac_scan/data_frac_scan_pro/M_',num2str(M),'_rngw_',num2str(nrngw),'.mat']);
        [~, idx_max] = max(data.S_max_array);
        chis_critical_frac(Midx,widx) = data.chi_sel_values(idx_max);
    end
end

% 3. Rand Scan Data (ER benchmark)
for Midx = 1:length(Ms)
    M = Ms(Midx);
    for widx = 1:num_w_rand
        nrngw = (Midx-1)*100 + widx;
        data = load(['../../stage_1_2_connect_frac_scan/data_random_coupling_scan/random_coupling_scan_M_',num2str(M),'_rngw_',num2str(nrngw),'.mat']);
        tmp = max(data.S_array, [], 2);
        [~, idx_max] = max(tmp);
        chis_critical_rand(Midx,widx) = data.chi_real_array(idx_max);
    end
end

% Compute Statistics
chis_c_ave_w = mean(chis_critical, 2);
chis_c_std_w = std(chis_critical, 0, 2);

chis_c_ave_w_frac = mean(chis_critical_frac, 2);
chis_c_std_w_frac = std(chis_critical_frac, 0, 2);

chis_c_ave_w_rand = mean(chis_critical_rand, 2);
chis_c_std_w_rand = std(chis_critical_rand, 0, 2);

%% --- Plotting ---
Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;
Benchmark_grey   = [150 150 150]./255;

hFig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 550 360]);

hold on;
x_vals = 1./(Ms - 1);

% Shaded error band helper: light fill between y-dy and y+dy
shade = @(x, y, dy, c) fill([x, fliplr(x)], [(y-dy)', fliplr((y+dy)')], c, ...
    'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');

% 1. Calculate Linear Fits
p1 = polyfit(x_vals, chis_c_ave_w, 1);
y1_fit = polyval(p1, x_vals);

p2 = polyfit(x_vals, chis_c_ave_w_frac, 1);
y2_fit = polyval(p2, x_vals);

p3 = polyfit(x_vals, chis_c_ave_w_rand, 1);
y3_fit = polyval(p3, x_vals);

% 2. Shaded error bands around the data means
shade(x_vals, chis_c_ave_w, chis_c_std_w, Deep_sky_blue);
shade(x_vals, chis_c_ave_w_frac, chis_c_std_w_frac, Vermilion_orange);
shade(x_vals, chis_c_ave_w_rand, chis_c_std_w_rand, Benchmark_grey);

% 3. Plot the Fitted Lines on top
e1 = plot(x_vals, y1_fit, '-', 'Color', Deep_sky_blue, 'LineWidth', 2);
e2 = plot(x_vals, y2_fit, '-', 'Color', Vermilion_orange, 'LineWidth', 2);
e3 = plot(x_vals, y3_fit, '-', 'Color', Benchmark_grey, 'LineWidth', 2);

% 4. Mean data points as semi-transparent filled dots
dot_alpha = 0.5; dot_size = 45;
scatter(x_vals, chis_c_ave_w, dot_size, Deep_sky_blue, 'filled', ...
    'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');
scatter(x_vals, chis_c_ave_w_frac, dot_size, Vermilion_orange, 'filled', ...
    'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');
scatter(x_vals, chis_c_ave_w_rand, dot_size, Benchmark_grey, 'filled', ...
    'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');

% Styling
grid on; ax1 = gca;
ax1.GridColor = [0.85 0.85 0.85]; ax1.GridAlpha = 0.5;
xlabel('$1/(M-1)$', 'Interpreter', 'latex', 'FontSize', 19);
ylabel('\chi^*', 'Interpreter', 'tex', 'FontName', 'Times New Roman', ...
    'FontAngle', 'italic', 'FontSize', 21);
set(ax1, 'FontSize', 18, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);

lgd = legend([e1, e2, e3], {'Stage 1', 'Stage 2', 'Benchmark'}, ...
    'Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 15);
lgd.Box = 'off';

xlim([min(x_vals), max(x_vals)]);

%% --- Export ---
exportgraphics(hFig, 'supp_connectivity_scaling_redrawn.pdf', 'ContentType', 'vector');
