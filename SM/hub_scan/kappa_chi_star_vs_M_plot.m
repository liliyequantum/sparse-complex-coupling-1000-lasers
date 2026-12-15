clear;clc;close all;
% For each laser number M, load the connect_scan data for kappa = 0.5:0.1:1.5,
% find chi* (the chi maximizing <S>) for each kappa, then plot the mean of
% kappa*chi* vs M with the std as a shaded band, plus a linear fit.

M_list    = [24, 100, 300, 500, 800, 1000];
rngw_list = [1,  201, 401, 501, 601, 701];   % rng seed used for each M
kappa_list = 0.5:0.1:1.5;

data_path = './data_connect_scan/';

Deep_sky_blue    = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;

n_M = length(M_list);
n_k = length(kappa_list);
kappa_chi_star = zeros(n_M, n_k);   % kappa*chi* for each (M, kappa)

for m_idx = 1:n_M
    M = M_list(m_idx);
    rngw = rngw_list(m_idx);
    for k_idx = 1:n_k
        kappa = kappa_list(k_idx);
        fname = ['connect_scan_M_',num2str(M),'_rngw_',num2str(rngw),...
            '_kappa_',num2str(kappa),'.mat'];
        data = load(fullfile(data_path, fname));
        [~, idx_max] = max(data.S_array);
        chi_star = data.chi_real_array(idx_max);
        kappa_chi_star(m_idx, k_idx) = kappa*chi_star;
    end
end

mean_kcs = mean(kappa_chi_star, 2).';
std_kcs  = std(kappa_chi_star, 0, 2).';

% x axis: 1/(M-1)
x = 1./(M_list-1);

% linear fit of the mean values vs 1/(M-1)
p = polyfit(x, mean_kcs, 1);
x_fit = linspace(min(x), max(x), 200);
y_fit = polyval(p, x_fit);

f = figure(1); clf; set(f,'Color','w');
set(f,'Units','pixels','Position',[100 100 380 760]);   % narrow and tall
hold on
% shaded band: mean +/- std
fill([x, fliplr(x)], [mean_kcs+std_kcs, fliplr(mean_kcs-std_kcs)],...
    Deep_sky_blue,'FaceAlpha',0.2,'EdgeColor','none')
plot(x_fit, y_fit,'--','LineWidth',2,'Color',Vermilion_orange)
plot(x, mean_kcs,'o','MarkerSize',7,...
    'MarkerFaceColor',Deep_sky_blue,'MarkerEdgeColor',Deep_sky_blue)
hold off
xlabel('$1/(M-1)$','Interpreter','latex')
ylabel('$\kappa\,\chi^*$','Interpreter','latex')
fprintf('fit: kappa*chi* = %.3f/(M-1) + %.3f\n', p(1), p(2));   % (no legend)
set(gca,'FontSize',20,'LineWidth',1.2,'TickLabelInterpreter','latex',...
    'TickDir','out','Box','off')
exportgraphics(gcf, 'kappa_chi_star_vs_M.png');
