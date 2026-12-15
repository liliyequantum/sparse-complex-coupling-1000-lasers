clear;clc;close all;
M = 100;
rngw = 201;
n_cores = 1;
kappa =1;  % pick from 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0 1.1 1.2 1.3 1.4 1.5 2.0
load(['./data_connect_scan/connect_scan_M_',num2str(M),'_rngw_',num2str(rngw),'_kappa_',num2str(kappa),'.mat'])

red = [177, 28, 34]./255;
orange_light = [240, 150, 90]./255;
yellow = [255,192,0]./255;%[248, 221, 116]./255;

Deep_sky_blue = [0 114 178]./255;
Vermilion_orange = [213 94 0]./255;
Bluish_green = [0 158 15]./255;
Deep_royal_purple = [123 102 179]./255;

[S_max, idx_max] = max(S_array);
chi_star = chi_real_array(idx_max);

f = figure(1); clf; set(f,'Color','w');
set(f,'Units','pixels','Position',[100 100 300 340]);   % 420×340 px, compact
plot(chi_real_array, S_array,'-o','LineWidth',2.5,...
    'Color',Deep_sky_blue,...
    'MarkerSize',5,'MarkerFaceColor','w','MarkerEdgeColor',Deep_sky_blue)
hold on
plot(chi_star, S_max,'p','MarkerSize',14,...
    'MarkerFaceColor',Vermilion_orange,'MarkerEdgeColor',Vermilion_orange)  % highlight the peak
text(0.97, 0.05, ['$\langle S\rangle_{\max}$ = ',num2str(S_max,'%.2f')],...
    'Units','normalized','Interpreter','latex','FontSize',16,'Color',Vermilion_orange,...
    'HorizontalAlignment','right','VerticalAlignment','bottom')
hold off
xlabel('$\chi$','Interpreter','latex')
ylabel('$\langle S\rangle$','Interpreter','latex')
title(['$\kappa$ = ',num2str(kappa,'%.1f'),', $\kappa\,\chi^*$ = ',num2str(kappa*chi_star,'%.2f')],'Interpreter','latex','FontSize',18)
set(gca,'FontSize',20,'LineWidth',1.2,'TickLabelInterpreter','latex',...
    'TickDir','out','Box','off')
% xticks([0,0.05,0.1])
% xticks([0,0.02,0.04])
ylim([0,1])
% Pin the axes drawing area so it never auto-resizes with label/title widths.
% Left margin + width must fit inside the figure width (here 85+200 < 300 px),
% with the left margin wide enough for the size-20 tick labels + ylabel.
set(gca,'Units','pixels','InnerPosition',[85 55 200 250])
exportgraphics(gcf, 'my_plot.png');

f = figure(3); set(f,'Color','w');clf; set(f,'Units','pixels','Position',[100 100 550 500]);   % 800×500 px
nexttile; A = A_list{idx_max};%A = A_list{30};%
imagesc(A); caxis([0 kappa]);
colormap(gca,[1 1 1; Deep_sky_blue]);
axis off;





