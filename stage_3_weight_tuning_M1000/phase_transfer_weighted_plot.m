%% phase_transfer_weighted_plot.m
% Plotting half of the WEIGHTED phase-transfer experiment; run
% phase_transfer_weighted_run.m first (it writes
% phase_transfer_weighted_results/phase_transfer_weighted_M*_rng*_bfrac_*.mat).
%
% Single-column PRL figure (8.6 cm wide), 3 panels, weight-tuned matrix
% at rho = K_tot/K_0 = 0.7, M = 1000 (Fig. 2(c) budget scan):
%   (a) tailored coupling phases theta_pq = psi_q - psi_p, drawn ONLY on
%       the sparse link support of the tuned matrix (red positive, blue
%       negative, absent links white) -- this displays the topology
%       together with the phases; the K_pq amplitudes are too sparse
%       (1.2%) to convey more in a 2.6 cm panel and are quantified in the
%       text (range, corner concentration) and in SM Sec. S6-B at M = 100
%   (b) predicted per-laser phases psi_p versus laser number (sorted by
%       detuning), with a dashed linear fit
%   (c) spatiotemporal cos(Omega_p(t)) of the transferred run
%       K_pq e^{i(psi_q-psi_p)}, deep in the locked regime (tc_win)
clear; close all;

%% ---------------- configuration ----------------
M         = 1000;
num_rng_w = 701;
bfrac     = 0.7;
panel_c   = 'cplx';    % 'cplx' (transferred coupling run) or 'wt' (weighted real run)
tc_win    = [350 400]; % ns, panel (c) time window (frequency-locked regime)

outdir = './phase_transfer_weighted_results';
R = load(fullfile(outdir, sprintf('phase_transfer_weighted_M%d_rng%d_bfrac_%g.mat', ...
    M, num_rng_w, bfrac)));

fs = 10;  lw = 0.5;                      % PRL single column: 10 pt labels, 9 pt ticks
lt = [1 M/2 M];                          % laser-index ticks
% link-dot area (pt^2), panels (a)/(b): the 2.6 cm panel spans 1000 lasers
% (0.0026 cm each), so the dot diameter must stay a few laser spacings or
% the 1.2%-sparse matrix smears into a dense block and the hubs vanish
msz = 0.2;

% ---- fixed layout (cm): fig 9.2 x 9.6, square panels, colorbars at right ----
f = figure('Visible','off','Units','centimeters','Position',[1 1 9.2 9.6], ...
    'Color','w');
sq = 2.6;                                % square panel edge
xL = 1.15;  xR = 5.60;  xC = 8.00;       % left/right panel, panel-c colorbar column
xA = xL + sq + 0.12;                     % panel (a) colorbar
xB = xR + sq + 0.12;                     % panel (b) colorbar
y1 = 6.05;  y2 = 1.15;                   % row baselines
hc = 3.4;                                % panel (c) height
wc = xC - xL - 0.25;                     % panel (c) width

% ColorBrewer RdBu diverging map (blue = negative, neutral midpoint, red =
% positive), colorblind-safe; used by panel (b)
rdbu = [0.0196 0.1882 0.3804; 0.1294 0.4000 0.6745; 0.2627 0.5765 0.7647; ...
        0.5725 0.7725 0.8706; 0.8196 0.8980 0.9412; 0.9686 0.9686 0.9686; ...
        0.9922 0.8588 0.7804; 0.9569 0.6471 0.5098; 0.8392 0.3765 0.3020; ...
        0.6980 0.0941 0.1686; 0.4039 0.0000 0.1216];

%% ---------------- (a) tailored phases theta_pq on the sparse links ----------------
ax = newax(f, [xL y1 sq sq]);  hold(ax,'on');
fprintf('rho = %g: %d active links, w in [%.3f, %.3f], mean %.3f\n', ...
    bfrac, numel(R.w_link), min(R.w_link), max(R.w_link), mean(R.w_link));
iu  = R.lp < R.lq;                       % one direction per link
lpu = R.lp(iu);  lqu = R.lq(iu);
thu = R.dpsi(iu);                        % theta_pq, p = row < q = col
% antisymmetric matrix: (p,q) holds theta_pq, (q,p) holds -theta_pq;
% smallest |theta| first so the largest phases draw on top
[~, order] = sort(abs(thu), 'ascend');
rr = [lpu(order); lqu(order)];
cc = [lqu(order); lpu(order)];
vv = [thu(order); -thu(order)];
scatter(ax, cc, rr, msz, vv, 'filled');
cl = ceil(max(abs(thu))/0.5)*0.5;        % symmetric scale, 0.5 rad steps
cmap_b = interp1(linspace(0,1,size(rdbu,1)), rdbu, ...
    linspace(0.1,0.9,256));             % 0.1-0.9: skip the darkest ends
colormap(ax, cmap_b);  clim(ax, [-cl cl]);
set(ax,'YDir','reverse');
style_axis(ax, fs, lw);
xlim(ax, [0.5 M+0.5]);  ylim(ax, [0.5 M+0.5]);
xticks(ax, lt);  yticks(ax, lt);
xlabel(ax, 'Laser No.','Interpreter','latex','FontSize',fs);
ylabel(ax, 'Laser No.','Interpreter','latex','FontSize',fs);
text(ax, 0.00, 1.13, '(a)','Units','normalized','FontSize',fs,'Interpreter','latex');
text(ax, 0.72, 1.13, '$\theta_{pq}=\psi_q-\psi_p$ (rad)', ...
    'Units','normalized','FontSize',fs-1, ...
    'Interpreter','latex','HorizontalAlignment','center');
cb = colorbar(ax);
cb.Units = 'centimeters';  cb.Position = [xA y1 0.22 sq];
cb.FontSize = fs-1;  cb.LineWidth = lw;  cb.TickLabelInterpreter = 'latex';
cb.Ticks = [-cl 0 cl];
set(ax,'Position',[xL y1 sq sq]);        % undo colorbar shrink

%% ---------------- (b) predicted phases psi_p versus detuning ----------------
% psi versus Delta visualizes Eq. (prediction) directly: in the small-
% coupling-angle limit psi ~ (Delta_p - mean)/(sqrt(1+alpha^2) kbar)
wf = './../freq_disorders/M_1000/freq_disorder_M_1000_num_rng_w_701_std_w_14.mat';
if exist(wf, 'file') ~= 2
    wf = '../../freq_disorders/M_1000/freq_disorder_M_1000_num_rng_w_701_std_w_14.mat';
end
FW = load(wf);  Wd = FW.sorted_W(:);
ax = newax(f, [xR y1 sq sq]);  hold(ax,'on');
psi = R.psi(:);
% dashed line: THEORETICAL slope 1/(sqrt(1+alpha^2) kbar) of the
% linearized locking condition; the intercept (no theory: psi is defined
% up to a constant) is least-squares fitted on the mid-detuning bulk,
% excluding the hub lasers of extreme detuning, which the strong hub
% coupling pulls back toward zero
kbar = 2*sum(R.w_link)/M;
a_th = 1/(sqrt(1 + 5^2)*kbar);
mid  = abs(Wd - mean(Wd)) <= 1.5*std(Wd);
b_ls = mean(psi(mid) - a_th*Wd(mid));
pf   = [a_th, b_ls];
fprintf('psi: range [%.3f, %.3f] rad; theory slope %.4f rad/(rad/ns) (kbar %.2f), fitted intercept %.4f (%d mid lasers)\n', ...
    min(psi), max(psi), a_th, kbar, b_ls, nnz(mid));
% psi colored by detuning, with the white center of the diverging map
% darkened so the small-detuning points stay visible on the white ground
scatter(ax, Wd, psi, 4, Wd, 'filled');
colormap(ax, cmap_b*0.93);  clim(ax, max(abs(Wd))*[-1 1]);
plot(ax, [min(Wd) max(Wd)], polyval(pf, [min(Wd) max(Wd)]), '--', ...
    'Color', [0.25 0.25 0.25], 'LineWidth', 1.2);   % theory slope, fitted intercept
style_axis(ax, fs, lw);
rp = ceil(max(abs(psi))/0.25)*0.25;
rw = ceil(max(abs(Wd))/10)*10;
xlim(ax, rw*[-1 1]);  ylim(ax, rp*[-1 1]);
xticks(ax, [-rw 0 rw]);  yticks(ax, [-rp 0 rp]);
xlabel(ax, '$\Delta_p$ (rad/ns)','Interpreter','latex','FontSize',fs);
ylabel(ax, '$\psi_p$ (rad)','Interpreter','latex','FontSize',fs);
text(ax, 0.00, 1.13, '(b)','Units','normalized','FontSize',fs,'Interpreter','latex');

%% ---------------- (c) spatiotemporal cos(Omega_p(t)) ----------------
ax = newax(f, [xL y2 wc hc]);
if strcmp(panel_c,'cplx'); C = R.cosOm_cplx; else; C = R.cosOm_wt; end
sel = R.t_show >= tc_win(1) & R.t_show <= tc_win(2);
imagesc(ax, R.t_show(sel), 1:M, C(:,sel));
set(ax,'YDir','normal');
colormap(ax, hot(256));  clim(ax, [-1 1]);   % hot: black = -1, white = +1
style_axis(ax, fs, lw);
xlim(ax, tc_win);  ylim(ax, [1 M]);  yticks(ax, lt);
xlabel(ax, '$t$ (ns)','Interpreter','latex','FontSize',fs);
ylabel(ax, 'Laser No.','Interpreter','latex','FontSize',fs);
text(ax, 0.00, 1.08, '(c)','Units','normalized','FontSize',fs,'Interpreter','latex');
if strcmp(panel_c,'cplx'); aveS = R.aveS3; else; aveS = R.aveS1; end
text(ax, 0.50, 1.08, sprintf('$\\langle S\\rangle = %.4f$', aveS), ...
    'Units','normalized','FontSize',fs-1,'Interpreter','latex', ...
    'HorizontalAlignment','center');
cb = colorbar(ax);
cb.Units = 'centimeters';  cb.Position = [xC y2 0.22 hc];
cb.FontSize = fs-1;  cb.LineWidth = lw;  cb.TickLabelInterpreter = 'latex';
cb.Ticks = -1:0.5:1;
cb.TickLabels = {'$-1$','$-0.5$','$0$','$0.5$','$1$'};
% horizontal colormap label above the colorbar (fits the 8.6 cm width)
xcb = (xC + 0.11 - xL)/wc;               % colorbar center, panel-c normalized
text(ax, xcb, 1.08, '$\cos\Omega_p(t)$','Units','normalized', ...
    'FontSize',fs-1,'Interpreter','latex','HorizontalAlignment','center');
set(ax,'Position',[xL y2 wc hc]);

%% ---------------- export ----------------
exportgraphics(f, fullfile(outdir,'fig3_phase_transfer_weighted.pdf'), ...
    'ContentType','auto');
exportgraphics(f, fullfile(outdir,'fig3_phase_transfer_weighted.png'), ...
    'Resolution', 600);
fprintf('Figure written to %s (fig3_phase_transfer_weighted.pdf/.png)\n', outdir);

%% ================= local functions =================
function ax = newax(f, pos_cm)
    ax = axes(f,'Units','centimeters','Position',pos_cm);
end

function style_axis(ax, fs, lw)
    set(ax,'FontSize',fs-1,'LineWidth',lw,'TickLabelInterpreter','latex', ...
        'TickDir','in','Box','on','Layer','top','XTickLabelRotation',0);
end
