%% phase_transfer_plot.m
% Plotting half of the phase-transfer experiment; run phase_transfer_run.m
% first (it writes phase_transfer_results/phase_transfer_run_<type>_M*_rng*.mat
% for diode alpha=5 tau=3 and vcsel alpha=2 tau=1, seeds rng = 1..5).
%
% One figure per laser type, 6 panels (panels a-e show seed = show_seed):
%   (a) pair traces varphi_q(t) - varphi_p(t), optimized real-K run
%   (b) average matrix Delta_pq = <varphi_q(t) - varphi_p(t)> (M x M)
%   (c) transfer quality on the coupled links: Delta_pq against
%       theta_pq = psi_q - psi_p (identity line = perfect fit)
%   (d) pair traces varphi_q(t) - varphi_p(t) after the transfer
%       Kc = K .* e^{i theta} (should collapse to ~0)
%   (e) spatiotemporal cos(Omega_p(t)) of the transferred run, with <S>
%   (f) <S> across the 5 seeds: real K vs transferred Kc
%
% Panel (b) (as in the small-M phase-pattern panels of the binary networks):
% delta_pq = psi_q - psi_p with lasers in ascending detuning order (the
% order is re-derived from the GA detuning vector, so it is enforced even
% if the stored order changes), 13-level RdBu map on [-pi/6, pi/6], ticks
% at 1, M/2, M. Panel (e) rows use the same order. Symbol K is written
% K_pq everywhere (K alone is the coupling budget in the SI).
clear; close all;

%% ---------------- configuration ----------------
M         = 20;
rng_seeds = 1:5;
show_seed = 1;         % seed displayed in panels (a)-(e)
n_tau_win = 60;        % panel (e) time window: last n_tau_win * tau ns

% must match phase_transfer_run.m
cases = struct( ...
    'laser_type', {'diode', 'vcsel'}, ...
    'alpha',      {5,       2}, ...
    'tau',        {3,       1}, ...
    'K_budget',   {7,       10});   % per-laser budget of the GA (Sec. S1)

outdir = './phase_transfer_results';

fs = 10;  lw = 0.5;
col_real = [0.20 0.30 0.70];
col_cplx = [0.85 0.33 0.10];
col_gray = [0.55 0.55 0.55];

% ColorBrewer RdBu diverging map (blue = negative, neutral gray midpoint,
% red = positive), colorblind-safe; used by panel (b)
rdbu = [0.0196 0.1882 0.3804; 0.1294 0.4000 0.6745; 0.2627 0.5765 0.7647; ...
        0.5725 0.7725 0.8706; 0.8196 0.8980 0.9412; 0.9686 0.9686 0.9686; ...
        0.9922 0.8588 0.7804; 0.9569 0.6471 0.5098; 0.8392 0.3765 0.3020; ...
        0.6980 0.0941 0.1686; 0.4039 0.0000 0.1216];
% panel (b): same small-M settings as the superseded binary Fig. 3(a) (M = 24):
% 13 uniform bins skipping the darkest ends, color scale +-pi/6
cl_b = pi/6;
cmap = interp1(linspace(0,1,size(rdbu,1)), rdbu, linspace(0.1,0.9,13));
lt_ticks = [1 M/2 M];                    % laser-index ticks

for c = 1:numel(cases)
    lt = cases(c).laser_type;

    %% ---------------- load all seeds ----------------
    R = cell(1, numel(rng_seeds));
    for j = 1:numel(rng_seeds)
        R{j} = load(fullfile(outdir, ...
            sprintf('phase_transfer_run_%s_M%d_rng%d.mat', lt, M, rng_seeds(j))));
    end
    S_ga   = cellfun(@(r) r.best_S_ga, R);
    S_real = cellfun(@(r) r.aveS1,     R);
    S_cplx = cellfun(@(r) r.aveS3,     R);
    Rs = R{rng_seeds == show_seed};          % seed shown in panels (a)-(e)

    % laser order for panels (b),(e): ascending frequency detuning, taken
    % from the GA data file of the shown seed (same file phase_transfer_run
    % loaded). The GA detuning is already sorted (detuning_mode = 'file'),
    % so ord is the identity, but it is enforced here regardless.
    ga_file = sprintf('./%s_balanced/ga_real_alpha_%.1f_tau_%.1f/ga_M_%d_K_%.3f_rng_%d_warm.mat', ...
        lt, cases(c).alpha, cases(c).tau, M, cases(c).K_budget, show_seed);
    G = load(ga_file, 'detuning');
    [~, ord] = sort(G.detuning(:), 'ascend');
    if ~isequal(ord(:).', 1:M)
        warning('%s: lasers re-ordered by detuning for panels (b),(e)', lt);
    end
    psi_s = Rs.psi(ord);                      % locked mean phases, detuning order
    D_b   = psi_s.' - psi_s;                  % delta_pq = psi_q - psi_p (as Fig. 3a)

    fprintf('\n===== %s (alpha=%g, tau=%g) =====\n', lt, cases(c).alpha, cases(c).tau);
    for j = 1:numel(rng_seeds)
        fprintf('rng=%d : <S> GA %.4f | real K %.4f | transferred %.4f | rms eps %.2e rad\n', ...
            rng_seeds(j), S_ga(j), S_real(j), S_cplx(j), R{j}.res_rms);
    end
    fprintf('mean+/-std : real K %.4f+/-%.4f | transferred %.4f+/-%.4f\n', ...
        mean(S_real), std(S_real), mean(S_cplx), std(S_cplx));

    %% ---------------- figure: manual cm layout, symmetric column gaps ----------------
    % axes are w x h cm; columns at x1/x2/x3 (left edges), rows at y1 (top)
    % and y2 (bottom); the column-2 colorbars live in the x2->x3 gap.
    f = figure('Visible','off','Units','centimeters','Position',[1 1 15.5 11], ...
        'Color','w');
    w  = 3.3;   h  = 3.3;                 % panel size
    x1 = 1.35;  x2 = 6.35;  x3 = 11.85;   % column left edges
    y1 = 6.45;  y2 = 1.15;                % row bottom edges
    cbw = 0.22; cbgap = 0.12;             % colorbar width / gap to its panel

    axT = axes(f,'Position',[0 0 1 1],'Visible','off');
    % text(axT, 0.5, 0.97, sprintf('%s, $\\alpha=%g$, $\\tau=%g$ ns, rng $=%d$', ...
    %     lt, cases(c).alpha, cases(c).tau, show_seed), ...
    %     'Units','normalized','HorizontalAlignment','center', ...
    %     'Interpreter','latex','FontSize',fs+1);

    %% (a) real-K run: pair traces varphi_q(t) - varphi_p(t)
    ax = newax(f, [x1 y1 w h]);  hold(ax,'on');
    plot(ax, Rs.t_show, Rs.dvphi_real, 'Color',[col_gray 0.35], 'LineWidth',0.3);
    style_axis(ax, fs, lw);
    xlim(ax, [Rs.t_show(1) Rs.t_show(end)]);
    ylim(ax, [-pi pi]);  yticks(ax, [-pi 0 pi]);   % transient excursion clipped
    yticklabels(ax, {'$-\pi$','$0$','$\pi$'});
    xlabel(ax, '$t$ (ns)','Interpreter','latex','FontSize',fs);
    ylabel(ax, '$\varphi_q(t)-\varphi_p(t)$ (rad)','Interpreter','latex','FontSize',fs);
    text(ax, 0.02, 1.09, '(a) real $K_{pq}$','Units','normalized','FontSize',fs, ...
        'Interpreter','latex');

    %% (b) average matrix Delta_pq
    ax = newax(f, [x2 y1 w h]);
    cl = cl_b;
    imagesc(ax, D_b);  set(ax,'YDir','reverse');   % laser 1 (lowest detuning) at top
    colormap(ax, cmap);  clim(ax, [-cl cl]);
    style_axis(ax, fs, lw);
    xlim(ax, [1 M]);  ylim(ax, [1 M]);
    xticks(ax, lt_ticks);  yticks(ax, lt_ticks);
    xlabel(ax, 'Laser No.','Interpreter','latex','FontSize',fs);
    ylabel(ax, 'Laser No. ','Interpreter','latex','FontSize',fs);
    text(ax, 0.02, 1.09, ...
        '(b) $\bar{\delta}_{pq}=\bar{\varphi}_q-\bar{\varphi}_p$', ...
        'Units','normalized','FontSize',fs,'Interpreter','latex');
    cb = colorbar(ax);
    cb.Units = 'centimeters';  cb.Position = [x2+w+cbgap y1 cbw h];
    cb.FontSize = fs-1;  cb.LineWidth = lw;  cb.TickLabelInterpreter = 'latex';
    cb.Ticks = [-cl 0 cl];
    cb.TickLabels = {'$-\pi/6$', '$0$', '$\pi/6$'};
    set(ax,'Position',[x2 y1 w h]);        % undo colorbar shrink

    %% (c) transfer fit: Delta_pq vs theta_pq = psi_q - psi_p (links only)
    ax = newax(f, [x3 y1 w h]);  hold(ax,'on');
    r = 1.2*max([abs([Rs.dpsi; Rs.dm]); 0.1]);
    plot(ax, [-r r], [-r r], 'k--', 'LineWidth', lw);
    scatter(ax, Rs.dpsi, Rs.dm, 6, col_real, 'filled');
    style_axis(ax, fs, lw);
    axis(ax, [-r r -r r], 'square');
    xlabel(ax, '$\theta_{pq}=\psi_q-\psi_p$ (rad)','Interpreter','latex','FontSize',fs);
    ylabel(ax, '$\bar{\delta}_{pq}$ (rad)','Interpreter','latex','FontSize',fs);
    ex = floor(log10(Rs.res_rms));  mant = Rs.res_rms/10^ex;
    text(ax, 0.06, 0.86, {'rms $\varepsilon\approx$', ...
        sprintf('$%.1f\\times10^{%d}$', mant, ex)}, ...
        'Units','normalized','FontSize',fs-1.5,'Interpreter','latex');
    text(ax, 0.02, 1.09, '(c)','Units','normalized','FontSize',fs,'Interpreter','latex');

    %% (d) transferred run: pair traces after Kc = K.*e^{i theta}
    ax = newax(f, [x1 y2 w h]);  hold(ax,'on');
    plot(ax, Rs.t_show, Rs.dvphi_cplx, 'Color',[col_gray 0.35], 'LineWidth',0.3);
    style_axis(ax, fs, lw);
    xlim(ax, [Rs.t_show(1) Rs.t_show(end)]);
    ylim(ax, [-pi pi]);  yticks(ax, [-pi 0 pi]);   % transient excursion clipped
    yticklabels(ax, {'$-\pi$','$0$','$\pi$'});
    xlabel(ax, '$t$ (ns)','Interpreter','latex','FontSize',fs);
    ylabel(ax, '$\varphi_q(t)-\varphi_p(t)$ (rad)','Interpreter','latex','FontSize',fs);
    text(ax, 0.02, 1.09, '(d) $K_{pq}\,e^{i\theta_{pq}}$', ...
        'Units','normalized','FontSize',fs,'Interpreter','latex');

    %% (e) spatiotemporal cos(Omega_p(t)), transferred run
    ax = newax(f, [x2 y2 w h]);
    t_end  = Rs.t_show(end);
    tc_win = [t_end - n_tau_win*cases(c).tau, t_end];
    sel = Rs.t_show >= tc_win(1) & Rs.t_show <= tc_win(2);
    imagesc(ax, Rs.t_show(sel), 1:M, Rs.cosOm_cplx(ord,sel));   % detuning order
    set(ax,'YDir','normal');
    colormap(ax, hot(256));  clim(ax, [-1 1]);   % hot: black = -1, white = +1
    style_axis(ax, fs, lw);
    xlim(ax, tc_win);  ylim(ax, [1 M]);  yticks(ax, lt_ticks);
    xlabel(ax, '$t$ (ns)','Interpreter','latex','FontSize',fs);
    ylabel(ax, 'Laser No.','Interpreter','latex','FontSize',fs);
    text(ax, 0.02, 1.09, '(e) $\cos\Omega_p(t)$','Units','normalized', ...
        'FontSize',fs,'Interpreter','latex');
    text(ax, 0.95, 0.92, sprintf('$\\langle S\\rangle \\approx %.4f$', Rs.aveS3), ...
        'Units','normalized','FontSize',fs-1,'Interpreter','latex', ...
        'HorizontalAlignment','right','BackgroundColor','w','Margin',1);
    cb = colorbar(ax);
    cb.Units = 'centimeters';  cb.Position = [x2+w+cbgap y2 cbw h];
    cb.FontSize = fs-1;  cb.LineWidth = lw;  cb.TickLabelInterpreter = 'latex';
    cb.Ticks = [-1 0 1];
    set(ax,'Position',[x2 y2 w h]);        % undo colorbar shrink

    %% (f) <S> across seeds: real K vs transferred Kc
    ax = newax(f, [x3 y2 w h]);  hold(ax,'on');
    % zoomed <S> axis (bars rise from y_base) so that the gain from the
    % coupling phases, ~0.96 -> ~0.999, is visible
    y_base = 0.9;
    hb = bar(ax, rng_seeds, [S_real(:) S_cplx(:)], 0.85, 'LineWidth', lw, ...
        'BaseValue', y_base);
    hb(1).FaceColor = col_real;  hb(2).FaceColor = col_cplx;
    style_axis(ax, fs, lw);
    xticks(ax, rng_seeds);  xlim(ax, [0.4 numel(rng_seeds)+0.6]);
    ylim(ax, [y_base 1.03]);  yticks(ax, [0.9 0.95 1]);
    yticklabels(ax, {'$0.9$','$0.95$','$1$'});
    yline(ax, 1, ':', 'Color', col_gray, 'LineWidth', lw);   % complete-sync ceiling
    xlabel(ax, 'Random seed','Interpreter','latex','FontSize',fs);
    ylabel(ax, '$\langle S\rangle$','Interpreter','latex','FontSize',fs);
    % in-axes labels (a legend overflows this narrow tile)
    text(ax, 0.05, 0.90, 'real $K_{pq}$','Units','normalized','Color',col_real, ...
        'FontSize',fs-2,'Interpreter','latex','BackgroundColor','w','Margin',0.5);
    text(ax, 0.45, 0.89, '$K_{pq}e^{i\theta_{pq}}$','Units','normalized','Color',col_cplx, ...
        'FontSize',fs-2,'Interpreter','latex','BackgroundColor','w','Margin',0.5);
    text(ax, 0.02, 1.09, sprintf( ...
        '(f) $\\langle S\\rangle: %.4f \\to %.4f$', ...
        mean(S_real), mean(S_cplx)), ...
        'Units','normalized','FontSize',fs-1,'Interpreter','latex');

    %% ---------------- export ----------------
    exportgraphics(f, fullfile(outdir, sprintf('supp_phase_transfer_%s.pdf', lt)), ...
        'ContentType','auto');
    exportgraphics(f, fullfile(outdir, sprintf('supp_phase_transfer_%s.png', lt)), ...
        'Resolution', 600);
    fprintf('Figure written to %s (fig_phase_transfer_%s.pdf/.png)\n', outdir, lt);
end

%% ================= local functions =================
function ax = newax(f, pos_cm)
    ax = axes(f,'Units','centimeters','Position',pos_cm);
end

function s = pilabel(x)
    % LaTeX label (no $) for x = k*pi/2, k integer: pi/2, pi, 3pi/2, ...
    k = round(2*x/pi);
    if mod(k,2) == 0
        if k == 2; s = '\pi'; else; s = sprintf('%d\\pi', k/2); end
    elseif k == 1
        s = '\pi/2';
    else
        s = sprintf('%d\\pi/2', k);
    end
end

function style_axis(ax, fs, lw)
    set(ax,'FontSize',fs-1,'LineWidth',lw,'TickLabelInterpreter','latex', ...
        'TickDir','in','Box','on','Layer','top','XTickLabelRotation',0);
end
