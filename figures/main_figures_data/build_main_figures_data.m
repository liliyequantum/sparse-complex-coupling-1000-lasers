function build_main_figures_data
%BUILD_MAIN_FIGURES_DATA Make the small data pack of the main-text Figs. 1-3.
%   build_main_figures_data reads the full Zenodo data that the plotting
%   scripts of Figs. 1-3 load (list: ../required_data.txt) and keeps only
%   the variables those scripts use. The result, main_figures_data.mat
%   (this folder, a few MB), is part of the GitHub repository, so that
%   ../make_main_figures.m redraws Figs. 1-3 without the Zenodo data.
%
%   What is kept, per data folder (all other variables are dropped):
%     Fig. 1  data_phase_pattern, freq_disorders     whole files (small)
%     Fig. 2  data_connect_scan                      S_array, chi_real_array
%             data_frac_scan_pro                     S_max_array, chi_sel_values
%             data_random_coupling_scan              S_array, chi_real_array
%             stage_3_piga_sparse/data_piga          best_of_run.val
%             stage_4_phase_transfer/...results      aveS3
%             data_piga_gen_500, data_piga_gen_1000  best_fitness
%             data_piga_weighted_M1000               best_fitness, binary_best_S
%     Fig. 3  phase_transfer_weighted_M1000_..._0.7  w_link, lp, lq, dpsi, psi,
%                                                    aveS1, aveS3, and t_show,
%                                                    cosOm_cplx cut to the plotted
%                                                    window 350-400 ns (cosOm_wt,
%                                                    the alternative panel_c = 'wt',
%                                                    is left out)
%             freq_disorders                         whole file (small)
%   The numbers are copied unchanged; only unused variables and the
%   unplotted part of the time traces are left out.
%
%   Needs the Zenodo data unzipped into the repository root. Run from any folder.

here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..');
tc_win = [350 400];                      % ns, Fig. 3(c) window (phase_transfer_weighted_plot.m)

% the files read by Figs. 1-3
txt = splitlines(strtrim(fileread(fullfile(here, '..', 'required_data.txt'))));
txt = txt(~startsWith(txt, '%'));
parts = split(txt, sprintf('\t'));
keep = ismember(parts(:, 1), {'fig1', 'fig2', 'fig3'});
paths = unique(parts(keep, 2), 'stable');

files = struct('path', paths, 'data', []);
for k = 1:numel(paths)
    p = paths{k};
    f = fullfile(root, p);
    if exist(f, 'file') ~= 2
        error('build_main_figures_data:missing', ...
            'missing %s: unzip the Zenodo data into the repository root first', p);
    end
    if contains(p, 'data_connect_scan/') || contains(p, 'data_random_coupling_scan/')
        D = load(f, 'S_array', 'chi_real_array');
    elseif contains(p, 'data_frac_scan_pro/')
        D = load(f, 'S_max_array', 'chi_sel_values');
    elseif contains(p, 'stage_3_piga_sparse/data_piga/')
        B = load(f, 'best_of_run');
        D.best_of_run = struct('val', B.best_of_run.val);
    elseif contains(p, 'stage_4_phase_transfer/phase_transfer_results/')
        D = load(f, 'aveS3');
    elseif contains(p, 'data_piga_gen_500/') || contains(p, 'data_piga_gen_1000/')
        D = load(f, 'best_fitness');
    elseif contains(p, 'data_piga_weighted_M1000/')
        D = load(f, 'best_fitness', 'binary_best_S');
    elseif contains(p, 'phase_transfer_weighted_results/phase_transfer_weighted_M')
        A = load(f, 'w_link', 'lp', 'lq', 'dpsi', 'psi', 'aveS1', 'aveS3', ...
            't_show', 'cosOm_cplx');
        sel = A.t_show >= tc_win(1) & A.t_show <= tc_win(2);
        D = rmfield(A, {'t_show', 'cosOm_cplx'});
        D.t_show = A.t_show(sel);
        D.cosOm_cplx = A.cosOm_cplx(:, sel);
    elseif contains(p, 'data_phase_pattern/') || startsWith(p, 'freq_disorders/')
        D = load(f);
    else
        error('build_main_figures_data:rule', 'no rule for %s', p);
    end
    files(k).data = D;
end

created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
note = ['Variables of the Zenodo data files read by the plotting scripts of ' ...
    'Figs. 1-3, keyed by their path in the repository; made by ' ...
    'build_main_figures_data.m, read by make_main_figures.m'];
out = fullfile(here, 'main_figures_data.mat');
save(out, 'files', 'created', 'note', '-v7');
d = dir(out);
fprintf('%d files -> %s (%.1f MB)\n', numel(files), out, d.bytes/2^20);
end
