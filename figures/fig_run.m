function R = fig_run(panels, script, subs, jitter_step)
%FIG_RUN One call of a plotting script, for run_figure_scripts.
%   R = fig_run(panels, script)                  run the script as it is
%   R = fig_run(panels, script, subs)            replace parameter lines first:
%       subs = {'^M = 100;', 'M = 24;'; ...}     (regexp at a line start, once)
%   R = fig_run(panels, script, subs, step)      also store un-jittered scatter x
%
%   panels  text naming the paper panels this run draws, e.g. '(a) M = 24'
%   script  path of the plotting script relative to the repository root

if nargin < 3 || isempty(subs), subs = cell(0, 2); end
if nargin < 4, jitter_step = 0; end
R = struct('panels', panels, 'script', script, 'subs', {subs}, ...
    'jitter_step', jitter_step);
end
