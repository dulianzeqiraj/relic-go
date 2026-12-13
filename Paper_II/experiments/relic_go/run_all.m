function run_all(slots)
%RUN_ALL Run every computation of Paper II of RELIC-GO, in dependency order, from the data of the Fushe-Kuqe study
%   and the synthetic test: the results in res/ and res_fk/, the working files in out/ and the figures in figs/
%   (65 jobs).
%   RUN_ALL or RUN_ALL(slots) starts the jobs as separate MATLAB or GNU Octave processes, at most slots (default 4)
%   at a time, one thread each (Linux, macOS and Windows). Each job writes its console output to out/run_<job>.log
%   and its exit code to out/run_<job>.rc; a line per start and end goes to run_all.log. On Windows each job runs
%   from a batch file, out/run_<job>.bat, in a minimised window. RUN_ALL(0) runs the jobs one after the other in
%   this session (any system; slower). Without a display, GNU Octave draws the figures under xvfb-run
%   when it is installed. Run it from the relic_go folder.
if nargin < 1, slots = 4; end
here = fileparts(mfilename('fullpath'));
addpath(here); addpath(fullfile(here, 'res_fk')); rg_setup();
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
J = jobs();
logf = fullfile(here, 'run_all.log');
say = @(varargin) logline(logf, sprintf(varargin{:}));
T0 = tic; names = {J.name}; state = zeros(1, numel(J));   % 0 waiting, 1 running, 2 done, 3 failed
t0 = zeros(1, numel(J));
while true
    for i = find(state == 1)                                        % finished jobs
        rc = fullfile(here, 'out', ['run_' J(i).name '.rc']);
        if exist(rc, 'file')
            txt = strtrim(fileread(rc));
            if isempty(txt), continue, end                          % still being written
            code = str2double(txt);
            state(i) = 2 + (code ~= 0);
            say('%7.0f s  end    %-18s rc %d (%.1f min)\n', toc(T0), J(i).name, code, (toc(T0) - t0(i)) / 60);
        end
    end
    for i = find(state == 0)                                        % jobs whose dependency failed
        if any(state(ismember(names, J(i).deps)) == 3)
            state(i) = 3; say('%7.0f s  skip   %-18s (a dependency failed)\n', toc(T0), J(i).name);
        end
    end
    ready = find(state == 0 & arrayfun(@(j) all(state(ismember(names, j.deps)) == 2), J));
    [~, o] = sort(-[J(ready).est]); ready = ready(o);              % longest first
    for i = ready
        if slots > 0 && nnz(state == 1) >= slots, break, end
        t0(i) = toc(T0); say('%7.0f s  start  %-18s %s\n', toc(T0), J(i).name, J(i).expr);
        if slots == 0
            state(i) = 2 + ~run_here(here, J(i));
            say('%7.0f s  end    %-18s %s (%.1f min)\n', toc(T0), J(i).name, ifelse(state(i) == 2, 'done', 'failed'), ...
                (toc(T0) - t0(i)) / 60);
        else
            start(here, J(i)); state(i) = 1;
        end
    end
    if all(state >= 2), break, end
    if ~any(state == 1) && isempty(ready)
        say('stuck: %s\n', strjoin(names(state == 0), ' ')); break
    end
    if slots > 0, pause(5); end
end
say('finished in %.1f min: %d done, %d failed %s\n', toc(T0) / 60, nnz(state == 2), nnz(state == 3), ...
    strjoin(names(state == 3), ' '));
end

function logline(file, line)
% one line of run_all.log, written at once
fid = fopen(file, 'a'); fprintf(fid, '%s', line); fclose(fid);
end

function J = jobs()
% name, MATLAB expression, dependencies, estimated minutes
J = struct('name', {}, 'expr', {}, 'deps', {}, 'est', {});
EL = 'arrayfun(@(k) sprintf(''el%02d'', k), 1:25, ''UniformOutput'', false)';
EO = 'arrayfun(@(k) sprintf(''eo%02d'', k), 1:25, ''UniformOutput'', false)';
Q5 = '[0.5 0.7 1 1.4 2]'; Q7 = '[0.5 0.7 0.8 1 1.25 1.4 2]';
% synthetic test
J = add(J, 'truth', 'rg_exp_truth', {}, 11);
J = add(J, 'survival', 'rg_exp_survival', {'truth'}, 5);
J = add(J, 'aquitard', 'rg_exp_aquitard', {}, 5);
J = add(J, 'robust', 'rg_exp_robust', {'truth'}, 14);
J = add(J, 'decide', 'rg_exp_decide', {'truth'}, 2);
J = add(J, 'tail', 'rg_exp_tail', {}, 1);
% field site: data, ensembles and the sections of the chloride study
J = add(J, 'geo', 'fkcl_geo(fkcl_config())', {}, 1);          % shoreline, origin and places from the coordinates of the workbook
J = add(J, 'chem', 'rg_fk_chem', {'geo'}, 1);                 % every field computation reads fk_obs: hydrochem.json, fk_maps.json
J = add(J, 'maps', 'rg_maps_data', {'geo'}, 1);
F = {'chem', 'maps'};
J = add(J, 'export', 'rg_fk_export', F, 8);
J = add(J, 'ens_open', 'rg_ens_open', F, 6);                  % also the calibrations of both boundaries (out/fk_calib_*.mat)
J = add(J, 'ens_depth', 'rg_ens_depth', {'ens_open'}, 2);
J = add(J, 'ens_sections', 'rg_ens_sections', {'ens_open', 'export'}, 3);
for t = {'p05', 'p50', 'p95'}
    J = add(J, ['fk_' t{1}], sprintf('rg_exp_fk(''%s'')', t{1}), {'export'}, 17);
    J = add(J, ['fk2_' t{1}], sprintf('rg_exp_fk2(''%s'')', t{1}), {'export'}, 17 + 13 * strcmp(t{1}, 'p05'));
end
J = add(J, 'rob_p50_narrow', 'rg_exp_fk2rob(''p50'', [0.8 1 1.25], ''narrow'')', {'export'}, 4);
J = add(J, 'rob_p50_wide', sprintf('rg_exp_fk2rob(''p50'', %s, ''wide'')', Q5), {'export'}, 5);
J = add(J, 'rob_p05_wide', sprintf('rg_exp_fk2rob(''p05'', %s, ''wide'')', Q5), {'export'}, 5);
J = add(J, 'profile', 'rg_exp_profile', {'export'}, 2);
J = add(J, 'profile_pump', 'rg_exp_profile_pump', {'export'}, 8);
J = add(J, 'fkshift', 'rg_exp_fkshift', {'export'}, 1);
J = add(J, 'collect', 'rg_collect', {'survival', 'aquitard', 'robust', 'decide', 'tail', 'fk_p05', 'fk_p50', 'fk_p95'}, 1);
J = add(J, 'fig_data', 'rg_fig_data', {'collect', 'ens_depth', 'fk2_p05', 'fk2_p50', 'fk2_p95', 'rob_p50_narrow', ...
                                'rob_p50_wide', 'rob_p05_wide', 'profile', 'profile_pump', 'fkshift'}, 1);
% field site: computations that read fk_fig.json
J = add(J, 'wellpump_p05', 'rg_exp_fkwellpump(''p05'')', {'fig_data'}, 15);
J = add(J, 'wellpair_p05', 'rg_exp_fkwellpair(''p05'')', {'wellpump_p05'}, 2);
J = add(J, 'fk3open', 'rg_exp_fk3open', {'fig_data', 'ens_open'}, 4);
J = add(J, 'secens_el', 'rg_exp_fk3secens(''el'')', {'fig_data', 'ens_sections'}, 14);
J = add(J, 'secens_eo', 'rg_exp_fk3secens(''eo'')', {'fig_data', 'ens_sections'}, 24);
J = add(J, 'fktail', 'rg_exp_fktail', {'fig_data'}, 1);
J = add(J, 'fk2flush', 'rg_exp_fk2flush', {'fk2_p05', 'fk2_p50', 'fk2_p95'}, 2);
J = add(J, 'flushq_p50', sprintf('rg_exp_fk3flushq(''p50'', %s, ''all'')', Q7), {'fk2_p50'}, 7);
J = add(J, 'flushq_p05', sprintf('rg_exp_fk3flushq(''p05'', %s, ''all'')', Q7), {'fk2_p05'}, 5);
J = add(J, 'tail_el', sprintf('rg_exp_fk3tail(''el'', %s)', EL), {'secens_el'}, 1);
J = add(J, 'tail_eo', sprintf('rg_exp_fk3tail(''eo'', %s)', EO), {'secens_eo'}, 1);
J = add(J, 'draw_p50', 'rg_exp_fk3draw(''p50'')', {'export'}, 90);
J = add(J, 'draw_o50', 'rg_exp_fk3drawo(''o50'', 4080)', {'fk3open'}, 39);
for q = [1 1.4 2]
    J = add(J, sprintf('coast_p05_q%d', round(100 * q)), sprintf('rg_exp_fk3coast(''p05'', %g)', q), {'export'}, 20);
end
J = add(J, 'coast_o05_q100', 'rg_exp_fk3coast(''o05'', 1, [1670 2410])', {'fk3open'}, 24);
J = add(J, 'grid', 'rg_exp_fk3grid', {'export'}, 22);
J = add(J, 'gridc_el01', 'rg_exp_fk3gridc({''el01''}, ''el01'')', {'secens_el'}, 2);
J = add(J, 'forget', 'rg_exp_fk3forget', {'export'}, 4);
sr = {'p05', 1; 'p50', 1; 'p95', 1; 'p50', 4};
for a = 1:size(sr, 1)
    J = add(J, sprintf('shore_%s_r%d', sr{a, :}), sprintf('rg_exp_fk3shore(''%s'', {''balla'', ''w26'', ''w17'', ''w50''}, %d)', sr{a, :}), ...
        {'export'}, 29 + 17 * (sr{a, 2} == 4));
end
% field site: the low-intrusion member under the narrow family, dispersivity and age of the water, clay release with
% advection, the table of the calibration, and the caps with the abstraction that preceded the sample
J = add(J, 'rob_p05_narrow', 'rg_exp_fk2rob(''p05'', [0.8 1 1.25], ''narrow'')', {'export'}, 4);
for t = {'p05', 'p50', 'p95'}
    J = add(J, ['fkdisp_' t{1}], sprintf('rg_exp_fkdisp(''%s'')', t{1}), {'fig_data'}, 1);
end
for t = {'o05', 'o50', 'o95'}
    J = add(J, ['fkdisp_' t{1}], sprintf('rg_exp_fkdisp(''%s'')', t{1}), {'fig_data', 'fk3open'}, 1 + 2 * strcmp(t{1}, 'o95'));
end
J = add(J, 'fkclay2', 'rg_exp_fkclay2', {'fig_data'}, 1);
J = add(J, 'fk_params', 'rg_fk_params', {'ens_open'}, 1);
for t = {'p05', 'p50'}
    J = add(J, ['fkpumpcap_' t{1}], sprintf('rg_exp_fkpumpcap(''%s'')', t{1}), {'export', ['fk2_' t{1}]}, 1);
end
J = add(J, 'fig_data8', 'rg_fig_data8', {'fig_data', 'ens_open', 'coast_p05_q100', 'forget', 'secens_el', 'secens_eo', ...
                                  'shore_p50_r4'}, 1);
J = add(J, 'figs', 'rg_figs', {'fig_data8'}, 9);
J = add(J, 'text_values', 'rg_text_values', {'collect', 'fig_data', 'fktail', 'tail_el', 'tail_eo', 'forget', ...
                                    'profile', 'fk2_p05', 'fk2_p50', 'fk2_p95', 'shore_p05_r1', 'shore_p50_r1', ...
                                    'shore_p95_r1', 'shore_p50_r4'}, 1);   % values that the text derives
end

function J = add(J, name, expr, deps, est)
J(end + 1) = struct('name', name, 'expr', expr, 'deps', {deps}, 'est', est);
end

function start(here, j)
% start one job as a separate process; its exit code goes to out/run_<job>.rc
log = fullfile(here, 'out', ['run_' j.name '.log']); rc = fullfile(here, 'out', ['run_' j.name '.rc']);
if exist(rc, 'file'), delete(rc); end
expr = sprintf('addpath(pwd); addpath(fullfile(pwd, ''res_fk'')); rg_setup(); %s', j.expr);
octave = exist('OCTAVE_VERSION', 'builtin') ~= 0;
if ispc                                                          % Windows: one batch file per job, started without waiting
    if octave
        exe = fullfile(OCTAVE_HOME, 'bin', 'octave-cli.exe');
        if ~exist(exe, 'file'), exe = 'octave-cli'; end
        cmd = sprintf('"%s" --eval "%s" > "%s" 2>&1', exe, expr, log);
    else
        cmd = sprintf('"%s" -wait -singleCompThread -logfile "%s" -batch "%s" > NUL 2>&1', ...
                      fullfile(matlabroot, 'bin', 'matlab.exe'), log, expr);
    end
    bat = fullfile(here, 'out', ['run_' j.name '.bat']);
    fid = fopen(bat, 'w');
    fprintf(fid, '@echo off\r\ncd /d "%s"\r\nset OMP_NUM_THREADS=1\r\n%s\r\n>"%s" echo %%ERRORLEVEL%%\r\n', ...
            here, strrep(cmd, '%', '%%'), rc);
    fclose(fid);
    system(sprintf('start "%s" /min cmd /c "%s"', j.name, bat));
    return
end
if octave
    exe = fullfile(OCTAVE_HOME, 'bin', 'octave');
    if ~exist(exe, 'file'), exe = 'octave'; end
    cmd = sprintf('%s --no-gui --eval "%s"', exe, expr);
    [nx, ~] = system('command -v xvfb-run');
    if strcmp(j.name, 'figs') && isempty(getenv('DISPLAY')) && nx == 0, cmd = ['xvfb-run -a ' cmd]; end
else
    cmd = sprintf('"%s" -singleCompThread -batch "%s"', fullfile(matlabroot, 'bin', 'matlab'), expr);
end
system(sprintf('(cd "%s" && OMP_NUM_THREADS=1 %s > "%s" 2>&1; echo $? > "%s") &', here, cmd, log, rc));
end

function ok = run_here(here, j)
% run one job in this session, with its console output in out/run_<job>.log
old = cd(here); back = onCleanup(@() cd(old));
log = fullfile(here, 'out', ['run_' j.name '.log']);
if exist(log, 'file'), delete(log); end
diary(log); ok = true;
try
    eval(j.expr);
catch err
    fprintf('%s\n', err.message); ok = false;
end
diary('off'); close all;
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end
