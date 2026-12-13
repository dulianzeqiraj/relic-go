function run_all(slots)
%RUN_ALL Run every computation of Paper I of RELIC-GO, in dependency order, from the data of the Fushe-Kuqe study
%   and the synthetic test: the results in res/ and res_fk/, the working files in out/ and the figures in figs/
%   (66 jobs).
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
Q5 = '[0.5 0.7 1 1.4 2]';
% synthetic test
J = add(J, 'truth', 'rg_exp_truth', {}, 11);
J = add(J, 'survival', 'rg_exp_survival', {'truth'}, 5);
for k = 1:3, J = add(J, sprintf('family%d', k), sprintf('rg_exp_family(%d, 3)', k), {'truth'}, 4); end
J = add(J, 'family_collect', 'rg_exp_family(''collect'')', {'family1', 'family2', 'family3'}, 4);
J = add(J, 'exchange', 'rg_exp_exchange', {'truth'}, 6);
J = add(J, 'chord', 'rg_exp_chord', {'exchange'}, 1);      % linear model fitted to the isotherm (Table 3)
J = add(J, 'capsyn', 'rg_exp_capsyn', {'truth'}, 2);       % the two bounds of Corollary 5 (Section 4.4)
J = add(J, 'decide', 'rg_exp_decide', {'truth'}, 2);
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
for t = {'p05', 'p50'}
    J = add(J, ['fkcap_' t{1}], sprintf('rg_exp_fkcap(''%s'')', t{1}), {'export'}, 50);   % Corollary 5 at the site
end
J = add(J, 'rob_p50_narrow', 'rg_exp_fk2rob(''p50'', [0.8 1 1.25], ''narrow'')', {'export'}, 4);
J = add(J, 'rob_p50_wide', sprintf('rg_exp_fk2rob(''p50'', %s, ''wide'')', Q5), {'export'}, 5);
J = add(J, 'rob_p05_wide', sprintf('rg_exp_fk2rob(''p05'', %s, ''wide'')', Q5), {'export'}, 5);
J = add(J, 'profile', 'rg_exp_profile', {'export'}, 2);
J = add(J, 'profile_pump', 'rg_exp_profile_pump', {'export'}, 8);
J = add(J, 'fkshift', 'rg_exp_fkshift', {'export'}, 1);
J = add(J, 'collect', 'rg_collect', {'survival', 'family_collect', 'exchange', 'decide', 'fk_p05', 'fk_p50', 'fk_p95'}, 1);
J = add(J, 'fig_data', 'rg_fig_data', {'collect', 'ens_depth', 'fk2_p05', 'fk2_p50', 'fk2_p95', 'rob_p50_narrow', ...
                                'rob_p50_wide', 'rob_p05_wide', 'profile', 'profile_pump', 'fkshift'}, 1);
% field site: computations that read fk_fig.json
J = add(J, 'fkwells', 'rg_exp_fkwells', {'fig_data'}, 3);
for t = {'p05', 'p50', 'p95'}
    J = add(J, ['wellpump_' t{1}], sprintf('rg_exp_fkwellpump(''%s'')', t{1}), {'fig_data'}, 15);
    J = add(J, ['wellpair_' t{1}], sprintf('rg_exp_fkwellpair(''%s'')', t{1}), {['wellpump_' t{1}]}, 2);
end
J = add(J, 'fk3open', 'rg_exp_fk3open', {'fig_data', 'ens_open'}, 4);
J = add(J, 'secens_el', 'rg_exp_fk3secens(''el'')', {'fig_data', 'ens_sections'}, 14);
J = add(J, 'secens_eo', 'rg_exp_fk3secens(''eo'')', {'fig_data', 'ens_sections'}, 24);
J = add(J, 'tail_el', sprintf('rg_exp_fk3tail(''el'', %s)', EL), {'secens_el'}, 1);
J = add(J, 'tail_eo', sprintf('rg_exp_fk3tail(''eo'', %s)', EO), {'secens_eo'}, 1);
J = add(J, 'draw_p50', 'rg_exp_fk3draw(''p50'')', {'export'}, 90);
J = add(J, 'draw_o50', 'rg_exp_fk3drawo(''o50'', 4080)', {'fk3open'}, 39);
cq = {'p05', 1; 'p05', 1.4; 'p05', 2; 'p50', 1; 'p95', 1};
for a = 1:size(cq, 1)
    J = add(J, sprintf('coast_%s_q%d', cq{a, 1}, round(100 * cq{a, 2})), sprintf('rg_exp_fk3coast(''%s'', %g)', cq{a, :}), ...
        {'export'}, 1 + 19 * strcmp(cq{a, 1}, 'p05'));
end
for t = {'o05', 'o50', 'o95'}
    J = add(J, ['coast_' t{1} '_q100'], sprintf('rg_exp_fk3coast(''%s'', 1, [1670 2410])', t{1}), {'fk3open'}, ...
        3 + 21 * ~strcmp(t{1}, 'o95'));
end
J = add(J, 'grid', 'rg_exp_fk3grid', {'export'}, 22);
J = add(J, 'gridc_el01', 'rg_exp_fk3gridc({''el01''}, ''el01'')', {'secens_el'}, 2);
J = add(J, 'gridc_p05', 'rg_exp_fk3gridc({''p05''}, ''p05'')', {'export'}, 2);
J = add(J, 'gridc_p50', 'rg_exp_fk3gridc({''p50''}, ''p50'')', {'export'}, 6);
J = add(J, 'forget', 'rg_exp_fk3forget', {'export'}, 4);
J = add(J, 'profile2035', 'rg_exp_profile2035', {'profile_pump', 'fig_data'}, 2);
J = add(J, 'aquifer', 'rg_fk_aquifer', {'ens_open'}, 1);
J = add(J, 'figs', 'rg_figs', {'fig_data', 'fkwells', 'profile2035', 'aquifer'}, 9);
J = add(J, 'text_values', 'rg_text_values', {'collect', 'fig_data'}, 1);   % values that the text derives
J = add(J, 'rev', 'rg_fk_rev', {'chem', 'export', 'ens_sections', 'secens_el', 'secens_eo'}, 1);   % analyses, end-member, grid
J = add(J, 'mcx', 'rg_exp_mcx', {'geo'}, 1);                  % four-cation exchange columns, loss of normality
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
