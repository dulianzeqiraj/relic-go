function out = rg_ens_open()
%RG_ENS_OPEN Areal chloride model of the chloride study calibrated again with the sea boundary at the open coast.
%   The model of the chloride study has its sea boundary at the shore of the Patok lagoon, where the shoreline of
%   the elevation model lies. Here the boundary is moved to the open coast in the rows of the lagoon (fk_areal):
%   only the Robin link between the western edge of the aquifer and the sea becomes longer. Geometry, prior,
%   targets and the cells in which the targets are evaluated stay those of the chloride study, and the 20 000 prior
%   draws are the same (fk_ens). Both calibrations, with their 2000 members, are evaluated at the mapped wells
%   (fk_members).
%   Output:  res_fk/ens_open.json  (both calibrations: weights, posterior quantiles, the members at the wells)
%            out/fk_section_o05.mat, _o50.mat, _o95.mat  (inputs of the variable-density section with the boundary
%            at the open coast, for the members at the 5th, 50th and 95th percentile of the deep-wedge area; listed
%            in res_fk/members.json)
%   usage: rg_ens_open
here = fileparts(fileparts(mfilename('fullpath')));
O = fk_obs(); Mp = jsondecode(fileread(fullfile(here, 'res_fk', 'members.json')));
maps = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_maps.json')));
L = fk_ens('lagoon'); E = fk_ens('open');
out = struct('N', int32(20000), 'x_open', 0.3, 'rows', [32.25 36.5], ...
             'shift_rows', {num2cell(L.m.shore(E.m.rows_open)' - 0.3)}, 'names', {L.names});
par = {'R', 'eta', 'b_c', 'b_e', 'L_B', 'ground', 'w', 'Cl_s'};
ens = {'lagoon', L; 'open', E};
for a = 1:2
    X = ens{a, 2}; post = struct(); prm = struct();
    for k = 1:numel(X.names), post.(X.names{k}) = wq(X.S(:, k), X.w); end
    for k = 1:numel(par), prm.(par{k}) = wq(X.P.(par{k}), X.w); end
    out.(ens{a, 1}) = struct('ess', X.ess, 'post', post, 'params', prm);
    fprintf('%s boundary: effective sample size %.0f\n', ens{a, 1}, X.ess);
end
for a = 1:2
    name = ens{a, 1}; X = ens{a, 2};
    F = fk_members(X);
    e = struct('unique', int32(numel(unique(X.idx))), 'wedge_area', q3(F.wa), 'hlit', q3(F.hlit), 'z', F.ZS, ...
               'f340', q3(F.f340), 'P186_340', mean(F.f340 >= O.G.w340, 1), 'zeta340', q3(F.zeta340), ...
               'h340', q3(F.h340), 'base340', q3(F.base340), 'P186_base340', mean(F.base340 >= O.G.w340), ...
               'f341', q3(F.f341), 'f503', q3(F.f503), 'z341', q3(F.z341), 'z503', q3(F.z503), ...
               'P047_341', mean(F.z341 >= O.G.w341, 1), 'P047_503', mean(F.z503 >= O.G.w503, 1));
    obs = cellfun(@(n) maps.pwells.(n).cl, F.pwells);
    cl = O.CLF + F.pw * (O.CLS - O.CLF);
    e.pw = struct('names', {F.pwells}, 'q', q3(cl), 'Pge', mean(cl >= obs, 1), 'obs', obs);
    lim = cellfun(@(n) lower_limit(maps.profile.wells.(['x' n]).cl), F.prof);
    cl = O.CLF + F.pr * (O.CLS - O.CLF);
    e.prof = struct('names', {F.prof}, 'q', q3(cl), 'Pge', mean(cl >= lim, 1), 'lim', lim);
    ex = rg_omap();
    for b = 1:2
        tds = upper_limit(maps.wells.(['x' F.extra{b}]){3});
        flim = (tds * O.CLS / O.SALT - O.CLF) / (O.CLS - O.CLF);
        Z = reshape(F.ex(:, b, :), [], 9);
        ex = rg_omap(ex, F.extra{b}, struct('tds', tds, 'flim', flim, 'top', q3(F.extop(:, b)), 'q', q3(Z), ...
                                            'Pabove', mean(Z > flim, 1)));
    end
    e.extra = ex;
    out.(name).members = e;
    picks = Mp.([name '_pick']); tg = {'05', '50', '95'}; pk = rg_omap(); sorted = sort(F.wa);
    for t = 1:3
        d = picks.(['x' tg{t}]); r = find(X.idx == d, 1);
        pos = floor(str2double(['0.' tg{t}]) * 2000) + 1;
        if isempty(r) || F.wa(r) ~= sorted(pos)
            error('rg:ens', 'member %d is not at the %s-th percentile of the wedge area (%s)', d, tg{t}, name);
        end
        pk = rg_omap(pk, tg{t}, struct('member', int32(d - 1), 'wedge_area', F.wa(r)));
        if strcmp(name, 'open')
            p = fkcl_member(X.P, d); j = round(36.5 / X.m.dx) + 1;
            sec = fk_secin(X.m, p, X.m.shore(j));
            fn = fullfile(here, 'out', ['fk_section_o' tg{t} '.mat']);
            if ~exist(fn, 'file')                % an existing file may hold the converged state (rg_exp_fk3open)
                S = sec; S.index = d - 1; save('-v7', fn, '-struct', 'S');
            end
            sc = struct('Qin', sec.Qin, 'L', sec.L, 'eta', sec.eta, 'R', sec.R, 'b_c', sec.b_c, 'w', sec.w, ...
                        'ground', sec.ground, 'toe_strack', sec.toe_strack, 'shore', sec.shore, ...
                        'nx', int32(numel(sec.top)), 'Kmin', min(sec.Kcol), 'Kmax', max(sec.Kcol));
            if t == 1, secs = rg_omap(); end
            secs = rg_omap(secs, tg{t}, sc);
            fprintf('section o%s: member %d, inflow %.3f m2/d, L %.0f m, toe (sharp interface) %.0f m from the open coast\n', ...
                    tg{t}, d - 1, sec.Qin, sec.L, sec.toe_strack);
        end
    end
    out.(name).picks = pk;
    fprintf('%s: members run\n', name);
end
out.sections = secs;
rg_json(out, fullfile(here, 'res_fk', 'ens_open.json'));
for a = 1:2
    o = out.(ens{a, 1}); e = o.members;
    fprintf('--- boundary at the %s: ESS %.0f\n', ens{a, 1}, o.ess);
    fprintf('   posterior (5, 50, 95%%): head %s m; f_mid SW %s; toe area %s km2\n', mat2str(o.post.h_lit, 3), ...
            mat2str(o.post.fmid_sw, 3), mat2str(o.post.toe_area_km2, 4));
    fprintf('   well 340: P(f >= %g) at %s m: %s; at the base %.3f\n', O.G.w340, mat2str(F.ZS), mat2str(e.P186_340, 3), e.P186_base340);
    fprintf('   P wells: P(model >= observed) %s; profile wells: P(model >= class limit) %s\n', mat2str(e.pw.Pge, 4), mat2str(e.prof.Pge, 4));
end
end

function q = wq(x, w)
% weighted quantiles 5, 50 and 95 %: the first value, in increasing order, at which the cumulative weight reaches q
[xs, o] = sort(x(:)); c = cumsum(w(o)); qs = [0.05 0.5 0.95]; q = zeros(1, 3);
for k = 1:3
    j = find(c >= qs(k), 1, 'first'); if isempty(j), j = numel(xs); end
    q(k) = xs(j);
end
end

function Q = q3(A)
% quantiles 5, 50 and 95 % of each column (rows of the result); a vector gives one row
if isvector(A), Q = fkcl_quantile(A(:), [0.05 0.5 0.95])'; else, Q = fkcl_quantile(A, [0.05 0.5 0.95])'; end
end

function v = lower_limit(cls)
% lower limit of a chloride or TDS class written as 'a-b', '>a' or '<b' (mg/L)
t = regexp(cls, '[0-9.]+', 'match'); if cls(1) == '<', v = 0; else, v = str2double(t{1}); end
end

function v = upper_limit(cls)
t = regexp(cls, '[0-9.]+', 'match'); v = str2double(t{end});
end
