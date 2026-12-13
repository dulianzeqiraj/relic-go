function rg_exp_fkwellpair(tag)
%RG_EXP_FKWELLPAIR Fushe-Kuqe, section A-A', one posterior member: the pair test of pumping alone.
%   For each well of the 1999 profile (345, 388, 505), the line of wells at its mapped distance pumps at the rate
%   that rg_exp_fkwellpump found (lower limit of the chloride class of 1999 in the pumped water by 1999). The state
%   of 1999 is then read at the depth intervals of all three wells: mean and largest seawater fraction of each
%   interval and largest value of the whole column. Writes res_fk/fk_wellpair_<tag>.json.
here = rg_setup(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, ['log_fkwellpair_', tag, '.txt']), 'w'); T0 = tic;
F = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
P = jsondecode(fileread(fullfile(here, 'res_fk', ['fk_wellpump_', tag, '.json'])));
names = {'345', '388', '505'}; k3 = [2 3 4]; dist = 1000 * F.profEns.dist(:)'; ztop = F.profile.wtop(k3)'; zbot = F.profile.wbase(k3)';
hw = 150; Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
n = 136; dts = 365.25 / 4 * ones(1, n);
res = struct('pumped', {}, 'mult', {}, 'sample', {}, 'mean', {}, 'max', {}, 'colMax', {}, 'colMean', {}, 'natMean', {}, 'natColMax', {}, 'ok', {});
for w = 1:numel(names)
    m = P.res(w).mult;
    r = struct('pumped', names{w}, 'mult', m, 'sample', NaN, 'mean', nan(1, 3), 'max', nan(1, 3), 'colMax', nan(1, 3), 'colMean', nan(1, 3), ...
               'natMean', nan(1, 3), 'natColMax', nan(1, 3), 'ok', false);
    if isfinite(m)
        B = rg_fk_section(tag, [dist(w) - hw, dist(w) + hw, ztop(w) - g0, zbot(w) - g0]); c = B.cn; ok = true;
        for j = 1:3
            bj = find(abs(B.xs - dist(j)) <= hw & B.zs >= ztop(j) - g0 & B.zs <= zbot(j) - g0); cj = find(abs(B.xs - dist(j)) <= hw);
            r.natMean(j) = mean(c(bj)); r.natColMax(j) = max(c(cj));
        end
        for k = 1:n
            cold = c; [c, in] = vdt_step(B.s, B.op, cold, dts(k), m * B.Qin, cold);
            if ~in.ok || any(~isfinite(c)), ok = false; break; end
        end
        if ok
            r.sample = B.o' * c; r.ok = true;
            for j = 1:3
                bj = find(abs(B.xs - dist(j)) <= hw & B.zs >= ztop(j) - g0 & B.zs <= zbot(j) - g0); cj = find(abs(B.xs - dist(j)) <= hw);
                r.mean(j) = mean(c(bj)); r.max(j) = max(c(bj)); r.colMax(j) = max(c(cj)); r.colMean(j) = mean(c(cj));
            end
        end
    end
    res(end + 1) = r; %#ok<AGROW>
    say(lg, 'member %s, pumping at well %s, %.3f of the inflow: sample %.5f; means at 345, 388, 505: %s; largest in the intervals: %s; largest in the columns: %s; natural means %s\n', ...
        tag, names{w}, m, r.sample, mat2str(r.mean, 4), mat2str(r.max, 4), mat2str(r.colMax, 4), mat2str(r.natMean, 3));
end
J = struct('tag', tag, 'res', res, 'names', {names}, 'dist', dist, 'ztop', ztop, 'zbot', zbot);
fid = fopen(fullfile(here, 'res_fk', ['fk_wellpair_', tag, '.json']), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
