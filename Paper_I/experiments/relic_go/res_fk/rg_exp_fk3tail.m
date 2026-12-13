function rg_exp_fk3tail(name, tags)
%RG_EXP_FK3TAIL Fushe-Kuqe, section A-A': salt held against the natural flow (Proposition 4 of Paper II) for further
%   members of the posterior. As rg_exp_fktail.m, for a list of sections whose steady state is stored
%   (rg_exp_fk3open.m, rg_exp_fk3secens.m): the return fraction of the depth intervals of wells 388 and 505 for a
%   cut at the column of well 345, and that of well 505 for a cut at the column of well 388, with the natural
%   chloride of the three intervals. The wells keep their distances from the model shore (they lie south of the
%   rows in which the open coast replaces the lagoon shore).
%   Writes res_fk/fk3_tail_<name>.json and out/log_fk3tail_<name>.txt.
here = rg_setup(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, ['log_fk3tail_', name, '.txt']), 'w'); T0 = tic;
Fg = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
names = {'345', '388', '505'}; k3 = [2 3 4]; dist = 1000 * Fg.profEns.dist(:)';
ztop = Fg.profile.wtop(k3)'; zbot = Fg.profile.wbase(k3)'; hw = 150; Sobs = fk_obs(); CLS = Sobs.CLS; CLF = Sobs.CLF;
pairs = [1 2; 1 3; 2 3];
R = struct('name', name, 'tags', {tags}, 'dist', dist, 'pairs', pairs);
logH = nan(numel(tags), 3); logHm = logH; gap = logH; clMean = nan(numel(tags), 3); clMax = clMean; colMax = clMean; ok = false(numel(tags), 1);
for t = 1:numel(tags)
    try
        B = rg_fk_section(tags{t}); s = B.s; op = B.op; cn = B.cn; g0 = B.Z.ground;
        F = rg_frozen(s, op, cn, 0, Inf); T = F.T; R0 = rg_cut(T, B.xs, [], F.b); x = R0.x; col = R0.col;
        for b = 1:3
            k = abs(B.xs - dist(b)) <= hw & B.zs >= ztop(b) - g0 & B.zs <= zbot(b) - g0;
            clMean(t, b) = CLF + (CLS - CLF) * mean(cn(k)); clMax(t, b) = CLF + (CLS - CLF) * max(cn(k));
            [~, j0] = min(abs(x - dist(b))); colMax(t, b) = max(cn(col == j0));
        end
        for p = 1:3
            a = pairs(p, 1); b = pairs(p, 2); [~, j0] = min(abs(x - dist(a))); Rc = rg_cut(T, B.xs, j0, F.b);
            bx = find(abs(B.xs - dist(b)) <= hw & B.zs >= ztop(b) - g0 & B.zs <= zbot(b) - g0 & col > j0);
            hb = Rc.h(bx); logH(t, p) = log10(max(mean(hb), realmin)); logHm(t, p) = log10(max(max(hb), realmin));
            gap(t, p) = max(abs(Rc.h(col > j0) - Rc.hf(col > j0)));
        end
        ok(t) = true;
        say(lg, '%s: return fraction (largest in the interval) 345 to 388 10^%.2f, 345 to 505 10^%.2f, 388 to 505 10^%.2f; natural chloride of the three intervals %s mg/L (largest %s); largest natural fraction in the three columns %s; two forms agree to %.1e (%.0f s)\n', ...
            tags{t}, logHm(t, 1), logHm(t, 2), logHm(t, 3), mat2str(round(clMean(t, :))), mat2str(round(clMax(t, :))), mat2str(colMax(t, :), 3), max(gap(t, :)), toc(T0));
    catch err
        say(lg, '%s: failed (%s)\n', tags{t}, err.message);
    end
    R.ok = ok; R.logH = logH; R.logHmax = logHm; R.gap = gap; R.clMean = clMean; R.clMax = clMax; R.colMax = colMax;
    fid = fopen(fullfile(here, 'res_fk', ['fk3_tail_', name, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
end
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
