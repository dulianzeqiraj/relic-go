function rg_exp_fkdisp(tag)
%RG_EXP_FKDISP Fushe-Kuqe, section A-A', one posterior member: the dispersivity of the section and the
%   age of its water. For longitudinal dispersivities of 10, 50, 100 and 300 m (transverse: one tenth) the steady
%   state of the member is computed again on the same grid, and with it
%   (A) the seawater fraction at well 340 in the three depth bands and the toe of the wedge;
%   (B) the largest age of a relic in the gravel that still supplies the part that the wedge leaves open (frozen
%       natural flow, Theorem 1), and the e-folding time of the slowest flushing mode;
%   (C) the return fractions of Proposition 4 from the column of well 345 to the depth intervals of wells 388 and
%       505 and from the column of well 388 to the interval of well 505 (largest value in the interval);
%   (D) the mean age of the water, from the steady age equation T a = pore volume, in the three bands of well 340
%       and in the intervals of wells 388 and 505.
%   Writes res_fk/fkdisp_<tag>.json and out/log_fkdisp_<tag>.txt.
here = rg_setup(); P = rg_par(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, ['log_fkdisp_', tag, '.txt']), 'w'); T0 = tic;
Sobs = fk_obs(); Gobs = Sobs.G.w340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
Fg = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
k3 = [2 3 4]; dist = 1000 * Fg.profEns.dist(:)'; ztop = Fg.profile.wtop(k3)'; zbot = Fg.profile.wbase(k3)';
pairs = [1 2; 1 3; 2 3];
aLs = [10 50 100 300]; nA = numel(aLs); ages = 0:3000;
Z = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z.ground; C = fkcl_config();
R = struct('tag', tag, 'aL', aLs, 'aT', aLs / 10, 'Gobs', Gobs, 'bands', bands, 'xw', xw, 'hw', hw, 'dist', dist, ...
           'pairs', pairs, 'Qin', Z.Qin, 'phi', C.secPhi, 'CLS', Sobs.CLS, 'CLF', Sobs.CLF);
nat = nan(nA, nb); need = nat; Tstar = nat; ageB = nat; ef = nan(nA, 1); toe = ef; logHm = nan(nA, 3);
ageI = nan(nA, 3); clI = ageI; gapN = ef; ok = false(nA, 1);
c0 = [];
for a = 1:nA
    try
        so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', aLs(a), ...
                    'aT', aLs(a) / 10, 'Qin', Z.Qin, 'mode', 'field');
        s = fkcl_vd_init(Z.xe(:)', Z.ze(:), Z.top(:)', Z.bot(:)', Z.Kcol(:)', so);
        xs = reshape(s.xc(s.ii), [], 1); zs = reshape(s.zc(s.jj), [], 1); N = numel(xs);
        O = zeros(N, nb);
        for b = 1:nb
            wc = find(abs(xs - xw) <= hw & zs >= bands(b, 1) - g0 & zs <= bands(b, 2) - g0);
            O(wc, b) = 1 / numel(wc);
        end
        op = vdt_ops(s, find(O(:, 2) > 0));
        if isempty(c0), c0 = min(max(reshape(Z.c(s.act), [], 1), 0), 1); end
        if a > 1                                     % reach the state of the new dispersivity by implicit steps
            dt = 30; k = 0;
            while dt < 3e7 && k < 400
                [c1, in] = vdt_step(s, op, c0, dt, 0, c0); k = k + 1;
                if in.ok && all(isfinite(c1)), c0 = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
                if dt < 1e-2, error('rg:fk', 'continuation to the dispersivity %g m failed', aLs(a)); end
            end
        end
        [cn, in] = vdt_step(s, op, c0, Inf, 0, c0);
        if ~in.ok, error('rg:fk', 'steady state for the dispersivity %g m did not converge', aLs(a)); end
        gapN(a) = in.res; c0 = cn;
        % (A) the screens of well 340 and the toe (seaward-most column without seawater at half strength)
        nat(a, :) = O' * cn; need(a, :) = max(Gobs - nat(a, :), 0);
        h = cn >= 0.5; if any(h), toe(a) = max(xs(h)); else, toe(a) = 0; end
        % (B) survival caps of a relic of the strength of seawater on top of the natural state
        Fy = rg_frozen(s, op, cn, 0, P.dty); G = rg_aged(Fy, O, ages); eb = 1 - cn;
        for b = 1:nb
            cap = squeeze(G(:, b, :))' * eb;
            if need(a, b) == 0, Tstar(a, b) = Inf; else
                kk = find(cap >= need(a, b), 1, 'last'); if ~isempty(kk), Tstar(a, b) = ages(kk); end
            end
        end
        E = rg_principal(Fy.T, op.store, 0); ef(a) = E.efold;
        % (C) return fractions of Proposition 4 for the natural flow
        F = rg_frozen(s, op, cn, 0, Inf); T = F.T; R0 = rg_cut(T, xs, [], F.b); x = R0.x; col = R0.col;
        for p = 1:3
            i1 = pairs(p, 1); i2 = pairs(p, 2); [~, j0] = min(abs(x - dist(i1))); Rc = rg_cut(T, xs, j0, F.b);
            bx = find(abs(xs - dist(i2)) <= hw & zs >= ztop(i2) - g0 & zs <= zbot(i2) - g0 & col > j0);
            logHm(a, p) = log10(max(max(Rc.h(bx)), realmin));
        end
        % (D) mean age of the water (years): T a = pore volume, with T the steady operator of the natural flow
        A = (T \ op.store) / 365.25;
        ageB(a, :) = (O' * A)';
        for i = 1:3
            k = abs(xs - dist(i)) <= hw & zs >= ztop(i) - g0 & zs <= zbot(i) - g0;
            ageI(a, i) = mean(A(k)); clI(a, i) = Sobs.CLF + (Sobs.CLS - Sobs.CLF) * mean(cn(k));
        end
        ok(a) = true;
        say(lg, '%s, dispersivity %g m: well 340 bands %s (need %s); toe %.0f m; largest age %s y; e-folding %.1f y; return 345->388 10^%.2f, 345->505 10^%.2f, 388->505 10^%.2f; mean age at well 340 %s y, in the intervals of 345, 388, 505 %s y (natural chloride %s mg/L); Newton %.1e (%.0f s)\n', ...
            tag, aLs(a), mat2str(nat(a, :), 3), mat2str(need(a, :), 3), toe(a), mat2str(Tstar(a, :)), ef(a), ...
            logHm(a, 1), logHm(a, 2), logHm(a, 3), mat2str(round(ageB(a, :))), mat2str(round(ageI(a, :))), ...
            mat2str(round(clI(a, :))), gapN(a), toc(T0));
    catch err
        say(lg, '%s, dispersivity %g m: failed (%s)\n', tag, aLs(a), err.message);
    end
    R.ok = ok; R.nat = nat; R.need = need; R.toe = toe; R.Tstar = Tstar; R.efold = ef; R.logHmax = logHm;
    R.ageBands = ageB; R.ageInt = ageI; R.clInt = clI; R.gapNewton = gapN;
    fid = fopen(fullfile(here, 'res_fk', ['fkdisp_', tag, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
end
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
