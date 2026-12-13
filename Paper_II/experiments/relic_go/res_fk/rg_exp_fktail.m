function rg_exp_fktail()
%RG_EXP_FKTAIL Fushe-Kuqe, section A-A', three posterior members: salt held against the natural flow
%   (Proposition 4 of Paper II). For each member: the slices in which a cell passes more water landward than seaward (the
%   circulation of the wedge), the ratios landward of them, and the return fraction of the depth intervals of
%   wells 388 and 505 for a cut at the column of well 345 and at that of well 388. Writes res_fk/fk_tail.json.
here = rg_setup(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, 'log_fktail.txt'), 'w'); T0 = tic;
Fg = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
tags = {'p05', 'p50', 'p95'}; names = {'345', '388', '505'}; k3 = [2 3 4]; dist = 1000 * Fg.profEns.dist(:)';
ztop = Fg.profile.wtop(k3)'; zbot = Fg.profile.wbase(k3)'; hw = 150; x340 = 1000 * Fg.shore.dist;
res = struct('tag', {}, 'x', {}, 'eta', {}, 'xCirc', {}, 'nStep', {}, 'etaLand', {}, 'aL', {}, 'dx', {}, 'cut', {}, 'cbar', {}, 'logCbar', {}, 'cmax', {}, 'ledger', {}, 'decay', {}, 'zetaHat', {}, 'xOne', {}, 'zetaLand', {});
for t = 1:3
    B = rg_fk_section(tags{t}); s = B.s; op = B.op; cn = B.cn; N = op.N; g0 = B.Z.ground;
    F = rg_frozen(s, op, cn, 0, Inf); T = F.T; R = rg_cut(T, B.xs, [], F.b); x = R.x; nc = numel(x); eta = R.eta; col = R.col;
    fin = isfinite(eta); circ = find(fin & eta >= 1, 1, 'last'); if isempty(circ), circ = 1; end
    land = (circ + 1:nc - 1)'; nStep = nnz(~fin(land)); el = eta(land); el = el(isfinite(el));
    jj = (circ + 1:nc - 2)'; W = R.Wm * cn; ell = full(sum(T, 1))';
    led = max(abs((R.Wm(jj + 1, :) * cn + R.Lm(jj, :) * (ell .* cn) - R.Wp(jj, :) * cn) ./ max(R.Wp(jj, :) * cn, realmin)));
    ok = isfinite(eta(jj)); dc = max(full(W(jj(ok) + 1)) ./ max(eta(jj(ok)) .* full(W(jj(ok))), realmin));
    cbar = full(W ./ max(R.P, realmin)); cmax = accumarray(col, cn, [nc 1], @max);
    r = struct('tag', tags{t}, 'x', x', 'eta', eta', 'xCirc', x(circ), 'nStep', nStep, 'etaLand', [min(el) median(el) max(el)], 'aL', s.aL, 'dx', median(diff(x)), ...
               'cut', [], 'cbar', cbar', 'logCbar', log10(max(cbar', realmin)), 'cmax', cmax', 'ledger', full(led), 'decay', full(dc), ...
               'zetaHat', R.zetaHat', 'xOne', x(find(R.zetaHat >= 1 - 1e-9, 1, 'last')), 'zetaLand', []);
    k1 = find(R.zetaHat >= 1 - 1e-9, 1, 'last'); zl = R.zeta(col > k1); r.zetaLand = [min(zl), median(zl), max(zl)];
    say(lg, '   return ratios: the running maximum is one up to x = %.0f m; landward of it %.4f to %.4f (median %.4f)\n', r.xOne, r.zetaLand([1 3 2]));
    say(lg, 'member %s: %d slices; a cell passes more water landward than seaward up to x = %.0f m; landward of it %d slices with a cell that has no seaward neighbour;\n   ratios there %.4f to %.4f (median %.4f); ledger of the cuts closed to %.1e; largest W(j+1)/(eta_j W_j) %.6f\n', ...
        tags{t}, nc, x(circ), nStep, min(el), max(el), median(el), full(led), full(dc));
    cuts = struct('at', {}, 'xcut', {}, 'to', {}, 'n', {}, 'h', {}, 'logH', {}, 'hMax', {}, 'logHmax', {}, 'border', {}, 'borderBar', {}, 'closed', {}, 'gap', {}, 'logProd', {}, 'viol', {});
    pairs = [1 2; 1 3; 2 3];
    for p = 1:size(pairs, 1)
        a = pairs(p, 1); b = pairs(p, 2); [~, j0] = min(abs(x - dist(a))); Rc = rg_cut(T, B.xs, j0, F.b);
        bx = find(abs(B.xs - dist(b)) <= hw & B.zs >= ztop(b) - g0 & B.zs <= zbot(b) - g0 & col > j0);
        hb = Rc.h(bx); [~, jb] = min(abs(x - dist(b))); n = jb - j0; aM = median(R.pp(col > j0 & col < nc) ./ max(R.pm(col > j0 & col < nc) - R.pp(col > j0 & col < nc), realmin));
        c = struct('at', names{a}, 'xcut', x(j0), 'to', names{b}, 'n', n, 'h', mean(hb), 'logH', log10(max(mean(hb), realmin)), 'hMax', max(hb), 'logHmax', log10(max(max(hb), realmin)), ...
                   'border', max(cn(col == j0)), 'borderBar', cbar(j0), 'closed', n * log10(aM / (1 + aM)), 'gap', max(abs(Rc.h(col > j0) - Rc.hf(col > j0))), ...
                   'logProd', sum(log10(R.zetaHat(j0 + 1:jb))), 'viol', 0);
        zq = R.zetaHat; zq(1:j0) = 1; pq = cumprod(zq); c.viol = max(Rc.h(col > j0) - pq(col(col > j0)));
        cuts(end + 1) = c; %#ok<AGROW>
        say(lg, '   cut at the column of well %s (x = %.0f m, largest natural fraction %.3e): return fraction of the interval of well %s, %d columns landward: mean 10^%.2f, largest 10^%.2f;\n      product of the running maxima 10^%.2f (largest h - zbar %.1e); (a/(1+a))^n = 10^%.2f; two forms agree to %.1e\n', ...
            names{a}, x(j0), c.border, names{b}, n, c.logH, c.logHmax, c.logProd, c.viol, c.closed, c.gap);
    end
    r.cut = cuts; res(end + 1) = r; %#ok<AGROW>
end
J = struct('res', res, 'dist', dist, 'x340', x340);
fid = fopen(fullfile(here, 'res_fk', 'fk_tail.json'), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
