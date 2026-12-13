function rg_exp_tail()
%RG_EXP_TAIL Synthetic test of Proposition 4 of Paper II: salt held against the flow.
%   Natural flow of the test section, landward of the circulation of the wedge.
%   (1) Ledger of every cut, for the steady state, for the modern label and for a relic in the slow zone.
%   (2) Decay of the seaward transfer, W(j+1) <= eta_j W(j): the steady state and the modern label at every step;
%       equality where the flow is layered; and the relic, whose store declines and which does not obey it.
%   (3) Return fraction h of the cells landward of the cut: the two forms, the bound z <= h C for the salt that
%       enters, in the steady state and along the history, and the product of the ratios as its closed form.
%   (4) Certificate for the pumped wells and for a screen farther inland: Theorem 3 against Proposition 4 of Paper II.
%   (5) Return ratios of the cells and the product of their running maxima as a comparison vector: the condition
%       T_II zbar >= |T_I,dI| 1, the bound h <= zbar, equality where the flow is layered.
%   (6) Flows that change: random sequences of the natural flows of the inflows P.Qrob, one comparison vector
%       for the whole family.
%   Writes out/rg_tail.mat and out/log_tail.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_tail.txt'), 'w'); T0 = tic;
if exist('OCTAVE_VERSION', 'builtin'), rand('seed', P.seed); else, rng(P.seed); end %#ok<RAND>
B = rg_base(P.Q); s = B.s; op = B.op; N = op.N; cn = B.cn; yr = 365.25;
F = rg_frozen(s, op, cn, 0, P.dty); T = F.T; St = F.S;
R0 = rg_cut(T, B.xs); nc = numel(R0.x);
bad = find(~(R0.eta(2:nc - 1) < 1), 1, 'last'); if isempty(bad), j0 = 2; else, j0 = bad + 2; end
R = rg_cut(T, B.xs, j0, F.b); col = R.col; I = col > j0; S0 = col == j0; h = R.h; x = R.x;
jj = (j0:nc - 2)'; eta = R.eta; ell = full(sum(T, 1))';
tail.j0 = j0; tail.x0 = x(j0); tail.x = x'; tail.eta = eta'; tail.etaMin = R.etaMin'; tail.skip = full(R.skip); tail.nI = nnz(I);
tail.bLand = full(R.bLand); tail.ellLand = max(abs(ell(I)));
say(lg, 'section of %d cells in %d slices; every cell passes more water seaward than landward from slice %d (x = %.0f m) on; %d cells landward of it;\n   sea source there %.1e, outflow there %.1e, links between slices that are not neighbours %.1e\n', ...
    N, nc, j0, x(j0), nnz(I), tail.bLand, tail.ellLand, tail.skip);
led = @(z, zo) (R.Wm(jj + 1, :) * z + R.Lm(jj, :) * (ell .* z) + R.Lm(jj, :) * (St .* (z - zo)) - R.Wp(jj, :) * z) ./ max(R.Wp(jj, :) * z, realmin);
dec = @(z) (R.Wm(jj + 1, :) * z) ./ max(eta(jj) .* (R.Wm(jj, :) * z), realmin);

% ---------------------------------------------------------------- steady state
W = R.Wm * cn; cbar = W ./ max(R.P, realmin);
tail.ledSteady = full(max(abs(led(cn, cn)))); d0 = full(dec(cn)); tail.decSteady = max(d0); tail.decSteadyMin = min(d0);
lay = (eta(jj) - R.etaMin(jj)) < 1e-3 * eta(jj);                % slices in which all cells have the same ratio
tail.nLay = nnz(lay); tail.decLay = [min(d0(lay)), max(d0(lay))]; tail.etaLay = [min(eta(jj(lay))), max(eta(jj(lay)))];
dx = x(j0 + 1) - x(j0);
tail.aLay = median(R.pp(I & col < nc) ./ (R.pm(I & col < nc) - R.pp(I & col < nc))); tail.dL = tail.aLay * dx; tail.dx = dx;
tail.lenDisc = dx / log(1 + 1 / tail.aLay); tail.aL = s.aL;
tail.cbar = cbar'; tail.logCbar = log10(max(cbar', realmin));
say(lg, 'steady state: ledger of the %d cuts closed to %.1e; W(j+1)/(eta_j W_j) between %.4f and %.6f; in the %d layered slices (eta %.4f to %.4f) between %.6f and %.6f\n', ...
    numel(jj), tail.ledSteady, tail.decSteadyMin, tail.decSteady, tail.nLay, tail.etaLay, tail.decLay);
say(lg, '   dispersion number of the cells %.4f (median), dispersion length %.2f m for a dispersivity of %g m; decay length of the discrete tail %.1f m (columns of %g m)\n', ...
    tail.aLay, tail.dL, s.aL, tail.lenDisc, dx);

% ---------------------------------------------------------------- return fraction
tail.hGap = max(abs(R.h(I) - R.hf(I))); tail.hRange = [min(h(I)), max(h(I))]; C0 = max(cn(S0));
tail.steadyViol = max(cn(I) - h(I) * C0); tail.steadyTight = max(cn(I) ./ max(h(I) * C0, realmin)); tail.C0 = C0; tail.C0min = min(cn(S0));
hh = h; hh(~I) = 0; Wh = R.Wm * hh; n1 = (j0 + 1:nc - 1)';
prodEta = cumprod([1; eta(j0 + 1:nc - 2)]) * R.Pp(j0);            % P+_0 times eta_{j0+1} ... eta_{n-1}
tail.closed = full(Wh(n1) ./ prodEta); tail.closedMax = max(tail.closed);
hbar = full(Wh(n1) ./ R.P(n1)); tail.hbar = hbar'; tail.logHbar = log10(max(hbar', realmin)); tail.xh = x(n1)' - x(j0);
tail.hbarUniform = max(abs(hbar(1:8)' ./ (tail.aLay / (1 + tail.aLay)).^(1:8) - 1));
say(lg, 'return fraction landward of x = %.0f m: the two forms agree to %.1e; range %.3e to %.4f; steady state: largest c - h C %.1e, largest c/(h C) %.4f (border between %.3e and %.3e)\n', ...
    x(j0), tail.hGap, tail.hRange, tail.steadyViol, tail.steadyTight, tail.C0min, C0);
say(lg, '   transfer of h over the product of the ratios: largest %.6f; mean return fraction of the first slices %s; against (a/(1+a))^n to %.1e\n', ...
    tail.closedMax, mat2str(hbar(1:6)', 4), tail.hbarUniform);

% ---------------------------------------------------------------- return ratios of the slices (rows): a comparison vector in closed form
Ta = abs(T - spdiags(diag(T), 0, N, N)); dT = full(max(abs(diag(T))));
zh = R.zetaHat; zh(1:j0) = 1; pv = cumprod(zh); pin = pv(col);    % product of the running maxima from the cut to the slice of each cell
tail.zeta = [min(R.zeta(I)), median(R.zeta(I)), max(R.zeta(I))]; tail.zetaMax = R.zetaMax'; tail.zetaHat = R.zetaHat';
tail.nOne = nnz(R.zeta >= 1 - 1e-12); tail.xOne = x(find(R.zetaHat >= 1 - 1e-12, 1, 'last'));
tail.supRes = min(T(I, I) * pin(I) - full(sum(Ta(I, S0), 2))) / dT;
tail.rowViol = max(h(I) - pin(I)); tail.rowTight = max(h(I) ./ pin(I)); tail.logPin = log10(max(pv(n1)', realmin));
jl = find(R.zetaMax(1:nc - 1) > (1 + 1e-3) * min(R.zeta(col == nc)), 1, 'last');   % landward of this slice all ratios agree to 0.1 %
Rl = rg_cut(T, B.xs, jl, F.b); Il = col > jl; zl = max(R.zeta(Il));
tail.lay = struct('j', jl, 'x', x(jl), 'n', nc - jl, 'zeta', [min(R.zeta(Il)), zl], 'dL', dx * zl / (1 - zl), ...
    'eq', max(abs(Rl.h(Il) ./ zl .^ (col(Il) - jl) - 1)), 'logLast', log10(max(Rl.h(col == nc))), 'logLastClosed', (nc - jl) * log10(zl));
say(lg, 'return ratios of the %d cells landward of the cut: %.4f to %.4f (median %.4f); %d cells of the section have the ratio one, the last at x = %.0f m\n', ...
    nnz(I), tail.zeta([1 3 2]), tail.nOne, tail.xOne);
say(lg, '   product of the running maxima as comparison vector: smallest (T_II zbar - |T_I,dI| 1)_i %.1e of the largest diagonal entry; largest h - zbar %.1e; largest h/zbar %.4f\n', ...
    tail.supRes, tail.rowViol, tail.rowTight);
say(lg, '   layered part, landward of x = %.0f m (%d slices, ratios %.6f to %.6f, dispersion length %.3f m): h over zeta^n within %.1e of one; last slice 10^%.2f against 10^%.2f\n', ...
    tail.lay.x, tail.lay.n, tail.lay.zeta, tail.lay.dL, tail.lay.eq, tail.lay.logLast, tail.lay.logLastClosed);

% ---------------------------------------------------------------- labels along the natural flow
e0 = zeros(N, 1); e0(B.low) = P.amp * (1 - cn(B.low)); nY = 1000; ages = [50 100 300 1000];
tail.relicInside = sum(op.store(I) .* e0(I)) / sum(op.store .* e0);
[La, Ua, Pa, Qm] = lu(F.A); sol = @(v) Qm * (Ua \ (La \ (Pa * v)));
m = zeros(N, 1); r = e0; z = (cn + e0) .* (~I); c = cn + e0;
o1 = B.o; inW = all(I(o1 > 0)); kk = find(I & abs(B.xs - (x(j0) + 5 * dx)) < 1); [~, od] = sort(abs(B.zs(kk) - mean(B.zs(kk)))); o2 = zeros(N, 1); o2(kk(od(1:3))) = 1 / 3;
os = {o1, o2}; nm = {'pumped wells', 'screen five columns landward of the cut'};
ledM = 0; ledR = 0; ledZ = 0; decM = 0; decR = 0; monoM = 0; violZ = -Inf; violM = -Inf; violP = -Inf; Cz = 0; Cm = 0; Cc = max(c(S0));
cert = struct('age', num2cell(ages)); prof = zeros(numel(ages), nc); decRat = zeros(numel(ages), 1); stoR = zeros(numel(ages), 1);
for k = 1:nY
    mo = m; ro = r; zo = z;
    m = sol(St .* m + F.b); r = sol(St .* r); z = sol(St .* z + F.b); c = cn + r;
    ledM = max(ledM, full(max(abs(led(m, mo))))); ledR = max(ledR, full(max(abs(led(r, ro))))); ledZ = max(ledZ, full(max(abs(led(z, zo)))));
    decM = max(decM, full(max(dec(m)))); decR = max(decR, full(max(dec(r)))); monoM = min(monoM, min(m - mo));
    Cz = max(Cz, max(z(S0))); Cm = max(Cm, max(m(S0))); Cc = max(Cc, max(c(S0)));
    violZ = max(violZ, max(z(I) - h(I) * Cz)); violM = max(violM, max(m(I) - h(I) * Cm)); violP = max(violP, max(z(I) - pin(I) * Cz));
    a = find(ages == k);
    if ~isempty(a)
        prof(a, :) = full(R.Wm * c ./ max(R.P, realmin))'; decRat(a) = full(max(dec(c))); stoR(a) = sum(op.store(I) .* r(I)) / sum(op.store(I) .* e0(I));
        for q = 1:2
            o = os{q}; G = o' * c; t = struct('name', nm{q}, 'G', G, 'inside', o' * (c - z), 'outside', o' * z, 'border', Cc, 'oh', o' * hh, ...
                'cert6', G - Cc, 'cert6h', G - (o' * hh) * Cc, 'x', mean(B.xs(o > 0)));
            if q == 1, cert(a).wells = t; else, cert(a).screen = t; end
        end
    end
end
tail.ages = ages; tail.cert = cert; tail.profile = prof; tail.logProfile = log10(max(prof, realmin)); tail.decTotal = decRat'; tail.storeLeft = stoR';
tail.ledModern = ledM; tail.ledRelic = ledR; tail.ledOutside = ledZ; tail.decModern = decM; tail.decRelic = decR; tail.logDecRelic = log10(decR);
tail.monoModern = monoM; tail.violOutside = violZ; tail.violModern = violM; tail.violProduct = violP; tail.wellsInside = inW; tail.nY = nY;
say(lg, 'labels along %d years of the natural flow: ledger closed to %.1e (modern), %.1e (relic), %.1e (salt from outside the set)\n', nY, ledM, ledR, ledZ);
say(lg, '   W(j+1)/(eta_j W_j): modern label at most %.6f (smallest increment of the label %.1e); relic label up to %.3e\n', decM, monoM, decR);
say(lg, '   z - h C: largest %.1e for the salt from outside, %.1e for the modern label; z - zbar C: largest %.1e\n', violZ, violM, violP);
say(lg, 'relic of %.0f %% seawater in the slow zone (%.4f of it landward of the cut); pumped wells landward of the cut: %d\n', 100 * P.amp, tail.relicInside, inW);
for a = 1:numel(ages)
    for q = 1:2
        if q == 1, t = cert(a).wells; else, t = cert(a).screen; end
        say(lg, '   age %4d y, %s (x = %.0f m): sample %.5f, of which inside the set at the start %.5f; border since the start %.4f; o''h = %.3e;\n      certified by Theorem 3 of Paper II %.5f, with the return fraction %.5f\n', ...
            ages(a), t.name, t.x, t.G, t.inside, t.border, t.oh, t.cert6, t.cert6h);
    end
    say(lg, '   age %4d y: relic store landward of the cut %.4f of the start; largest W(j+1)/(eta_j W_j) of the chloride %.3e\n', ages(a), stoR(a), decRat(a));
end

% ---------------------------------------------------------------- flows that change: one comparison vector for a family
Qs = P.Qrob; nQ = numel(Qs); Tf = cell(1, nQ); bf = Tf; sf = Tf; zf = zeros(N, nQ); cf = zeros(N, nQ);
for a = 1:nQ
    Ba = rg_base(Qs(a)); Fa = rg_frozen(Ba.s, Ba.op, Ba.cn, 0, P.dty); Ra = rg_cut(Fa.T, Ba.xs, [], Fa.b);
    Tf{a} = Fa.T; bf{a} = Fa.b; zf(:, a) = Ra.zeta; cf(:, a) = Ba.cn;
    [Lf, Uf, Pf, Qf] = lu(Fa.A); sf{a} = @(v) Qf * (Uf \ (Lf \ (Pf * v)));
end
zs = accumarray(col, max(zf, [], 2), [nc 1], @max); zhF = flipud(cummax(flipud(zs)));
jF = find(zhF >= 1 - 1e-12, 1, 'last') + 1;                       % landward of this slice every ratio of every flow is below one
IF = col > jF; SF = col == jF; zq = zhF; zq(1:jF) = 1; pF = cumprod(zq); piF = pF(col);
supF = Inf; bF = 0; hF = zeros(N, nQ);
for a = 1:nQ
    Taa = abs(Tf{a} - spdiags(diag(Tf{a}), 0, N, N)); rhs = full(sum(Taa(IF, SF), 2));
    supF = min(supF, min(Tf{a}(IF, IF) * piF(IF) - rhs) / full(max(abs(diag(Tf{a}))))); bF = max(bF, max(abs(bf{a}(IF))));
    hF(IF, a) = Tf{a}(IF, IF) \ rhs;
end
nSeq = 20; nK = 500; violF = -Inf; tightF = 0; violH = -Inf; worst = struct('G', 0, 'bound', 0, 'border', 0, 'ratio', 0);
oF = zeros(N, 1); kq = find(col == jF + 3); oF(kq) = 1 / numel(kq);   % a screen over the whole thickness, three slices landward of the cut
for q = 1:nSeq
    seq = ceil(nQ * rand(nK, 1)); z = (cf(:, 1) + e0) .* (~IF); Cz = 0;
    for k = 1:nK
        a = seq(k); z = sf{a}(St .* z + bf{a}); Cz = max(Cz, max(z(SF)));
        violF = max(violF, max(z(IF) - piF(IF) * Cz)); tightF = max(tightF, max(z(IF) ./ (piF(IF) * Cz)));
        violH = max(violH, max(z(IF) - max(hF(IF, :), [], 2) * Cz));
        g = oF' * z; if g / ((oF' * piF) * Cz) > worst.ratio, worst = struct('G', g, 'bound', (oF' * piF) * Cz, 'border', Cz, 'ratio', g / ((oF' * piF) * Cz)); end
    end
end
tail.fam = struct('Q', Qs, 'j', jF, 'x', x(jF), 'nI', nnz(IF), 'zetaHat', zhF', 'zetaLand', [min(zhF(jF + 1:nc)), max(zhF(jF + 1:nc))], 'supRes', supF, 'bLand', bF, ...
    'nSeq', nSeq, 'nK', nK, 'viol', violF, 'tight', tightF, 'violSingle', violH, 'screen', worst, 'screenX', x(jF + 3), 'oPi', oF' * piF);
say(lg, 'family of %d natural flows (inflows %s m2/d): every return ratio is below one landward of slice %d (x = %.0f m); running maxima there %.4f to %.4f;\n   smallest (T_II zbar - |T_I,dI| 1)_i over the flows %.1e of the largest diagonal entry\n', ...
    nQ, mat2str(Qs), jF, x(jF), tail.fam.zetaLand, supF);
say(lg, '   %d random sequences of %d yearly steps: largest z - zbar C %.1e, largest z/(zbar C) %.4f; with the largest return fraction of the single flows in place of zbar, largest excess %.1e\n', ...
    nSeq, nK, violF, tightF, violH);
say(lg, '   screen three slices landward of the cut (x = %.0f m, o''zbar = %.3e): closest approach %.3e against the bound %.3e (border %.4f)\n', ...
    tail.fam.screenX, tail.fam.oPi, worst.G, worst.bound, worst.border);
save(fullfile(out, 'rg_tail.mat'), 'tail', '-v7');
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
