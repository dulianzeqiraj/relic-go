function rg_exp_fk2(tag)
%RG_EXP_FK2 Fushe-Kuqe, section A-A', one posterior member: the central well at its mapped distance from the
%   model shoreline (positions read from the maps, res_fk/rg_maps_data.m).
%   (A) natural seawater fraction at three screen bands; (B) survival caps of a relic in the gravels;
%   (C) pumping alone, constant from 1965 or shut down in 1990: pumping needed for the observed fraction in 2001,
%       heads, and the sodium deviation with Gaines-Thomas exchange (Theorem 2 of Paper I) for a range of exchange capacities;
%   (D) robust cap for a family of inflows (Theorem 2 of Paper II); (E) age-structured bound for a prograding shore (Corollary 1 of Paper II).
%   Writes out/rg_fk2_<tag>.mat, out/log_fk2_<tag>.txt and res_fk/fk2_<tag>.json.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, ['log_fk2_', tag, '.txt']), 'w'); T0 = tic;
Sobs = fk_obs(); Gobs = Sobs.G.w340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
ex = Sobs.ex;   % well 193 and Adriatic seawater (meq/L)
cecs = [20 60 200 600]; dNa = ex.Nas - ex.Naf; dObs = Sobs.dNa.w340 / dNa; relObs = Sobs.relObs.w340;
Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
R = struct('tag', tag, 'Gobs', Gobs, 'xw', xw, 'hw', hw, 'bands', bands, 'cecs', cecs, 'relObs', relObs, 'ground', g0, 'ex', ex);

% ---------------------------------------------------------------- (A) the screens
Bs = cell(1, nb); nat = zeros(1, nb);
for b = 1:nb
    Bs{b} = rg_fk_section(tag, [xw - hw, xw + hw, bands(b, 1) - g0, bands(b, 2) - g0]);
    nat(b) = Bs{b}.o' * Bs{b}.cn;
end
B = Bs{2}; s = B.s; N = B.op.N; cn = B.cn; Qin = B.Z.Qin; store = B.op.store;
O = zeros(N, nb); for b = 1:nb, O(:, b) = Bs{b}.o; end
R.N = N; R.Qin = Qin; R.nat = nat; R.cells = sum(O > 0, 1);
say(lg, 'member %s: N %d, inflow %.4f m2/d, ground %.2f m; screens at %d +- %d m from the model shore, depth bands %s m below ground (%s cells)\n', ...
    tag, N, Qin, g0, xw, hw, mat2str(bands), mat2str(R.cells));
say(lg, '(A) natural seawater fraction at the screens: %s (observed %.4f)\n', mat2str(nat, 4), Gobs);
% depth at which the natural state reaches the observed fraction in the well columns
col = abs(B.xs - xw) <= hw; zz = unique(B.zs(col)); prof = zeros(size(zz));
for i = 1:numel(zz), prof(i) = mean(cn(col & B.zs == zz(i))); end
k = find(prof >= Gobs, 1, 'first');
if isempty(k), R.zObs = NaN; elseif k == 1, R.zObs = zz(1) + g0; else
    R.zObs = g0 + zz(k - 1) + (zz(k) - zz(k - 1)) * (log(Gobs) - log(max(prof(k - 1), 1e-300))) / (log(prof(k)) - log(max(prof(k - 1), 1e-300)));
end
k5 = find(prof >= 0.5, 1, 'first'); if isempty(k5), R.zHalf = NaN; else, R.zHalf = zz(k5) + g0; end
R.zz = zz + g0; R.prof = prof; R.top = mean(B.top(col)) + g0; R.bot = mean(B.bot(col)) + g0;
say(lg, '    aquifer %.0f to %.0f m below ground in the well columns; the natural state reaches %.4f at %.0f m and one half at %.0f m below ground\n', R.top, R.bot, Gobs, R.zObs, R.zHalf);

% ---------------------------------------------------------------- (B) survival caps, frozen natural flow
Fy = rg_frozen(s, B.op, cn, 0, P.dty); ages = 0:1500; nA = numel(ages); eb = 1 - cn;
G = rg_aged(Fy, O, ages); cap = zeros(nA, nb); for b = 1:nb, cap(:, b) = squeeze(G(:, b, :))' * eb; end
need = max(Gobs - nat, 0); Tstar = nan(1, nb);
for b = 1:nb
    if need(b) == 0, Tstar(b) = Inf; else, k = find(cap(:, b) >= need(b), 1, 'last'); if ~isempty(k), Tstar(b) = ages(k); end, end
end
E = rg_principal(Fy.T, store, 0);
R.need = need; R.Tstar = Tstar; R.efold = E.efold; R.cap = cap([1 26 51 101 151 201 301 501], :); R.capAges = ages([1 26 51 101 151 201 301 501]);
say(lg, '(B) relic still needed beyond the natural state %s; largest age of a relic in the gravels that can supply it %s y (e-folding time of the slowest mode %.1f y)\n', ...
    mat2str(need, 4), mat2str(Tstar), E.efold);
say(lg, '    caps at %s y: shallow %s; middle %s; deep %s\n', mat2str(R.capAges), mat2str(R.cap(:, 1)', 3), mat2str(R.cap(:, 2)', 3), mat2str(R.cap(:, 3)', 3));

% ---------------------------------------------------------------- (C) pumping alone
n = 144; dts = 365.25 / 4 * ones(1, n); shapes = {ones(1, n), [ones(1, 100), zeros(1, 44)]}; snames = {'constant 1965-2001', 'stopped in 1990'};
mgrid = [0.05 0.1 0.2 0.4 0.8 1.6 3.2 6.4]; pm = struct('band', {}, 'shape', {}, 'needed', {}, 'mult', {}, 'sample', {}, 'incMin', {}, 'incMax', {}, ...
    'h0', {}, 'hMin', {}, 'hEnd', {}, 'rel', {}, 'err', {}, 'minPi', {}, 'direct', {}, 'peak', {}, 'yrPeak', {}, 'evals', {});
for b = 1:nb
    Bb = Bs{b}; ob = Bb.o; topc = find(abs(Bb.xs - xw) <= hw & Bb.zs - Bb.top < 5);
    h0 = vdt_flux(Bb.op, cn, 0); h0 = mean(h0(topc));
    for a = 1:2
        r = struct('band', b, 'shape', snames{a}, 'needed', nat(b) < Gobs, 'mult', 0, 'sample', nat(b), 'incMin', 0, 'incMax', 0, 'h0', h0, 'hMin', h0, 'hEnd', h0, ...
                   'rel', zeros(1, numel(cecs)), 'err', zeros(1, numel(cecs)), 'minPi', NaN, 'direct', zeros(1, numel(cecs)), 'peak', nat(b), 'yrPeak', NaN, 'evals', 0);
        if nat(b) < Gobs
            fun = @(m) lastSample(Bb, cn, dts, m * Qin * shapes{a}, ob);
            [m, ne] = findMult(fun, Gobs, mgrid, nat(b)); r.evals = ne; r.mult = m;
            if isfinite(m)
                H = histPump(Bb, cn, dts, m * Qin * shapes{a}, topc);
                smp = ob' * H.C; r.sample = smp(end); [r.peak, kp] = max(smp); r.yrPeak = 1965 + kp / 4;
                dC = diff([H.c0, H.C], 1, 2); r.incMin = min(dC(:)); r.incMax = max(dC(:)); r.hMin = min(H.head); r.hEnd = H.head(end);
                for q = 1:numel(cecs)
                    exq = ex; exq.cec = cecs(q); M = rg_exchange(Bb, H, exq, ob, struct('keep', false));
                    r.rel(q) = M.direct / M.sample; r.err(q) = M.err; r.direct(q) = M.direct; r.minPi = M.minPi;
                end
                clear H
            else
                r.sample = NaN; r.rel(:) = NaN;
            end
        end
        pm(end + 1) = r; %#ok<AGROW>
        say(lg, '(C) band %d-%d m, pumping %s: needed %d; %.3f of the inflow (%.2f m2/d) gives %.5f in 2001 (peak %.5f in %.1f); head at the top of the aquifer %.2f m naturally, lowest %.2f, in 2001 %.2f;\n    increments of chloride %.2e..%.2e; sodium deviation over the seawater sodium of the sample for cec %s meq/L: %s (identity to %.1e); observed %+.3f; %d marches\n', ...
            bands(b, 1), bands(b, 2), snames{a}, r.needed, r.mult, r.mult * Qin, r.sample, r.peak, r.yrPeak, r.h0, r.hMin, r.hEnd, r.incMin, r.incMax, mat2str(cecs), mat2str(r.rel, 4), max(r.err), relObs, r.evals);
    end
end
R.pm = pm;

% ---------------------------------------------------------------- (D) robust cap: a family of inflows
qm = [0.5 0.7 1 1.4 2]; nQ = numel(qm); LA = cell(nQ, 4); LT = cell(nQ, 4); Sq = zeros(N, nQ); cmin = cn; ef = zeros(1, nQ);
for a = 1:nQ
    if qm(a) == 1, Ba = B; else, Ba = rg_fk_section(tag, [xw - hw, xw + hw, bands(2, 1) - g0, bands(2, 2) - g0], qm(a)); end
    Fa = rg_frozen(Ba.s, Ba.op, Ba.cn, 0, P.dty); Sq(:, a) = Fa.S; cmin = min(cmin, Ba.cn);
    [LA{a, 1}, LA{a, 2}, LA{a, 3}, LA{a, 4}] = lu(Fa.A); [LT{a, 1}, LT{a, 2}, LT{a, 3}, LT{a, 4}] = lu(Fa.A');
    Ea = rg_principal(Fa.T, store, 0); ef(a) = Ea.efold;
    say(lg, '(D) inflow %.2f of the member (%.2f m2/d): natural fraction at the screens %s, e-folding time %.1f y\n', qm(a), qm(a) * Qin, mat2str((O' * Ba.cn)', 3), ef(a));
end
ebar = 1 - cmin; gB = O; e = ebar; GB = zeros(N, nA, nb); EB = zeros(N, nA); GB(:, 1, :) = O; EB(:, 1) = e; capQ = zeros(nA, nb, nQ);
gq = repmat(O, [1 1 nQ]); for a = 1:nQ, capQ(1, :, a) = O' * ebar; end
hiB = nan(nA, nb); hiF = nan(nA, 1);
for m = 2:nA
    cg = zeros(N, nb, nQ); ce = zeros(N, nQ);
    for a = 1:nQ
        cg(:, :, a) = bsxfun(@times, Sq(:, a), LT{a, 4} * (LT{a, 2} \ (LT{a, 1} \ (LT{a, 3} * gB))));
        ce(:, a) = LA{a, 4} * (LA{a, 2} \ (LA{a, 1} \ (LA{a, 3} * (Sq(:, a) .* e))));
        gq(:, :, a) = bsxfun(@times, Sq(:, a), LT{a, 4} * (LT{a, 2} \ (LT{a, 1} \ (LT{a, 3} * gq(:, :, a))))); capQ(m, :, a) = gq(:, :, a)' * ebar;
    end
    gn = max(cg, [], 3); en = max(ce, [], 2);
    for b = 1:nb, ok = gB(:, b) > 1e-250; hiB(m, b) = max(gn(ok, b) ./ gB(ok, b)); end
    ok = e > 1e-250; hiF(m) = max(en(ok) ./ e(ok));
    gB = gn; e = en; GB(:, m, :) = reshape(gB, N, 1, nb); EB(:, m) = e;
end
capSplit = zeros(nA, nb); capBack = zeros(nA, nb); capFwd = zeros(nA, nb); Trob = nan(1, nb); Tsingle = nan(nQ, nb);
for b = 1:nb
    Gb = GB(:, :, b); capBack(:, b) = Gb' * ebar; capFwd(:, b) = EB' * O(:, b); Cross = Gb' * EB;
    for m = 0:nA - 1, capSplit(m + 1, b) = min(diag(fliplr(Cross(1:m + 1, 1:m + 1)))); end
    if need(b) == 0, Trob(b) = Inf; else, k = find(capSplit(:, b) >= need(b), 1, 'last'); if ~isempty(k), Trob(b) = ages(k); end, end
    for a = 1:nQ
        if need(b) == 0, Tsingle(a, b) = Inf; else, k = find(capQ(:, b, a) >= need(b), 1, 'last'); if ~isempty(k), Tsingle(a, b) = ages(k); end, end
    end
end
ix = [1 51 101 201 301 501 1001 1501];
R.qm = qm; R.efq = ef; R.Trob = Trob; R.Tsingle = Tsingle; R.capSplit = capSplit(ix, :); R.capAgesR = ages(ix); R.hiB = hiB(end, :); R.hiF = hiF(end);
R.capSplitAll = capSplit; R.capQmid = squeeze(capQ(:, 2, :));
say(lg, '(D) robust cap (split envelope) at %s y: shallow %s; middle %s; deep %s\n    largest age: single flows (rows: inflow multiples %s) %s; any sequence of the family %s y; yearly factor at most %s (backward) %.6f (forward)\n', ...
    mat2str(ages(ix)), mat2str(capSplit(ix, 1)', 3), mat2str(capSplit(ix, 2)', 3), mat2str(capSplit(ix, 3)', 3), mat2str(qm), mat2str(Tsingle), mat2str(Trob), mat2str(hiB(end, :), 6), hiF(end));

% ---------------------------------------------------------------- (E) a shore that moved seaward: cell ages x / w
ws = [1 2.5 5 10 25 50 100]; shoreB = zeros(numel(ws), nb); ageW = xw ./ ws;
for b = 1:nb
    Gb = GB(:, :, b); supG = Gb; for m = nA - 1:-1:1, supG(:, m) = max(supG(:, m), supG(:, m + 1)); end
    for i = 1:numel(ws)
        mi = min(floor(B.xs / ws(i)), nA - 1) + 1;
        shoreB(i, b) = sum(ebar .* supG(sub2ind([N nA], (1:N)', mi)));
    end
end
R.ws = ws; R.shore = shoreB; R.ageW = ageW;
k = zeros(1, nb); for b = 1:nb, kk = find(shoreB(:, b) >= need(b), 1, 'first'); if isempty(kk), k(b) = NaN; else, k(b) = ws(kk); end, end
R.wsNeed = k;
say(lg, '(E) shore moving seaward at %s m/y (the sea left the position of the well %s y ago): bound of the relic part, shallow %s; middle %s; deep %s; slowest speed of the list that still allows the relic needed: %s m/y\n', ...
    mat2str(ws), mat2str(round(ageW)), mat2str(shoreB(:, 1)', 3), mat2str(shoreB(:, 2)', 3), mat2str(shoreB(:, 3)', 3), mat2str(k));

xs = B.xs; zs = B.zs; top = B.Z.top; bot = B.Z.bot; xe = B.Z.xe; ze = B.Z.ze; %#ok<NASGU>
save('-v7', fullfile(out, ['rg_fk2_', tag, '.mat']), 'R', 'cap', 'capSplit', 'capBack', 'capFwd', 'capQ', 'ages', 'xs', 'zs', 'top', 'bot', 'xe', 'ze', 'cn', 'O', 'prof', 'zz');
J = rmfield(R, {'capSplitAll', 'capQmid'}); fid = fopen(fullfile(here, 'res_fk', ['fk2_', tag, '.json']), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function v = lastSample(Bb, cn, dts, Qw, o)
try
    C = vdt_march(Bb.s, Bb.op, cn, dts, Qw); v = o' * C(:, end);
    if ~isfinite(v), v = NaN; end
catch
    v = NaN;
end
end

function [m, ne] = findMult(fun, G, mgrid, f0)
%FINDMULT Pumping multiple at which the increasing function fun reaches G: bracket on mgrid, then four safeguarded
%   steps of the secant rule on log(fun).
a = 0; fa = f0; b = NaN; fb = NaN; ne = 0;
for i = 1:numel(mgrid)
    v = fun(mgrid(i)); ne = ne + 1;
    if ~isfinite(v), break; end
    if v >= G, b = mgrid(i); fb = v; break; else, a = mgrid(i); fa = v; end
end
if ~isfinite(b), m = NaN; return; end
for it = 1:4
    t = (log(G) - log(max(fa, 1e-300))) / (log(fb) - log(max(fa, 1e-300))); t = min(max(t, 0.1), 0.9);
    x = a + t * (b - a); v = fun(x); ne = ne + 1;
    if ~isfinite(v), break; end
    if v >= G, b = x; fb = v; else, a = x; fa = v; end
    if abs(v - G) < 2e-3 * G, a = x; b = x; fa = v; fb = v; break; end
end
if a == b, m = a; else
    t = (log(G) - log(max(fa, 1e-300))) / (log(fb) - log(max(fa, 1e-300))); m = a + min(max(t, 0), 1) * (b - a);
end
end

function H = histPump(Bb, cn, dts, Qw, topc)
%HISTPUMP Coupled march from the natural state with the step operators kept (as rg_history, any pumping record).
s = Bb.s; op = Bb.op; N = op.N; n = numel(dts);
H.A = cell(1, n); H.St = zeros(N, n); H.b = zeros(N, n); H.C = zeros(N, n); H.c0 = cn; H.n = n; H.nAge = 0; H.head = zeros(1, n);
c = cn;
for k = 1:n
    cold = c; [c, in] = vdt_step(s, op, cold, dts(k), Qw(k), cold);
    if ~in.ok, error('rg:fk2', 'step %d did not converge', k); end
    F = rg_frozen(s, op, c, Qw(k), dts(k));
    H.A{k} = F.A; H.St(:, k) = F.S; H.b(:, k) = F.b; H.C(:, k) = c;
    h = vdt_flux(op, c, Qw(k)); H.head(k) = mean(h(topc));
end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
