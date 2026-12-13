function rg_exp_fkcap(tag)
%RG_EXP_FKCAP Fushe-Kuqe, section A-A', one posterior member: bounds on the sodium excess that pumping alone can
%   leave in the water of the central well (Corollary 5 of Paper I). A line of wells at the mapped distance of
%   well 340 pumps from one depth band from 1965 at a constant rate until a stop year (1970 to 1995) or until 2001,
%   and the rate is the one that brings the observed seawater fraction to the pumped water in 2001. For every case
%   and exchange capacity: the sodium deviation of the sample (march), the part of the secant identity (15) that
%   comes from falls of the equilibrium loading (bound (b)), and the bound E^n that holds for every flow (bound (a)).
%   Writes out/log_fkcap_<tag>.txt and res_fk/fkcap_<tag>.json.
here = rg_setup(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, ['log_fkcap_', tag, '.txt']), 'w'); T0 = tic;
Sobs = fk_obs(); Gobs = Sobs.G.w340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
ex = Sobs.ex; cecs = [20 60 200 600]; nX = numel(cecs); relObs = Sobs.relObs.w340; dObs = relObs * Gobs;
Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
n = 144; dts = 365.25 / 4 * ones(1, n); stops = [1970 1975 1980 1985 1990 1995 2001]; nS = numel(stops);
mgrid = [0.05 0.1 0.2 0.4 0.8 1.6 3.2 6.4];
R = struct('tag', tag, 'Gobs', Gobs, 'relObs', relObs, 'cecs', cecs, 'stops', stops, 'bands', bands, 'xw', xw, 'hw', hw);
% single cell, no flow: the smallest seawater fraction from which a fall to the sample leaves the observed excess
R.peakNeed = zeros(1, nX);
for q = 1:nX
    e = ex; e.cec = cecs(q); t = dObs + rg_gt(Gobs + dObs, Gobs, e);
    lo = Gobs; hi = 1;
    if rg_gt(hi, hi, e) < t, R.peakNeed(q) = NaN; continue; end
    for it = 1:200, mid = (lo + hi) / 2; if rg_gt(mid, mid, e) >= t, hi = mid; else, lo = mid; end, end
    R.peakNeed(q) = hi;
end
say(lg, 'member %s: observed fraction %.5f, excess %.3f of the marine sodium (%.5f on the scale of u); one cell without flow needs a fall from %s for X = %s meq/L\n', ...
    tag, Gobs, relObs, dObs, mat2str(R.peakNeed, 4), mat2str(cecs));
cs = struct('band', {}, 'stop', {}, 'mult', {}, 'sample', {}, 'peak', {}, 'yrPeak', {}, 'hMin', {}, 'rel', {}, 'fall', {}, 'cap', {}, ...
    'capX', {}, 'capZ', {}, 'err', {}, 'evals', {});
for b = 1:nb
    Bb = rg_fk_section(tag, [xw - hw, xw + hw, bands(b, 1) - g0, bands(b, 2) - g0]); cn = Bb.cn; ob = Bb.o; Qin = Bb.Z.Qin;
    nat = ob' * cn; topc = find(abs(Bb.xs - xw) <= hw & Bb.zs - Bb.top < 5);
    if nat >= Gobs
        say(lg, 'band %d-%d m: the natural state already holds %.5f, no pumping needed\n', bands(b, 1), bands(b, 2), nat); continue;
    end
    for a = 1:nS
        sh = [ones(1, round(4 * (stops(a) - 1965))), zeros(1, n - round(4 * (stops(a) - 1965)))];
        r = struct('band', b, 'stop', stops(a), 'mult', NaN, 'sample', NaN, 'peak', NaN, 'yrPeak', NaN, 'hMin', NaN, ...
                   'rel', nan(1, nX), 'fall', nan(1, nX), 'cap', nan(1, nX), 'capX', nan(1, nX), 'capZ', nan(1, nX), 'err', nan(1, nX), 'evals', 0);
        fun = @(m) lastSample(Bb, cn, dts, m * Qin * sh, ob);
        [m, ne] = findMult(fun, Gobs, mgrid, nat); r.evals = ne; r.mult = m;
        if isfinite(m)
            H = histPump(Bb, cn, dts, m * Qin * sh, topc);
            smp = ob' * H.C; r.sample = smp(end); [r.peak, kp] = max(smp); r.yrPeak = 1965 + kp / 4; r.hMin = min(H.head);
            for q = 1:nX
                exq = ex; exq.cec = cecs(q);
                M = rg_exchange(Bb, H, exq, ob, struct('keep', false));
                [E, ~, who] = rg_cap(H.c0, H.C, exq); w = who(find(who > 0, 1, 'last'));
                r.rel(q) = M.direct / M.sample; r.fall(q) = M.fallBound / M.sample; r.cap(q) = E / M.sample; r.err(q) = M.err;
                if ~isempty(w), r.capX(q) = Bb.xs(w); r.capZ(q) = Bb.zs(w) + g0; end
            end
            clear H
        end
        cs(end + 1) = r; %#ok<AGROW>
        say(lg, 'band %d-%d m, stop %d: rate %.3f of the inflow, sample %.5f (peak %.5f in %.1f), lowest head %.2f m; for X = %s: deviation %s, falls bound %s, bound for every flow %s (set at x = %s m); identity %.1e; %d marches\n', ...
            bands(b, 1), bands(b, 2), stops(a), r.mult, r.sample, r.peak, r.yrPeak, r.hMin, mat2str(cecs), mat2str(r.rel, 4), mat2str(r.fall, 4), mat2str(r.cap, 4), mat2str(r.capX, 5), max(r.err), r.evals);
    end
end
R.cases = cs;
ok = arrayfun(@(c) isfinite(c.mult), cs); R.nCases = sum(ok);
if any(ok)
    RL = reshape([cs(ok).rel], nX, []); FL = reshape([cs(ok).fall], nX, []); CP = reshape([cs(ok).cap], nX, []);
    R.relMax = max(RL, [], 2)'; R.fallMax = max(FL, [], 2)'; R.capMin = min(CP, [], 2)'; R.capMax = max(CP, [], 2)';
    say(lg, 'over the %d cases: largest deviation %s, largest falls bound %s, bound for every flow %s to %s (observed %+.3f)\n', ...
        R.nCases, mat2str(R.relMax, 4), mat2str(R.fallMax, 4), mat2str(R.capMin, 3), mat2str(R.capMax, 3), relObs);
end
fid = fopen(fullfile(here, 'res_fk', ['fkcap_', tag, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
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
