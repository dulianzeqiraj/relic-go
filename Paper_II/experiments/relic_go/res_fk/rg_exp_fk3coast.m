function rg_exp_fk3coast(tag, qm, xs, bsel)
%RG_EXP_FK3COAST Fushe-Kuqe, section A-A', one posterior member: a model case for the coastal wells 503
%   and 341 at their mapped distances from the sea boundary (1.05 and 0.4 km from the lagoon shore). (A) The natural state at the wells:
%   seawater fraction against depth and the depth at which it reaches the fraction of the sample (4.76% and
%   4.71%). (B) For a screen in each of four depth intervals (the top 10 m of the aquifer and the three bands used
%   for the central well) that holds less than the sample in the natural state: constant abstraction from 1965
%   that brings the pumped water to the fraction of the sample in 2001, its share of the inflow, the decline of
%   the head, the chloride of 1984, 1999 and 2001 against the three analyses, and the sodium deviation with
%   Gaines-Thomas exchange for four exchange capacities against the deficits of the samples.
%   qm (default 1) multiplies the inflow of the member (a wedge that is shorter or longer than the calibrated one).
%   xs (default [1050 400]): distances of wells 503 and 341 from the sea boundary of the section (m); for the
%   sections cut from the open coast (tags o05, o50, o95) they are 1670 and 2410 m. bsel (default all): indices
%   of the depth intervals to run.
%   Writes res_fk/fk3_coast_<tag>_q<100 qm>.json and out/log_fk3coast_<tag>_q<100 qm>.txt.
if nargin < 2 || isempty(qm), qm = 1; end
if nargin < 3 || isempty(xs), xs = [1050 400]; end
if nargin < 4, bsel = []; end
here = rg_setup(); out = fullfile(here, 'out'); lab = sprintf('%s_q%d', tag, round(100 * qm));
lg = fopen(fullfile(out, ['log_fk3coast_', lab, '.txt']), 'w'); T0 = tic;
Sobs = fk_obs(); ex = Sobs.ex; cecs = [20 60 200 600]; nC = numel(cecs);
CLS = Sobs.CLS; CLF = Sobs.CLF; hw = 150;
wells = struct('name', {'503', '341'}, 'x', {xs(1), xs(2)}, 'G', {Sobs.G.w503, Sobs.G.w341}, 'relObs', {Sobs.relObs.w503, Sobs.relObs.w341}, 'cl', {Sobs.trend.w503, Sobs.trend.w341});
Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
n = 144; dts = 365.25 / 4 * ones(1, n); kS = [76 136 144];                  % 1984, 1999, 2001
R = struct('tag', tag, 'qm', qm, 'xs', xs, 'cecs', cecs, 'years', [1984 1999 2001]);
B = rg_fk_section(tag, [], qm); cn = B.cn; R.Qin = B.Qin;
for w = 1:numel(wells)
    W = wells(w); xw = W.x; col = abs(B.xs - xw) <= hw;
    zz = unique(B.zs(col)); prof = zeros(size(zz)); for i = 1:numel(zz), prof(i) = mean(cn(col & B.zs == zz(i))); end
    topG = mean(B.top(col)) + g0; botG = mean(B.bot(col)) + g0;
    k = find(prof >= W.G, 1, 'first');
    if isempty(k), zObs = NaN; elseif k == 1, zObs = zz(1) + g0; else
        zObs = g0 + zz(k - 1) + (zz(k) - zz(k - 1)) * (log(W.G) - log(max(prof(k - 1), 1e-300))) / (log(prof(k)) - log(max(prof(k - 1), 1e-300)));
    end
    ztop = 5 * ceil(topG / 5); bands = [ztop, ztop + 10; 40 60; 60 90; 90 120]; nb = size(bands, 1);
    say(lg, 'member %s, inflow %.2f of the calibrated one, well %s at %d m from the sea boundary: aquifer %.0f to %.0f m below ground; natural state at the top cell %.4f, reaches %.4f at %.0f m below ground\n', ...
        tag, qm, W.name, xw, topG, botG, prof(1), W.G, zObs);
    rw = struct('name', W.name, 'x', xw, 'G', W.G, 'top', topG, 'bot', botG, 'zObs', zObs, 'zz', zz + g0, 'prof', prof, 'bands', bands, 'relObs', W.relObs, 'cl', W.cl);
    cs = struct('band', {}, 'nat', {}, 'needed', {}, 'mult', {}, 'Qw', {}, 'h0', {}, 'hEnd', {}, 'smp', {}, 'clm', {}, 'chg', {}, 'rel', {}, 'relT', {}, 'err', {}, 'evals', {}, 'halved', {});
    for b = 1:nb
        if ~isempty(bsel) && ~ismember(b, bsel), continue; end
        Bb = rg_fk_section(tag, [xw - hw, xw + hw, bands(b, 1) - g0, bands(b, 2) - g0], qm); ob = Bb.o; cn = Bb.cn;
        if ~any(ob > 0), continue; end
        topc = find(abs(Bb.xs - xw) <= hw & Bb.zs - Bb.top < 5); h0 = vdt_flux(Bb.op, cn, 0); h0 = mean(h0(topc)); nat = ob' * cn;
        r = struct('band', bands(b, :), 'nat', nat, 'needed', nat < W.G, 'mult', 0, 'Qw', 0, 'h0', h0, 'hEnd', h0, 'smp', nat * [1 1 1], 'clm', (CLF + nat * (CLS - CLF)) * [1 1 1], ...
                   'chg', 0, 'rel', zeros(1, nC), 'relT', zeros(nC, 3), 'err', zeros(1, nC), 'evals', 0, 'halved', 0);
        if nat < W.G
            fun = @(m) lastSample(Bb, cn, dts, m * Bb.Qin, ob, topc);
            [m, ne] = findUp(fun, W.G, [0.02 0.05 0.1 0.2 0.4 0.8 1.6 3.2], nat); r.evals = ne; r.mult = m; r.Qw = m * Bb.Qin;
            if isfinite(m)
                H = march(Bb, cn, dts, m * Bb.Qin * ones(1, n), topc);
                if H.n ~= n, kk = zeros(1, 3); for i = 1:3, [~, kk(i)] = min(abs(H.t - kS(i) / 4)); end, else, kk = kS; end
                smp = ob' * H.C; r.smp = smp(kk); r.clm = CLF + r.smp * (CLS - CLF); r.chg = r.smp(3) / r.smp(1) - 1; r.hEnd = H.head(end); r.halved = H.halved;
                for q = 1:nC
                    exq = ex; exq.cec = cecs(q); M = rg_exchange(Bb, H, exq, ob, struct('keep', true));
                    r.rel(q) = M.direct / M.sample; r.err(q) = M.err;
                    for i = 1:3, r.relT(q, i) = (ob' * (M.U(:, kk(i)) - H.C(:, kk(i)))) / smp(kk(i)); end
                    clear M
                end
                clear H
            else
                r.smp(:) = NaN; r.clm(:) = NaN; r.rel(:) = NaN; r.relT(:) = NaN; r.chg = NaN;
            end
        end
        cs(end + 1) = r; %#ok<AGROW>
        if r.needed
            say(lg, '   screen %d-%d m: natural %.4f; abstraction %.3f of the inflow (%.2f m2/d), head %.2f -> %.2f m; chloride 1984, 1999, 2001: %s mg/L (observed %s), change 1984-2001 %+.0f%% (observed %+.0f%%);\n      sodium deviation over marine sodium in 2001 for %s meq/L: %s (observed %+.3f); in 1984: %s (identity %.1e, %d evaluations, %d halved, %.0f s)\n', ...
                bands(b, 1), bands(b, 2), nat, r.mult, r.Qw, r.h0, r.hEnd, mat2str(round(r.clm)), mat2str(W.cl), 100 * r.chg, 100 * (W.cl(3) / W.cl(1) - 1), mat2str(cecs), mat2str(r.rel, 3), W.relObs, mat2str(r.relT(:, 1)', 3), max(r.err), r.evals, r.halved, toc(T0));
        else
            say(lg, '   screen %d-%d m: natural %.4f, above the sample (%.4f): %.0f mg/L without abstraction\n', bands(b, 1), bands(b, 2), nat, W.G, CLF + nat * (CLS - CLF));
        end
    end
    rw.cases = cs;
    R.(['w', W.name]) = rw;
    fid = fopen(fullfile(here, 'res_fk', ['fk3_coast_', lab, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
end
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function v = lastSample(Bb, cn, dts, Qw, o, topc)
try
    H = march(Bb, cn, dts, Qw * ones(1, numel(dts)), topc, false); v = o' * H.cEnd;
    if ~isfinite(v), v = NaN; end
catch
    v = NaN;
end
end

function [m, ne] = findUp(fun, G, mgrid, f0)
%FINDUP Argument at which the increasing function fun reaches G: bracket on mgrid, then safeguarded secant steps on
%   the logarithm.
a = 0; fa = f0; b = NaN; fb = NaN; ne = 0;
for i = 1:numel(mgrid)
    v = fun(mgrid(i)); ne = ne + 1;
    if ~isfinite(v), break; end
    if v >= G, b = mgrid(i); fb = v; break; else, a = mgrid(i); fa = v; end
end
if ~isfinite(b), m = NaN; return; end
lgf = @(x) log(max(x, 1e-300));
for it = 1:6
    t = (lgf(G) - lgf(fa)) / (lgf(fb) - lgf(fa)); t = min(max(t, 0.08), 0.92);
    x = a + t * (b - a); v = fun(x); ne = ne + 1;
    if ~isfinite(v), break; end
    if v >= G, b = x; fb = v; else, a = x; fa = v; end
    if abs(v - G) < 2e-3 * G, a = x; b = x; fa = v; fb = v; break; end
end
if a == b, m = a; else, t = (lgf(G) - lgf(fa)) / (lgf(fb) - lgf(fa)); m = a + min(max(t, 0), 1) * (b - a); end
end

function H = march(Bb, cn, dts, Qw, topc, keep)
%MARCH Coupled march from the natural state under the pumping record Qw (one value per step of dts); a step that
%   fails is halved. With keep (default) the step operators are stored for the exchange march.
if nargin < 6, keep = true; end
s = Bb.s; op = Bb.op; N = op.N; c = cn; t = 0; k = 0; halved = 0;
H.A = {}; H.St = zeros(N, 0); H.b = zeros(N, 0); H.C = zeros(N, 0); H.c0 = cn; H.head = []; H.t = [];
for i = 1:numel(dts)
    left = dts(i); dt = dts(i);
    while left > 1e-9
        dt = min(dt, left);
        [c1, in] = vdt_step(s, op, c, dt, Qw(i), c);
        if ~(in.ok && all(isfinite(c1)))
            dt = dt / 2; halved = halved + 1;
            if dt < 0.02, error('rg:fk3', 'pumping step %d failed', i); end
            continue
        end
        c = c1; left = left - dt; t = t + dt; k = k + 1;
        h = vdt_flux(op, c, Qw(i)); H.head(k) = mean(h(topc)); H.t(k) = t / 365.25;
        if keep
            F = rg_frozen(s, op, c, Qw(i), dt);
            H.A{k} = F.A; H.St(:, k) = F.S; H.b(:, k) = F.b; H.C(:, k) = c;
        end
    end
end
H.n = k; H.halved = halved; H.nAge = 0; H.cEnd = c;
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
