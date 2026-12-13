function rg_exp_fk3drawo(tag, xw, vsel)
%RG_EXP_FK3DRAWO Fushe-Kuqe, section A-A', one posterior member: pumping with the documented decline of
%   the heads. A line of wells at the mapped distance of the central well pumps at a constant rate from 1965 to
%   2001 from one of three depth bands. The rate is set so that the head at the top of the aquifer in the well
%   columns has fallen by a prescribed amount in 2001: (a) to sea level, (b) by 6 m, the decline documented for
%   the centre of the well field. For each case: the abstraction as a share of the inflow, the seawater fraction
%   of the pumped water in 2001 and the year in which it passed the observed fraction, and the sodium deviation
%   with Gaines-Thomas exchange for four exchange capacities. (c) A variant of the member with the inflow raised
%   until the natural head at the well is 6 m, pumped down to sea level in 2001.
%   xw is the distance of the line of wells from the sea boundary (default 2050 m, the lagoon shore; 4080 m for the
%   sections with the boundary at the open coast), vsel the variants to run (default all three).
%   Writes res_fk/fk3_draw_<tag>.json and out/log_fk3draw_<tag>.txt.
if nargin < 2 || isempty(xw), xw = 2050; end
if nargin < 3 || isempty(vsel), vsel = 1:3; end
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, ['log_fk3draw_', tag, '.txt']), 'w'); T0 = tic;
Sobs = fk_obs(); Gobs = Sobs.G.w340; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
ex = Sobs.ex; cecs = [20 60 200 600];
dNa = ex.Nas - ex.Naf; relObs = Sobs.relObs.w340;
Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
n = 144; dts = 365.25 / 4 * ones(1, n);
R = struct('tag', tag, 'xw', xw, 'Gobs', Gobs, 'bands', bands, 'cecs', cecs, 'relObs', relObs);
res = struct('variant', {}, 'band', {}, 'target', {}, 'qmult', {}, 'Qin', {}, 'h0', {}, 'nat', {}, 'mult', {}, 'Qw', {}, 'hEnd', {}, 'draw', {}, 'sample', {}, 'yrObs', {}, ...
             'rel', {}, 'err', {}, 'evals', {}, 'steps', {}, 'halved', {}, 't', {}, 'smp', {}, 'head', {});
% inflow multiple that gives a natural head of 6 m at the well (variant c)
box = [xw - hw, xw + hw, bands(2, 1) - g0, bands(2, 2) - g0];
B1 = rg_fk_section(tag, box); h1 = headTop(B1, B1.cn, xw, hw);
qa = 1; ha = h1; qb = max(1.2, 6 / h1); Bq = rg_fk_section(tag, box, qb); hb = headTop(Bq, Bq.cn, xw, hw);
for it = 1:4
    qc = qa + (6 - ha) * (qb - qa) / (hb - ha); Bq = rg_fk_section(tag, box, qc); hc = headTop(Bq, Bq.cn, xw, hw);
    qa = qb; ha = hb; qb = qc; hb = hc;
    if abs(hc - 6) < 0.01, break; end
end
q6 = qb;
say(lg, 'member %s, wells at %d m from the sea boundary: natural head at the top of the aquifer at the well %.2f m; an inflow of %.3f times the calibrated one gives %.2f m\n', tag, xw, h1, q6, hb);
R.h0 = h1; R.q6 = q6; R.h6 = hb;
vars = {'calibrated inflow, head lowered to sea level', 1, NaN; 'calibrated inflow, head lowered by 6 m', 1, 6; 'inflow for a natural head of 6 m, head lowered to sea level', q6, NaN};
for iv = vsel(:)'
    qm = vars{iv, 2};
    for b = 1:nb
        Bb = rg_fk_section(tag, [xw - hw, xw + hw, bands(b, 1) - g0, bands(b, 2) - g0], qm); cn = Bb.cn; ob = Bb.o;
        topc = find(abs(Bb.xs - xw) <= hw & Bb.zs - Bb.top < 5);
        h0 = vdt_flux(Bb.op, cn, 0); h0 = mean(h0(topc)); nat = ob' * cn;
        target = vars{iv, 3}; if isnan(target), target = h0; end
        fun = @(m) drawOf(Bb, cn, dts, m * Bb.Qin, topc, h0);
        [m, ne] = findUp(fun, target, [0.1 0.2 0.4 0.8 1.6 3.2 6.4 12.8], 0);
        r = struct('variant', vars{iv, 1}, 'band', b, 'target', target, 'qmult', qm, 'Qin', Bb.Qin, 'h0', h0, 'nat', nat, 'mult', m, 'Qw', m * Bb.Qin, 'hEnd', NaN, 'draw', NaN, ...
                   'sample', NaN, 'yrObs', NaN, 'rel', nan(1, numel(cecs)), 'err', nan(1, numel(cecs)), 'evals', ne, 'steps', 0, 'halved', 0, 't', [], 'smp', [], 'head', []);
        if isfinite(m)
            H = march(Bb, cn, dts, m * Bb.Qin * ones(1, n), topc);
            smp = ob' * H.C; r.sample = smp(end); r.hEnd = H.head(end); r.draw = h0 - H.head(end); r.steps = H.n; r.halved = H.halved;
            k = find(smp >= Gobs, 1, 'first');
            if nat >= Gobs, r.yrObs = 1965; elseif ~isempty(k), r.yrObs = 1965 + H.t(k); end
            for q = 1:numel(cecs)
                exq = ex; exq.cec = cecs(q); M = rg_exchange(Bb, H, exq, ob, struct('keep', false));
                r.rel(q) = M.direct / M.sample; r.err(q) = M.err;
            end
            kk = unique([1:4:H.n, H.n]); r.t = 1965 + H.t(kk); r.smp = smp(kk); r.head = H.head(kk);
            clear H
        end
        res(end + 1) = r; %#ok<AGROW>
        say(lg, '%s, band %d-%d m: natural head %.2f m, natural fraction %.5f; abstraction %.3f of the inflow (%.2f m2/d) lowers the head by %.2f m to %.2f m in 2001;\n   pumped water in 2001: %.4f of seawater (observed %.4f, passed in %.0f); sodium deviation over marine sodium for %s meq/L: %s (identity %.1e; observed %+.3f); %d evaluations, %d steps, %d halved (%.0f s)\n', ...
            vars{iv, 1}, bands(b, 1), bands(b, 2), h0, nat, r.mult, r.Qw, r.draw, r.hEnd, r.sample, Gobs, r.yrObs, mat2str(cecs), mat2str(r.rel, 3), max(r.err), relObs, ne, r.steps, r.halved, toc(T0));
        R.res = res; fid = fopen(fullfile(here, 'res_fk', ['fk3_draw_', tag, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
    end
end
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function h = headTop(B, c, xw, hw)
topc = find(abs(B.xs - xw) <= hw & B.zs - B.top < 5); h = vdt_flux(B.op, c, 0); h = mean(h(topc));
end

function d = drawOf(Bb, cn, dts, Qw, topc, h0)
%DRAWOF Decline of the head at the top of the aquifer in the well columns at the end of the pumping record.
try
    H = march(Bb, cn, dts, Qw * ones(1, numel(dts)), topc, false); d = h0 - H.head(end);
    if ~isfinite(d), d = NaN; end
catch
    d = NaN;
end
end

function [m, ne] = findUp(fun, G, mgrid, f0)
%FINDUP Argument at which the increasing function fun reaches G: bracket on mgrid, then safeguarded secant steps.
a = 0; fa = f0; b = NaN; fb = NaN; ne = 0;
for i = 1:numel(mgrid)
    v = fun(mgrid(i)); ne = ne + 1;
    if ~isfinite(v), break; end
    if v >= G, b = mgrid(i); fb = v; break; else, a = mgrid(i); fa = v; end
end
if ~isfinite(b), m = NaN; return; end
for it = 1:7
    t = (G - fa) / (fb - fa); t = min(max(t, 0.05), 0.95);
    x = a + t * (b - a); v = fun(x); ne = ne + 1;
    if ~isfinite(v), break; end
    if v >= G, b = x; fb = v; else, a = x; fa = v; end
    if abs(v - G) < 5e-3 * max(abs(G), 1e-6), a = x; b = x; fa = v; fb = v; break; end
end
if a == b, m = a; else, t = (G - fa) / (fb - fa); m = a + min(max(t, 0), 1) * (b - a); end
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
