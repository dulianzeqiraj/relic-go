function rg_exp_aquitard()
%RG_EXP_AQUITARD Synthetic test, fourth part: a relic stored in a layer of very low permeability (Proposition 3 of Paper II).
%   (1) One-dimensional check of the flux bound, of the cumulative bound with salty faces and of the square-root
%   law of a marker, on a fine grid. (2) The section of rg_base with a 16 m thick aquitard (1e-5 m/d) between two
%   gravel layers (inflow P.QA), exchanging with them by molecular diffusion: survival cap by the powers of the natural step operator against the closed form, the chlorine
%   isotope signal of the released chloride, and a check with the coupled model.
%   Writes out/rg_aquitard.mat and out/log_aquitard.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_aquitard.txt'), 'w'); T0 = tic;

% ---------------------------------------------------------------- (1) one-dimensional layer, fine grid
b = 16; De = 0.25e-4; phic = 0.25; n = 320; h = b / n; ep = P.eps37; Rm = 3;
K1 = spdiags(ones(n, 1) * [-1 2 -1], -1:1, n, n); K1(1, 1) = 3; K1(n, n) = 3;       % faces at zero (half-cell distance)
K1 = K1 * De / h^2;                                                               % per unit volume
dt = 5; nt = round(3000 * 365.25 / dt); tt = (1:nt) * dt;
I = speye(n); A = phic / dt * I + K1; Ai = phic / dt * I + (1 - ep) * K1; Ar = Rm * phic / dt * I + K1;
[L1, U1, P1] = lu(A); [L2, U2, P2] = lu(Ai); [L3, U3, P3] = lu(Ar);
if exist('OCTAVE_VERSION', 'builtin'), rand('seed', P.seed); else, rng(P.seed); end %#ok<RAND>
c = ones(n, 1); ci = c; cr = c; cz = rand(n, 1); J = zeros(1, nt); Ji = J; Jr = J; Jz = J;
gf = 2 * De / h;                                                                  % face conductance
for k = 1:nt
    c = U1 \ (L1 \ (P1 * (phic / dt * c))); ci = U2 \ (L2 \ (P2 * (phic / dt * ci)));
    cr = U3 \ (L3 \ (P3 * (Rm * phic / dt * cr))); cz = U1 \ (L1 \ (P1 * (phic / dt * cz)));
    J(k) = gf * c(1); Ji(k) = (1 - ep) * gf * ci(1); Jr(k) = gf * cr(1); Jz(k) = gf * cz(1);
end
S = rg_slab(tt, b, De, phic);
ks = round([50 100 300 710 1500 3000] * 365.25 / dt);
slab.t = tt(ks) / 365.25; slab.J = J(ks); slab.series = S.J(ks); slab.bound = S.Jhalf(ks); slab.tau = S.tau / 365.25;
k1 = round(365.25 / dt); k10 = round(10 * 365.25 / dt);                              % the grid resolves the profile after about a year
slab.maxOverBound = max(J(k10:end) ./ S.Jhalf(k10:end)); slab.maxRand = max(Jz(k10:end) ./ S.Jhalf(k10:end));
slab.maxOverBound1 = max(J(k1:end) ./ S.Jhalf(k1:end)); slab.firstSteps = max(J(1:k1) ./ S.Jhalf(1:k1));
slab.errSeries = max(abs(J(ks) ./ S.J(ks) - 1));
slab.delta = 1000 * (Ji(ks) ./ J(ks) - 1); slab.deltaEarly = 1000 * (sqrt(1 - ep) - 1); slab.deltaLate = 1000 * (-ep + ep * tt(ks) / S.tau);
slab.ratioR = Jr(ks) ./ J(ks); slab.sqrtR = sqrt(Rm);
say(lg, 'layer of %g m: time constant %.0f y; flux against the series at %s y: largest relative difference %.1e\n', b, slab.tau, mat2str(round(slab.t)), slab.errSeries);
say(lg, '   flux over the half-space bound: largest value %.4f after ten years, %.4f after one year (uniform relic; %.4f in the first year, where the grid of %.2f m does not resolve the profile), %.4f (random relic below one)\n', ...
    slab.maxOverBound, slab.maxOverBound1, slab.firstSteps, h, slab.maxRand);
say(lg, '   heavy isotope (eps %.4f): delta of the released chloride %s per mil; early limit %.3f; late line %s\n', ep, mat2str(slab.delta, 3), slab.deltaEarly, mat2str(slab.deltaLate, 3));
say(lg, '   retarded marker (R = %g): flux ratio to chloride %s; square root of R %.4f\n', Rm, mat2str(slab.ratioR, 4), slab.sqrtR);
% faces at varying, unequal salinities: the cumulative release through both faces stays below the fresh-face one
c = ones(n, 1); cf = ones(n, 1); cum = 0; cumF = 0; worst = -Inf; worstF = -Inf;
for k = 1:round(1500 * 365.25 / dt)
    f1 = 0.3 * (1 + sin(2 * pi * k * dt / (40 * 365.25))) / 2;                     % face values between 0 and 0.3
    f2 = 0.3 * (1 + cos(2 * pi * k * dt / (170 * 365.25))) / 2;
    rhs = phic / dt * c; rhs(1) = rhs(1) + gf / h * f1; rhs(n) = rhs(n) + gf / h * f2;
    c = U1 \ (L1 \ (P1 * rhs)); cum = cum + dt * gf * ((c(1) - f1) + (c(n) - f2));
    cf = U1 \ (L1 \ (P1 * (phic / dt * cf))); cumF = cumF + dt * gf * (cf(1) + cf(n));
    worst = max(worst, cum / (4 * sqrt(phic * De * k * dt / pi))); worstF = max(worstF, cum / cumF);
end
slab.cumWorst = worst; slab.cumWorstFresh = worstF;
say(lg, '   faces at varying, unequal salinities (0 to 0.3): cumulative release through both faces over the fresh-face release, largest value %.4f; over the half-space bound %.4f\n', worstF, worst);

% ---------------------------------------------------------------- (2) section with an aquitard
QA = P.QA; opt = struct('Klow', 1e-5, 'low', [2000 4500 32 48], 'dz', 0.5);
B = rg_base(QA, opt); s = B.s; op = B.op; N = op.N; o = B.o;
% the layer exchanges with the gravel by molecular diffusion (and by the small flow through it) only: the faces that
% touch a cell of the layer take no mechanical dispersion from the flow of the gravel next to them, and on the faces
% between the layer and the gravel the diffusive path is the half cell of the layer (the gravel half is mixed by
% the transverse dispersion of its own flow). Only the dispersion reads s.dxf and s.dzf once the operators exist.
inL = B.low > 0; fxL = inL(s.a) | inL(s.b); fzL = inL(s.u) | inL(s.d);
op.Mzx(fxL, :) = 0; op.Mxz(fzL, :) = 0;
ix = xor(inL(s.a), inL(s.b)); iz = xor(inL(s.u), inL(s.d));
s.dxf(ix) = s.dxf(ix) / 2; s.dzf(iz) = s.dzf(iz) / 2; B.s = s; B.op = op;
cn = rg_sec_natural(s, op); B.cn = cn;
Fy = rg_frozen(s, op, cn, 0, P.dty);
% flux-weighted samples of the upper and of the lower gravel layer at the seaward end of the contact
xcol = min(B.xs(inL)); inx = abs(B.xs - xcol) < 1; colU = find(inx & B.zs < opt.low(3)); colD = find(inx & B.zs > opt.low(4));
qx = Fy.q(1:op.nfx); fa = zeros(N, 1);                                             % seaward flux through the left face of every cell
for f = 1:op.nfx, fa(s.b(f)) = -qx(f) * op.Ax(f); end
Qup = sum(fa(colU)); oq = zeros(N, 1); oq(colU) = fa(colU) / Qup;
Qdn = sum(fa(colD)); od = zeros(N, 1); od(colD) = fa(colD) / Qdn;
Lup = opt.low(2) - (xcol - 50); ebq = (1 - cn) .* B.low; Bg = opt.low(3); tL = Lup * s.phi * Bg / Qup;   % transit time of the contact (d)
natU = oq' * cn; natD = od' * cn; natL = max(cn(inL));
agesA = [0 25 50 100 200 300 500 710 1000 1500 2000 3000];
G = rg_aged(Fy, [oq, od], agesA); capq = squeeze(G(:, 1, :))' * ebq; capw = squeeze(G(:, 2, :))' * ebq;   % upper and lower layer
bL = opt.low(4) - opt.low(3); tA = max(agesA, 1e-9) * 365.25;
Sa = rg_slab(tA, bL, s.phi * s.Dm, s.phi); Sb = rg_slab(max(tA - tL, 1e-9), bL, s.phi * s.Dm, s.phi);
Sb.cum(tA <= tL) = 0; Sb.cumHalf(tA <= tL) = 0;
quasi = Sa.J * Lup / Qup;                                                          % one face, quasi-steady
closed = (Sa.cum - Sb.cum) / (s.phi * Bg);                                         % one face, plug flow along the contact
bound = (Sa.cumHalf - Sb.cumHalf) / (s.phi * Bg);                                  % the same with the half-space release
say(lg, 'aquitard section: N %d, inflow %.2f m2/d, natural flux of the upper layer %.4f and of the lower layer %.4f m2/d at %.0f m, contact length %.0f m, transit time of the contact %.0f y, time constant %.0f y\n', ...
    N, QA, Qup, Qdn, xcol, Lup, tL / 365.25, Sa.tau / 365.25);
say(lg, '   natural state: upper layer %.2e, lower layer %.2e, largest value inside the layer %.2e\n', natU, natD, natL);
for k = 2:numel(agesA)
    say(lg, '   age %4d y: relic in the water of the upper layer %.5f (lower layer %.5f); plug-flow closed form %.5f (ratio %.3f); quasi-steady %.5f (ratio %.3f); half-space bound %.5f\n', ...
        agesA(k), capq(k), capw(k), closed(k), capq(k) / closed(k), quasi(k), capq(k) / quasi(k), bound(k));
end
% mass balance of Proposition 3(c) of Paper II: time average of the outlet concentration against 2 J_half(t) L / Q, every year
[Lt, Ut, Pt, Qt] = lu(Fy.A'); g = oq; nY = agesA(end); capAll = zeros(1, nY);
for m = 1:nY
    g = Fy.S .* (Qt * (Ut \ (Lt \ (Pt * g)))); capAll(m) = g' * ebq;
end
avgAll = cumsum(capAll) ./ (1:nY); Sy = rg_slab((1:nY) * 365.25, bL, s.phi * s.Dm, s.phi);
massAll = 2 * Sy.Jhalf * Lup / Qup; [avgWorst, iw] = max(avgAll ./ massAll);
avgq = [NaN, avgAll(agesA(2:end))]; massq = [NaN, massAll(agesA(2:end))];
plugWorst = max(capAll(ceil(tL / 365.25):end) ./ ((Sy.cumHalf(ceil(tL / 365.25):end) - 2 * sqrt(s.phi * s.phi * s.Dm * max((ceil(tL / 365.25):nY) * 365.25 - tL, 0) / pi)) / (s.phi * Bg)));
say(lg, '   mass balance: time average of the outlet concentration over the bound 2 J_half L / Q: largest value %.4f (at %d y); at ages %s: %s\n', ...
    avgWorst, iw, mat2str(agesA(2:end)), mat2str(avgq(2:end) ./ massq(2:end), 3));
say(lg, '   plug-flow inequality (not a bound for a dispersive layer): outlet concentration over kappa J_half L / Q from the transit time on, largest value %.4f; largest difference of the yearly march to the stored caps %.1e\n', ...
    plugWorst, max(abs(capAll(agesA(2:end)) - capq(2:end)')));
% chlorine isotopes of the released chloride (frozen natural flow)
[KD, bD] = rg_moldiff(s, op, Fy.q); Au = Fy.A - ep * KD; x = cn + ebq; u = x; dl = nan(1, numel(agesA)); k = 2;
[La, Ua, Pa, Qa] = lu(Fy.A); [Lb, Ub, Pb, Qb] = lu(Au);
for y = 1:agesA(end)
    x = Qa * (Ua \ (La \ (Pa * (Fy.S .* x + Fy.b)))); u = Qb * (Ub \ (Lb \ (Pb * (Fy.S .* u + Fy.b - ep * bD))));
    if y == agesA(k), dl(k) = 1000 * (oq' * (u - x)) / (oq' * x); k = k + 1; if k > numel(agesA), break; end, end
end
say(lg, '   delta 37Cl of the water of the upper layer (per mil) at ages %s: %s; early limit %.3f\n', mat2str(agesA(2:end)), mat2str(dl(2:end), 3), 1000 * (sqrt(1 - ep) - 1));
% coupled model: relic of strength 1 and 0.05, ages 500 and 1000 y, five-year steps
vd = struct('amp', {}, 'age', {}, 'nl', {}, 'lin', {});
for a = [1 0.05]
    e0 = a * ebq; c = cn + e0; r = e0; y0 = 0;
    for T = [500 1000]
        for kk = 1:round((T - y0) / 5)
            cold = c; [c, in] = vdt_step(s, op, cold, 5 * 365.25, 0, cold);
            if ~in.ok, error('rg:aquitard', 'step did not converge'); end
            F = rg_frozen(s, op, c, 0, 5 * 365.25); r = F.A \ (F.S .* r);
        end
        y0 = T; k = find(agesA == T);
        v = struct('amp', a, 'age', T, 'nl', oq' * r, 'lin', a * capq(k)); vd(end + 1) = v; %#ok<AGROW>
        say(lg, '   coupled model, strength %.2f, age %d y: relic in the upper layer %.6f; frozen natural flow %.6f (%+.1f %%)\n', a, T, v.nl, v.lin, 100 * (v.lin / v.nl - 1));
    end
end
cfg = B.cfg; xs = B.xs; zs = B.zs; low = B.low; tauSec = Sa.tau / 365.25; %#ok<NASGU>
tJ = tt(1:20:end) / 365.25; J1 = J(1:20:end); Jb = S.Jhalf(1:20:end); Js = S.J(1:20:end); dJ = 1000 * (Ji(1:20:end) ./ J(1:20:end) - 1); %#ok<NASGU>
tLy = tL / 365.25; %#ok<NASGU>
save('-v7', fullfile(out, 'rg_aquitard.mat'), 'slab', 'agesA', 'capq', 'capw', 'closed', 'quasi', 'bound', 'dl', 'vd', 'Qup', 'Qdn', 'QA', 'xcol', 'natU', 'natD', 'natL', 'Lup', 'tLy', 'cfg', 'xs', 'zs', 'low', ...
     'avgq', 'massq', 'avgWorst', 'plugWorst', ...
     'tauSec', 'tJ', 'J1', 'Jb', 'Js', 'dJ', 'cn', 'opt', 'ep');
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
