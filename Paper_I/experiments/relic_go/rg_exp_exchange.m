function rg_exp_exchange()
%RG_EXP_EXCHANGE Synthetic test of Theorem 2 of Paper I: sodium with non-linear (Gaines-Thomas) cation exchange.
%   (1) Hypotheses (E1), (E2) of the isotherm for the fresh water and the seawater of rg_par.
%   (2) The secant identity along the three histories of rg_exp_truth and along a pure freshening.
%   (3) The sign rule on two monotone histories: seawater invading a fresh aquifer, fresh water flushing a salt one.
%   (4) Sharpness: a soft sodium-rich fresh water for which (E2) fails.
%   Writes out/rg_exchange.mat and out/log_exchange.txt. Needs out/rg_truth.mat (inflow and relic strength of the
%   two alternative histories).
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_exchange.txt'), 'w'); T0 = tic;
T = load(fullfile(out, 'rg_truth.mat'), 'QM', 'a1');
B = rg_base(P.Q); N = B.op.N; nS = B.nS;

% ---------------------------------------------------------------- (1) the isotherm
ex = P.ex; cs = linspace(0, 1, 4001)';
hypo = isoCheck(ex, cs); bad = isoCheck(P.exBad, cs);
say(lg, 'isotherm: Na %.1f to %.1f meq/L, Na + M %.1f to %.1f meq/L, K %.2f: sodium fraction of the exchanger %.4f (fresh) to %.4f (seawater);\n   (E1) smallest dq/du on the grid %.2e; (E2) smallest slope of q* %.3e (condition %.1f >= %.1f); effective retardation 1 + dq/du at c = 0, 0.02, 0.1, 1: %s (cec %g meq/L)\n', ...
    ex.Naf, ex.Nas, ex.Nf, ex.Ns, ex.K, hypo.beta(1), hypo.beta(end), hypo.minQu, hypo.minSlope, hypo.lhs, hypo.rhs, mat2str(hypo.Reff, 4), ex.cec);
say(lg, 'sodium-rich soft water: (E2) condition %.1f >= %.1f fails; q* falls up to c = %.4f (smallest slope %.3e)\n', bad.lhs, bad.rhs, bad.cTurn, bad.minSlope);

% ---------------------------------------------------------------- (2) the secant identity along four histories
e0 = zeros(N, 1); e0(B.low) = P.amp * (1 - B.cn(B.low));
BM = rg_base(T.QM); BR = rg_base(P.QR); eR = zeros(N, 1); eR(BR.low) = 1 - BR.cn(BR.low);
Bs = {BM, B, BR, B};
Hs = {rg_history(BM, zeros(N, 1), 0, nS, P.dty), rg_history(B, e0, P.age, nS, P.dty), ...
      rg_history(BR, T.a1 * eR, P.ageR, nS, P.dty), rg_history(B, e0, P.age, 0, P.dty)};
names = {'seawater only', 'truth (mixed)', 'relic dominated', 'freshening only'};
dNa = ex.Nas - ex.Naf; id = struct('name', names);
for h = 1:4
    Bh = Bs{h}; Hh = Hs{h}; exh = ex; exh.cec = ex.cec * ones(N, 1); exh.cec(Bh.low) = P.exCecLow;
    M = rg_exchange(Bh, Hh, exh, Bh.o);
    dC = diff([Hh.c0, Hh.C], 1, 2);
    id(h).direct = M.direct; id(h).adjoint = M.adjoint; id(h).err = M.err; id(h).rel = M.direct / M.sample; id(h).G = M.sample;
    id(h).meq = M.direct * dNa; id(h).minLam = M.minLam; id(h).maxLam = M.maxLam; id(h).minPi = M.minPi; id(h).minAdj = M.minAdj;
    id(h).budget = M.budget; id(h).dmin = M.dmin; id(h).dmax = M.dmax; id(h).newton = M.newton; id(h).res = M.res;
    id(h).incMin = min(dC(:)); id(h).incMax = max(dC(:));
    nA = Hh.nAge; id(h).ageing = sum(M.step(1:nA)); id(h).pumping = sum(M.step(nA + 1:end)); id(h).cum = M.cum; id(h).d = M.d;
    % the linear model of Corollary 2 of Paper I with the retardation factors of rg_par, for comparison
    Rf = P.Rf(1) * ones(N, 1); Rf(Bh.low) = P.Rf(2); ML = rg_marker(Bh, Hh, struct('R', Rf), Bh.o); id(h).relLinear = ML.direct / ML.sample;
    say(lg, '%-16s: sodium deviation at the sample %+.6e (march) %+.6e (secant identity), relative error %.1e; %+.4f of the seawater sodium of the sample (%+.3f meq/L); linear model %+.4f;\n   secant slopes %.3f..%.3f, slope of q* >= %.3e, smallest adjoint weight %.1e; budget %.4e <= %.4e; deviation over the cells %.2e..%.2e; Newton <= %d iterations, residual %.1e; ageing part %+.3e, pumping part %+.3e\n', ...
        names{h}, M.direct, M.adjoint, M.err, id(h).rel, id(h).meq, id(h).relLinear, M.minLam, M.maxLam, M.minPi, M.minAdj, M.budget(1), M.budget(2), M.dmin, M.dmax, M.newton, M.res, id(h).ageing, id(h).pumping);
end

% ---------------------------------------------------------------- (3) monotone histories: the sign rule
% invasion: a fresh aquifer (c = 0) under the natural flow; flushing: an aquifer full of seawater under the same flow
Bz = B; Bz.cn = zeros(N, 1);
mono = struct('name', {'seawater invades a fresh aquifer', 'fresh water flushes a salt aquifer'});
c0s = {zeros(N, 1), ones(N, 1)}; yrs = [400 400];
for a = 1:2
    Ha = rg_history(Bz, c0s{a}, yrs(a), 0, P.dty);
    exh = ex; exh.cec = ex.cec * ones(N, 1); exh.cec(B.low) = P.exCecLow;
    M = rg_exchange(B, Ha, exh, B.o); dC = diff([Ha.c0, Ha.C], 1, 2);
    mono(a).incMin = min(dC(:)); mono(a).incMax = max(dC(:)); mono(a).dmin = M.dmin; mono(a).dmax = M.dmax; mono(a).err = M.err;
    mono(a).rel = M.direct / max(M.sample, realmin); mono(a).G = M.sample; mono(a).minPi = M.minPi; mono(a).budget = M.budget; mono(a).d = M.d; mono(a).c = Ha.C(:, end);
    say(lg, '%s (%d y): increments of chloride %.2e..%.2e; sodium deviation over the cells %.3e..%.3e; at the wells %+.4f of chloride %.5f; identity to %.1e; budget %.4e <= %.4e\n', ...
        mono(a).name, yrs(a), mono(a).incMin, mono(a).incMax, M.dmin, M.dmax, mono(a).rel, M.sample, M.err, M.budget(1), M.budget(2));
end
% exactly monotone histories: the frozen natural flow, a linear recursion, from a fresh and from a salt aquifer
Fy = rg_frozen(B.s, B.op, B.cn, 0, P.dty); nf = 400;
frozen = struct('name', {'frozen natural flow, fresh aquifer', 'frozen natural flow, salt aquifer'});
for a = 1:2
    Hf = struct('n', nf, 'nAge', nf, 'c0', c0s{a}); Hf.A = cell(1, nf); Hf.St = repmat(Fy.S, 1, nf); Hf.b = repmat(Fy.b, 1, nf); Hf.C = zeros(N, nf);
    c = c0s{a}; for k = 1:nf, Hf.A{k} = Fy.A; c = Fy.A \ (Fy.S .* c + Fy.b); Hf.C(:, k) = c; end
    exh = ex; exh.cec = ex.cec * ones(N, 1); exh.cec(B.low) = P.exCecLow;
    M = rg_exchange(B, Hf, exh, B.o); dC = diff([Hf.c0, Hf.C], 1, 2);
    frozen(a).incMin = min(dC(:)); frozen(a).incMax = max(dC(:)); frozen(a).dmin = M.dmin; frozen(a).dmax = M.dmax; frozen(a).err = M.err;
    frozen(a).rel = M.direct / max(M.sample, realmin); frozen(a).G = M.sample; frozen(a).budget = M.budget;
    say(lg, '%s (%d y): increments of chloride %.2e..%.2e; sodium deviation over the cells %.3e..%.3e; at the wells %+.4f of chloride %.5f; identity to %.1e\n', ...
        frozen(a).name, nf, frozen(a).incMin, frozen(a).incMax, M.dmin, M.dmax, frozen(a).rel, M.sample, M.err);
end
% a steady wedge keeps no signature: the flushing run continued shows the decay of the total deviation
Hl = rg_history(Bz, ones(N, 1), 2000, 0, P.dty); exh = ex; exh.cec = ex.cec * ones(N, 1); exh.cec(B.low) = P.exCecLow;
Ml = rg_exchange(B, Hl, exh, B.o); tot = zeros(1, Hl.n);
for k = 1:Hl.n, tot(k) = sum(B.op.store .* (1 + lamAt(Ml.U(:, k), Hl.C(:, k), exh)) .* abs(Ml.U(:, k) - Hl.C(:, k))); end
fade.t = [100 200 400 800 1200 1600 2000]; fade.tot = tot(fade.t); fade.sample = (B.o' * (Ml.U(:, fade.t) - Hl.C(:, fade.t))) ./ (B.o' * Hl.C(:, fade.t));
fade.G = B.o' * Hl.C(:, fade.t); fade.dCmax = max(abs(Hl.C(:, fade.t) - Hl.C(:, fade.t - 1)), [], 1);
fade.ts = 1:Hl.n; fade.GS = B.o' * Hl.C; fade.sampleS = (B.o' * (Ml.U - Hl.C)) ./ fade.GS; fade.totS = tot;   % yearly series, for the figure
say(lg, 'fading: total deviation (dissolved and sorbed) after %s y: %s; at the wells relative to chloride: %s; chloride of the wells %s; largest yearly change of chloride %s\n', ...
    mat2str(fade.t), mat2str(fade.tot, 4), mat2str(fade.sample, 4), mat2str(fade.G, 4), mat2str(fade.dCmax, 3));

% ---------------------------------------------------------------- (4) sharpness: (E2) fails
exb = P.exBad; exb.cec = exb.cec * ones(N, 1); exb.cec(B.low) = P.exCecLow;
Hb = rg_history(Bz, zeros(N, 1), 400, 0, P.dty); Mb = rg_exchange(B, Hb, exb, B.o); dCb = diff([Hb.c0, Hb.C], 1, 2);
sharp.incMin = min(dCb(:)); sharp.dmax = Mb.dmax; sharp.dmin = Mb.dmin; sharp.minPi = Mb.minPi; sharp.err = Mb.err; sharp.nPos = nnz(Mb.d > 1e-12);
sharp.cAtMax = Hb.C(find(Mb.d == max(Mb.d), 1), end); sharp.relMax = max(Mb.d ./ max(Hb.C(:, end), 1e-12) .* (Hb.C(:, end) > 1e-6));
say(lg, 'sharpness (sodium-rich soft water, seawater invades, increments of chloride >= %.1e): sodium excess in %d cells, largest %+.3e at chloride %.4f (largest relative excess %.3f); smallest slope of q* met %.3e; identity to %.1e\n', ...
    sharp.incMin, sharp.nPos, sharp.dmax, sharp.cAtMax, sharp.relMax, sharp.minPi, sharp.err);

xs = B.xs; zs = B.zs; low = B.low; cfg = B.cfg; %#ok<NASGU>
save('-v7', fullfile(out, 'rg_exchange.mat'), 'P', 'hypo', 'bad', 'id', 'mono', 'frozen', 'fade', 'sharp', 'xs', 'zs', 'low', 'cfg', 'cs');
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function h = isoCheck(ex, cs)
[qs, qu, bet] = rg_gt(cs, cs, ex);
h.beta = bet; h.q = qs; h.minSlope = min(diff(qs) ./ diff(cs));
% (E1) on a grid of (u, c): u between the admissible ends
h.minQu = Inf;
for c = [0 0.01 0.05 0.2 0.5 1]
    Nt = ex.Nf + c * (ex.Ns - ex.Nf); ulo = -ex.Naf / (ex.Nas - ex.Naf); uhi = (Nt - ex.Naf) / (ex.Nas - ex.Naf);
    uu = linspace(ulo, uhi, 2001)'; uu = uu(2:end - 1); qq = rg_gt(uu, c * ones(size(uu)), ex); h.minQu = min(h.minQu, min(diff(qq) ./ diff(uu)));
end
dNa = ex.Nas - ex.Naf; dM = (ex.Ns - ex.Nas) - (ex.Nf - ex.Naf); Mf = ex.Nf - ex.Naf;
h.lhs = dNa * Mf; h.rhs = 0.5 * dM * ex.Naf;
h.cTurn = max(0, (h.rhs - h.lhs) / (0.5 * dNa * dM));
cc = [0 0.02 0.1 1]'; [~, q1] = rg_gt(cc, cc, ex); h.Reff = (1 + q1)';
end

function L = lamAt(u, c, ex)
[q0, dq] = rg_gt(c, c, ex); d = u - c; L = dq; k = abs(d) > 1e-10;
if any(k), q1 = rg_gt(u, c, ex); L(k) = (q1(k) - q0(k)) ./ d(k); end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
