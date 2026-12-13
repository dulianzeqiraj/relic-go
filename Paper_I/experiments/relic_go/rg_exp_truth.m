function rg_exp_truth()
%RG_EXP_TRUTH Synthetic test, first part: structure of the operators, exact labels, the truth and three histories
%   that give the same chloride at the sample, the markers along them, and the variable-density check.
%   Writes out/rg_truth.mat and out/log_truth.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_truth.txt'), 'w'); T0 = tic;
B = rg_base(P.Q); s = B.s; op = B.op; N = op.N; cn = B.cn; o = B.o; nS = B.nS;
say(lg, 'section: N %d cells, inflow %.3f m2/d, natural sample %.5f, steps to the sample %d\n', N, P.Q, o' * cn, nS);

% ---------------------------------------------------------------- structure of the step operator (Lemma 1)
St = struct();
cases = {'natural flow, one year', 0, P.dty, cn};
Cp = vdt_march(s, op, cn, B.dts(1:nS), B.Qws(1:nS));
cases(2, :) = {'pumped flow of mid-2001, one quarter', B.Qws(nS), B.dts(nS), Cp(:, nS)};
for k = 1:2
    F = rg_frozen(s, op, cases{k, 4}, cases{k, 2}, cases{k, 3}); T = F.T; q = F.q;
    offd = T - spdiags(diag(T), 0, N, N);
    qs = q(op.nfx + op.nfz + 1:op.nfx + op.nfz + op.ns); Fs = qs .* op.As; in = Fs > 0;
    td = (s.phi * s.Dm + s.aL * abs(qs)) .* op.As / (0.5 * s.dx(1));
    fin = accumarray(s.e0, s.qin .* s.dz(s.in_j), [N 1]) + accumarray(s.s0(in), Fs(in) + td(in), [N 1]);
    fout = accumarray(s.s0(~in), -Fs(~in), [N 1]) + accumarray(s.s0(in), td(in), [N 1]) + cases{k, 2} * op.w;
    Mm = full(F.A) \ diag(F.S);
    St(k).name = cases{k, 1}; St(k).maxOff = full(max(offd(:))); St(k).rowErr = max(abs(full(sum(T, 2)) - fin));
    St(k).colErr = max(abs(full(sum(T, 1))' - fout)); St(k).minM = min(Mm(:)); St(k).maxRowM = max(sum(Mm, 2));
    St(k).maxMass = max((op.store' * Mm) ./ op.store');
    fresh = accumarray(s.e0, s.qin .* s.dz(s.in_j), [N 1]);
    St(k).freshErr = max(abs(full(sum(T, 2)) - F.b - fresh));
    St(k).inv = max(Mm * (1 - cn) - (1 - cn));
    say(lg, 'structure (%s): largest off-diagonal %.1e; row sums = boundary inflow to %.1e; column sums = boundary outflow to %.1e;\n   smallest entry of M %.2e; largest row sum of M %.12f; largest mass factor %.12f; T1 - b = fresh inflow to %.1e; max of M(1-cn) - (1-cn) %.1e\n', ...
        St(k).name, St(k).maxOff, St(k).rowErr, St(k).colErr, St(k).minM, St(k).maxRowM, St(k).maxMass, St(k).freshErr, St(k).inv);
end

% ---------------------------------------------------------------- the truth and its labels (Proposition 1)
e0 = zeros(N, 1); e0(B.low) = P.amp * (1 - cn(B.low));
H = rg_history(B, e0, P.age, nS, P.dty);
Gs = o' * H.C(:, H.n);
truth = struct('G', Gs, 'Cl', B.Cl(Gs), 'relic', o' * H.r, 'wedge', o' * H.w, 'new', o' * H.new, 'gap', H.gap, ...
               'linres', H.linres, 'share', (o' * H.r) / Gs, 'massLeft', sum(op.store .* H.r) / sum(op.store .* e0));
say(lg, 'truth: relic of %.0f %% seawater in the slow zone, %d years before 1965: sample %.5f (%.0f mg/L) = relic %.5f + natural wedge %.5f + seawater entered since %.5f;\n   relic share %.4f; labels add up to %.1e; chloride in its linear step to %.1e; relic mass left %.4f\n', ...
    100 * P.amp, P.age, Gs, truth.Cl, truth.relic, truth.wedge, truth.new, truth.share, truth.gap, truth.linres, truth.massLeft);

% ---------------------------------------------------------------- two other histories with the same sample
% (M) seawater only: the inflow at which pumping alone gives the sample
f = @(Q) sampleNoRelic(Q, nS) - Gs;
Qa = 0.70; Qb = P.Q; fa = f(Qa); fb = f(Qb); itM = 0;
if fa < 0, error('rg:truth', 'lower end of the inflow bracket too high'); end
while abs(Qb - Qa) > 1e-7 && itM < 60
    Qm = 0.5 * (Qa + Qb); fm = f(Qm); itM = itM + 1;
    if fm > 0, Qa = Qm; fa = fm; else, Qb = Qm; fb = fm; end %#ok<NASGU>
end
QM = 0.5 * (Qa + Qb); BM = rg_base(QM); HM = rg_history(BM, zeros(N, 1), 0, nS, P.dty);
say(lg, 'seawater only: inflow %.5f m2/d gives %.6f (%d bisections); new seawater %.5f, natural wedge %.5f\n', QM, BM.o' * HM.C(:, HM.n), itM, BM.o' * HM.new, BM.o' * HM.w);
% (R) relic dominated: higher inflow, younger and stronger relic
BR = rg_base(P.QR); eR = zeros(N, 1); eR(BR.low) = 1 - BR.cn(BR.low);
gR = @(a) sampleRelic(BR, a * eR, P.ageR, nS, P.dty) - Gs;
a0 = 0; g0 = gR(a0); a1 = 0.5; g1 = gR(a1); itR = 0;
while abs(g1) > 1e-9 && itR < 30
    a2 = a1 - g1 * (a1 - a0) / (g1 - g0); a0 = a1; g0 = g1; a1 = a2; g1 = gR(a1); itR = itR + 1;
end
if a1 > 1 || a1 < 0, error('rg:truth', 'relic-dominated alternative needs amplitude %.3f', a1); end
HR = rg_history(BR, a1 * eR, P.ageR, nS, P.dty);
say(lg, 'relic dominated: inflow %.2f m2/d, relic of %.1f %% seawater %d years before 1965 gives %.6f (%d secant steps); relic %.5f, wedge %.5f, new %.5f\n', ...
    P.QR, 100 * a1, P.ageR, BR.o' * HR.C(:, HR.n), itR, BR.o' * HR.r, BR.o' * HR.w, BR.o' * HR.new);
hyp = struct('name', {'seawater only', 'truth (mixed)', 'relic dominated'}, 'Q', {QM, P.Q, P.QR}, 'amp', {0, P.amp, a1}, ...
             'age', {0, P.age, P.ageR}, 'G', {BM.o' * HM.C(:, HM.n), Gs, BR.o' * HR.C(:, HR.n)}, ...
             'relic', {0, truth.relic, BR.o' * HR.r}, 'wedge', {BM.o' * HM.w, truth.wedge, BR.o' * HR.w}, ...
             'new', {BM.o' * HM.new, truth.new, BR.o' * HR.new});

% ---------------------------------------------------------------- markers (Theorem 1 of Paper I)
Bs = {BM, B, BR}; Hs = {HM, H, HR};
mk = struct('name', {'conservative', 'retarded', 'loss', 'isotope'});
MK = cell(3, 4);
for h = 1:3
    Bh = Bs{h}; Hh = Hs{h}; Rf = P.Rf(1) * ones(N, 1); Rf(Bh.low) = P.Rf(2);
    lam = zeros(N, 1); lam(Bh.low) = log(2) / (P.halfLoss * 365.25);
    par = {struct(), struct('R', Rf), struct('lam', lam), struct('eps', P.eps37)};
    for m = 1:4
        M = rg_marker(Bh, Hh, par{m}, Bh.o);
        stp = M.step; nA = Hh.nAge;
        MK{h, m} = struct('direct', M.direct, 'adjoint', M.adjoint, 'terms', M.terms, 'rel', M.direct / M.sample, ...
            'minAdj', M.minAdj, 'dmin', M.dmin, 'dmax', M.dmax, 'ageing', sum(sum(stp(1:nA, :))), 'pumping', sum(sum(stp(nA + 1:end, :))), ...
            'err', abs(M.direct - M.adjoint) / max(abs(M.direct), 1e-300), 'd', M.d, 'cum', cumsum(sum(stp, 2)));
        say(lg, '%-16s %-12s: deviation at the sample %+.6e (march) %+.6e (identity), relative to chloride %+.4f; ageing part %+.3e, pumping part %+.3e; smallest adjoint weight %.1e; deviation over the cells %.2e..%.2e\n', ...
            hyp(h).name, mk(m).name, M.direct, M.adjoint, M.direct / M.sample, MK{h, m}.ageing, MK{h, m}.pumping, M.minAdj, M.dmin, M.dmax);
    end
    % monotone histories (Corollary 2 of Paper I): increments of chloride
    dC = diff([Hh.c0, Hh.C], 1, 2);
    hyp(h).incMin = min(dC(:)); hyp(h).incMax = max(dC(:));
    say(lg, '%-16s: increments of chloride per step between %.2e and %.2e\n', hyp(h).name, hyp(h).incMin, hyp(h).incMax);
end
% pure freshening: the relic of the truth flushed by the natural flow only (no pumping)
HF = rg_history(B, e0, P.age, 0, P.dty); Rf = P.Rf(1) * ones(N, 1); Rf(B.low) = P.Rf(2);
MF = rg_marker(B, HF, struct('R', Rf), o); dCF = diff([HF.c0, HF.C], 1, 2);
fresh = struct('incMax', max(dCF(:)), 'dmin', MF.dmin, 'dmax', MF.dmax, 'rel', MF.direct / MF.sample);
say(lg, 'freshening only (relic flushed, no pumping): largest increment of chloride %.2e; retarded marker deviation over the cells %.2e..%.2e; at the wells %+.4f of chloride\n', ...
    fresh.incMax, MF.dmin, MF.dmax, fresh.rel);

% ---------------------------------------------------------------- variable-density check of the frozen-flow theory
R0 = rg_pumped(B, cn, [nS B.nF], cn);
Fy = rg_frozen(s, op, cn, 0, P.dty); Gw = rg_aged(Fy, R0.W, [0 P.age]);
vd = struct('amp', num2cell(P.amps));
for k = 1:numel(P.amps)
    ek = zeros(N, 1); ek(B.low) = P.amps(k) * (1 - cn(B.low));
    Hk = rg_history(B, ek, P.age, nS, P.dty);
    vd(k).G = o' * Hk.C(:, Hk.n); vd(k).relic = o' * Hk.r; vd(k).modern = o' * (Hk.w + Hk.new);
    vd(k).relicLin = Gw(:, 1, 2)' * ek; vd(k).modernLin = o' * R0.C(:, nS);
    vd(k).errRelic = vd(k).relicLin / vd(k).relic - 1; vd(k).errModern = vd(k).modernLin / vd(k).modern - 1;
    vd(k).share = vd(k).relic / vd(k).G; vd(k).shareLin = vd(k).relicLin / (vd(k).relicLin + vd(k).modernLin);
    say(lg, 'relic strength %.2f: coupled model: relic %.6f, modern %.6f, share %.4f; frozen natural and pumped flows: relic %.6f (%+.1f %%), modern %.6f (%+.1f %%), share %.4f\n', ...
        P.amps(k), vd(k).relic, vd(k).modern, vd(k).share, vd(k).relicLin, 100 * vd(k).errRelic, vd(k).modernLin, 100 * vd(k).errModern, vd(k).shareLin);
end
structure = St; markers = MK; mkNames = {mk.name}; %#ok<NASGU>
cfg = B.cfg; xs = B.xs; zs = B.zs; low = B.low; yr = B.yr; dC1 = H.dt; nAge = H.nAge; %#ok<NASGU>
Ctruth = H.C(:, H.n); rtruth = H.r; wtruth = H.w; newtruth = H.new; W0 = R0.W; C0s = R0.C(:, [nS B.nF]); %#ok<NASGU>
save('-v7', fullfile(out, 'rg_truth.mat'), 'P', 'structure', 'truth', 'hyp', 'markers', 'mkNames', 'fresh', 'vd', 'cfg', 'xs', 'zs', ...
     'low', 'yr', 'nAge', 'Ctruth', 'rtruth', 'wtruth', 'newtruth', 'W0', 'C0s', 'cn', 'e0', 'QM', 'a1');
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function g = sampleNoRelic(Q, nS)
B = rg_base(Q); C = vdt_march(B.s, B.op, B.cn, B.dts(1:nS), B.Qws(1:nS)); g = B.o' * C(:, nS);
end

function g = sampleRelic(B, e0, years, nS, dty)
c = rg_age_nl(B, e0, years, dty); C = vdt_march(B.s, B.op, c, B.dts(1:nS), B.Qws(1:nS)); g = B.o' * C(:, nS);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
