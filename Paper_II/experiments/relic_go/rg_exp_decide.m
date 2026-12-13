function rg_exp_decide()
%RG_EXP_DECIDE Synthetic test of the statements on layers of low permeability and on decisions.
%   (1) Residual signature of Proposition 3(d) of Paper II: the chlorine isotope ratio of the chloride that remains in a layer
%       against its largest remaining concentration, on a fine one-dimensional grid; and the arithmetic of one
%       published profile (largest remaining concentration and isotope ratio from the abstract of the study).
%   (2) Corollary 2 of Paper II: the rise of the relic concentration between two sections of a receiving layer, with the
%       exact fluxes of the label through the sections, for a relic in the layer only and for a section filled
%       with relic; the count from the emplacement and the count from the maximum of the rise.
%   (3) Theorem 3 of Paper II on the layer: the pore water of the layer certified against the history of its border.
%   (4) Theorem 4 of Paper I: sharp bounds of the shares of several origins from markers with interval signatures (linear
%       programmes against random truths; the closed form of two groups; panels that decide), and the sample of
%       the truth with the signatures of its own labels.
%   Writes out/rg_decide.mat and out/log_decide.txt. Needs out/rg_truth.mat.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_decide.txt'), 'w'); T0 = tic;
if exist('OCTAVE_VERSION', 'builtin'), rand('seed', P.seed); else, rng(P.seed); end %#ok<RAND>

% ---------------------------------------------------------------- (1) residual signature
b = 16; De = 0.25e-4; phic = 0.25; n = 320; h = b / n; ep = P.eps37;
K1 = spdiags(ones(n, 1) * [-1 2 -1], -1:1, n, n); K1(1, 1) = 3; K1(n, n) = 3; K1 = K1 * De / h^2;
tau = b^2 * phic / (pi^2 * De); dt = 20; tq = [0.25 0.5 1 2 3 3.7 5 6]; kq = round(tq * tau / dt);
I = speye(n); [L1, U1, P1] = lu(phic / dt * I + K1); [L2, U2, P2] = lu(phic / dt * I + (1 - ep) * K1);
c = ones(n, 1); ci = c; res = struct('t', tq, 'Cmax', [], 'dCentre', [], 'dAll', [], 'dOut', [], 'closed', [], 'first', []);
ks = 5:5:kq(end); res.ts = ks * dt / tau; res.CmaxS = zeros(1, numel(ks)); res.dCentreS = res.CmaxS; res.dOutS = res.CmaxS;   % dense series, for the figure
for k = 1:kq(end)
    c = U1 \ (L1 \ (P1 * (phic / dt * c))); ci = U2 \ (L2 \ (P2 * (phic / dt * ci)));
    if mod(k, 5) == 0
        [cm, im] = max(c); res.CmaxS(k / 5) = cm; res.dCentreS(k / 5) = 1000 * (ci(im) / cm - 1); res.dOutS(k / 5) = 1000 * ((1 - ep) * ci(1) / c(1) - 1);
    end
    j = find(kq == k);
    if ~isempty(j)
        [cm, im] = max(c);
        res.Cmax(j) = cm; res.dCentre(j) = 1000 * (ci(im) / cm - 1); res.dAll(j) = 1000 * (sum(ci) / sum(c) - 1);
        res.dOut(j) = 1000 * ((1 - ep) * ci(1) / c(1) - 1);
        res.closed(j) = 1000 * ((4 / (pi * cm))^ep - 1); res.first(j) = (4 / pi) * exp(-k * dt / tau);
    end
end
say(lg, 'layer of %g m, time constant %.0f y, eps %.4f; at t/tau = %s:\n', b, tau / 365.25, ep, mat2str(tq));
say(lg, '   largest remaining concentration %s (first mode %s)\n', mat2str(res.Cmax, 4), mat2str(res.first, 4));
say(lg, '   delta of the remaining chloride (per mil): at the centre %s; whole layer %s; closed form from the largest concentration %s\n', ...
    mat2str(res.dCentre, 4), mat2str(res.dAll, 4), mat2str(res.closed, 4));
say(lg, '   delta of the chloride being released (per mil) %s\n', mat2str(res.dOut, 4));
late = tq >= 2; res.errLate = max(abs(res.dCentre(late) - res.closed(late)));
say(lg, '   largest difference between the closed form and the centre for t >= 2 tau: %.2e per mil\n', res.errLate);
% one published profile: largest remaining chloride 0.6 +/- 0.1 g/L of 19 g/L, delta between +6 and +8 per mil
pub.C0 = 19; pub.Cmax = [0.5 0.6 0.7]; pub.alpha = [1.0012 1.0017 1.0020 1.0023 1.0027]; pub.obs = [6 8];
pub.eps = 1 - 1 ./ pub.alpha; pub.x = log(4 * pub.C0 ./ (pi * pub.Cmax));       % t / tau
pub.delta = 1000 * (exp(pub.eps' * pub.x) - 1);                                % rows: alpha; columns: Cmax
pub.epsObs = log(1 + pub.obs / 1000) / pub.x(2); pub.alphaObs = 1 ./ (1 - pub.epsObs);
pub.epsObsAll = [log(1 + pub.obs(1) / 1000) / pub.x(1), log(1 + pub.obs(2) / 1000) / pub.x(3)]; pub.alphaObsAll = 1 ./ (1 - pub.epsObsAll);
say(lg, 'published profile: t/tau = %s for the largest remaining concentrations %s g/L of %g g/L\n', mat2str(pub.x, 4), mat2str(pub.Cmax), pub.C0);
for a = 1:numel(pub.alpha), say(lg, '   ratio of the diffusion coefficients %.4f: delta of the remaining chloride %s per mil\n', pub.alpha(a), mat2str(pub.delta(a, :), 3)); end
say(lg, '   observed %g to %g per mil: ratio between %.4f and %.4f at 0.6 g/L (%.4f to %.4f over 0.5 to 0.7 g/L)\n', pub.obs, pub.alphaObs, pub.alphaObsAll);

% ---------------------------------------------------------------- (2) and (3) the section with the layer
[B, Fy, opt, inL] = rg_aqsection(P); s = B.s; op = B.op; N = op.N; cn = B.cn;
qx = Fy.q(1:op.nfx); fa = zeros(N, 1); for f = 1:op.nfx, fa(s.b(f)) = -qx(f) * op.Ax(f); end
xa = 3550; xb = 2550; dX = xa - xb;                              % upstream and downstream sections of the upper layer
ca_ = find(abs(B.xs - xa) < 1 & B.zs < opt.low(3)); cb_ = find(abs(B.xs - xb) < 1 & B.zs < opt.low(3));
Qa = sum(fa(ca_)); Qb = sum(fa(cb_)); oa = zeros(N, 1); oa(ca_) = fa(ca_) / Qa; ob = zeros(N, 1); ob(cb_) = fa(cb_) / Qb;
ebq = (1 - cn) .* B.low; C0 = max(ebq); bL = opt.low(4) - opt.low(3); nY = 3000;
% the stretch between the two planes, and the row weights that give the fluxes of a label through the planes
% (advection and dispersion), the net release of the face of the layer, and the store of the stretch
upL = B.zs < opt.low(3); Om = upL & B.xs > xb - 1 & B.xs < xa - 1; gUp = upL & B.xs > xa - 1; gDn = upL & B.xs < xb - 1;
Tt = Fy.T'; wOm = Tt * double(Om); netOut = @(G) wOm .* G - (Tt * double(G)) .* Om;      % net flux from the stretch into the set G
wA = -netOut(gUp); wB = netOut(gDn); wC = -netOut(inL); wAll = netOut(~Om); so = op.store .* Om; PV = sum(so);
two.closure = full(max(abs(wAll - (wB - wA - wC)))) / full(max(abs(wAll)));                 % no other neighbour of the stretch
rf = 1 - cn; FA = zeros(2, nY); FB = FA; RL = FA; ST = FA; S0 = [so' * ebq, so' * rf];
Apat = spones(Fy.A); idx = find(~inL); bd = idx(any(Apat(inL, ~inL), 1))';
[La, Ua, Pa, Qm] = lu(Fy.A); sol = @(x) Qm * (Ua \ (La \ (Pa * x)));
[~, kc] = min((B.xs - 3250).^2 + 100 * (B.zs - 40).^2 + 1e12 * (~inL)); core = find(inL & abs(B.xs - B.xs(kc)) < 1);
r = ebq; c = cn + ebq; z = cn .* (~inL); z2 = []; k0 = 500;
caT = zeros(1, nY); cbT = caT; cmaxB = 0; zmaxB = 0; cmaxB2 = 0; zmaxB2 = 0; viol = -Inf; viol2 = -Inf;
agesI = [100 300 1000 2000 3000]; isl = struct('age', num2cell(agesI));
for m = 1:nY
    r = sol(Fy.S .* r); c = sol(Fy.S .* c + Fy.b); z = sol(Fy.S .* z + Fy.b); rf = sol(Fy.S .* rf);
    caT(m) = oa' * r; cbT(m) = ob' * r;
    FA(:, m) = [wA' * r; wA' * rf]; FB(:, m) = [wB' * r; wB' * rf]; RL(:, m) = [wC' * r; wC' * rf]; ST(:, m) = [so' * r; so' * rf];
    cmaxB = max(cmaxB, max(c(bd))); zmaxB = max(zmaxB, max(z(bd))); viol = max(viol, max(z(inL)) - zmaxB);
    if m == k0, z2 = c .* (~inL); end
    if m > k0
        z2 = sol(Fy.S .* z2 + Fy.b); cmaxB2 = max(cmaxB2, max(c(bd))); zmaxB2 = max(zmaxB2, max(z2(bd)));
        viol2 = max(viol2, max(z2(inL)) - zmaxB2);
    end
    j = find(agesI == m);
    if ~isempty(j)
        isl(j).point = c(kc); isl(j).pointOld = c(kc) - z(kc); isl(j).core = mean(c(core)); isl(j).coreOld = mean(c(core) - z(core));
        isl(j).border = cmaxB; isl(j).borderZ = zmaxB; isl(j).certPoint = c(kc) - cmaxB; isl(j).certCore = mean(c(core)) - cmaxB;
        isl(j).border2 = cmaxB2; isl(j).certPoint2 = c(kc) - cmaxB2; isl(j).certCore2 = mean(c(core)) - cmaxB2;
        if m > k0, isl(j).pointOld2 = c(kc) - z2(kc); isl(j).coreOld2 = mean(c(core) - z2(core)); else, isl(j).pointOld2 = NaN; isl(j).coreOld2 = NaN; end
    end
end
Sy = rg_slab((1:nY) * 365.25, bL, s.phi * s.Dm, s.phi); yr = 365.25;
tab = PV / Qb / yr;                                               % transit time between the sections (y)
two.Q = Qb; two.Qa = Qa; two.tab = tab; two.PV = PV; two.dX = dX; two.ages = [50 100 300 1000 2000 3000];
two.advDiff = max(abs([Qa * caT - FA(1, :), Qb * cbT - FB(1, :)])) / max(FB(1, :));   % dispersive part of the fluxes
names2 = {'relic in the layer only', 'section filled with relic'}; C0s = [C0, 1];
for j = 1:2
    t = struct('name', names2{j}, 'C0', C0s(j), 'S0', S0(j));
    t.ca = FA(j, :) / Qa; t.cb = FB(j, :) / Qb; t.rise = t.cb - t.ca; gain = FB(j, :) - FA(j, :);   % flux concentrations
    t.mass0 = cumsum(gain) * yr ./ (dX * C0s(j) * Sy.cumHalf + S0(j));     % bound of Corollary 2 of Paper II, counted from the emplacement
    [t.worst0, t.worst0Age] = max(t.mass0);
    t.balance = max(abs(diff([S0(j), ST(j, :)]) - yr * (FA(j, :) - FB(j, :) + RL(j, :)))) / max(ST(j, :));
    [t.riseMax, t1] = max(t.rise); t.t1 = t1; t.c1 = ST(j, t1) / PV; kk = t1 + 1:nY; T = kk - t1; t.T = T;
    t.nInc = nnz(diff(t.rise(t1:nY)) > 1e-13 * t.riseMax);
    t.mass1 = cumsum(gain(kk)) * yr ./ (dX * C0s(j) * Sy.cumHalf(T) + ST(j, t1));     % the same bound, counted from the maximum of the rise
    t.worst1 = max(t.mass1);
    t.rel1 = cumsum(RL(j, kk)) * yr ./ (dX * C0s(j) * Sy.cumHalf(T)); t.relWorst = max(t.rel1);   % net release of the face over its bound
    rs = max(t.rise(kk), realmin);
    t.lim = (2 * C0s(j) * Sy.Jhalf(T) * dX + ST(j, t1) ./ (T * yr)) ./ rs / Qb;       % largest flow that Corollary 2 of Paper II allows, over the true flow
    t.limFace = 2 * C0s(j) * Sy.Jhalf(T) * dX ./ rs / Qb;                             % the release term of that flow limit alone
    [t.limMin, i] = min(t.lim); t.limMinT = T(i); [t.faceMin, i] = min(t.limFace); t.faceMinT = T(i);
    below = find(t.limFace < 1); if isempty(below), t.faceBelow = [NaN NaN]; else, t.faceBelow = [T(below(1)), T(below(end))]; end
    if j == 1, run = t; else, run(2) = t; end
    say(lg, 'two sections of the upper layer, %s: store of the stretch at the emplacement %.4g of its pore volume; balance of the stretch closed to %.1e\n', t.name, S0(j) / PV, t.balance);
    say(lg, '   ages %s y: upstream %s, downstream %s\n', mat2str(two.ages), mat2str(t.ca(two.ages), 4), mat2str(t.cb(two.ages), 4));
    say(lg, '   counted from the emplacement: relic gained over the bound n_f dx N_half + store: largest %.4f (at %d y); at these ages %s\n', t.worst0, t.worst0Age, mat2str(t.mass0(two.ages), 4));
    say(lg, '   the rise has its maximum %.4g at %d y (store of the stretch then %.4g of its pore volume) and increases %d times afterwards\n', t.riseMax, t1, t.c1, t.nInc);
    say(lg, '   counted from that maximum: relic gained over the bound: largest %.4f; net release of the face over n_f dx N_half: largest %.4f\n', t.worst1, t.relWorst);
    say(lg, '   flow limit of the solved form over the true flow: smallest %.4f (%d y after the maximum); release term alone: smallest %.4f (%d y after), below one from %g to %g y after\n', ...
        t.limMin, t.limMinT, t.faceMin, t.faceMinT, t.faceBelow);
    iT = [50 100 300 1000 2000]; iT = iT(iT <= numel(T));
    say(lg, '   %s y after the maximum: flow limit over the true flow %s; release term alone %s\n', mat2str(iT), mat2str(t.lim(iT), 4), mat2str(t.limFace(iT), 4));
end
two.run = run;
say(lg, 'two sections, %d m apart: flow %.4f (upstream %.4f) m2/d, pore volume %.0f m2, transit time %.1f y; sea source inside the layer %.1e; other neighbours of the stretch %.1e; dispersive part of the fluxes %.1e\n', ...
    dX, Qb, Qa, PV, tab, max(abs(Fy.b(inL))), two.closure, two.advDiff);
say(lg, 'island certificate on the layer (%d cells, %d border cells): largest violation of the inequality %.1e (start at the emplacement), %.1e (start %d y later)\n', nnz(inL), numel(bd), viol, viol2, k0);
for j = 1:numel(agesI)
    say(lg, '   age %4d y: pore water at the centre %.4f (old part %.4f), core mean %.4f (old part %.4f); largest chloride on the border since the emplacement %.4f: certified %.4f and %.4f; since %d y: border %.4f, certified %.4f and %.4f (old parts %.4f, %.4f)\n', ...
        agesI(j), isl(j).point, isl(j).pointOld, isl(j).core, isl(j).coreOld, isl(j).border, isl(j).certPoint, isl(j).certCore, k0, isl(j).border2, isl(j).certPoint2, isl(j).certCore2, isl(j).pointOld2, isl(j).coreOld2);
end

% ---------------------------------------------------------------- (4) Theorem 4 of Paper I
% (a) random truths against the linear programmes
nT = 2000; mc.n = nT; mc.out = 0; mc.margin = Inf; mc.resid = 0; mc.empty = 0; mc.width = zeros(1, nT);
for t = 1:nT
    J = 2 + floor(4 * rand); K = 1 + floor(4 * rand);
    Am = rand(K, J); Ap = Am + 0.3 * rand(K, J); a = Am + rand(K, J) .* (Ap - Am);
    rho = -log(rand(J, 1)); rho = rho / sum(rho); sig = 0.05 * rand(K, 1); y = a * rho + (2 * rand(K, 1) - 1) .* sig;
    w = double(rand(J, 1) < 0.5); if all(w == w(1)), w(1) = 1 - w(1); end
    [lo, hi, ok] = rg_lp(w, Am, Ap, y, sig);
    if ~ok, mc.empty = mc.empty + 1; continue; end
    v = w' * rho; mc.out = mc.out + (v < lo - 1e-9 || v > hi + 1e-9); mc.margin = min(mc.margin, min(v - lo, hi - v)); mc.width(t) = hi - lo;
end
say(lg, 'decision theorem, %d random truths (2 to 5 origins, 1 to 4 markers): empty sets %d; truths outside the bounds %d; smallest margin %.1e; median width of the interval of a group share %.3f\n', ...
    nT, mc.empty, mc.out, mc.margin, median(mc.width));
% (b) two groups, one marker: closed form against the linear programme, and the detection threshold
nG = 2000; grp.n = nG; grp.err = 0; grp.missAbove = 0; grp.nAbove = 0; grp.zeroBelow = 0; grp.nBelow = 0;
for t = 1:nG
    ja = 1 + floor(3 * rand); jb = 1 + floor(3 * rand); J = ja + jb;
    Am = [0.3 * rand(1, ja), 0.6 + 0.3 * rand(1, jb)]; Ap = Am + 0.1 * rand(1, J);          % the two groups are separated
    al = [min(Am(1:ja)), max(Ap(1:ja))]; be = [min(Am(ja + 1:end)), max(Ap(ja + 1:end))];
    sig = 0.03 * rand; rho = -log(rand(J, 1)); rho = rho / sum(rho);
    if rand < 0.5, rho(ja + 1:end) = rho(ja + 1:end) * 0.2 * rand; rho = rho / sum(rho); end
    a = Am + rand(1, J) .* (Ap - Am); y = a * rho + (2 * rand - 1) * sig; w = [zeros(ja, 1); ones(jb, 1)];
    [lo, hi, ok] = rg_lp(w, Am, Ap, y, sig); if ~ok, continue; end
    loC = min(max((y - sig - al(2)) / (be(2) - al(2)), 0), 1); hiC = max(min((y + sig - al(1)) / (be(1) - al(1)), 1), 0);
    grp.err = max(grp.err, max(abs(lo - loC), abs(hi - hiC)));
    thr = (2 * sig + al(2) - al(1)) / (be(1) - al(1)); rb = sum(rho(ja + 1:end));
    if rb > thr, grp.nAbove = grp.nAbove + 1; grp.missAbove = grp.missAbove + (lo <= 0); else, grp.nBelow = grp.nBelow + 1; grp.zeroBelow = grp.zeroBelow + (lo <= 0); end
end
say(lg, 'two groups, one marker (%d cases): largest difference between the closed form and the linear programme %.1e; shares above the threshold %d, of which not detected %d; shares below it %d, of which not detected %d\n', ...
    nG, grp.err, grp.nAbove, grp.missAbove, grp.nBelow, grp.zeroBelow);
% (c) panels that decide among pure origins: enumeration, the greedy rule, and a direct test
nP = 300; pan.n = nP; pan.agree = 0; pan.greedySame = 0; pan.none = 0; pan.size = zeros(1, nP); pan.adv = 0; pan.advTot = 0; pan.rnd = 0; pan.rndTot = 0;
for t = 1:nP
    J = 3 + floor(4 * rand); K = 3 + floor(6 * rand);
    Am = rand(K, J); Ap = Am + 0.25 * rand(K, J); sig = 0.04 * rand(K, 1);
    prs = nchoosek(1:J, 2); nPr = size(prs, 1); sep = false(K, nPr);
    for q = 1:nPr
        i = prs(q, 1); j = prs(q, 2);
        sep(:, q) = max(Am(:, i) - Ap(:, j), Am(:, j) - Ap(:, i)) > 2 * sig;       % the two intervals are more than two errors apart
    end
    if ~all(any(sep, 1)), pan.none = pan.none + 1; pan.size(t) = NaN; continue; end
    bestN = Inf; bestS = [];
    for msk = 1:2^K - 1
        S = bitget(msk, 1:K) > 0;
        if nnz(S) < bestN && all(any(sep(S, :), 1)), bestN = nnz(S); bestS = S; end
    end
    S = false(1, K); left = true(1, nPr);                                          % greedy: the marker that separates most of the remaining pairs
    while any(left), [~, k] = max(sum(sep(:, left), 2)); S(k) = true; left = left & ~sep(k, :); end
    pan.size(t) = bestN; pan.greedySame = pan.greedySame + (nnz(S) == bestN);
    % direct test of the best panel: readings of a pure origin never admit another one
    okPanel = true;
    for tr = 1:40
        j = ceil(J * rand); a = Am(:, j) + rand(K, 1) .* (Ap(:, j) - Am(:, j)); y = a + (2 * rand(K, 1) - 1) .* sig;
        for i = setdiff(1:J, j)
            adm = all(Am(bestS, i) - sig(bestS) <= y(bestS) & y(bestS) <= Ap(bestS, i) + sig(bestS));
            pan.rndTot = pan.rndTot + 1; pan.rnd = pan.rnd + adm; okPanel = okPanel && ~adm;
        end
    end
    pan.agree = pan.agree + okPanel;
    % and a panel one marker short admits two origins for some reading
    for k = find(bestS)
        S2 = bestS; S2(k) = false; q = find(~any(sep(S2, :), 1), 1); if isempty(q), continue; end
        i = prs(q, 1); j = prs(q, 2); y = zeros(K, 1);
        for kk = find(S2)                                                           % a reading that both origins admit
            lo2 = max(Am(kk, i), Am(kk, j)); hi2 = min(Ap(kk, i), Ap(kk, j));
            if lo2 <= hi2, y(kk) = (lo2 + hi2) / 2; else, y(kk) = (lo2 + hi2) / 2; end
        end
        both = all(Am(S2, i) - sig(S2) <= y(S2) & y(S2) <= Ap(S2, i) + sig(S2)) && all(Am(S2, j) - sig(S2) <= y(S2) & y(S2) <= Ap(S2, j) + sig(S2));
        pan.advTot = pan.advTot + 1; pan.adv = pan.adv + both;
    end
end
say(lg, 'panels (%d random tables of 3 to 6 origins and 3 to 8 markers): no panel decides in %d; smallest panels of %s markers (counts %s); the greedy rule finds the smallest size in %d of %d\n', ...
    nP, pan.none, mat2str(unique(pan.size(~isnan(pan.size)))), mat2str(histc(pan.size(~isnan(pan.size)), unique(pan.size(~isnan(pan.size))))), pan.greedySame, nP - pan.none);
say(lg, '   direct test: a wrong origin admitted by the smallest panel in %d of %d readings; a panel one marker short admits two origins in %d of %d constructed readings\n', pan.rnd, pan.rndTot, pan.adv, pan.advTot);

% (d) the sample of the truth: every marker is linear in the shares, with the signatures of the labels
Bt = rg_base(P.Q); T = load(fullfile(out, 'rg_truth.mat'), 'e0', 'truth');
H = rg_history(Bt, T.e0, P.age, Bt.nS, P.dty); o = Bt.o; G = o' * H.C(:, H.n);
lamv = zeros(Bt.op.N, 1); lamv(Bt.low) = log(2) / (P.halfLoss * 365.25); Rv = P.Rf(1) * ones(Bt.op.N, 1); Rv(Bt.low) = P.Rf(2);
mk = struct('name', {'retarded', 'loss', 'isotope'}, 'R', {Rv, 1, 1}, 'lam', {0, lamv, 0}, 'eps', {0, 0, P.eps37});
sgn = struct('name', {mk.name});
for m = 1:numel(mk)
    [dR, dM, GR, GM] = splitMarker(Bt, H, mk(m), o, T.e0);
    Mk = rg_marker(Bt, H, mk(m), o);
    sgn(m).aR = dR / GR; sgn(m).aM = dM / GM; sgn(m).y = Mk.direct / G; sgn(m).rhoR = GR / G; sgn(m).gap = abs(Mk.direct - dR - dM);
    sgn(m).meter = (sgn(m).y - sgn(m).aM) / (sgn(m).aR - sgn(m).aM);
    say(lg, 'truth, %-9s: deviation per unit chloride %+.6f = %.4f x %+.6f (relic) + %.4f x %+.6f (modern); split to %.1e; share from the two signatures %.4f\n', ...
        mk(m).name, sgn(m).y, GR / G, sgn(m).aR, GM / G, sgn(m).aM, sgn(m).gap, sgn(m).meter);
end
% signatures known to a quarter of their value, readings to 2 % of the reading (and 0.002 per mil for the isotope)
wid = 0.25; Am = zeros(3, 2); Ap = Am; y = zeros(3, 1); sig = y;
for m = 1:3
    v = [sgn(m).aM, sgn(m).aR]; Am(m, :) = v - wid * abs(v); Ap(m, :) = v + wid * abs(v); y(m) = sgn(m).y; sig(m) = 0.02 * abs(y(m));
end
sets = {1, 2, 3, [1 2], [1 2 3]}; dec = struct('panel', sets);
for q = 1:numel(sets)
    S = sets{q}; [lo, hi, ok] = rg_lp([0; 1], Am(S, :), Ap(S, :), y(S), sig(S)); dec(q).lo = lo; dec(q).hi = hi; dec(q).ok = ok;
    say(lg, '   panel %-18s: relic share between %.4f and %.4f (truth %.4f)\n', strjoin({mk(S).name}, ' + '), lo, hi, sgn(1).rhoR);
end
save('-v7', fullfile(out, 'rg_decide.mat'), 'P', 'res', 'pub', 'two', 'isl', 'viol', 'viol2', 'k0', 'mc', 'grp', 'pan', 'sgn', 'dec', 'wid', 'dX', 'C0', 'bL');
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function [dR, dM, GR, GM] = splitMarker(B, H, mk, o, e0)
%SPLITMARKER The deviation of a marker carried by the relic label and by the modern label along one history.
s = B.s; op = B.op; N = op.N; n = H.n; store = op.store;
Rf = getf(mk, 'R', 1) .* ones(N, 1); lam = getf(mk, 'lam', 0) .* ones(N, 1); ep = getf(mk, 'eps', 0);
r = e0; m = H.c0 - e0; ur = r; um = m;
for k = 1:n
    Au = H.A{k} + spdiags((Rf - 1) .* H.St(:, k) + lam .* store, 0, N, N); bu = H.b(:, k);
    if ep ~= 0, [KD, bD] = rg_moldiff(s, op, H.q(:, k)); Au = Au - ep * KD; bu = bu - ep * bD; end
    ur = Au \ (Rf .* H.St(:, k) .* ur); um = Au \ (Rf .* H.St(:, k) .* um + bu);
    r = H.A{k} \ (H.St(:, k) .* r); m = H.A{k} \ (H.St(:, k) .* m + H.b(:, k));
end
GR = o' * r; GM = o' * m; dR = o' * (ur - r); dM = o' * (um - m);
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
