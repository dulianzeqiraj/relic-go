function rg_collect()
%RG_COLLECT Gathers every number of Paper II from the result files of the experiments.
%   Synthetic test: reads out/rg_truth.mat, rg_survival.mat, rg_aquitard.mat, rg_robust.mat, rg_decide.mat and
%   rg_tail.mat and writes res/relic_go.json. Field site: reads out/rg_fk_<member>.mat and the hydrochemistry of the
%   chloride study, adds the closed-form numbers of the low-permeability layers (Proposition 3) and writes
%   res_fk/relic_go_fk.json; this part is skipped when the field runs are absent. Nothing is computed twice: the
%   paper reads these two files only.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par(); R = struct();
big = 1e99;                                               % stands for "never" (the natural wedge alone suffices)
R.par = P;

% ---------------------------------------------------------------- synthetic test: structure, truth, markers
T = load(fullfile(out, 'rg_truth.mat'));
R.cfg = rmfield(T.cfg, {'lowCells', 'wellCells'});
R.N = numel(T.xs);
R.structure = T.structure; R.truth = T.truth; R.hyp = T.hyp; R.mkNames = T.mkNames;
for k = 1:numel(R.structure), R.structure(k).logMinM = log10(R.structure(k).minM); end   % jsonencode writes numbers below about 1e-17 as zero: keep their logarithms
mk = struct('hyp', {}, 'marker', {}, 'direct', {}, 'adjoint', {}, 'rel', {}, 'ageing', {}, 'pumping', {}, 'err', {}, 'minAdj', {}, 'dmin', {}, 'dmax', {});
for h = 1:size(T.markers, 1)
    for j = 1:size(T.markers, 2)
        m = T.markers{h, j};
        mk(end + 1) = struct('hyp', T.hyp(h).name, 'marker', T.mkNames{j}, 'direct', m.direct, 'adjoint', m.adjoint, 'rel', m.rel, 'ageing', m.ageing, ...
                             'pumping', m.pumping, 'err', m.err, 'minAdj', m.minAdj, 'dmin', m.dmin, 'dmax', m.dmax); %#ok<AGROW>
    end
end
R.markers = mk; R.logMinAdj = log10(min(cellfun(@(m) m.minAdj, T.markers(:)))); R.fresh = T.fresh; R.vd = T.vd; R.Qseawater = T.QM; R.ampRelic = T.a1;

% ---------------------------------------------------------------- survival
S = load(fullfile(out, 'rg_survival.mat')); ix = [1 51 101 201 301 401 501 601 801 1001];
R.surv.efold = S.E.efold; R.surv.theta = S.theta; R.surv.efolds = (1 ./ real(S.nus(:)') / 365.25); R.surv.gapRatio = abs(S.th(2)) / S.th(1);
R.surv.phiMinMax = min(S.phi) / max(S.phi); R.surv.psiMinMax = min(S.psi) / max(S.psi);
R.surv.phiSlow = sum(S.phi(S.low > 0)) / sum(S.phi);
R.surv.ages = S.ages(ix); R.surv.names = S.names; R.surv.classes = S.cls;
R.surv.cap = S.cap(ix, :, :); R.surv.asyOverCap = S.asy(ix, :, :) ./ S.cap(ix, :, :);
R.surv.gamma = S.gam; R.surv.logGamma = log10(S.gam); R.surv.Tstar = S.Tstar; R.surv.GR = S.GR; R.surv.mono = S.mono; R.surv.errGeo = S.errGeo;
R.surv.mS = S.mS; R.surv.mF = S.mF;
% closed-form age bound of Theorem 1(d): psi-weighted envelope, sample functional on the slowest shape
vphi = T.W0(:, 1)' * S.phi; R.surv.vphi = vphi; R.surv.psiE = squeeze(S.asy(1, 2, :))' / vphi;
R.surv.Tclosed = 1 + log(S.gam(1, 2) * R.surv.psiE / S.GR) / log(1 / S.theta);
R.surv.vd = S.vd;
R.forget.ages = S.ages(ix); R.forget.lo = S.lo(ix, :); R.forget.hi = S.hi(ix, :); R.forget.dH = S.dH(ix, :);
R.forget.limFS = S.limFS; R.forget.limNS = S.limNS; R.forget.rate = S.rate; R.forget.birkhoff = S.bk; R.forget.viol = S.viol; R.forget.nR = S.nR; R.forget.nest = S.nest;
R.forget.efoldLength = -1 / log(R.surv.gapRatio);
R.knap = S.kn; R.lp = S.lpv; R.future = S.fut;

% ---------------------------------------------------------------- low-permeability layer
A = load(fullfile(out, 'rg_aquitard.mat'));
R.aq.slab = A.slab; R.aq.ages = A.agesA; R.aq.upper = A.capq; R.aq.lower = A.capw; R.aq.closed = A.closed; R.aq.quasi = A.quasi; R.aq.bound = A.bound;
R.aq.delta = A.dl; R.aq.vd = A.vd; R.aq.Qup = A.Qup; R.aq.Qdn = A.Qdn; R.aq.QA = A.QA; R.aq.L = A.Lup; R.aq.tL = A.tLy; R.aq.tau = A.tauSec;
R.aq.natU = A.natU; R.aq.natD = A.natD; R.aq.natL = A.natL; R.aq.eps = A.ep; R.aq.N = numel(A.xs); R.aq.low = A.opt.low; R.aq.Klow = A.opt.Klow; R.aq.dz = A.opt.dz;
R.aq.avg = A.avgq; R.aq.mass = A.massq; R.aq.avgWorst = A.avgWorst; R.aq.plugWorst = A.plugWorst;   % mass balance of Proposition 3(c)

% ---------------------------------------------------------------- robust cap and island certificate (Theorems 2 and 3)
B5 = load(fullfile(out, 'rg_robust.mat')); ix = [1 51 101 201 301 401 601 1001 1501 2001];
R.rob.Q = B5.Qs; R.rob.theta = B5.th; R.rob.efold = B5.ef; R.rob.thC = B5.thC; R.rob.thR = B5.thR; R.rob.gapC = B5.hiC - B5.loC; R.rob.gapR = B5.hiR - B5.loR;
R.rob.efC = -1 / log(B5.thC); R.rob.efR = -1 / log(B5.thR); R.rob.evC = B5.evC; R.rob.evR = B5.evR; R.rob.shareC = B5.shareC; R.rob.shareR = B5.shareR;
R.rob.itC = B5.itC; R.rob.itR = B5.itR; R.rob.jsrLow = B5.best; R.rob.jsrHigh = min(B5.thC, B5.thR); R.rob.perMax = max([B5.per.rho]); R.rob.nPer = numel(B5.per);
R.rob.ages = B5.agesR(ix); R.rob.back = B5.capBack(ix); R.rob.fwd = B5.capFwd(ix); R.rob.split = B5.capSplit(ix); R.rob.jbest = B5.jbest(ix);
R.rob.single = B5.capQ(ix, :); R.rob.random = B5.capRmax(ix); R.rob.logSingle = log10(max(B5.capQ(ix, :), realmin)); R.rob.logRandom = log10(max(B5.capRmax(ix), realmin));
R.rob.Tsingle = B5.Tst; R.rob.Trob = B5.Trob; R.rob.Tback = B5.Tback; R.rob.Tfwd = B5.Tfwd; R.rob.Trand = B5.Trand; R.rob.GR = B5.GR; R.rob.nR = B5.nR;
R.rob.worstSplit = B5.worstSplit; R.rob.worstBack = B5.worstBack; R.rob.worstFwd = B5.worstFwd; R.rob.worstSingle = B5.worstSingle;
R.rob.monoF = B5.monoF; R.rob.rowMax = B5.rowMax; R.rob.colMax = B5.colMax; R.rob.backMax = max(B5.capBack); R.rob.backArg = B5.agesR(find(B5.capBack == max(B5.capBack), 1));
R.rob.agest = B5.agest; R.rob.isl = B5.isl; R.rob.islBest = max([B5.isl.bestC]); R.rob.islWorst = min([B5.isl.bestC]); R.rob.islViol = max([B5.isl.viol]); R.rob.islSets = B5.isl(1).nSets;

% ---------------------------------------------------------------- layers and certificate (Proposition 3, Corollary 2 and Theorem 3)
D7 = load(fullfile(out, 'rg_decide.mat'));
R.dec.res = D7.res; R.dec.pub = D7.pub; R.dec.bL = D7.bL; R.dec.dX = D7.dX;
tw = rmfield(D7.two, 'run'); ia = round(D7.two.ages);
for j = 1:numel(D7.two.run)                               % the two runs of Corollary 2: relic in the layer only; section filled with relic
    r7 = D7.two.run(j); iT = [50 100 300 1000 2000]; iT = iT(iT <= numel(r7.T));
    q7 = struct('name', r7.name, 'C0', r7.C0, 'store0', r7.S0 / D7.two.PV, 'balance', r7.balance, 'ca', r7.ca(ia), 'cb', r7.cb(ia), 'rise', r7.rise(ia), ...
        'mass0', r7.mass0(ia), 'worst0', r7.worst0, 'worst0Age', r7.worst0Age, 'riseMax', r7.riseMax, 't1', r7.t1, 'c1', r7.c1, 'nInc', r7.nInc, ...
        'worst1', r7.worst1, 'relWorst', r7.relWorst, 'limMin', r7.limMin, 'limMinT', r7.limMinT, 'faceMin', r7.faceMin, 'faceMinT', r7.faceMinT, ...
        'faceBelow', r7.faceBelow, 'after', iT, 'limAt', r7.lim(iT), 'faceAt', r7.limFace(iT));
    if j == 1, tw.run = q7; else, tw.run(j) = q7; end
end
R.dec.two = tw;
R.dec.isl = D7.isl; R.dec.viol = D7.viol; R.dec.viol2 = D7.viol2; R.dec.k0 = D7.k0;

% ---------------------------------------------------------------- salt held against the flow (Proposition 4)
D8 = load(fullfile(out, 'rg_tail.mat')); R.tail = D8.tail; R.tail.logHmin = log10(D8.tail.hRange(1));

fid = fopen(fullfile(here, 'res', 'relic_go.json'), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
fprintf('written res/relic_go.json (%d top-level fields)\n', numel(fieldnames(R)));

% ---------------------------------------------------------------- Fushe-Kuqe
tags = {'p05', 'p50', 'p95'}; ia = [11 26 51 76 101 151 201 301 501];
if ~exist(fullfile(out, 'rg_fk_p50.mat'), 'file'), fprintf('no field runs in out/: res_fk is left as it is\n'); return; end
for t = 1:3
    Z = load(fullfile(out, ['rg_fk_', tags{t}, '.mat']));
    f = struct();
    f.Qin = Z.Qin; f.N = Z.N; f.K = [min(Z.Kcol) max(Z.Kcol)]; f.thick = [min(Z.bot - Z.top) max(Z.bot - Z.top)]; f.ground = Z.ground;
    f.st = Z.st; f.efold = Z.efold; f.theta = Z.theta; f.xk = Z.xk; f.nat = Z.nat; f.L = Z.xe(end) - Z.xe(1);   % length of the section (m)
    f.toe = max(Z.xs(Z.cn >= Z.Gobs)) / 1000; f.max4 = max(Z.cn(Z.xs >= 4000));   % farthest cell with the observed fraction (km); largest natural value from 4 km inland
    Ts = Z.Tstar; Ts(~isfinite(Ts)) = big; f.Tstar = reshape(Ts(1:15), 3, 5); f.TstarLine = Ts(16);
    f.capAges = Z.agesS(ia); f.capLine = Z.capS(ia, 16); f.capMid4 = Z.capS(ia, 5); f.capMid5 = Z.capS(ia, 8);
    f.mAges = Z.mAges; f.later = Z.later; f.need = Z.need([5 8 16]);
    for a = 1:numel(Z.fl)
        Tn = Z.fl(a).Tstar; Tn(~isfinite(Tn)) = big;
        f.flush(a) = struct('name', Z.fl(a).name, 'Tstar', reshape(Tn(1:15), 3, 5), 'TstarLine', Tn(16), 'steps', Z.fl(a).steps, 'years', Z.fl(a).t(end));
    end
    f.pm = rmfield(Z.pm, 'screens'); f.pmBase4 = Z.pm.screens(6, :); f.pmMid4 = Z.pm.screens(5, :);
    R.fk.(tags{t}) = f;
end

% ---------------------------------------------------------------- low-permeability layers at Fushe-Kuqe (closed forms)
G = P.G340; y = 365.25;
cl.phic = P.clayPhi; cl.Dp = P.clayDp; cl.DpSI = P.clayDp / 86400;   % cases: low, central, generous (porosity; pore diffusion coefficient, m2/d and m2/s)
cl.C0 = 1; cl.G = G; cl.ages = P.clayAges;                 % years since the end of the marine conditions
cl.Jhalf = zeros(3, numel(cl.ages));                       % largest release of one face (m/d per unit of seawater)
for i = 1:3, cl.Jhalf(i, :) = cl.C0 * cl.phic(i) * sqrt(cl.Dp(i) ./ (pi * cl.ages * y)); end
cl.Qmax = 2 * 4000 * cl.Jhalf / G;                         % largest flow of a layer that 2 faces over 4 km can bring to G (m2/d)
cl.nfL = [8 16 32];                                        % faces x contact length (km)
cl.loadNeed = zeros(3, numel(cl.ages), 3);                 % faces x contact length needed for the whole inflow (km): member x age x case
cl.Tmax = zeros(3, numel(cl.nfL), 3);                      % largest age (y) for the whole inflow: member x load x case
cl.shareMax = zeros(3, numel(cl.ages), 3);                 % share of the inflow that the sampled layer may carry: member x age x case
cl.coverOnly = zeros(3, numel(cl.ages), 3);                % seawater fraction from the cover alone (one face, 4 km, whole inflow)
cl.transit = zeros(3, numel(cl.ages));                     % least transit time (y) over 4 km per metre of gravel (porosity 0.25): case x age
for i = 1:3
    cl.transit(i, :) = 4000 * 0.25 ./ cl.Qmax(i, :) / y;
    for t = 1:3
        Q = R.fk.(tags{t}).Qin;
        cl.loadNeed(t, :, i) = G * Q ./ cl.Jhalf(i, :) / 1000;
        cl.Tmax(t, :, i) = (cl.phic(i) * cl.C0)^2 * cl.Dp(i) * (1000 * cl.nfL).^2 / (pi * G^2 * Q^2) / y;
        cl.shareMax(t, :, i) = cl.Qmax(i, :) / Q;
        cl.coverOnly(t, :, i) = 4000 * cl.Jhalf(i, :) / Q;
    end
end
cl.b = [5 10 20 35 70];                                    % thickness of a layer drained on both faces (m); 70 = the cover drained on one
cl.tau = zeros(3, numel(cl.b));                            % time constants (y): case x thickness
for i = 1:3, cl.tau(i, :) = cl.b.^2 / (pi^2 * cl.Dp(i)) / y; end
cl.left = zeros(numel(cl.b), numel(cl.ages)); cl.fluxRatio = cl.left;   % central case
for i = 1:numel(cl.b)
    Sl = rg_slab(cl.ages * y, cl.b(i), cl.phic(2) * cl.Dp(2), cl.phic(2));
    cl.left(i, :) = Sl.left; cl.fluxRatio(i, :) = Sl.J ./ Sl.Jhalf;
end
cl.alpha = P.clayAlpha; cl.eps = 1 - 1 ./ cl.alpha; cl.deltaEarly = 1000 * (sqrt(1 - cl.eps) - 1);
% delta 37Cl of the release of a layer against its relative age t/tau (series of Proposition 3), both fractionations
cl.rel = [0.02 0.05 0.1 0.2 0.3 0.5 0.7 0.85 1 1.2 1.5 2 3];
cl.deltaRel = zeros(2, numel(cl.rel)); kk = (0:400)';
for j = 1:2
    for i = 1:numel(cl.rel)
        s35 = sum(exp(-(2 * kk + 1).^2 * cl.rel(i))); s37 = (1 - cl.eps(j)) * sum(exp(-(2 * kk + 1).^2 * (1 - cl.eps(j)) * cl.rel(i)));
        cl.deltaRel(j, i) = 1000 * (s37 / s35 - 1);
    end
end
cl.decline25 = sqrt(cl.ages ./ (cl.ages + 25));
R.clay = cl;

% ---------------------------------------------------------------- hydrochemistry of the chloride study
H = jsondecode(fileread(fullfile(here, 'res_fk', 'hydrochem.json')));
sw = H.seawater_mgL; NaSea = sw.Na / 22.98977; SO4Sea = 2 * sw.SO4 / 96.06; ClSea = sw.Cl / 35.453;
W = H.wells;
for i = 1:numel(W)
    if iscell(W), w = W{i}; else, w = W(i); end
    c = struct(); c.well = w.well; c.f = w.f; c.Cl = w.Cl; c.dNa = w.dNa; c.dCa = w.dCa; c.dMg = w.dMg; c.dSO4 = w.dSO4; c.NaCl = w.NaCl; c.BEX = w.BEX; c.BEXmix = w.BEX_mix;
    c.relNa = w.dNa / max(w.f * NaSea, realmin); c.relSO4 = w.dSO4 / max(w.f * SO4Sea, realmin);
    c.dK = w.dK; c.gainNa = w.gain_Na; c.gainCl = w.gain_Cl; c.gainOther = w.gain_other_max;
    c.relK = w.dK / max(w.f * sw.K / 39.0983, realmin); c.relMg = w.dMg / max(w.f * 2 * sw.Mg / 24.305, realmin);
    if isfield(w, 'ClBr_marine') && ~isempty(w.ClBr_marine), c.ClBrMarine = w.ClBr_marine(:)'; c.ClBrHalite = w.ClBr_halite_min; else, c.ClBrMarine = [NaN NaN]; c.ClBrHalite = NaN; end
    if i == 1, R.chem = c; else, R.chem(i) = c; end
end
R.sea = struct('Cl', sw.Cl, 'Na', sw.Na, 'ClBr', H.seawater_ClBr, 'NaClMolar', NaSea / ClSea);

D = struct('fk', R.fk, 'clay', R.clay, 'chem', R.chem, 'sea', R.sea);   % field results, kept apart from the synthetic ones
if ~exist(fullfile(here, 'res_fk'), 'dir'), mkdir(fullfile(here, 'res_fk')); end
fid = fopen(fullfile(here, 'res_fk', 'relic_go_fk.json'), 'w'); fprintf(fid, '%s', jsonencode(D)); fclose(fid);
fprintf('written res_fk/relic_go_fk.json (%d top-level fields)\n', numel(fieldnames(D)));
end
