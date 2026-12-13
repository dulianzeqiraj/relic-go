function rg_collect()
%RG_COLLECT Gathers every number of Paper I from the result files of the experiments.
%   Synthetic test: reads out/rg_truth.mat, rg_survival.mat, rg_family.mat, rg_exchange.mat and rg_decide.mat and
%   writes res/relic_go.json. Field site: reads out/rg_fk_<member>.mat and the hydrochemistry of the chloride study,
%   adds the closed-form numbers of the low-permeability layers and writes res_fk/relic_go_fk.json; this part is
%   skipped when the field runs are absent. Nothing is computed twice: the paper reads these two files only.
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

% ---------------------------------------------------------------- survival, forgetting, identified sets
S = load(fullfile(out, 'rg_survival.mat')); ix = [1 51 101 201 301 401 501 601 801 1001];
R.surv.efold = S.E.efold; R.surv.theta = S.theta; R.surv.efolds = (1 ./ real(S.nus(:)') / 365.25); R.surv.gapRatio = abs(S.th(2)) / S.th(1);
R.surv.phiMinMax = min(S.phi) / max(S.phi); R.surv.psiMinMax = min(S.psi) / max(S.psi);
R.surv.phiSlow = sum(S.phi(S.low > 0)) / sum(S.phi);
R.surv.ages = S.ages(ix); R.surv.names = S.names; R.surv.classes = S.cls;
R.surv.cap = S.cap(ix, :, :); R.surv.asyOverCap = S.asy(ix, :, :) ./ S.cap(ix, :, :);
R.surv.gamma = S.gam; R.surv.logGamma = log10(S.gam); R.surv.Tstar = S.Tstar; R.surv.GR = S.GR; R.surv.mono = S.mono; R.surv.errGeo = S.errGeo;
R.surv.mS = S.mS; R.surv.mF = S.mF;
R.surv.vd = S.vd;
R.forget.ages = S.ages(ix); R.forget.lo = S.lo(ix, :); R.forget.hi = S.hi(ix, :); R.forget.dH = S.dH(ix, :);
R.forget.limFS = S.limFS; R.forget.limNS = S.limNS; R.forget.rate = S.rate; R.forget.birkhoff = S.bk; R.forget.viol = S.viol; R.forget.nR = S.nR; R.forget.nest = S.nest;
R.forget.efoldLength = -1 / log(R.surv.gapRatio);
R.knap = S.kn; R.lp = S.lpv; R.future = S.fut;

F = load(fullfile(out, 'rg_family.mat'));
R.family.Q = F.Qs; R.family.modern = F.mS; R.family.efold = F.efold; R.family.need = F.need; R.family.Tmax = F.Tmax; R.family.share = F.share;
R.family.minAges = P.minAges; R.family.setShare = F.setS; R.family.nfeas = F.nfeas; R.family.future = F.fut; R.family.futAges = F.aA; R.family.G = F.Gs;

% ---------------------------------------------------------------- non-linear exchange (Theorem 2 of Paper I)
X = load(fullfile(out, 'rg_exchange.mat'));
R.exch.hypo = rmfield(X.hypo, {'beta', 'q'}); R.exch.hypo.betaF = X.hypo.beta(1); R.exch.hypo.betaS = X.hypo.beta(end);
R.exch.bad = rmfield(X.bad, {'beta', 'q'});
R.exch.id = rmfield(X.id, {'cum', 'd'});
for k = 1:numel(R.exch.id), R.exch.id(k).logMinAdj = log10(X.id(k).minAdj); R.exch.id(k).logDmax = log10(max(X.id(k).dmax, realmin)); end
R.exch.mono = rmfield(X.mono, {'d', 'c'}); R.exch.frozen = X.frozen;
for k = 1:2
    R.exch.mono(k).logDmin = log10(max(abs(X.mono(k).dmin), realmin)); R.exch.mono(k).logDmax = log10(max(abs(X.mono(k).dmax), realmin));
    R.exch.frozen(k).logIncMin = log10(max(abs(X.frozen(k).incMin), realmin)); R.exch.frozen(k).logIncMax = log10(max(abs(X.frozen(k).incMax), realmin));
    R.exch.frozen(k).logDmin = log10(max(abs(X.frozen(k).dmin), realmin)); R.exch.frozen(k).logDmax = log10(max(abs(X.frozen(k).dmax), realmin));
end
R.exch.fade = X.fade; R.exch.sharp = X.sharp; R.exch.errMax = max([X.id.err, X.mono.err, X.frozen.err]);

% ---------------------------------------------------------------- decisions (Theorem 4 of Paper I)
D7 = load(fullfile(out, 'rg_decide.mat'));
R.dec.res = D7.res;
R.dec.mc = rmfield(D7.mc, 'width'); R.dec.mc.widthMedian = median(D7.mc.width); R.dec.grp = D7.grp;
R.dec.pan = rmfield(D7.pan, 'size'); R.dec.pan.sizes = [nnz(D7.pan.size == 1), nnz(D7.pan.size == 2), nnz(D7.pan.size == 3), nnz(D7.pan.size > 3 & isfinite(D7.pan.size))];
R.dec.sgn = D7.sgn; R.dec.dec = D7.dec; R.dec.wid = D7.wid;
for k = 1:numel(R.dec.sgn), R.dec.sgn(k).logY = log10(abs(D7.sgn(k).y)); R.dec.sgn(k).logAR = log10(abs(D7.sgn(k).aR)); R.dec.sgn(k).logAM = log10(abs(D7.sgn(k).aM)); end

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
% delta 37Cl of the release of a layer against its relative age t/tau (series of Proposition 3 of Paper II), both fractionations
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
