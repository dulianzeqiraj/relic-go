function rg_text_values()
%RG_TEXT_VALUES Values that the text of Paper II derives from the results with a formula of its own: distances
%   on the map, return fractions turned into chloride, dispersion lengths, decay times of the backward envelopes,
%   the decay length of the steady wedge and the rule of the moving shore, the release of clay layers by the series
%   of the half-space problem and its fall in 25 years, and a limit of the synthetic test. The text only formats
%   these values; every exponential, logarithm, square root, series, regression and root of the paper is
%   evaluated here. The checks stop the run if a value no longer supports its sentence.
%   Reads res/relic_go.json and the field results in res_fk/; writes res/text_values.json and
%   res_fk/text_values.json. Needs rg_collect.m and the field runs.
here = rg_setup(); rf = fullfile(here, 'res_fk');
rd = @(name) jsondecode(fileread(fullfile(rf, name)));
R = jsondecode(fileread(fullfile(here, 'res', 'relic_go.json')));
YEAR = 365.25; TAGS = {'p05', 'p50', 'p95'};

% ---------------------------------------------------------------------------------------- synthetic test
AQ = R.aq; ag = AQ.ages;
S = struct();
S.farLimit = erf((AQ.low(4) - AQ.low(3)) / (2 * sqrt(R.cfg.Dm * YEAR * ag(end))));   % limit of part (c), last age
if ~(max(AQ.lower) < 0.1 * S.farLimit), error('rg_text_values: lower bound of the layer'); end
rg_json(S, fullfile(here, 'res', 'text_values.json'));
if ~exist(fullfile(rf, 'fk_fig.json'), 'file'), return, end      % synthetic test only

% ---------------------------------------------------------------------------------------- field site
F = rd('fk_fig.json'); O = rd('relic_go_fk.json');
W = F.wells; chem = lst(O.chem);
CH = containers.Map(); for k = 1:numel(chem), CH(chem{k}.well) = chem{k}; end
seaCl = O.sea.Cl; Clf = CH('193').Cl; Gs = R.par.G340;
span = seaCl - Clf;                                      % chloride of a unit seawater fraction above the fresh level
V = struct();

% distances between wells on the map (km)
pairs = [340 121; 340 344; 340 342; 340 120; 340 275; 345 388; 388 505; 340 341];
dm = rg_omap();
for k = 1:rows(pairs)
    a = find(W.name == pairs(k, 1)); b = find(W.name == pairs(k, 2));
    dm = rg_omap(dm, sprintf('%d-%d', pairs(k, 1), pairs(k, 2)), sqrt((W.x(a) - W.x(b))^2 + (W.y(a) - W.y(b))^2));
end
V.dist = dm;

% return fractions of the natural flow turned into chloride, and the dispersion lengths of the closed form of
% layered flow
TA = rd('fk_tail.json'); res = lst(TA.res);
lg = zeros(3, 2);                                        % members x (345 to 388, 345 to 505)
for i = 1:3
    r = res{find(cellfun(@(x) strcmp(x.tag, TAGS{i}), res), 1)}; cuts = lst(r.cut);
    lg(i, 1) = cutv(cuts, '345', '388'); lg(i, 2) = cutv(cuts, '345', '505');
end
V.held = [10^max(lg(:, 1)) * span, 10^max(lg(:, 2)) * span];
d = TA.dist; dw = [d(2) - d(1), d(3) - d(2), d(3) - d(1)];
dlen = @(x, top, low) x / log((top - Clf) / (low - Clf));
V.dispLength = [dlen(dw(2), 500, 300), dlen(dw(3), seaCl, 300), dlen(dw(1), seaCl, 400)];
V.thr = [log10((400 - Clf) / span), log10((300 - Clf) / span)];
TLl = rd('fk3_tail_el.json'); TLo = rd('fk3_tail_eo.json');
r50 = [TLl.logHmax; TLo.logHmax];                        % 50 sections: 345 to 388, 345 to 505, 388 to 505
V.held50 = 10^max(r50(:, 2)) * span;

% decay times of the backward envelopes of the two families
V.envDecay = [-1 / log(F.narrow.hiB), -1 / log(F.wide.p50.hiB), -1 / log(F.wide.p05.hiB)];

% moving shore: decay length of the steady wedge at the well, the rule exp(w tau / lambda) - 1, and the exchange
% capacity at which the sodium deviation of 2001 reaches that of well 340
SHR = struct('p50', rd('fk3_shore_p50_r4.json'), 'p50c', rd('fk3_shore_p50_r1.json'), ...
             'p95', rd('fk3_shore_p95_r1.json'), 'p05', rd('fk3_shore_p05_r1.json'));
MEM = cellfun(@(t) rd(sprintf('fk2_%s.json', t)), TAGS, 'UniformOutput', false);
TAU = struct('p50', MEM{2}.efold, 'p50c', MEM{2}.efold, 'p95', MEM{3}.efold, 'p05', MEM{1}.efold);
WSP = struct('w17', 1.7, 'w26', 2.6, 'w50', 5.0);
xw = 1000 * F.shore.dist; cec = F.cecs(:)'; target = CH('340').relNa;
keys = fieldnames(SHR); lam = rg_omap(); rul = rg_omap(); xn = rg_omap();
for q = 1:numel(keys)
    k = keys{q}; Sk = SHR.(k); prof = Sk.prof; L = zeros(1, 3);
    for b = 1:3
        p = prof(b, :); x = Sk.xc(:)';
        use = abs(x - xw) <= 300 & ~isnan(p) & p ~= 0;
        X = x(use); Y = log(p(use));
        mx = 0; my = 0; for j = 1:numel(X), mx = mx + X(j); my = my + Y(j); end
        mx = mx / numel(X); my = my / numel(Y);
        sxx = 0; sxy = 0; for j = 1:numel(X), sxx = sxx + (X(j) - mx)^2; sxy = sxy + (X(j) - mx) * (Y(j) - my); end
        L(b) = -sxx / sxy;
    end
    lam = rg_omap(lam, k, L);
    sc = rg_omap();
    for w = fieldnames(WSP)'
        sc = rg_omap(sc, w{1}, exp(WSP.(w{1}) * TAU.(k) ./ L) - 1);
    end
    rul = rg_omap(rul, k, sc);
    rr = lst(Sk.res); rb = rr{find(cellfun(@(r) strcmp(r.scen, 'balla'), rr), 1)}.rel2001;
    xv = cell(1, 3);
    for b = 1:3
        y = rb(b, :); xv{b} = [];
        for j = 1:numel(cec) - 1
            if y(j) <= target && target <= y(j + 1)
                xv{b} = cec(j) * (cec(j + 1) / cec(j))^(log(target / y(j)) / log(y(j + 1) / y(j))); break
            end
        end
    end
    xn = rg_omap(xn, k, xv);
end
V.lambda = lam; V.rule = rul; V.xna = xn;

% clay: release of a layer with fresh faces over the half-space flux (series solution), time constants, thicknesses
W2 = F.twosec; dpc = W2.Dp(2); ages = W2.ages(:)'; H = [10 20 35];
rel = zeros(3, numel(ages));
for i = 1:3, for j = 1:numel(ages), rel(i, j) = release(H(i), dpc, ages(j) * YEAR); end, end
V.releaseAges = ages; V.release = rel;
V.tau = H.^2 / (pi^2 * dpc) / YEAR;
V.hyoung = pi * sqrt(2 * dpc * [2000 6000] * YEAR);    % thickness whose half time constant is the age

% fall of the chloride in 25 years under H_C, and the checks of the forgetting runs
fac = Gs / (Gs + Clf / (seaCl - Clf));                   % total chloride against chloride above the background
tauc = H.^2 / (pi^2 * dpc * YEAR);
for i = 1:3
    for a = [2000 6000]
        if ~(abs(relfrac(a / tauc(i)) - rel(i, ages == a)) < 2e-3), error('rg_text_values: release series'); end
    end
end
ua = 1.0; ub = 8.0;                                      % age, in time constants, at which a tenth is left
for it = 1:60
    um = 0.5 * (ua + ub);
    if relfrac(um) > 0.1, ua = um; else, ub = um; end
end
tau10 = 2000 / ua;
if ~(abs(relfrac(ua) - 0.1) < 1e-6 && 500 < tau10 && tau10 < 560), error('rg_text_values: tau10'); end
for a = [2000 3000 6000 10000]                           % the layer with a tenth left at 2000 years falls most
    for u = [0.05 0.5 1 2 3 ua]
        if decl(a / u, a, 25) > decl(tau10, 2000, 25) + 1e-12, error('rg_text_values: worst layer'); end
    end
end
V.tau10 = tau10;
V.declC = fac * decl(tau10, 2000, 25);
V.d20 = fac * max(decl(tauc(2), 2000, 25), decl(tauc(2), 6000, 25));
FG = rd('fk3_forget.json'); TH = rd('profile_geom.json');
efs = cellfun(@(m) m.efold, MEM); thr_ = lst(TH.res);
efmax = max([efs, cellfun(@(r) r.efold, thr_)]);
runs = [lst(FG.sections), lst(FG.layer)]; lay = lst(FG.layer);
for k = 1:numel(runs)
    e = runs{k}.limit - exp(-25 / runs{k}.efold);
    if ~(0 <= e && e < 0.011), error('rg_text_values: yearly step of the forgetting runs'); end
end
fallLay = 1 - max(cellfun(@(r) r.limit, lay));
if ~(abs(max(cellfun(@(r) r.efold, lay)) - efmax) < 0.5 && abs(fallLay - (1 - exp(-25 / efmax))) < 5e-3)
    error('rg_text_values: slowest layer');
end
facC = 1 - Clf / max(CH('341').Cl, CH('503').Cl);        % seawater part of the chloride of the coastal wells
V.drop17 = floor(100 * facC * (1 - exp(-17 / max(efs)))) / 100;   % rounded down
rg_json(V, fullfile(rf, 'text_values.json'));
fprintf('text values: res/text_values.json, res_fk/text_values.json\n');
end

function v = cutv(cuts, at, to)
k = find(cellfun(@(c) strcmp(c.at, at) && strcmp(c.to, to), cuts), 1); v = cuts{k}.logHmax;
end

function r = release(h, dp, t)
% flux of a layer of thickness h (m) with fresh faces over the half-space flux; dp in m2/d, t in d
a = h * h / (4 * dp * t); s = 0;
for j = 1:199, s = s + (-1)^j * exp(-j * j * a); end
r = 1 + 2 * s;
end

function r = relfrac(u)
% release over the half-space flux at the age u, in time constants (first form of the series)
s = 0; for k = 0:59, s = s + exp(-(2 * k + 1)^2 * u); end
r = 4 / sqrt(pi) * sqrt(u) * s;
end

function r = decl(tau, T, dt)
% fall of the release of a layer with the time constant tau (y) between the ages T and T + dt (y)
r = 1 - ser(T + dt, tau) / ser(T, tau);
end

function s = ser(t, tau)
s = 0; for k = 0:59, s = s + exp(-(2 * k + 1)^2 * t / tau); end
end

function c = lst(x)
% list of objects as a cell row (jsondecode gives a struct array or a cell)
if iscell(x), c = x(:)'; else, c = num2cell(x(:)'); end
end
