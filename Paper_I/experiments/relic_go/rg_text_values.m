function rg_text_values()
%RG_TEXT_VALUES Values that the text of Paper I derives from the results with a formula of its own: distances
%   on the map, the fall in 25 years of the release of clay layers (series of the half-space problem), and the
%   contraction of Birkhoff in the synthetic test. The text only formats these values; every exponential,
%   logarithm, square root and series of the paper is evaluated here. The checks stop the run if a value no
%   longer supports its sentence.
%   Reads res/relic_go.json and the field results in res_fk/; writes res/text_values.json and
%   res_fk/text_values.json. Needs rg_collect.m and the field runs.
here = rg_setup(); rf = fullfile(here, 'res_fk');
rd = @(name) jsondecode(fileread(fullfile(rf, name)));
R = jsondecode(fileread(fullfile(here, 'res', 'relic_go.json')));
YEAR = 365.25;

% ---------------------------------------------------------------------------------------- synthetic test
bk = R.forget.birkhoff;                                  % rows: block length (y), projective diameter, coefficient
S = struct();
S.birkhoffGap = 2 / (exp(bk(end, 2) / 2) + 1);           % 1 - tanh(Delta/4) for the longest block
rg_json(S, fullfile(here, 'res', 'text_values.json'));
if ~exist(fullfile(rf, 'fk_fig.json'), 'file'), return, end      % synthetic test only

% ---------------------------------------------------------------------------------------- field site
F = rd('fk_fig.json'); O = rd('relic_go_fk.json');
W = F.wells; chem = lst(O.chem);
CH = containers.Map(); for k = 1:numel(chem), CH(chem{k}.well) = chem{k}; end
seaCl = O.sea.Cl; Clf = CH('193').Cl; Gs = R.par.G340;
V = struct();

% distances between wells on the map (km)
pairs = [340 121; 340 344; 340 342; 340 120; 340 275; 345 388; 388 505; 340 341];
dm = rg_omap();
for k = 1:rows(pairs)
    a = find(W.name == pairs(k, 1)); b = find(W.name == pairs(k, 2));
    dm = rg_omap(dm, sprintf('%d-%d', pairs(k, 1), pairs(k, 2)), sqrt((W.x(a) - W.x(b))^2 + (W.y(a) - W.y(b))^2));
end
V.dist = dm;

% clay: release of a layer with fresh faces over the half-space flux (series solution), for the check below
W2 = F.twosec; dpc = W2.Dp(2); ages = W2.ages(:)'; H = [10 20 35];
rel = zeros(3, numel(ages));
for i = 1:3, for j = 1:numel(ages), rel(i, j) = release(H(i), dpc, ages(j) * YEAR); end, end

% fall of the chloride in 25 years under H_C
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
V.declH = fac * (1 - sqrt(2000 / 2025));                % half-space release, 2000 years
V.declC = fac * decl(tau10, 2000, 25);
V.d10 = fac * decl(tauc(1), 2000, 25);
V.d20 = fac * max(decl(tauc(2), 2000, 25), decl(tauc(2), 6000, 25));
rg_json(V, fullfile(rf, 'text_values.json'));
fprintf('text values: res/text_values.json, res_fk/text_values.json\n');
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
