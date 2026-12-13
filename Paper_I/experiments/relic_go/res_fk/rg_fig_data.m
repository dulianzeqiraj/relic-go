function out = rg_fig_data()
%RG_FIG_DATA Arrays for the field figures and the field text. Reads the result files of res_fk and writes
%   res_fk/fk_fig.json with plain arrays, and evaluates the closed forms that need no model run: Corollary 2 of Paper II on the
%   chloride profile of 1999 and the flow implied by a groundwater age. Values taken from files that JSONENCODE
%   wrote keep its number style (pl, rg_json).
%   usage: rg_fig_data
here = fileparts(mfilename('fullpath'));
J = @(name) jsondecode(fileread(fullfile(here, name)));
maps = J('fk_maps.json'); ed = J('ens_depth.json'); old = J('relic_go_fk.json');
pg = J('profile_geom.json'); pp = J('profile_pump.json');
tg = {'p05', 'p50', 'p95'};
for t = 1:3, fk.(tg{t}) = J(['fk2_' tg{t} '.json']); end
nar = J('fk2rob_p50_narrow.json');
wid.p05 = J('fk2rob_p05_wide.json'); wid.p50 = J('fk2rob_p50_wide.json');     % horizon of 3000 years
O = fk_obs(); CLS = O.CLS; CLF = O.CLF;    % chloride of Adriatic seawater and of the fresh end member (mg/L)
pl = @(v) struct('rg_plain_', {v});          % number style of JSONENCODE
out = struct();

% ------------------------------------------------------------------ wells of the maps
wn = fieldnames(maps.wells); n = numel(wn); W = struct('name', zeros(1, n, 'int32'), 'x', 0, 'y', 0, 'tds', zeros(1, n, 'int32'), 'type', zeros(1, n, 'int32'));
for a = 1:n
    w = maps.wells.(wn{a});
    W.name(a) = int32(str2double(wn{a}(2:end))); W.x(a) = w{1}; W.y(a) = w{2};
    if isempty(w{3}), W.tds(a) = 0; else, W.tds(a) = find(strcmp(maps.tds_classes, w{3})); end
    W.type(a) = find(strcmp({'Na-Cl', 'Na-HCO3', 'Ca-Mg-HCO3', 'Mg-Ca-HCO3'}, w{4})); W.type(a) = min(W.type(a), 3);
end
out.wells = W;
out.tds_classes = maps.tds_classes(:)';
pn = fieldnames(maps.pwells); P = struct('name', zeros(1, 0, 'int32'), 'x', [], 'y', [], 'cl', [], 'depth', [], 'dist', [], 'q05', [], ...
                                         'q50', [], 'q95', [], 'Pge', []);
for a = 1:numel(pn)
    w = maps.pwells.(pn{a}); e = ed.(['pw_' pn{a}]);
    P.name(a) = str2double(pn{a}(2:end)); P.x(a) = w.xy(1); P.y(a) = w.xy(2); P.cl(a) = w.cl; P.depth(a) = w.depth;
    P.dist(a) = e.dist; P.q05(a) = e.q(1); P.q50(a) = e.q(2); P.q95(a) = e.q(3); P.Pge(a) = e.Pge;
end
out.pwells = P;
sh = maps.shore; w340 = maps.wells.x340;
out.shore = struct('lagoon', sh.lagoon_x_at_340, 'sea', sh.open_sea_x_at_340, 'y', w340{2}, 'x340', w340{1}, ...
                   'dist', sh.globe_dist_340, 'distSea', round((w340{1} - sh.open_sea_x_at_340) * 100) / 100);

% ------------------------------------------------------------------ profile of 1999
pr = maps.profile; mpp = pr.m_per_px(:)'; c0 = pr.coast_px;
km = @(px, a) (px - c0) * mpp(a) / 1000.0;
wpn = fieldnames(pr.wells); lim = cell2mat(struct2cell(pr.class_limits_px))';    % >500|400-500, ..., 200-300|<200
cols = pr.cols; Wp = cellfun(@(k) pr.wells.(k), wpn, 'UniformOutput', false);
out.profile = struct('mpp', mpp, 'x', km(cols(:, 1)', 1), 'top', cols(:, 2)', 'base', cols(:, 3)', 'lens', {nul(cols(:, 4)')}, ...
    'wname', int32(cellfun(@(k) str2double(k(2:end)), wpn))', 'wx', cellfun(@(w) km(w.px, 1), Wp)', ...
    'wx2', cellfun(@(w) km(w.px, 2), Wp)', 'wdepth', cellfun(@(w) w.depth, Wp)', 'wtop', cellfun(@(w) w.top, Wp)', ...
    'wbase', cellfun(@(w) w.base, Wp)', 'wcl', {cellfun(@(w) w.cl, Wp, 'UniformOutput', false)'}, ...
    'limx', km(lim, 1), 'limcl', int32([500 400 300 200]), 'lensEnd', km(pr.clay_lens_end_px, 1), 'xmax', km(cols(end, 1), 1));
en = {'345', '388', '505'}; E = cellfun(@(k) ed.(['prof_' k]), en, 'UniformOutput', false);
out.profEns = struct('name', int32([345 388 505]), 'dist', cellfun(@(e) e.dist, E), 'q05', cellfun(@(e) e.q(1), E), ...
    'q50', cellfun(@(e) e.q(2), E), 'q95', cellfun(@(e) e.q(3), E), 'P300', cellfun(@(e) e.P300, E), ...
    'P400', cellfun(@(e) e.P400, E), 'P500', cellfun(@(e) e.P500, E));

% ------------------------------------------------------------------ ensemble against depth at well 340
d = ed.deep_340;
out.deep340 = struct('z', d.z, 'q05', d.q05, 'q50', d.q50, 'q95', d.q95, 'P186', d.P186, 'zeta', d.zeta, 'dist', d.dist);
mf = {'zz', 'prof', 'nat', 'need', 'Qin', 'zObs', 'zHalf', 'efold', 'Tstar', 'top', 'bot', 'ground'};
for t = 1:3
    for k = 1:numel(mf), mem.(tg{t}).(mf{k}) = fk.(tg{t}).(mf{k}); end
end
out.members = pl(mem);

% ------------------------------------------------------------------ profile geometry (thin layer)
R = lst(pg.res); nr = numel(R); G = struct('scale', [], 'q', [], 'toe', [], 'efold', [], 'head', [], 'T345', [], ...
                                           'T388', [], 'T505', [], 'T389', [], 'xw', []);
for a = 1:nr
    r = R{a}; T = num(r.Tstar);
    G.scale(a) = r.scale; G.q(a) = r.q; G.toe(a) = r.toe; G.efold(a) = r.efold; G.head(a) = r.head;
    G.T345(a) = T(2); G.T388(a) = T(3); G.T505(a) = T(4); G.T389(a) = T(1);
    if r.q == 1, G.xw(end + 1, :) = r.xw(:)'; end
end
G.Qcal = pg.Qcal; G.Kcal = pg.Kcal; G.lim = pg.lim;
out.geom = pl(G);

% ------------------------------------------------------------------ chemistry and pumping
C = lst(old.chem); cw = {'503', '341', '340'}; ch = cell(1, 3);
for a = 1:3, ch{a} = C{find(cellfun(@(c) strcmp(num2str(c.well), cw{a}), C), 1)}; end
out.chem = pl(struct('well', [503 341 340], 'f', cellfun(@(c) c.f, ch), 'dNa', cellfun(@(c) c.dNa, ch), ...
                  'dCa', cellfun(@(c) c.dCa, ch), 'dMg', cellfun(@(c) c.dMg, ch), 'relNa', cellfun(@(c) c.relNa, ch)));
pump = {};
for t = 1:3
    pm = lst(fk.(tg{t}).pm);
    for a = 1:numel(pm)
        r = pm{a}; rel = num(r.rel);
        if r.needed && r.mult ~= 0 && ~isnan(rel(1))
            pump{end + 1} = struct('member', tg{t}, 'band', r.band, 'stopped', int32(~isempty(strfind(r.shape, 'stopped'))), ...
                'mult', r.mult, 'Qw', r.mult * fk.(tg{t}).Qin, 'rel', r.rel, 'h0', r.h0, 'hMin', r.hMin, 'hEnd', r.hEnd, ...
                'peak', r.peak, 'sample', r.sample); %#ok<AGROW>
        end
    end
end
out.pump = pl(pump);
R = lst(pp.res); pumpProf = cell(1, numel(R));
for a = 1:numel(R)
    r = R{a};
    pumpProf{a} = struct('scale', r.scale, 'q', r.q, 'mult', r.mult, 'Qw', r.Qw, 'rel', r.rel, 'h0', r.h0, 'hMin', r.hMin, ...
                         'sample', r.sample);
end
out.pumpProf = pl(pumpProf);
out.cecs = pl(fk.p50.cecs); out.relObs = pl(fk.p50.relObs);

% ------------------------------------------------------------------ caps and the moving shore (shallow band = column 1)
out.narrow = pl(family(nar));
for t = 1:2
    q = tg{t}; f = family(wid.(q)); f.Tsingle = fk.(q).Tsingle; wide.(q) = f;
    % the two computations of the wide family agree where both are complete
    if ~isequal(wid.(q).qm, fk.(q).qm) || ~isequal(wid.(q).ws, nar.ws), error('rg:fig', 'wide family %s: qm or ws differ', q); end
    a = wid.(q).need; b = fk.(q).need;
    if ~all(abs(a - b) < 1e-9 * max(abs(a), 1e-30) | (a == 0 & b == 0)), error('rg:fig', 'wide family %s: need differs', q); end
    if ~all(abs(wid.(q).ef ./ fk.(q).efq - 1) < 1e-9), error('rg:fig', 'wide family %s: e-folding differs', q); end
    a = num(wid.(q).Trob); b = num(fk.(q).Trob);
    if ~all(a == b | (isnan(a) & isnan(b)) | (~isnan(b) & b >= 1500 & (isnan(a) | a >= 1500))), error('rg:fig', 'wide family %s: Trob differs', q); end
end
out.wide = pl(wide);
if ~isequal(fk.p95.need(:)', [0 0 0]), error('rg:fig', 'the 95th-percentile member needs a pumping'); end
sf = J('fk_shift.json');                         % natural state of the three sections against the distance from the shore
shf = struct('xd', sf.xd, 'xw', sf.xw);
for t = 1:3
    q = tg{t}; shf.(q) = struct('f', sf.(q).f, 'Qin', sf.(q).Qin, 'thick', sf.(q).thick);
    % the last distance is that of the well: same numbers as the runs
    if sf.xd(end) ~= sf.xw || ~all(abs(sf.(q).f(end, :) - fk.(q).nat(:)') < 1e-9), error('rg:fig', 'shift %s differs', q); end
end
out.shift = pl(shf);
out.shoreBound = pl(struct('ws', nar.ws, 'need50', fk.p50.need, 'need05', fk.p05.need, 'horizon', nar.agesAll(end)));

% ------------------------------------------------------------------ Corollary 2 of Paper II on the profile of 1999
cl = old.clay; phic = cl.phic; Dp = cl.Dp; ages = [500 1000 2000 4000 6000 10000];
npx = pr.wells.x355.px - pr.wells.x388.px;                % wells 355 (< 200 mg/L) and 388 (400-500 mg/L)
rise = 200.0;                                             % guaranteed by the classes of the two wells (mg/L)
dc = rise / (CLS - CLF);
nf = int32(2); C0 = 1.0;
Qmem = [fk.p95.Qin fk.p50.Qin fk.p05.Qin];
cor = struct('rise', rise, 'dc', dc, 'npx', int32(npx), 'dx', npx * mpp, 'nf', nf, 'C0', C0, 'phic', pl(phic), 'Dp', pl(Dp), ...
             'ages', int32(ages), 'Qlim', [], 'Tlim', [], 'Qcal', pl(pg.Qcal), 'Qmem', pl(Qmem), 'riseDrawn', 300.0, ...
             'npxDrawn', int32(lim(4) - lim(1)));
nf = double(nf);
% the store of the stretch: pore area of the first gravel layer between the two wells, per metre of width
[~, o] = sort(cols(:, 1)); cs = cols(o, :);
p1 = pr.wells.x388.px; p2 = pr.wells.x355.px;
nodes = [p1; cs(cs(:, 1) > p1 & cs(:, 1) < p2, 1); p2];
area_px = 0;                                                  % m times pixel
for a = 1:numel(nodes) - 1
    u = nodes(a); v = nodes(a + 1); area_px = area_px + 0.5 * (thick_at(cs, u) + thick_at(cs, v)) * (v - u);
end
phig0 = 0.25;                                                 % porosity of the gravel, as in the sections
cor.phig = phig0; cor.Bmean = area_px / npx; cor.Bends = [thick_at(cs, p1) thick_at(cs, p2)];
cor.pore = phig0 * area_px * mpp; cor.Qstore = zeros(2, numel(ages)); cor.TlimStore = {};
cor.lensFree = (p2 - pr.clay_lens_end_px) / npx;
Qlim = cell(1, 2); Tlim = cell(1, 2); TS = cell(1, 2);
for a = 1:2
    dx = npx * mpp(a); Qlim{a} = zeros(3, numel(ages)); Tlim{a} = zeros(3, 3); TS{a} = zeros(3, 3);
    for k = 1:3
        for b = 1:numel(ages)
            T = ages(b); Qlim{a}(k, b) = 2 * nf * phic(k) * C0 * dx / dc * sqrt(Dp(k) / (pi * T * 365.25));
        end
        for b = 1:3
            Q = Qmem(b); Tlim{a}(k, b) = 4 * Dp(k) / pi * (nf * phic(k) * C0 * dx / (Q * dc))^2 / 365.25;
        end
    end
    % stored term of the corrected solved form for a stretch that held seawater (mean concentration one) T years ago
    for b = 1:numel(ages), cor.Qstore(a, b) = cor.pore(a) / (dc * ages(b) * 365.25); end
    for k = 1:3
        aa = 2 * nf * phic(k) * C0 * sqrt(Dp(k) / pi); bb = cor.pore(a) / dx;
        for b = 1:3
            Q = Qmem(b); TS{a}(k, b) = ((aa + sqrt(aa * aa + 4 * bb * Q * dc / dx)) / (2 * Q * dc / dx))^2 / 365.25;
        end
    end
end
cor.Qlim = Qlim; cor.Tlim = Tlim; cor.TlimStore = TS;
out.twosec = cor;

% ------------------------------------------------------------------ flow implied by a groundwater age (plug flow)
phig = 0.25; Bl = 30.0; Ll = 6500.0; age = 7000.0;
out.ageFlow = struct('phi', phig, 'B', Bl, 'L', Ll, 'age', age, 'Q', phig * Bl * Ll / (age * 365.25), ...
                     'share', phig * Bl * Ll / (age * 365.25) / pg.Qcal);

rg_json(out, fullfile(here, 'fk_fig.json'));
fprintf('written %s\n', fullfile(here, 'fk_fig.json'));
fprintf('Corollary 2 of Paper II: rise of at least %.0f mg/L (%.5f of seawater) over %d px = %.0f / %.0f m\n', rise, dc, npx, cor.dx);
fprintf('  stretch: mean thickness %.1f m (%.1f m at well 388, %.1f m at well 355), pore area %.0f / %.0f m2 per m; clay lens absent over %.0f%% of it\n', ...
        cor.Bmean, cor.Bends, cor.pore, 100 * cor.lensFree);
fprintf('flow implied by an age of %.0f y over %.1f km (B %.0f m, porosity %.2f): %.4f m2/d = %.4f of the calibrated inflow\n', ...
        age, Ll / 1000, Bl, phig, out.ageFlow.Q, out.ageFlow.share);
end

function f = family(r)
% shallow band is column 1, middle band column 2, deep band column 3
f = struct('ages', r.agesAll, 'cap', r.capAll(:, 1), 'capMid', r.capAll(:, 2), 'Trob', r.Trob, 'ws', r.ws, ...
           'shore', r.shore(:, 1), 'shoreMid', r.shore(:, 2), 'shoreDeep', r.shore(:, 3), 'qm', r.qm, 'ef', r.ef, ...
           'hiB', r.hiB(1), 'hiF', r.hiF, 'need', r.need, 'natq', r.natq, 'capAt', struct('ages', r.ages, 'cap', r.cap));
end

function t = thick_at(cs, px)
% thickness of the first gravel layer at pixel px, linear between the digitised columns
for a = 1:size(cs, 1) - 1
    c1 = cs(a, :); c2 = cs(a + 1, :);
    if c1(1) <= px && px <= c2(1)
        s = (px - c1(1)) / (c2(1) - c1(1));
        t = (c1(3) - c1(2)) + s * ((c2(3) - c2(2)) - (c1(3) - c1(2))); return
    end
end
error('rg:fig', 'pixel %g outside the profile', px);
end

function c = nul(x)
% a row of numbers as a list with null for NaN
c = num2cell(x); c(isnan(x)) = {[]};
end

function L = lst(v)
% a decoded JSON list of objects as a cell array (JSONDECODE gives a struct array when the objects share fields)
if iscell(v), L = v(:)'; else, L = num2cell(v(:)'); end
end

function x = num(v)
% a decoded JSON list of numbers that may hold null, as a row of doubles with NaN for null
if iscell(v), x = cellfun(@(e) ifempty(e), v(:)'); else, x = double(v(:)'); end
end

function y = ifempty(e)
if isempty(e), y = NaN; else, y = double(e); end
end
