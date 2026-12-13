function rg_exp_fk3open(tags)
%RG_EXP_FK3OPEN Fushe-Kuqe: variable-density sections of the areal model calibrated again with the sea
%   boundary at the open coast (rg_ens_open.m writes their inputs: members at the 5th, 50th and 95th
%   percentile of the deep-wedge area of that calibration, cut along the row of section A-A' from the open
%   coast). The inputs hold the interface of the areal model as a first guess; the steady state of the coupled
%   model is reached from it by implicit steps of growing length and a Newton solve, and is stored in the input
%   file, so that rg_fk_section reads these sections like the calibrated ones.
%   Read out: the natural state at the distance of the central well from the open coast (three bands, profile
%   against depth, depth at which the observed fraction is reached, head, e-folding time of the slowest mode,
%   largest age of a relic in the gravel for the part left open), at the wells of known depth and at the coastal
%   wells 503 and 341 and well 275, each at its distance from the open coast.
%   Writes res_fk/fk3_open.json and out/log_fk3open.txt.
if nargin < 1, tags = {'o05', 'o50', 'o95'}; end
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par(); C = fkcl_config();
lg = fopen(fullfile(out, 'log_fk3open.txt'), 'w'); T0 = tic;
Sobs = fk_obs(); Gobs = Sobs.G.w340; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1); xw = 4080;
CLS = Sobs.CLS; CLF = Sobs.CLF; ages = 0:4000;
F = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
names = {'P6', 'P8', 'P10', 'P12', 'P17', '345', '388', '505'}; nw = numel(names);
% distance from the sea boundary (m): the wells of the transect at their easting from the open coast; the wells of
% the profile lie south of the lagoon, where the boundary did not move, and keep their distance
dist = [2010 3910 5240 6680 8170, round(1000 * F.profEns.dist(:)')];
k3 = [2 3 4]; ztop = [nan(1, 5), F.profile.wtop(k3)']; zbot = [F.pwells.depth(:)', F.profile.wbase(k3)'];
obs = [F.pwells.cl(:)', 500 400 300];
coast = struct('name', {'503', '341', '275'}, 'x', {1670, 2410, 1880}, 'G', {Sobs.G.w503, Sobs.G.w341, NaN});
R = struct('tags', {tags}, 'xw', xw, 'Gobs', Gobs, 'bands', bands, 'names', {names}, 'dist', dist, 'obs', obs, 'zbot', zbot);
for t = 1:numel(tags)
    tag = tags{t}; f = fullfile(out, ['fk_section_', tag, '.mat']); Z = load(f); g0 = Z.ground;
    if ~isfield(Z, 'conv')
        so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'Qin', Z.Qin, 'mode', 'field');
        s = fkcl_vd_init(Z.xe(:)', Z.ze(:), Z.top(:)', Z.bot(:)', Z.Kcol(:)', so); op = vdt_ops(s, 1);
        c0 = Z.c(s.act); [c, ns] = steady(s, op, min(max(c0(:), 0), 1));
        cc = Z.c; cc(s.act) = c; Z.c_guess = Z.c; Z.c = cc; Z.conv = 1; save('-v7', f, '-struct', 'Z');
        say(lg, 'member %s: steady state of the coupled model reached in %d implicit steps and stored (%.0f s)\n', tag, ns, toc(T0));
    end
    B = rg_fk_section(tag, [xw - hw, xw + hw, bands(2, 1) - g0, bands(2, 2) - g0]);
    s = B.s; op = B.op; N = op.N; cn = B.cn; zc = B.zs + g0;
    O = zeros(N, nb);
    for b = 1:nb, k = find(B.xs >= xw - hw & B.xs <= xw + hw & zc >= bands(b, 1) & zc <= bands(b, 2)); O(k, b) = 1 / numel(k); end
    nat = (O' * cn)'; need = max(Gobs - nat, 0);
    [zz, prof, topG, botG, zObs] = profileAt(B, cn, xw, hw, g0, Gobs);
    topc = find(abs(B.xs - xw) <= hw & B.zs - B.top < 5); h = vdt_flux(op, cn, 0); h0 = mean(h(topc));
    Fz = rg_frozen(s, op, cn, 0, P.dty); E = rg_principal(Fz.T, op.store, 0);
    Tst = nan(1, nb); eb = 1 - cn;
    if any(need > 0)
        G = rg_aged(Fz, O, ages);
        for b = 1:nb, if need(b) > 0, Tst(b) = lastAbove(ages, (squeeze(G(:, b, :))' * eb)', need(b)); end, end
    end
    % toe: farthest column with half seawater at the base of the aquifer
    half = B.xs(cn >= 0.5); toe = 0; if ~isempty(half), toe = max(half); end
    r = struct('tag', tag, 'Qin', B.Qin, 'N', N, 'L', Z.L, 'ground', g0, 'gapStored', B.gapStored, 'gapNewton', B.gapNewton, 'nat', nat, 'need', need, 'zObs', zObs, ...
               'top', topG, 'bot', botG, 'head', h0, 'efold', E.efold, 'Tstar', Tst, 'toe', toe, 'zz', zz, 'prof', prof);
    say(lg, 'member %s: inflow %.3f m2/d, %d cells, section of %.0f m; residual of the stored state %.1e\n', tag, B.Qin, N, Z.L, B.gapStored);
    say(lg, '   well 340 at %d m from the open coast: aquifer %.0f to %.0f m below ground; natural state in the three bands %s; reaches %.4f at %.0f m below ground;\n', xw, topG, botG, mat2str(nat, 3), Gobs, zObs);
    say(lg, '   head at the top of the aquifer %.2f m; toe (half seawater) %.0f m from the coast; e-folding time %.1f y; part left open %s, largest age of a relic in the gravel %s y\n', ...
        h0, toe, E.efold, mat2str(need, 3), mat2str(round(Tst)));
    % wells of known depth
    vol = op.store; mean_ = nan(1, nw); max_ = nan(1, nw);
    for w = 1:nw
        col = abs(B.xs - dist(w)) <= hw; if ~any(col), continue; end
        z0 = ztop(w); if isnan(z0), z0 = mean(B.top(col)) + g0; end
        k = col & zc >= z0 - 2.5 & zc <= zbot(w) + 2.5; if ~any(k), continue; end
        mean_(w) = sum(vol(k) .* cn(k)) / sum(vol(k)); max_(w) = max(cn(k));
    end
    r.clMean = CLF + mean_ * (CLS - CLF); r.clMax = CLF + max_ * (CLS - CLF);
    say(lg, '   wells %s at %s m: chloride (mg/L), mean over the interval %s; largest %s; measured or class limit %s\n', strjoin(names, ', '), mat2str(dist), ...
        mat2str(round(r.clMean)), mat2str(round(r.clMax)), mat2str(round(obs)));
    % coastal wells and well 275
    cw = struct('name', {}, 'x', {}, 'G', {}, 'top', {}, 'zObs', {}, 'zz', {}, 'prof', {}, 'f40', {}, 'f50', {}, 'bands', {});
    for i = 1:numel(coast)
        W = coast(i); Gw = W.G; if isnan(Gw), Gw = 0.02; end
        [zz2, prof2, top2, ~, zO] = profileAt(B, cn, W.x, hw, g0, Gw);
        fb = zeros(1, nb); for b = 1:nb, k = abs(B.xs - W.x) <= hw & zc >= bands(b, 1) & zc <= bands(b, 2); fb(b) = mean(cn(k)); end
        f40 = interp1(zz2, prof2, 40, 'linear', NaN); if isnan(f40), f40 = prof2(1); end
        f50 = interp1(zz2, prof2, 50, 'linear', NaN);
        cw(end + 1) = struct('name', W.name, 'x', W.x, 'G', W.G, 'top', top2, 'zObs', zO, 'zz', zz2, 'prof', prof2, 'f40', f40, 'f50', f50, 'bands', fb); %#ok<AGROW>
        say(lg, '   well %s at %d m from the open coast: top of the aquifer %.0f m; natural state at the top cell %.4f (%.0f mg/L), at 50 m %.4f, in the three bands %s; reaches %.4f at %.0f m below ground\n', ...
            W.name, W.x, top2, prof2(1), CLF + prof2(1) * (CLS - CLF), f50, mat2str(fb, 3), Gw, zO);
    end
    r.coast = cw;
    R.(tag) = r;
    fid = fopen(fullfile(here, 'res_fk', 'fk3_open.json'), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
end
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function [zz, prof, topG, botG, zObs] = profileAt(B, cn, xw, hw, g0, G)
%PROFILEAT Natural state against depth below ground in the columns within hw of xw, and the depth at which it reaches G.
col = abs(B.xs - xw) <= hw; zz = unique(B.zs(col)); prof = zeros(size(zz));
for i = 1:numel(zz), prof(i) = mean(cn(col & B.zs == zz(i))); end
topG = mean(B.top(col)) + g0; botG = mean(B.bot(col)) + g0;
k = find(prof >= G, 1, 'first');
if isempty(k), zObs = NaN; elseif k == 1, zObs = zz(1) + g0; else
    zObs = g0 + zz(k - 1) + (zz(k) - zz(k - 1)) * (log(G) - log(max(prof(k - 1), 1e-300))) / (log(prof(k)) - log(max(prof(k - 1), 1e-300)));
end
zz = zz + g0;
end

function [c, k] = steady(s, op, c)
%STEADY Steady state by implicit steps of growing length and a final Newton solve.
dt = 10; k = 0;
while dt < 3e8 && k < 800
    [c1, in] = vdt_step(s, op, c, dt, 0, c); k = k + 1;
    if in.ok && all(isfinite(c1)), c = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
    if dt < 1e-2, error('rg:fk3', 'no steady state'); end
end
[c1, in] = vdt_step(s, op, c, Inf, 0, c);
if ~in.ok, error('rg:fk3', 'steady Newton solve failed'); end
c = min(max(c1, 0), 1);
end

function T = lastAbove(t, v, level)
%LASTABOVE Time after which the series stays below the level (linear interpolation in the logarithm of the value).
k = find(v >= level, 1, 'last');
if isempty(k), T = 0; elseif k == numel(t), T = Inf;
else
    a = log(max(v(k), 1e-300)); b = log(max(v(k + 1), 1e-300)); f = (a - log(level)) / max(a - b, 1e-300);
    T = t(k) + min(max(f, 0), 1) * (t(k + 1) - t(k));
end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
