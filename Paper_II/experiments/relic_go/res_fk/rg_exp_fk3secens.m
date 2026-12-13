function rg_exp_fk3secens(set, ks)
%RG_EXP_FK3SECENS Fushe-Kuqe: variable-density sections for members spread evenly over the posterior of
%   the areal model (rg_ens_sections.m writes their inputs: 25 members at the percentiles 2, 6, ..., 98 of the
%   area of the deep wedge). set = 'el': calibration with the sea boundary at the lagoon shore, the central well
%   2050 m from the boundary; set = 'eo': calibration with the boundary at the open coast, the well 4080 m from it.
%   ks (default 1:25): members to run. For every member the steady state of the coupled model is reached from the
%   interface of the areal model by implicit steps of growing length and a Newton solve and is stored in the input
%   file. Read out: the natural state at the central well (three bands, depth at which the observed fraction is
%   reached, head, toe, e-folding time of the slowest mode, largest age of a relic in the gravel for the part left
%   open), the chloride at the wells of known depth, and the natural state at wells 503, 341 and 275.
%   Writes res_fk/fk3_secens_<set>.json (after every member) and out/log_fk3secens_<set>.txt.
if nargin < 2 || isempty(ks), ks = 1:25; end
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par(); C = fkcl_config();
lg = fopen(fullfile(out, ['log_fk3secens_', set, '.txt']), 'a'); T0 = tic;
Sobs = fk_obs(); Gobs = Sobs.G.w340; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
CLS = Sobs.CLS; CLF = Sobs.CLF; Amax = 1500;
F = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
names = {'P6', 'P8', 'P10', 'P12', 'P17', '345', '388', '505'}; nw = numel(names);
k3 = [2 3 4]; ztop = [nan(1, 5), F.profile.wtop(k3)']; zbot = [F.pwells.depth(:)', F.profile.wbase(k3)'];
obs = [F.pwells.cl(:)', 500 400 300];
switch set
    case 'el', xw = 2050; dist = round(1000 * [F.pwells.dist(:)', F.profEns.dist(:)']); xc = [1050 400 110];
    case 'eo', xw = 4080; dist = [2010 3910 5240 6680 8170, round(1000 * F.profEns.dist(:)')]; xc = [1670 2410 1880];
    otherwise, error('rg:fk3', 'unknown set %s', set);
end
Gc = [Sobs.G.w503 Sobs.G.w341 NaN]; cname = {'503', '341', '275'};
fj = fullfile(here, 'res_fk', ['fk3_secens_', set, '.json']);
if exist(fj, 'file'), R = jsondecode(fileread(fj)); if ~isfield(R, 'mem'), R.mem = struct(); end
else, R = struct('set', set, 'xw', xw, 'Gobs', Gobs, 'bands', bands, 'names', {names}, 'dist', dist, 'obs', obs, 'xc', xc, 'mem', struct()); end
for k = ks(:)'
    tag = sprintf('%s%02d', set, k); f = fullfile(out, ['fk_section_', tag, '.mat']); t1 = tic;
    try
        Z = load(f); g0 = Z.ground;
        if ~isfield(Z, 'conv')
            so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'Qin', Z.Qin, 'mode', 'field');
            s = fkcl_vd_init(Z.xe(:)', Z.ze(:), Z.top(:)', Z.bot(:)', Z.Kcol(:)', so); op = vdt_ops(s, 1);
            c0 = Z.c(s.act); c = steady(s, op, min(max(c0(:), 0), 1));
            cc = Z.c; cc(s.act) = c; Z.c_guess = Z.c; Z.c = cc; Z.conv = 1; save('-v7', f, '-struct', 'Z');
        end
        B = rg_fk_section(tag, [xw - hw, xw + hw, bands(2, 1) - g0, bands(2, 2) - g0]);
        s = B.s; op = B.op; N = op.N; cn = B.cn; zc = B.zs + g0;
        O = zeros(N, nb);
        for b = 1:nb, kk = find(B.xs >= xw - hw & B.xs <= xw + hw & zc >= bands(b, 1) & zc <= bands(b, 2)); O(kk, b) = 1 / numel(kk); end
        nat = (O' * cn)'; need = max(Gobs - nat, 0);
        [~, ~, topG, botG, zObs] = profileAt(B, cn, xw, hw, g0, Gobs);
        topc = find(abs(B.xs - xw) <= hw & B.zs - B.top < 5); h = vdt_flux(op, cn, 0); h0 = mean(h(topc));
        Fz = rg_frozen(s, op, cn, 0, P.dty); E = rg_principal(Fz.T, op.store, 0);
        % largest age of a relic in the gravel for the part left open (envelope: seawater on top of the natural state)
        Tst = nan(1, nb);
        if any(need > 0)
            [Lf, Uf, Pf, Qf] = lu(Fz.A'); g = O; eb = 1 - cn; cap0 = eb' * g; done = need <= 0;
            for a = 1:Amax
                g = bsxfun(@times, Fz.S, Qf * (Uf \ (Lf \ (Pf * g)))); cap1 = eb' * g;
                for b = find(~done)
                    if cap1(b) < need(b)
                        fr = (log(max(cap0(b), 1e-300)) - log(need(b))) / max(log(max(cap0(b), 1e-300)) - log(max(cap1(b), 1e-300)), 1e-300);
                        Tst(b) = a - 1 + min(max(fr, 0), 1); done(b) = true;
                    end
                end
                cap0 = cap1; if all(done), break; end
            end
            Tst(~done) = Inf;
        end
        half = B.xs(cn >= 0.5); toe = 0; if ~isempty(half), toe = max(half); end
        vol = op.store; mean_ = nan(1, nw); max_ = nan(1, nw);
        for w = 1:nw
            col = abs(B.xs - dist(w)) <= hw; if ~any(col), continue; end
            z0 = ztop(w); if isnan(z0), z0 = mean(B.top(col)) + g0; end
            kk = col & zc >= z0 - 2.5 & zc <= zbot(w) + 2.5; if ~any(kk), continue; end
            mean_(w) = sum(vol(kk) .* cn(kk)) / sum(vol(kk)); max_(w) = max(cn(kk));
        end
        ctop = nan(1, 3); czObs = nan(1, 3); cb = nan(3, nb);
        for i = 1:3
            Gw = Gc(i); if isnan(Gw), Gw = Sobs.G.w275; end
            [~, pr, ~, ~, zO] = profileAt(B, cn, xc(i), hw, g0, Gw); ctop(i) = pr(1); czObs(i) = zO;
            for b = 1:nb, kk = abs(B.xs - xc(i)) <= hw & zc >= bands(b, 1) & zc <= bands(b, 2); cb(i, b) = mean(cn(kk)); end
        end
        r = struct('ok', true, 'Qin', B.Qin, 'N', N, 'K', mean(Z.Kcol(:)), 'ground', g0, 'gap', B.gapStored, 'nat', nat, 'need', need, 'zObs', zObs, 'top', topG, 'bot', botG, ...
                   'head', h0, 'efold', E.efold, 'Tstar', Tst, 'toe', toe, 'clMean', CLF + mean_ * (CLS - CLF), 'clMax', CLF + max_ * (CLS - CLF), 'ctop', ctop, 'czObs', czObs, 'cb', cb);
        say(lg, '%s: inflow %.2f m2/d, K %.0f m/d; well 340 %s, reaches %.4f at %.0f m, head %.2f m, toe %.0f m, e-folding %.1f y, largest age %s y; wells %s mg/L (largest %s); 503/341/275 at the top %s (%.0f s)\n', ...
            tag, B.Qin, r.K, mat2str(nat, 3), Gobs, zObs, h0, toe, E.efold, mat2str(round(Tst)), mat2str(round(r.clMean)), mat2str(round(r.clMax)), mat2str(ctop, 3), toc(t1));
    catch err
        r = struct('ok', false, 'msg', err.message);
        say(lg, '%s: failed (%s)\n', tag, err.message);
    end
    R.mem.(tag) = r;
    fid = fopen(fj, 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
end
say(lg, 'set %s, members %s: done in %.0f s\n', set, mat2str(ks), toc(T0)); fclose(lg);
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

function c = steady(s, op, c)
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

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
