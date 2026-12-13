function rg_exp_fk3forget()
%RG_EXP_FK3FORGET Fushe-Kuqe: the interval of Theorem 3 of Paper I for a repeated analysis.
%   A sample of 2001 and a second sample of the same screen 25 years later, under the natural flow: for a relic that
%   is m years old in 2001, the ratio of its part in the second sample to its part in the first lies in
%   [min_i g_{m+25,i}/g_{m,i}, max_i g_{m+25,i}/g_{m,i}], g_m = (M')^m o, and tends to theta^25. Proposition 3 of Paper I
%   sharpens the interval with the datum (the part that the wedge leaves open) and the envelope (seawater on top
%   of the natural state). Computed (A) for the three sections at the mapped distance of the central well, three
%   depth bands, and for constant inflows of 0.5 and 0.8 times the calibrated one; (B) for the first gravel layer
%   of the 1999 profile as a separate model, at wells 345, 388 and 505, for four through-flows and both readings
%   of the horizontal scale. Writes res_fk/fk3_forget.json and out/log_fk3forget.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par(); C = fkcl_config();
lg = fopen(fullfile(out, 'log_fk3forget.txt'), 'w'); T0 = tic;
Sobs = fk_obs(); Gobs = Sobs.G.w340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1); lagY = 25;
show = [0 10 25 50 75 100 125 150 200 250 300 400 500 750 1000 1500 2000 3000]; Amax = 3000;
R = struct('Gobs', Gobs, 'lag', lagY, 'ages', show, 'bands', bands);
cases = {'p05', 1; 'p50', 1; 'p95', 1; 'p50', 0.8; 'p50', 0.5; 'p05', 0.5};
A = struct('tag', {}, 'q', {}, 'nat', {}, 'need', {}, 'efold', {}, 'limit', {}, 'lo', {}, 'hi', {}, 'cap', {}, 'vlo', {}, 'vhi', {}, 'Tstar', {}, ...
           'ageBelow1', {}, 'ageBelow97', {}, 'ageNear', {}, 'curveAges', {}, 'curveLo', {}, 'curveHi', {});
for ic = 1:size(cases, 1)
    tag = cases{ic, 1}; qm = cases{ic, 2};
    Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
    B = rg_fk_section(tag, [xw - hw, xw + hw, bands(2, 1) - g0, bands(2, 2) - g0], qm); N = B.op.N; cn = B.cn;
    O = zeros(N, nb);
    for b = 1:nb, k = find(B.xs >= xw - hw & B.xs <= xw + hw & B.zs >= bands(b, 1) - g0 & B.zs <= bands(b, 2) - g0); O(k, b) = 1 / numel(k); end
    F = rg_frozen(B.s, B.op, cn, 0, P.dty); E = rg_principal(F.T, B.op.store, 0);
    theta = 1 / (1 + E.nu * P.dty); lim = theta^lagY;
    r = forget(F, O, 1 - cn, max(Gobs - (O' * cn)', 0), Amax, lagY, show);
    r.tag = tag; r.q = qm; r.nat = (O' * cn)'; r.need = max(Gobs - r.nat, 0); r.efold = E.efold; r.limit = lim;
    r.ageNear = nan(1, nb); for b = 1:nb, r.ageNear(b) = firstStay(r.hiAll(:, b) <= lim * 1.05 & r.loAll(:, b) >= lim / 1.05); end
    r = rmfield(r, {'hiAll', 'loAll'});
    A(end + 1) = orderfields(r, A); %#ok<AGROW>
    say(lg, '%s, inflow %.2f of the calibrated one: natural %s, relic needed %s, e-folding time %.1f y, limit of the ratio after %d y %.4f\n', ...
        tag, qm, mat2str(r.nat, 3), mat2str(r.need, 3), E.efold, lagY, lim);
    for b = 1:nb
        say(lg, '   band %d-%d m, ages %s y:\n      Theorem 3   lower %s\n                  upper %s\n      with the datum and the envelope (Proposition 3), ratio of the relic part: lower %s\n                  upper %s\n', ...
            bands(b, 1), bands(b, 2), mat2str(show), mat2str(r.lo(:, b)', 3), mat2str(r.hi(:, b)', 3), mat2str(r.vlo(:, b)', 3), mat2str(r.vhi(:, b)', 3));
        say(lg, '      largest age of the relic %g y; every relic at least %g y old falls (upper end below 1), at least %g y: by 3%% or more; within 5%% of the limit from %g y\n', ...
            r.Tstar(b), r.ageBelow1(b), r.ageBelow97(b), r.ageNear(b));
    end
end
R.sections = A;

% ---------------------------------------------------------------- (B) the first gravel layer of the 1999 profile
cols = [100 96.5 138.0; 200 91.8 131.6; 300 88.1 125.5; 400 83.7 117.4; 500 79.6 111.3; 600 74.9 106.6; 700 69.8 104.3; 800 66.8 98.5; ...
        900 63.1 88.1; 1000 52.0 75.9; 1100 39.1 63.4; 1160 31.7 57.4; 1200 28.0 52.6; 1300 25.6 40.5; 1400 29.0 35.4];
coast = 88; mpp = [5.0 6.8]; wpx = [622 943 1118]; wname = {'345', '388', '505'}; clLow = [500 400 300];
Z50 = load(fullfile(out, 'fk_section_p50.mat')); Qcal = Z50.Qin; Kcal = median(Z50.Kcol);
Clf = Sobs.CLF; Cls = Sobs.CLS; fr = @(cl) (cl - Clf) / (Cls - Clf);
qs = [1 0.5 0.2 0.1 0.05 0.02]; dx = 100; dz = 2; AmaxL = 6000;
showL = [0 25 50 100 150 200 300 400 500 750 1000 1500 2000 3000 4000 6000];
Lr = struct('scale', {}, 'q', {}, 'nat', {}, 'need', {}, 'efold', {}, 'limit', {}, 'lo', {}, 'hi', {}, 'cap', {}, 'vlo', {}, 'vhi', {}, 'Tstar', {}, ...
            'ageBelow1', {}, 'ageBelow97', {}, 'ageNear', {}, 'curveAges', {}, 'curveLo', {}, 'curveHi', {});
for a = 1:2
    x = (cols(:, 1) - coast) * mpp(a); L = floor(x(end) / dx) * dx; xe = 0:dx:L; xc = 0.5 * (xe(1:end - 1) + xe(2:end));
    top = interp1(x, cols(:, 2), xc, 'linear', 'extrap'); bot = interp1(x, cols(:, 3), xc, 'linear', 'extrap');
    top(xc < x(1)) = cols(1, 2); bot(xc < x(1)) = cols(1, 3);
    ze = (floor(min(top) / dz) * dz:dz:ceil(max(bot) / dz) * dz)'; xwl = (wpx - coast) * mpp(a);
    for b = 1:numel(qs)
        so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'Qin', qs(b) * Qcal, 'mode', 'field');
        s = fkcl_vd_init(xe, ze, top, bot, Kcal * ones(size(xc)), so);
        xs = reshape(s.xc(s.ii), [], 1); N = s.N;
        O = zeros(N, 3); for w = 1:3, [~, i1] = min(abs(xc - xwl(w))); k = find(abs(xs - xc(i1)) < 1); O(k, w) = 1 / numel(k); end
        op = vdt_ops(s, find(O(:, 1) > 0));
        if b == 1, c = zeros(N, 1); end
        dt = 10; k = 0; ok = true;
        while dt < 3e8 && k < 600
            [c1, in] = vdt_step(s, op, c, dt, 0, c); k = k + 1;
            if in.ok && all(isfinite(c1)), c = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
            if dt < 1e-2, ok = false; break; end
        end
        if ok, [c1, in] = vdt_step(s, op, c, Inf, 0, c); if in.ok, c = min(max(c1, 0), 1); else, ok = false; end, end
        if ~ok, error('rg:fk3', 'thin layer, scale %g, share %g: no steady state', mpp(a), qs(b)); end
        if qs(b) > 0.25, continue; end
        F = rg_frozen(s, op, c, 0, P.dty); E = rg_principal(F.T, op.store, 0); theta = 1 / (1 + E.nu * P.dty); lim = theta^lagY;
        nat = (O' * c)'; need = max(fr(clLow) - nat, 0);
        r = forget(F, O, 1 - c, need, AmaxL, lagY, showL);
        r.scale = mpp(a); r.q = qs(b); r.nat = nat; r.need = need; r.efold = E.efold; r.limit = lim;
        r.ageNear = nan(1, 3); for w = 1:3, r.ageNear(w) = firstStay(r.hiAll(:, w) <= lim * 1.05 & r.loAll(:, w) >= lim / 1.05); end
        r = rmfield(r, {'hiAll', 'loAll'});
        Lr(end + 1) = orderfields(r, Lr); %#ok<AGROW>
        say(lg, 'thin layer, scale %.1f m/px, %.0f%% of the calibrated inflow: natural at wells %s %s, relic needed %s, e-folding time %.1f y, limit of the ratio %.4f\n', ...
            mpp(a), 100 * qs(b), strjoin(wname, ', '), mat2str(nat, 3), mat2str(need, 3), E.efold, lim);
        for w = 1:3
            say(lg, '   well %s, ages %s y:\n      Theorem 3   lower %s\n                  upper %s\n      Proposition 3: lower %s\n                  upper %s\n      largest age %g y; falls for every relic at least %g y old, by 3%% or more from %g y; within 5%% of the limit from %g y\n', ...
                wname{w}, mat2str(showL), mat2str(r.lo(:, w)', 3), mat2str(r.hi(:, w)', 3), mat2str(r.vlo(:, w)', 3), mat2str(r.vhi(:, w)', 3), r.Tstar(w), r.ageBelow1(w), r.ageBelow97(w), r.ageNear(w));
        end
    end
end
R.layer = Lr; R.layerAges = showL; R.layerWells = {wname};
fid = fopen(fullfile(here, 'res_fk', 'fk3_forget.json'), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function r = forget(F, O, ebar, need, Amax, lagY, show)
%FORGET Ratio interval of Theorem 3 and bounds of Proposition 3 of Paper I against the age of the relic. The pulled-back
%   weights are kept scaled to a largest entry of one, with the logarithm of the scale, so that old ages do not
%   underflow.
N = size(O, 1); nO = size(O, 2); nT = Amax + lagY + 1;
[L, U, Pp, Qq] = lu(F.A');
G = zeros(N, nO, nT); lsc = zeros(nO, nT); g = O; ls = zeros(nO, 1);
for m = 1:nT
    mx = max(g, [], 1); g = bsxfun(@rdivide, g, mx); ls = ls + log(mx(:));
    G(:, :, m) = g; lsc(:, m) = ls;
    g = bsxfun(@times, F.S, Qq * (U \ (L \ (Pp * g))));
end
lo = nan(Amax + 1, nO); hi = lo; cap = lo; vlo = lo; vhi = lo; tiny = 1e-250;
for j = 1:nO
    for m = 0:Amax
        a = G(:, j, m + 1); p = G(:, j, m + 1 + lagY); sc = exp(lsc(j, m + 1 + lagY) - lsc(j, m + 1)); sa = exp(lsc(j, m + 1));
        ok = a > tiny;
        if m == 0, ok = a > 0; end
        rr = sc * p(ok) ./ a(ok); lo(m + 1, j) = min(rr); hi(m + 1, j) = max(rr);
        if m == 0 || any(~ok & p > tiny), hi(m + 1, j) = Inf; end        % cells that reach only the later sample
        cap(m + 1, j) = sa * (a' * ebar);
        if need(j) > 0 && cap(m + 1, j) >= need(j)
            a2 = max(a, 1e-300);
            vhi(m + 1, j) = sc * sa * rg_knap(p, a2, need(j) / sa, ebar, 'max') / need(j);
            vlo(m + 1, j) = sc * sa * rg_knap(p, a2, need(j) / sa, ebar, 'min') / need(j);
        end
    end
end
r.hiAll = hi; r.loAll = lo;
r.lo = lo(show(show <= Amax) + 1, :); r.hi = hi(show(show <= Amax) + 1, :); r.cap = cap(show(show <= Amax) + 1, :);
r.vlo = vlo(show(show <= Amax) + 1, :); r.vhi = vhi(show(show <= Amax) + 1, :);
r.Tstar = nan(1, nO); r.ageBelow1 = nan(1, nO); r.ageBelow97 = nan(1, nO);
for j = 1:nO
    if need(j) > 0, k = find(cap(:, j) >= need(j), 1, 'last'); if isempty(k), r.Tstar(j) = 0; elseif k == Amax + 1, r.Tstar(j) = Inf; else, r.Tstar(j) = k - 1; end, end
    r.ageBelow1(j) = firstStay(hi(:, j) < 1); r.ageBelow97(j) = firstStay(hi(:, j) <= 0.97);
end
st = max(1, round(Amax / 300)); r.curveAges = 0:st:Amax; r.curveLo = lo(1:st:end, :); r.curveHi = hi(1:st:end, :);
end

function a = firstStay(ok)
%FIRSTSTAY First age (index minus one) from which the condition holds for good; NaN if it does not hold at the end.
ok = ok(:)'; if ~ok(end), a = NaN; return; end
k = find(~ok, 1, 'last'); if isempty(k), a = 0; else, a = k; end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
