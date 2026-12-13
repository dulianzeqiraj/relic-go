function rg_exp_profile_pump()
%RG_EXP_PROFILE_PUMP The first gravel layer with the geometry of the profile of 1999: pumping alone.
%   The layer is open to the sea at the coast. A line of wells at the position of well 345 pumps from 1965 to 1999.
%   For two readings of the scale and two through-flows: the pumping that brings the lower limit of the chloride
%   class of 1999 to well 345, the head needed at the well, and the sodium deviation with Gaines-Thomas exchange.
%   Writes out/log_profile_pump.txt and res_fk/profile_pump.json.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par(); C = fkcl_config();
lg = fopen(fullfile(out, 'log_profile_pump.txt'), 'w'); T0 = tic;
cols = [100 96.5 138.0; 200 91.8 131.6; 300 88.1 125.5; 400 83.7 117.4; 500 79.6 111.3; 600 74.9 106.6; 700 69.8 104.3; 800 66.8 98.5; ...
        900 63.1 88.1; 1000 52.0 75.9; 1100 39.1 63.4; 1160 31.7 57.4; 1200 28.0 52.6; 1300 25.6 40.5; 1400 29.0 35.4];
coast = 88; mpp = [5.0 6.8]; wpx = 622;                    % well 345
Z50 = load(fullfile(out, 'fk_section_p50.mat')); Qcal = Z50.Qin; Kcal = median(Z50.Kcol);
Sobs = fk_obs(); Clf = Sobs.CLF; Cls = Sobs.CLS; Gt = (500 - Clf) / (Cls - Clf);
ex = Sobs.ex; cecs = [20 60 200 600];
qs = [1 0.2]; dx = 100; dz = 2; n = 136; dts = 365.25 / 4 * ones(1, n); mgrid = [0.02 0.05 0.1 0.2 0.4 0.8 1.6 3.2];
res = struct('scale', {}, 'q', {}, 'mult', {}, 'Qw', {}, 'sample', {}, 'h0', {}, 'hMin', {}, 'rel', {}, 'incMin', {}, 'incMax', {}, 'evals', {}, 'xw', {}, 'err', {});
for a = 1:2
    x = (cols(:, 1) - coast) * mpp(a); L = floor(x(end) / dx) * dx; xe = 0:dx:L; xc = 0.5 * (xe(1:end - 1) + xe(2:end));
    top = interp1(x, cols(:, 2), xc, 'linear', 'extrap'); bot = interp1(x, cols(:, 3), xc, 'linear', 'extrap');
    top(xc < x(1)) = cols(1, 2); bot(xc < x(1)) = cols(1, 3);
    ze = (floor(min(top) / dz) * dz:dz:ceil(max(bot) / dz) * dz)'; xw = (wpx - coast) * mpp(a);
    for b = 1:numel(qs)
        so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'Qin', qs(b) * Qcal, 'mode', 'field');
        s = fkcl_vd_init(xe, ze, top, bot, Kcal * ones(size(xc)), so);
        xs = reshape(s.xc(s.ii), [], 1); N = s.N; [~, ic] = min(abs(xc - xw)); wc = find(abs(xs - xc(ic)) < 1);
        op = vdt_ops(s, wc); o = op.w; Bb = struct('s', s, 'op', op);
        if b == 1, c = zeros(N, 1); end
        dt = 10; k = 0;
        while dt < 3e8 && k < 600
            [c1, in] = vdt_step(s, op, c, dt, 0, c); k = k + 1;
            if in.ok && all(isfinite(c1)), c = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
        end
        [c1, in] = vdt_step(s, op, c, Inf, 0, c); if in.ok, c = min(max(c1, 0), 1); end
        cn = c; h0 = vdt_flux(op, cn, 0); h0 = mean(h0(wc));
        fun = @(m) lastSample(s, op, cn, dts, m * Qcal * ones(1, n), o);
        [m, ne] = findMult(fun, Gt, mgrid, o' * cn);
        r = struct('scale', mpp(a), 'q', qs(b), 'mult', m, 'Qw', m * Qcal, 'sample', NaN, 'h0', h0, 'hMin', NaN, 'rel', nan(1, numel(cecs)), 'incMin', NaN, 'incMax', NaN, 'evals', ne, 'xw', xw, 'err', NaN);
        if isfinite(m)
            H.A = cell(1, n); H.St = zeros(N, n); H.b = zeros(N, n); H.C = zeros(N, n); H.c0 = cn; H.n = n; H.nAge = 0; hh = zeros(1, n); cc = cn;
            for k = 1:n
                cold = cc; [cc, in] = vdt_step(s, op, cold, dts(k), m * Qcal, cold);
                if ~in.ok, error('rg:pp', 'step %d did not converge', k); end
                F = rg_frozen(s, op, cc, m * Qcal, dts(k)); H.A{k} = F.A; H.St(:, k) = F.S; H.b(:, k) = F.b; H.C(:, k) = cc;
                h = vdt_flux(op, cc, m * Qcal); hh(k) = mean(h(wc));
            end
            dC = diff([H.c0, H.C], 1, 2); r.sample = o' * H.C(:, end); r.hMin = min(hh); r.incMin = min(dC(:)); r.incMax = max(dC(:)); er = 0;
            for q = 1:numel(cecs), exq = ex; exq.cec = cecs(q); M = rg_exchange(Bb, H, exq, o, struct('keep', false)); r.rel(q) = M.direct / M.sample; er = max(er, M.err); end
            r.err = er;
        end
        res(end + 1) = r; %#ok<AGROW>
        say(lg, 'scale %.1f, through-flow %.2f of the calibrated inflow, well 345 at %.0f m: pumping %.3f of the calibrated inflow (%.2f m2/d) brings %.5f (500 mg/L = %.5f) by 1999; head at the well %.1f m naturally, lowest %.1f m;\n   increments of chloride %.2e..%.2e; sodium deviation over the seawater sodium of the sample for cec %s: %s (identity to %.1e); %d marches\n', ...
            mpp(a), qs(b), xw, m, m * Qcal, r.sample, Gt, h0, r.hMin, r.incMin, r.incMax, mat2str(cecs), mat2str(r.rel, 3), r.err, ne);
    end
end
J = struct('res', res, 'Gt', Gt, 'cecs', cecs, 'Qcal', Qcal);
fid = fopen(fullfile(here, 'res_fk', 'profile_pump.json'), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function v = lastSample(s, op, cn, dts, Qw, o)
try
    C = vdt_march(s, op, cn, dts, Qw); v = o' * C(:, end); if ~isfinite(v), v = NaN; end
catch
    v = NaN;
end
end

function [m, ne] = findMult(fun, G, mgrid, f0)
a = 0; fa = f0; b = NaN; fb = NaN; ne = 0;
for i = 1:numel(mgrid)
    v = fun(mgrid(i)); ne = ne + 1;
    if ~isfinite(v), break; end
    if v >= G, b = mgrid(i); fb = v; break; else, a = mgrid(i); fa = v; end
end
if ~isfinite(b), m = NaN; return; end
best = b; dbest = abs(log(fb / G));                       % the search returns a rate that was marched, never an interpolated one
for it = 1:40
    t = (log(G) - log(max(fa, 1e-300))) / (log(fb) - log(max(fa, 1e-300))); t = min(max(t, 0.1), 0.9);
    if mod(it, 3) == 0, t = 0.5; end                      % a bisection step every third time: the response is steep where the wedge arrives
    x = a + t * (b - a); v = fun(x); ne = ne + 1;
    if ~isfinite(v), break; end
    if abs(log(v / G)) < dbest, best = x; dbest = abs(log(v / G)); end
    if abs(v - G) < 2e-3 * G, break; end
    if v >= G, b = x; fb = v; else, a = x; fa = v; end
    if b - a < 1e-9, break; end
end
m = best;
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
