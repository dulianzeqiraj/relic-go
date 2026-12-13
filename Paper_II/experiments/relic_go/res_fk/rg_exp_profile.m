function rg_exp_profile()
%RG_EXP_PROFILE The first gravel layer with the geometry of the hydrogeological profile of 1999 (digitised
%   from the map). The layer is open to the sea at the coast (the case most favourable to a
%   present wedge) and carries a share of the calibrated inflow. For both readings of the horizontal scale and a
%   range of through-flows: the natural steady state, the chloride that the present wedge gives at the five wells of
%   the profile over the drawn gravel interval, the slowest flushing mode and the largest age at which a relic in
%   the gravel can still supply the lower limit of the chloride class observed at each well.
%   Writes out/rg_profile.mat, out/log_profile.txt and res_fk/profile_geom.json.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par(); C = fkcl_config();
lg = fopen(fullfile(out, 'log_profile.txt'), 'w'); T0 = tic;
cols = [100 96.5 138.0; 200 91.8 131.6; 300 88.1 125.5; 400 83.7 117.4; 500 79.6 111.3; 600 74.9 106.6; 700 69.8 104.3; 800 66.8 98.5; ...
        900 63.1 88.1; 1000 52.0 75.9; 1100 39.1 63.4; 1160 31.7 57.4; 1200 28.0 52.6; 1300 25.6 40.5; 1400 29.0 35.4];
coast = 88; mpp = [5.0 6.8]; wpx = [410 622 943 1118 1330]; wname = {'389', '345', '388', '505', '355'};
clLow = [500 500 400 300 0]; clHigh = [Inf Inf 500 400 200];                 % chloride classes of 1999 (mg/L)
Z50 = load(fullfile(out, 'fk_section_p50.mat')); Qcal = Z50.Qin; Kcal = median(Z50.Kcol);
Sobs = fk_obs(); Clf = Sobs.CLF; Cls = Sobs.CLS; fr = @(cl) (cl - Clf) / (Cls - Clf);
qs = [1 0.5 0.2 0.1 0.05 0.02]; nq = numel(qs); ages = 0:6000; dx = 100; dz = 2;
say(lg, 'calibrated inflow of the median member %.3f m2/d, hydraulic conductivity %.1f m/d; layer open to the sea at the coast; cells %d m by %d m\n', Qcal, Kcal, dx, dz);
res = struct('scale', {}, 'q', {}, 'Q', {}, 'toe', {}, 'cl', {}, 'head', {}, 'efold', {}, 'Tstar', {}, 'N', {}, 'L', {}, 'xw', {}, 'thick', {}, 'ok', {});
keep = struct();
for a = 1:2
    x = (cols(:, 1) - coast) * mpp(a); L = floor(x(end) / dx) * dx; xe = 0:dx:L; xc = 0.5 * (xe(1:end - 1) + xe(2:end));
    top = interp1(x, cols(:, 2), xc, 'linear', 'extrap'); bot = interp1(x, cols(:, 3), xc, 'linear', 'extrap');
    top(xc < x(1)) = cols(1, 2); bot(xc < x(1)) = cols(1, 3);
    ze = (floor(min(top) / dz) * dz:dz:ceil(max(bot) / dz) * dz)';
    xw = (wpx - coast) * mpp(a);
    for b = 1:nq
        so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'Qin', qs(b) * Qcal, 'mode', 'field');
        s = fkcl_vd_init(xe, ze, top, bot, Kcal * ones(size(xc)), so);
        xs = reshape(s.xc(s.ii), [], 1); zs = reshape(s.zc(s.jj), [], 1); N = s.N;
        O = zeros(N, 5); for w = 1:5, [~, ic] = min(abs(xc - xw(w))); k = find(abs(xs - xc(ic)) < 1); O(k, w) = 1 / numel(k); end
        op = vdt_ops(s, find(O(:, 2) > 0));
        if b == 1, c = zeros(N, 1); end                    % continuation in the inflow: start from the state of the larger flow
        dt = 10; k = 0; ok = true;
        while dt < 3e8 && k < 600
            [c1, in] = vdt_step(s, op, c, dt, 0, c); k = k + 1;
            if in.ok && all(isfinite(c1)), c = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
            if dt < 1e-2, ok = false; break; end
        end
        if ok, [c1, in] = vdt_step(s, op, c, Inf, 0, c); if in.ok, c = min(max(c1, 0), 1); else, ok = false; end, end
        % toe: farthest column whose deepest cell holds at least half seawater
        toe = 0; for i = 1:numel(xc), kk = find(abs(xs - xc(i)) < 1); [~, j] = max(zs(kk)); if c(kk(j)) >= 0.5, toe = xc(i) + dx / 2; end, end
        h = vdt_flux(op, c, 0); topc = find(abs(zs - interp1(xc, top, xs)) <= dz); hin = mean(h(xs > L - dx));
        Fy = rg_frozen(s, op, c, 0, P.dty); E = rg_principal(Fy.T, op.store, 0);
        G = rg_aged(Fy, O, ages); eb = 1 - c; cap = zeros(numel(ages), 5); for w = 1:5, cap(:, w) = squeeze(G(:, w, :))' * eb; end
        nat = (O' * c)'; cl = Clf + nat * (Cls - Clf); need = max(fr(clLow) - nat, 0); Ts = nan(1, 5);
        for w = 1:4
            if need(w) == 0, Ts(w) = Inf; else, kk = find(cap(:, w) >= need(w), 1, 'last'); if isempty(kk), Ts(w) = 0; elseif kk == numel(ages), Ts(w) = Inf; else, Ts(w) = ages(kk); end, end
        end
        r = struct('scale', mpp(a), 'q', qs(b), 'Q', qs(b) * Qcal, 'toe', toe, 'cl', cl, 'head', hin, 'efold', E.efold, 'Tstar', Ts, 'N', N, 'L', L, 'xw', xw, ...
                   'thick', (O' * (interp1(xc, bot - top, xs)))', 'ok', ok);
        res(end + 1) = r; %#ok<AGROW>
        say(lg, 'scale %.1f m/px, through-flow %.2f of the calibrated inflow (%.3f m2/d): N %d, converged %d, toe %.0f m, head at the landward end %.1f m, e-folding time %.0f y;\n   chloride of the present wedge at wells %s: %s mg/L (classes of 1999: >500, >500, 400-500, 300-400, <200);\n   largest age of a relic in the gravel that still supplies the lower class limit: %s y\n', ...
            mpp(a), qs(b), r.Q, N, ok, toe, hin, E.efold, strjoin(wname, ', '), mat2str(round(cl)), mat2str(Ts(1:4)));
        if abs(qs(b) - 0.2) < 1e-9 || abs(qs(b) - 1) < 1e-9 || abs(qs(b) - 0.05) < 1e-9
            tagk = sprintf('s%d_q%d', round(10 * mpp(a)), round(100 * qs(b)));
            keep.(tagk) = struct('xs', xs, 'zs', zs, 'c', c, 'xe', xe, 'ze', ze, 'top', top, 'bot', bot, 'xw', xw, 'cap', cap(1:10:end, :), 'ages', ages(1:10:end));
        end
    end
end
% through-flow below which the present wedge reaches the lower class limit at the wells (interpolation in log q)
lim = nan(2, 4);
for a = 1:2
    rr = res([res.scale] == mpp(a)); q = [rr.q]; cl = reshape([rr.cl], 5, [])';
    for w = 1:4
        v = cl(:, w); k = find(v >= clLow(w), 1, 'first');
        if isempty(k), lim(a, w) = 0; elseif k == 1, lim(a, w) = Inf; else
            lim(a, w) = exp(log(q(k - 1)) + (log(q(k)) - log(q(k - 1))) * (log(clLow(w)) - log(v(k - 1))) / (log(v(k)) - log(v(k - 1))));
        end
    end
    say(lg, 'scale %.1f: share of the calibrated inflow below which the present wedge reaches the lower class limit at wells 389, 345, 388, 505: %s\n', mpp(a), mat2str(lim(a, :), 3));
end
save('-v7', fullfile(out, 'rg_profile.mat'), 'res', 'keep', 'cols', 'coast', 'mpp', 'wpx', 'wname', 'clLow', 'clHigh', 'Qcal', 'Kcal', 'qs', 'lim');
J = struct('res', res, 'lim', lim, 'Qcal', Qcal, 'Kcal', Kcal, 'qs', qs, 'wells', {wname}, 'clLow', clLow, 'dx', dx, 'dz', dz);
fid = fopen(fullfile(here, 'res_fk', 'profile_geom.json'), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
