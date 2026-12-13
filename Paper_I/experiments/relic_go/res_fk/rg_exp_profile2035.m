function rg_exp_profile2035()
%RG_EXP_PROFILE2035 The first gravel layer of the 1999 profile from 1965 to 2035.
%   The geometry, the two readings of the scale, the two through-flows and the pumping rates are those of
%   rg_exp_profile_pump.m: a line of wells at well 345 pumps from 1965 at the rate that brings the lower limit of the
%   chloride class of 1999 to it in 1999. From 1999 three histories continue to 2035:
%     P  the wells keep pumping at that rate;
%     S  the pumping stops in 1999;
%     R  the salt of 1999 is a relic: in 1999 every cell holds the lower limit of its mapped class (the natural state
%        where that is more), and from then on the natural flow acts alone.
%   Read out once a year: the chloride at the five wells of the profile (mean over the gravel column at the mapped
%   distance, as in rg_exp_profile.m), the farthest distance from the coast at which the mean of a column still
%   holds 500 and 200 mg/L, and for S and R the first year in which a well holds less than 200 mg/L, the lowest
%   class limit of 1999, and the mean chloride of every column. The fields of every year are kept for the first
%   reading of the scale. Writes out/rg_profile2035.mat, out/log_profile2035.txt and res_fk/profile2035.json.
here = rg_setup(); out = fullfile(here, 'out'); C = fkcl_config();
lg = fopen(fullfile(out, 'log_profile2035.txt'), 'w'); T0 = tic;
cols = [100 96.5 138.0; 200 91.8 131.6; 300 88.1 125.5; 400 83.7 117.4; 500 79.6 111.3; 600 74.9 106.6; 700 69.8 104.3; 800 66.8 98.5; ...
        900 63.1 88.1; 1000 52.0 75.9; 1100 39.1 63.4; 1160 31.7 57.4; 1200 28.0 52.6; 1300 25.6 40.5; 1400 29.0 35.4];
coast = 88; mpp = [5.0 6.8]; wpx = [410 622 943 1118 1330]; wname = {'389', '345', '388', '505', '355'}; ipump = 2;
Z50 = load(fullfile(out, 'fk_section_p50.mat')); Qcal = Z50.Qin; Kcal = median(Z50.Kcol);
PP = jsondecode(fileread(fullfile(here, 'res_fk', 'profile_pump.json')));
Fg = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json'))); Pr = Fg.profile;
limpx = Pr.limx(:)' * 1000 / Pr.mpp(1);                    % class limits of 1999 (500, 400, 300, 200 mg/L) in pixels from the coast
lowcl = [Pr.limcl(:)', NaN];                                % lower limit of the class of a cell; NaN beyond the last limit (< 200 mg/L)
Sobs = fk_obs(); Clf = Sobs.CLF; Cls = Sobs.CLS; fr = @(cl) (cl - Clf) / (Cls - Clf); tocl = @(f) Clf + f * (Cls - Clf);
qs = [1 0.2]; dx = 100; dz = 2; dtq = 365.25 / 4; n1 = 136; n2 = 144;          % quarterly steps: 1965 to 1999, 1999 to 2035
years = 1965:2035; i99 = find(years == 1999);
say(lg, 'calibrated inflow of the median member %.3f m2/d, hydraulic conductivity %.1f m/d; quarterly steps, %d to 1999 and %d to 2035\n', Qcal, Kcal, n1, n2);
cases = struct('scale', {}, 'q', {}, 'mult', {}, 'Qw', {}, 'clP', {}, 'clS', {}, 'clR', {}, 'colP', {}, 'colS', {}, 'colR', {}, ...
               'xc', {}, 'frP', {}, 'frS', {}, 'frR', {}, ...
               'y200S', {}, 'y200R', {}, 'xw', {}, 'L', {});
keep = struct();
for a = 1:2
    x = (cols(:, 1) - coast) * mpp(a); L = floor(x(end) / dx) * dx; xe = 0:dx:L; xc = 0.5 * (xe(1:end - 1) + xe(2:end));
    top = interp1(x, cols(:, 2), xc, 'linear', 'extrap'); bot = interp1(x, cols(:, 3), xc, 'linear', 'extrap');
    top(xc < x(1)) = cols(1, 2); bot(xc < x(1)) = cols(1, 3);
    ze = (floor(min(top) / dz) * dz:dz:ceil(max(bot) / dz) * dz)'; xw = (wpx - coast) * mpp(a); xl = limpx * mpp(a);
    for b = 1:numel(qs)
        k = find(abs([PP.res.scale] - mpp(a)) < 1e-9 & abs([PP.res.q] - qs(b)) < 1e-9);
        m = PP.res(k).mult;
        if ~isfinite(m), say(lg, 'scale %.1f, through-flow %.2f: no pumping rate in profile_pump.json, case skipped\n', mpp(a), qs(b)); continue; end
        so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'Qin', qs(b) * Qcal, 'mode', 'field');
        s = fkcl_vd_init(xe, ze, top, bot, Kcal * ones(size(xc)), so);
        xs = reshape(s.xc(s.ii), [], 1); zs = reshape(s.zc(s.jj), [], 1); N = s.N; nc = numel(xc);
        O = zeros(N, 5); for w = 1:5, [~, ic] = min(abs(xc - xw(w))); kk = find(abs(xs - xc(ic)) < 1); O(kk, w) = 1 / numel(kk); end
        A = zeros(nc, N); for i = 1:nc, kk = find(abs(xs - xc(i)) < 1); A(i, kk) = 1 / numel(kk); end
        op = vdt_ops(s, find(O(:, ipump) > 0));
        if b == 1, c = zeros(N, 1); end                    % as in rg_exp_profile_pump.m: the natural state of the larger flow starts the smaller one
        dt = 10; it = 0;
        while dt < 3e8 && it < 600
            [c1, in] = vdt_step(s, op, c, dt, 0, c); it = it + 1;
            if in.ok && all(isfinite(c1)), c = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
        end
        [c1, in] = vdt_step(s, op, c, Inf, 0, c); if in.ok, c = min(max(c1, 0), 1); end
        cn = c;
        % P: pumping from 1965 to 2035; S: from the state of 1999 without pumping
        [YP, c99, c35P] = march(s, op, cn, dtq, m * Qcal * ones(1, n1 + n2), O, A, 'P', n1);
        [YS, ~, c35S] = march(s, op, c99, dtq, zeros(1, n2), O, A, 'S', 0);
        % R: the mapped classes of 1999 as a relic over the natural state, natural flow from 1999
        low = lowcl(1 + sum(xs(:) >= xl(:)', 2)); f0 = fr(low(:)); f0(isnan(f0)) = 0; cR = max(cn, f0);
        [YR, ~, c35R] = march(s, op, cR, dtq, zeros(1, n2), O, A, 'R', 0);
        frontOf = @(Ycol) [front(Ycol, xe, tocl, 500); front(Ycol, xe, tocl, 200)];
        r = struct('scale', mpp(a), 'q', qs(b), 'mult', m, 'Qw', m * Qcal, ...
                   'clP', tocl(YP.w(1:4:end, :)), 'clS', tocl(YS.w(1:4:end, :)), 'clR', tocl(YR.w(1:4:end, :)), ...
                   'colP', round(10 * tocl(YP.col(1:4:end, :))) / 10, 'colS', round(10 * tocl(YS.col(1:4:end, :))) / 10, ...
                   'colR', round(10 * tocl(YR.col(1:4:end, :))) / 10, 'xc', xc / 1000, ...
                   'frP', frontOf(YP.col(1:4:end, :)), 'frS', frontOf(YS.col(1:4:end, :)), 'frR', frontOf(YR.col(1:4:end, :)), ...
                   'y200S', [], 'y200R', [], 'xw', xw, 'L', L);
        r.y200S = firstBelow(r.clS, years(i99:end), 200); r.y200R = firstBelow(r.clR, years(i99:end), 200);
        cases(end + 1) = r; %#ok<AGROW>
        p99 = r.clP(i99, :); p35 = r.clP(end, :); s35 = r.clS(end, :); r99 = r.clR(1, :); r35 = r.clR(end, :);
        say(lg, ['scale %.1f m/px, through-flow %.2f of the calibrated inflow, pumping %.4f of it (%.3f m2/d) at well 345 (%.0f m):\n' ...
                 '   chloride at wells %s (mg/L)\n   1999, pumped since 1965: %s\n   2035, pumping kept: %s\n   2035, pumping stopped in 1999: %s\n' ...
                 '   1999 as a relic: %s\n   2035 from the relic of 1999: %s\n' ...
                 '   farthest column with 500 and 200 mg/L (km): pumping 1999 %.2f %.2f, 2035 %.2f %.2f; stopped 2035 %.2f %.2f; relic 1999 %.2f %.2f, 2035 %.2f %.2f\n'], ...
            mpp(a), qs(b), m, m * Qcal, xw(ipump), strjoin(wname, ', '), mat2str(round(p99)), mat2str(round(p35)), mat2str(round(s35)), ...
            mat2str(round(r99)), mat2str(round(r35)), r.frP(1, i99), r.frP(2, i99), r.frP(1, end), r.frP(2, end), r.frS(1, end), r.frS(2, end), ...
            r.frR(1, 1), r.frR(2, 1), r.frR(1, end), r.frR(2, end));
        say(lg, '   first year below 200 mg/L at the five wells (NaN: not by 2035): pumping stopped %s, relic %s\n', mat2str(r.y200S), mat2str(r.y200R));
        tagk = sprintf('s%d_q%d', round(10 * mpp(a)), round(100 * qs(b)));
        keep.(tagk) = struct('xs', xs, 'zs', zs, 'xe', xe, 'top', top, 'bot', bot, 'xw', xw, 'cl99P', tocl(c99), 'cl35P', tocl(c35P), ...
                             'cl35S', tocl(c35S), 'cl99R', tocl(cR), 'cl35R', tocl(c35R), 'clN', tocl(cn));
        if a == 1, keep.(tagk).yearP = tocl(YP.c); keep.(tagk).yearS = tocl(YS.c); keep.(tagk).yearR = tocl(YR.c); end
    end
end
save('-v7', fullfile(out, 'rg_profile2035.mat'), 'cases', 'keep', 'years', 'wname', 'Qcal', 'Kcal', 'mpp', 'qs');
% the fields of the first reading at both through-flows, for the figure (km and m)
fig = struct();
for t = {'s50_q100', 's50_q20'}
    K = keep.(t{1});
    fig.(t{1}) = struct('x', K.xs / 1000, 'z', K.zs, 'xe', K.xe / 1000, 'top', K.top, 'bot', K.bot, 'dx', dx / 1000, 'dz', dz, ...
                        'cl99P', K.cl99P, 'cl35P', K.cl35P, 'cl35S', K.cl35S, 'cl99R', K.cl99R, 'cl35R', K.cl35R);
end
J = struct('cases', cases, 'years', years, 'wells', {wname}, 'Qcal', Qcal, 'fig', fig, 'clf', Clf, 'cls', Cls);
fid = fopen(fullfile(here, 'res_fk', 'profile2035.json'), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function [Y, c99, cEnd] = march(s, op, c, dt, Qw, O, A, tag, k99)
% quarterly steps from c with abstraction Qw(k) at the wells of op; the state after k99 steps is returned as c99,
% and Y.c holds the state at the start and after every fourth step
n = numel(Qw); Y.w = zeros(n + 1, size(O, 2)); Y.col = zeros(n + 1, size(A, 1)); Y.c = zeros(numel(c), floor(n / 4) + 1);
Y.w(1, :) = (O' * c)'; Y.col(1, :) = (A * c)'; Y.c(:, 1) = c; c99 = [];
for k = 1:n
    cold = c; [c, in] = vdt_step(s, op, cold, dt, Qw(k), cold);
    if ~in.ok || ~all(isfinite(c)), error('rg:p2035', 'history %s: step %d did not converge', tag, k); end
    c = min(max(c, 0), 1); Y.w(k + 1, :) = (O' * c)'; Y.col(k + 1, :) = (A * c)';
    if mod(k, 4) == 0, Y.c(:, k / 4 + 1) = c; end
    if k == k99, c99 = c; end
end
cEnd = c;
end

function y = firstBelow(cl, yrs, lim)
% first year in which each well (column of cl, one row a year) holds less than lim mg/L; NaN if it does not
y = nan(1, size(cl, 2));
for w = 1:size(cl, 2)
    k = find(cl(:, w) < lim, 1, 'first'); if ~isempty(k), y(w) = yrs(k); end
end
end

function f = front(Ycol, xe, tocl, lim)
% farthest distance from the coast (km, landward edge of the column) at which the mean of a column holds lim mg/L,
% for each row of Ycol
f = zeros(1, size(Ycol, 1));
for t = 1:size(Ycol, 1)
    k = find(tocl(Ycol(t, :)) >= lim, 1, 'last'); if ~isempty(k), f(t) = xe(k + 1) / 1000; end
end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
