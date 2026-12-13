function rg_exp_fk(tag)
%RG_EXP_FK Application to section A-A' of the Fushe-Kuqe aquifer, one posterior member of the chloride study
%   ('p05', 'p50' or 'p95'; inputs written by rg_fk_export.m).
%   (1) Structure of the yearly step of the natural flow and its slowest flushing mode.
%   (2) Survival caps of a relic hosted by the gravels (Theorem 1 of Paper II) for screens 3 to 7 km from the shore and the
%       largest age at which the observed seawater fraction of the central well can still be a relic.
%   (3) Sharp bounds of the relic part 25 years after the sample (Proposition 3 of Paper I): the resampling test.
%   (4) The same question with the coupled variable-density model: flushing of an aquifer filled with seawater,
%       of one filled below mid-depth, and of a brackish one.
%   (5) Seawater drawn in by pumping between 1965 and 2001: pumping and heads needed for the observed fraction.
%   Writes out/rg_fk_<tag>.mat and out/log_fk_<tag>.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, ['log_fk_', tag, '.txt']), 'w'); T0 = tic;
Gobs = obs340(here);                                      % seawater fraction of the central well (well 340, 2001)
B = rg_fk_section(tag); s = B.s; op = B.op; N = op.N; cn = B.cn; store = op.store; Qin = B.Z.Qin;
say(lg, 'member %s: N %d, inflow %.4f m2/d, K %.1f-%.1f m/d, thickness %.0f-%.0f m; stored state residual %.1e, after Newton %.1e, change %.1e\n', ...
    tag, N, Qin, min(B.Z.Kcol), max(B.Z.Kcol), min(B.Z.bot - B.Z.top), max(B.Z.bot - B.Z.top), B.gapStored, B.gapNewton, B.dStored);

% ---------------------------------------------------------------- (1) structure and slowest mode
Fy = rg_frozen(s, op, cn, 0, P.dty); T = Fy.T; M1 = Fy.A \ Fy.S;                 % M 1
od = T - spdiags(diag(T), 0, N, N);
st.offdiag = full(max(od(:))); st.rowmin = full(min(sum(T, 2))); st.colmin = full(min(sum(T, 1)));
st.M1max = max(M1); st.inv = max(M1 .* 0 + (Fy.A \ (Fy.S .* (1 - cn))) - (1 - cn));
E = rg_principal(T, store, 0); theta = 1 / (1 + E.nu * P.dty);
[h0, q0] = vdt_flux(op, cn, 0); %#ok<ASGLU>
st.turnover = sum(store) / Qin / 365.25;
say(lg, 'structure: largest off-diagonal %.1e, smallest row sum %.1e, smallest column sum %.1e, largest row sum of M %.12f, largest of M(1-cn)-(1-cn) %.1e\n', ...
    st.offdiag, st.rowmin, st.colmin, st.M1max, st.inv);
say(lg, 'slowest mode: e-folding time %.1f y (residuals %.1e, %.1e); pore volume over inflow %.1f y; yearly factor %.6f\n', E.efold, E.resRight, E.resLeft, st.turnover, theta);

% ---------------------------------------------------------------- (2) screens and survival caps
xk = [3 4 5 6 7]; dep = {'upper', 'middle', 'base'}; nx = numel(xk); O = zeros(N, 3 * nx); nat = zeros(3, nx);
mid = 0.5 * (B.top + B.bot);
for i = 1:nx
    inx = abs(B.xs - 1000 * xk(i)) <= 50;
    sel = {inx & B.zs <= B.top + 40, inx & abs(B.zs - mid) <= 20, inx & B.zs >= B.bot - 40};
    for d = 1:3, O(sel{d}, 3 * (i - 1) + d) = 1 / nnz(sel{d}); nat(d, i) = sum(cn(sel{d})) / nnz(sel{d}); end
end
O = [O, B.o]; nO = size(O, 2);                            % last: the line of wells, 4 to 6 km, mid-depth
ages = 0:1000; G = rg_aged(Fy, O, ages); eb = 1 - cn;
cap = zeros(numel(ages), nO); for j = 1:nO, cap(:, j) = squeeze(G(:, j, :))' * eb; end
natAll = [nat(:); B.o' * cn]'; need = max(Gobs - natAll, 0);
Tstar = nan(1, nO);
for j = 1:nO
    if need(j) == 0, Tstar(j) = Inf; else, k = find(cap(:, j) >= need(j), 1, 'last'); if ~isempty(k), Tstar(j) = ages(k); end, end
end
say(lg, 'natural seawater fraction at the screens (upper, middle, base; columns %s km):\n%s', mat2str(xk), sprintf('   %10.2e %10.2e %10.2e %10.2e %10.2e\n', nat'));
say(lg, 'largest age (y) at which a relic in the gravels can still supply %.4f (frozen natural flow, any relic field up to seawater):\n%s', Gobs, ...
    sprintf('   %6.0f %6.0f %6.0f %6.0f %6.0f\n', reshape(Tstar(1:3 * nx), 3, nx)'));
say(lg, '   line of wells (4-6 km, mid-depth): %.0f y; caps at 25, 50, 100, 200, 300 y: %s\n', Tstar(end), mat2str(cap([26 51 101 201 301], end)', 4));

% ---------------------------------------------------------------- (3) the relic part 25 years later
jj = [3 * 1 + 2, 3 * 2 + 2, nO]; nmS = {'middle screen at 4 km', 'middle screen at 5 km', 'line of wells'};
mAges = [10 25 50 75 100 150 200 300]; later = nan(numel(mAges), 2, numel(jj));
for a = 1:numel(jj)
    j = jj(a); Gj = squeeze(G(:, j, :));
    for m = 1:numel(mAges)
        k = mAges(m) + 1; g = Gj(:, k); p = Gj(:, k + 25);
        if need(j) > 0 && cap(k, j) >= need(j)
            later(m, 1, a) = rg_knap(p, max(g, realmin), need(j), eb, 'min') / need(j);
            later(m, 2, a) = rg_knap(p, max(g, realmin), need(j), eb, 'max') / need(j);
        end
    end
    say(lg, 'relic part 25 years after the sample over the part at the sample, %s, relic at least %s y old: lowest %s, highest %s\n', ...
        nmS{a}, mat2str(mAges), mat2str(later(:, 1, a)', 3), mat2str(later(:, 2, a)', 3));
end

% ---------------------------------------------------------------- (4) flushing with the coupled model
names = {'filled with seawater', 'seawater below mid-depth', 'brackish (16 % seawater)'};
c0s = {ones(N, 1), max(cn, double(B.zs >= mid)), max(cn, 0.16)};
fl = struct('name', {}, 't', {}, 'c', {}, 'Tstar', {}, 'steps', {}, 'fails', {});
for a = 1:3
    [tt, cc, info] = flush(s, op, c0s{a}, O, natAll, Gobs, 6000);
    f.name = names{a}; f.t = tt; f.c = cc; f.steps = info.steps; f.fails = info.fails; f.Tstar = nan(1, nO);
    for j = 1:nO
        if need(j) == 0, f.Tstar(j) = Inf; continue; end
        k = find(cc(j, :) >= Gobs, 1, 'last');
        if isempty(k), f.Tstar(j) = 0; elseif k == numel(tt), f.Tstar(j) = Inf; else, f.Tstar(j) = tt(k + 1); end
    end
    fl(end + 1) = f; %#ok<AGROW>
    say(lg, 'coupled model, aquifer %s: %d steps (%d halved), %.0f y simulated; years until the screens fall below %.4f:\n%s   line of wells %.0f y\n', ...
        names{a}, info.steps, info.fails, tt(end), Gobs, sprintf('   %6.0f %6.0f %6.0f %6.0f %6.0f\n', reshape(f.Tstar(1:3 * nx), 3, nx)'), f.Tstar(end));
end

% ---------------------------------------------------------------- (5) seawater drawn in by pumping, 1965-2001
n = 144; dts = 365.25 / 4 * ones(1, n); mult = [0.25 0.5 0.75 1 1.25 1.5 2 3 4];
topc = find(B.zs - B.top < 5 & B.xs >= 4000 & B.xs <= 6000);
pm = struct('mult', mult, 'sample', nan(size(mult)), 'best', nan(size(mult)), 'head', nan(size(mult)), 'headMin', nan(size(mult)), 'screens', nan(nO, numel(mult)));
h0top = mean(h0(topc));
for a = 1:numel(mult)
    [C, H] = vdt_march(s, op, cn, dts, mult(a) * Qin * ones(1, n));
    v = O' * C(:, end); pm.screens(:, a) = v; pm.sample(a) = v(end); pm.best(a) = max(v(4:3 * nx));   % screens from 4 km inland
    pm.head(a) = mean(H(topc, end)); pm.headMin(a) = min(H(topc, end));
    say(lg, 'pumping %.2f of the inflow (%.2f m2/d) for 36 y: pumped water %.5f, best screen from 4 km inland %.5f, head at the top of the well field %.2f m (lowest %.2f; without pumping %.2f)\n', ...
        mult(a), mult(a) * Qin, v(end), pm.best(a), pm.head(a), pm.headMin(a), h0top);
end
pm.h0 = h0top; pm.ground = B.Z.ground;
pm.multSample = crossing(mult, pm.sample, Gobs); pm.multBest = crossing(mult, pm.best, Gobs);
pm.headSample = interp1(mult, pm.head, pm.multSample); pm.headBest = interp1(mult, pm.head, pm.multBest);
hDoc = [B.Z.ground + 1.5, 1.5, 0];                         % documented lowest head; the same with the ground at sea level; sea level
pm.hDoc = hDoc; pm.multDoc = nan(1, 3); pm.sampleDoc = nan(1, 3); pm.bestDoc = nan(1, 3);
for a = 1:3
    if hDoc(a) >= h0top, pm.multDoc(a) = 0; pm.sampleDoc(a) = natAll(end); pm.bestDoc(a) = max(natAll(4:3 * nx));
    else
        pm.multDoc(a) = interp1(pm.head, mult, hDoc(a)); pm.sampleDoc(a) = exp(interp1(mult, log(max(pm.sample, 1e-300)), pm.multDoc(a)));
        pm.bestDoc(a) = exp(interp1(mult, log(max(pm.best, 1e-300)), pm.multDoc(a)));
    end
end
say(lg, 'pumping needed for %.4f by 2001: %.2f of the inflow (pumped water; head %.2f m), %.2f (best screen; head %.2f m); ground %.2f m, documented lowest head %.2f m\n', ...
    Gobs, pm.multSample, pm.headSample, pm.multBest, pm.headBest, B.Z.ground, hDoc(1));
say(lg, 'seawater at the best screen if the head never fell below %s m: %s (pumping %s of the inflow)\n', mat2str(hDoc, 3), mat2str(pm.bestDoc, 3), mat2str(pm.multDoc, 3));

xs = B.xs; zs = B.zs; top = B.Z.top; bot = B.Z.bot; xe = B.Z.xe; ze = B.Z.ze; Kcol = B.Z.Kcol; ground = B.Z.ground; phi = E.phi; psi = E.psi; efold = E.efold; %#ok<NASGU>
capS = cap; agesS = ages; %#ok<NASGU>
save('-v7', fullfile(out, ['rg_fk_', tag, '.mat']), 'tag', 'Qin', 'st', 'efold', 'theta', 'xk', 'nat', 'natAll', 'need', 'capS', 'agesS', 'Tstar', 'later', 'mAges', ...
     'fl', 'pm', 'xs', 'zs', 'top', 'bot', 'xe', 'ze', 'Kcol', 'ground', 'cn', 'phi', 'psi', 'Gobs', 'N');
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function [tt, cc, info] = flush(s, op, c, O, nat, Gobs, tmax)
%FLUSH Natural flushing by the coupled model from the state c; time steps grow to one year (two after 300 years,
%   five after 1500). Stops when every screen whose natural value is below Gobs has fallen below Gobs / 20.
t = 0; dt = 5; k = 0; fails = 0; tt = 0; cc = O' * c; watch = nat < Gobs;
while t < tmax * 365.25
    [c1, in] = vdt_step(s, op, c, dt, 0, c);
    if in.ok && all(isfinite(c1))
        c = c1; t = t + dt; k = k + 1; tt(end + 1) = t / 365.25; cc(:, end + 1) = O' * c; %#ok<AGROW>
        cap = 365.25; if t > 300 * 365.25, cap = 2 * 365.25; end, if t > 1500 * 365.25, cap = 5 * 365.25; end
        dt = min(dt * 1.3, cap);
        if all(cc(watch, end) < Gobs / 20), break; end
    else
        dt = dt / 2; fails = fails + 1;
        if dt < 1e-3, error('rg:fk', 'flushing step failed at %.1f y', t / 365.25); end
    end
end
info.steps = k; info.fails = fails;
end

function x = crossing(mult, v, G)
%CROSSING Multiple at which v reaches G (interpolation of log v); NaN if it never does, 0 if it does at once.
x = NaN; k = find(v >= G, 1, 'first');
if isempty(k), return; end
if k == 1, x = mult(1); return; end
l0 = log(max(v(k - 1), 1e-300)); l1 = log(v(k));
x = mult(k - 1) + (mult(k) - mult(k - 1)) * (log(G) - l0) / (l1 - l0);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end

function G = obs340(here)
%OBS340 Seawater fraction of the sample of 2001 of the central well (well 340), from the hydrochemistry of the
%   chloride study.
H = jsondecode(fileread(fullfile(here, 'res_fk', 'hydrochem.json')));
W = H.wells; if ~iscell(W), W = num2cell(W); end
G = W{cellfun(@(w) strcmp(w.well, '340'), W)}.f;
end
