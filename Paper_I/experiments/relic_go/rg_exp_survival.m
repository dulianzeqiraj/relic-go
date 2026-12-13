function rg_exp_survival()
%RG_EXP_SURVIVAL Synthetic test, second part (inflow of the truth, frozen natural and pumped flows): the slowest
%   flushing mode, the survival cap of a relic against its age (Theorem 1 of Paper II), the forgetting of its shape
%   (Theorem 3 of Paper I), the sharp bounds of a later sample (Proposition 3 of Paper I) and the checks with the coupled model.
%   Writes out/rg_survival.mat and out/log_survival.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_survival.txt'), 'w'); T0 = tic;
B = rg_base(P.Q); s = B.s; op = B.op; N = op.N; cn = B.cn; o = B.o; nS = B.nS; nF = B.nF; store = op.store;
ages = P.ages; nA = numel(ages);

% ---------------------------------------------------------------- slowest mode of the natural flushing
Fy = rg_frozen(s, op, cn, 0, P.dty);
E = rg_principal(Fy.T, store, 8);
theta = 1 / (1 + E.nu * P.dty); th = 1 ./ (1 + E.nus * P.dty);
psiM = store .* E.psi;                                   % left Perron vector of the yearly step M
say(lg, 'slowest mode: rate %.5e 1/d, e-folding time %.2f y (left vector: %.5e), residuals %.1e and %.1e, %d iterations; yearly factor %.8f\n', ...
    E.nu, E.efold, E.nuLeft, E.resRight, E.resLeft, E.iter, theta);
say(lg, 'next rates: e-folding times (y) %s; second over first yearly factor %.5f\n', mat2str(round(100 ./ real(E.nus(:)') / 365.25) / 100), abs(th(2)) / th(1));
say(lg, 'shape phi: min/max %.2e, share of its salt in the slow zone %.3f; survival potential psi: min/max %.2e\n', ...
    min(E.phi) / max(E.phi), sum(store(B.low) .* E.phi(B.low)) / sum(store .* E.phi), min(E.psi) / max(E.psi));

% ---------------------------------------------------------------- survival weights and caps (Theorem 1 of Paper II)
R0 = rg_pumped(B, cn, [nS nF], cn);
mS = o' * R0.C(:, nS); mF = o' * R0.C(:, nF);
O = [o, R0.W(:, 1), R0.W(:, 2)]; names = {'wells, natural flow', 'pumped water mid-2001', 'pumped water mid-2026'};
G = rg_aged(Fy, O, ages);                                 % N x 3 x nA
eb = [1 - cn, (1 - cn) .* B.low]; cls = {'anywhere', 'slow zone only'};
cap = zeros(nA, 3, 2);
for c = 1:2, for j = 1:3, cap(:, j, c) = squeeze(G(:, j, :))' * eb(:, c); end, end
mono = max(max(max(diff(cap(:, :, 1), 1, 1))));
g1 = squeeze(G(:, :, 2));                                 % age one year
gam = [max(g1 ./ psiM, [], 1); min(g1 ./ psiM, [], 1)];
asy = zeros(nA, 3, 2);
for c = 1:2, for j = 1:3, asy(:, j, c) = theta.^ages(:) * (O(:, j)' * E.phi) * (psiM' * eb(:, c)); end, end
say(lg, 'no-relic pumped flow: sample mid-2001 %.5f, mid-2026 %.5f\n', mS, mF);
for j = 1:3
    say(lg, 'cap, %s: anywhere %s | slow zone %s (ages 0, 100, 200, 300, 400, 600, 1000 y)\n', names{j}, ...
        mat2str(cap([1 101 201 301 401 601 1001], j, 1)', 4), mat2str(cap([1 101 201 301 401 601 1001], j, 2)', 4));
    say(lg, '   bounds of Theorem 1(d) of Paper II: constants %.3e and %.3e; asymptote/cap at 300, 600, 1000 y: %s\n', gam(1, j), gam(2, j), ...
        mat2str(asy([301 601 1001], j, 1)' ./ cap([301 601 1001], j, 1)', 4));
end
say(lg, 'largest increase of a cap (anywhere) between consecutive years: %.2e (invariance: never positive)\n', mono);
% psi-weighted mass decays exactly geometrically
x = eb(:, 2); m0 = psiM' * x; errGeo = 0;
[L, U, Pp, Qq] = lu(Fy.A);
for k = 1:50, x = Qq * (U \ (L \ (Pp * (Fy.S .* x)))); errGeo = max(errGeo, abs(psiM' * x / (m0 * theta^k) - 1)); end
say(lg, 'psi-weighted relic mass against theta^m over 50 years: largest relative difference %.1e\n', errGeo);

% age bound for the relic part of the truth (0.3 of saturation is the truth; the bound uses the admissible class)
Tr = load(fullfile(out, 'rg_truth.mat'), 'truth');
GR = Tr.truth.relic; Tstar = zeros(1, 2);
for c = 1:2, k = find(cap(:, 2, c) >= GR, 1, 'last'); Tstar(c) = ages(k); end
say(lg, 'age bound for the relic part of the truth (%.5f): %d y (anywhere), %d y (slow zone only); true age %d y\n', GR, Tstar(1), Tstar(2), P.age);

% ---------------------------------------------------------------- coupled-model check of the caps
chk = [50 100 200 300 400]; vd = struct('amp', {}, 'age', {}, 'nl', {}, 'lin', {}, 'nat', {}, 'natLin', {});
for a = [1 0.1]
    e0 = a * eb(:, 2); c = cn + e0; r = e0; yr0 = 0;
    for T = chk
        [c, r] = ageMore(B, c, r, T - yr0, P.dty); yr0 = T;
        Rk = rg_pumped(B, c, nS, [c - r, r]);
        v = struct('amp', a, 'age', T, 'nl', o' * Rk.X(:, 2, 1), 'lin', a * cap(T + 1, 2, 2), 'nat', o' * r, 'natLin', a * cap(T + 1, 1, 2));
        vd(end + 1) = v; %#ok<AGROW>
        say(lg, 'coupled model, strength %.1f, age %d y: relic in the pumped sample %.6f, frozen-flow value %.6f (%+.1f %%); at the wells before pumping %.6f against %.6f (%+.1f %%)\n', ...
            a, T, v.nl, v.lin, 100 * (v.lin / v.nl - 1), v.nat, v.natLin, 100 * (v.natLin / v.nat - 1));
    end
end

% ---------------------------------------------------------------- forgetting (Theorem 3 of Paper I)
gS = squeeze(G(:, 2, :)); gF = squeeze(G(:, 3, :)); gN = squeeze(G(:, 1, :));
zc = find(B.low);
dH = zeros(nA, 4); lo = dH; hi = dH;
for k = 1:nA
    [dH(k, 1), lo(k, 1), hi(k, 1)] = rg_hilbert(gF(:, k), gS(:, k));              % later sample / sample, any field
    [dH(k, 2), lo(k, 2), hi(k, 2)] = rg_hilbert(gF(zc, k), gS(zc, k));            % the same, fields in the slow zone
    [dH(k, 3), lo(k, 3), hi(k, 3)] = rg_hilbert(gN(:, k), gS(:, k));              % wells before pumping / sample
    [dH(k, 4), lo(k, 4), hi(k, 4)] = rg_hilbert(gN(zc, k), gS(zc, k));
end
limFS = (O(:, 3)' * E.phi) / (O(:, 2)' * E.phi); limNS = (O(:, 1)' * E.phi) / (O(:, 2)' * E.phi);
nest = [max(diff(hi(2:end, 1))), max(-diff(lo(2:end, 1)))];
say(lg, 'forgetting, later sample over sample: range of the ratio at ages 0, 100, 200, 300, 500, 1000 y: any field %s .. %s; limit %.5f\n', ...
    mat2str(lo([1 101 201 301 501 1001], 1)', 4), mat2str(hi([1 101 201 301 501 1001], 1)', 4), limFS);
say(lg, '   fields in the slow zone: %s .. %s; Hilbert distance (any field) %s\n', mat2str(lo([1 101 201 301 501 1001], 2)', 4), ...
    mat2str(hi([1 101 201 301 501 1001], 2)', 4), mat2str(dH([1 101 201 301 501 1001], 1)', 4));
say(lg, '   nestedness: largest increase of the upper end %.1e, of minus the lower end %.1e\n', nest(1), nest(2));
k1 = 701; k2 = 1001; rate = exp((log(dH(k2, 1)) - log(dH(k1, 1))) / (ages(k2) - ages(k1)));
say(lg, '   measured yearly contraction between 700 and 1000 y: %.5f; second over first yearly factor %.5f\n', rate, abs(th(2)) / th(1));
% Birkhoff coefficient of blocks of J years
Mm = full(Fy.A) \ diag(Fy.S); Js = [25 50 100 200 300 400 600]; bk = zeros(numel(Js), 3); Pj = eye(N); jj = 0;
for i = 1:numel(Js)
    while jj < Js(i), Pj = Pj * Mm; jj = jj + 1; end
    [tau, Dl] = rg_birkhoff(Pj); bk(i, :) = [Js(i), Dl, tau];
    say(lg, '   block of %d years: smallest entry %.2e, projective diameter %.3f, Birkhoff coefficient %.6f (per year %.6f)\n', Js(i), min(Pj(:)), Dl, tau, tau^(1 / Js(i)));
end
% random admissible fields stay inside the ranges
if exist('OCTAVE_VERSION', 'builtin'), rand('seed', P.seed); randn('seed', P.seed); else, rng(P.seed); end %#ok<RAND>
nR = 2000; viol = 0; chkA = [1 101 301 601];
for i = 1:nR
    z = exp(2 * randn(N, 1)) .* (rand(N, 1) < 0.2); z = min(z / max(z + 1e-300), 1) .* eb(:, 1);
    for k = chkA
        rt = (gF(:, k)' * z) / (gS(:, k)' * z);
        viol = viol + (rt < lo(k, 1) * (1 - 1e-12) || rt > hi(k, 1) * (1 + 1e-12));
    end
end
say(lg, '   %d random fields at 4 ages: %d ratios outside the sharp range\n', nR, viol);

% ---------------------------------------------------------------- sharp bounds of the later sample (Proposition 3 of Paper I)
kn = struct('age', {}, 'lo', {}, 'hi', {}, 'cap', {}, 'lam', {}, 'frac', {});
for T = [0 50 100 150 200 250 300 350 400]
    k = T + 1; a = gS(:, k); p = gF(:, k);
    [vh, xh, lamh] = rg_knap(p, a, GR, eb(:, 1), 'max'); [vl, xl, laml] = rg_knap(p, a, GR, eb(:, 1), 'min');
    v = struct('age', T, 'lo', vl, 'hi', vh, 'cap', a' * eb(:, 1), 'lam', [laml lamh], ...
               'frac', [sum(xh > 1e-12 & xh < eb(:, 1) - 1e-12), sum(xl > 1e-12 & xl < eb(:, 1) - 1e-12)]);
    kn(end + 1) = v; %#ok<AGROW>
    if T == 100, xh100 = xh; xl100 = xl; end
    say(lg, 'relic of the truth (%.5f in the sample), emplaced %d y before 1965 anywhere: its part in the water of mid-2026 lies in [%.5f, %.5f] (ratio %.4f..%.4f); cells in between: %d and %d\n', ...
        GR, T, vl, vh, vl / GR, vh / GR, v.frac(2), v.frac(1));
end
% the same bound by linear programming (GLPK in Octave, linprog in MATLAB) at 100 y
k = 101; a = gS(:, k); p = gF(:, k); lpv = [NaN NaN];
try
    if exist('OCTAVE_VERSION', 'builtin')
        sc = 1 / max(a);
        [~, f1] = glpk(-p / max(p), a' * sc, GR * sc, zeros(N, 1), eb(:, 1), 'S', repmat('C', 1, N), 1);
        [~, f2] = glpk(p / max(p), a' * sc, GR * sc, zeros(N, 1), eb(:, 1), 'S', repmat('C', 1, N), 1);
        lpv = [f2 * max(p), -f1 * max(p)];
    else
        oo = optimoptions('linprog', 'Display', 'none');
        [~, f1] = linprog(-p, [], [], a', GR, zeros(N, 1), eb(:, 1), oo); [~, f2] = linprog(p, [], [], a', GR, zeros(N, 1), eb(:, 1), oo);
        lpv = [f2, -f1];
    end
catch err
    say(lg, 'linear programme skipped: %s\n', err.message);
end
say(lg, 'linear programme at 100 y: [%.6f, %.6f]; knapsack [%.6f, %.6f]\n', lpv(1), lpv(2), kn(3).lo, kn(3).hi);
% truth of the later sample (coupled model, labels)
e0 = P.amp * eb(:, 2); [c, r] = ageMore(B, cn + e0, e0, P.age, P.dty); Rt = rg_pumped(B, c, [nS nF], [c - r, r]);
fut = struct('relicS', o' * Rt.X(:, 2, 1), 'relicF', o' * Rt.X(:, 2, 2), 'GS', o' * Rt.C(:, nS), 'GF', o' * Rt.C(:, nF));
say(lg, 'truth: relic in the sample %.5f, in the water of mid-2026 %.5f (ratio %.4f); chloride %.5f and %.5f\n', fut.relicS, fut.relicF, fut.relicF / fut.relicS, fut.GS, fut.GF);
phi = E.phi; psi = E.psi; nus = E.nus; cfg = B.cfg; xs = B.xs; zs = B.zs; low = B.low; %#ok<NASGU>
gS300 = gS(:, 301); gF300 = gF(:, 301); gS0 = gS(:, 1); gS100 = gS(:, 101); gF100 = gF(:, 101); %#ok<NASGU>
save('-v7', fullfile(out, 'rg_survival.mat'), 'P', 'E', 'theta', 'th', 'ages', 'cap', 'asy', 'gam', 'names', 'cls', 'Tstar', 'GR', 'vd', ...
     'dH', 'lo', 'hi', 'limFS', 'limNS', 'bk', 'rate', 'viol', 'nR', 'kn', 'lpv', 'fut', 'mS', 'mF', 'phi', 'psi', 'nus', 'cfg', 'xs', 'zs', 'low', ...
     'gS300', 'gF300', 'gS0', 'gS100', 'gF100', 'xh100', 'xl100', 'cn', 'mono', 'errGeo', 'nest');
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function [c, r] = ageMore(B, c, r, years, dty)
% Continue the natural flushing of the coupled model for some more years, with the relic label.
s = B.s; op = B.op;
for k = 1:round(years * 365.25 / dty)
    cold = c; [c, in] = vdt_step(s, op, cold, dty, 0, cold);
    if ~in.ok, error('rg:age', 'ageing step did not converge'); end
    F = rg_frozen(s, op, c, 0, dty); r = F.A \ (F.S .* r);
end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
