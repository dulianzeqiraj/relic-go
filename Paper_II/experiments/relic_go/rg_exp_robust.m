function rg_exp_robust()
%RG_EXP_ROBUST Synthetic test of Theorems 2 and 3 of Paper II.
%   (1) Robust survival cap for flows that change in time. The natural flows of the inflows P.Qrob form the family.
%       Backward envelope: g <- max_a M_a' g on the weights; forward envelope: e <- max_a M_a e on the relic field;
%       every sequence of flows of the family obeys G_R <= g_j' e_(m-j) for every split j of the age m. Compared
%       with the caps of the single flows, with random and periodic sequences, and with the eigenvalues of the two
%       Bellman operators (Collatz-Wielandt brackets; the selection matrices that attain them).
%   (2) Age-structured envelope: a relic whose part in cell i is at least m_i years old (a shoreline that moved).
%   (3) Island certificate: the salt that has entered a set without sea source since a given time never exceeds
%       the largest value met since then on the cells that border the set.
%   Writes out/rg_robust.mat and out/log_robust.txt. Needs out/rg_truth.mat.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_robust.txt'), 'w'); T0 = tic;
if exist('OCTAVE_VERSION', 'builtin'), rand('seed', P.seed); else, rng(P.seed); end %#ok<RAND>
B = rg_base(P.Q); op = B.op; N = op.N; cn = B.cn; o = B.o; nS = B.nS; store = op.store;
T = load(fullfile(out, 'rg_truth.mat'), 'W0', 'truth', 'e0', 'a1');
v = T.W0(:, 1); GR = T.truth.relic;                        % weights of the pumped sample of mid-2001 on the state of 1965; relic part of the truth

% ---------------------------------------------------------------- (1) the family and its step matrices
Qs = P.Qrob; nQ = numel(Qs); Md = cell(1, nQ); th = zeros(1, nQ); ef = zeros(1, nQ);
for a = 1:nQ
    Ba = rg_base(Qs(a)); Fa = rg_frozen(Ba.s, Ba.op, Ba.cn, 0, P.dty);
    Md{a} = full(Fa.A) \ diag(Fa.S);                       % dense step matrix (N of about a thousand)
    E = rg_principal(Fa.T, store, 0); th(a) = 1 / (1 + E.nu * P.dty); ef(a) = E.efold;
end
say(lg, 'family: inflows %s m2/d; e-folding times of the single flows %s y; yearly factors %s\n', mat2str(Qs), mat2str(ef, 5), mat2str(th, 8));
rowMax = 0; colMax = 0; for a = 1:nQ, rowMax = max(rowMax, max(sum(Md{a}, 2))); colMax = max(colMax, max((store' * Md{a}) ./ store')); end
say(lg, 'largest row sum of a step matrix %.12f; largest mass factor (s''M)_i/s_i %.12f\n', rowMax, colMax);
ages = 0:2000; nA = numel(ages); eb = 1 - cn;
GB = zeros(N, nA); EB = zeros(N, nA); GQ = zeros(N, nQ); capQ = zeros(nA, nQ);
g = v; e = eb; GB(:, 1) = g; EB(:, 1) = e; gq = repmat(v, 1, nQ); capQ(1, :) = v' * eb;
cwLo = nan(1, nA); cwHi = cwLo; rwLo = cwLo; rwHi = cwLo;
for m = 2:nA
    cg = zeros(N, nQ); ce = zeros(N, nQ);
    for a = 1:nQ, cg(:, a) = Md{a}' * g; ce(:, a) = Md{a} * e; gq(:, a) = Md{a}' * gq(:, a); capQ(m, a) = gq(:, a)' * eb; end
    gn = max(cg, [], 2); en = max(ce, [], 2);
    if m > 2, r = gn ./ g; cwLo(m) = min(r); cwHi(m) = max(r); r = en ./ e; rwLo(m) = min(r); rwHi(m) = max(r); end
    g = gn; e = en; GB(:, m) = g; EB(:, m) = e;
end
GQ(:) = gq; %#ok<NASGU>
capBack = GB' * eb; capFwd = EB' * v;                      % backward and forward envelopes
Cross = GB' * EB;                                          % Cross(j+1, i+1) = g_j' e_i
capSplit = zeros(nA, 1); jbest = zeros(nA, 1);
for m = 0:nA - 1
    d = diag(fliplr(Cross(1:m + 1, 1:m + 1)));             % entries (j+1, m-j+1), j = 0..m
    [capSplit(m + 1), jb] = min(d); jbest(m + 1) = jb - 1;
end
monoF = max(diff(capFwd)); monoS = max(diff(capSplit));
% eigenvalues of the two Bellman operators
[thC, loC, hiC, itC, psi, iaC] = bellman(Md, g, 'col');
[thR, loR, hiR, itR, xi, iaR] = bellman(Md, e, 'row');
Msel = zeros(N); for i = 1:N, Msel(:, i) = Md{iaC(i)}(:, i); end
Mrow = zeros(N); for i = 1:N, Mrow(i, :) = Md{iaR(i)}(i, :); end
evC = max(abs(eig(Msel))); evR = max(abs(eig(Mrow)));
shareC = accumarray(iaC, 1, [nQ 1])' / N; shareR = accumarray(iaR, 1, [nQ 1])' / N;
say(lg, 'backward Bellman operator (weights): eigenvalue in [%.12f, %.12f] after %d iterations (e-folding time %.2f y); column-selection matrix %.12f; share of the cells per flow %s\n', ...
    loC, hiC, itC, -1 / log(thC), evC, mat2str(shareC, 3));
say(lg, 'forward Bellman operator (relic field): eigenvalue in [%.12f, %.12f] after %d iterations (e-folding time %.2f y); row-selection matrix %.12f; share of the cells per flow %s\n', ...
    loR, hiR, itR, -1 / log(thR), evR, mat2str(shareR, 3));
say(lg, '   brackets from the cap recursions after 300 and 2000 steps: backward [%.8f, %.8f], [%.8f, %.8f]; forward [%.8f, %.8f], [%.8f, %.8f]\n', ...
    cwLo(301), cwHi(301), cwLo(end), cwHi(end), rwLo(301), rwHi(301), rwLo(end), rwHi(end));
% periodic sequences: lower bounds of the joint spectral radius
per = struct('a', {}, 'b', {}, 'L', {}, 'rho', {}); best = max(th); bestTxt = sprintf('single flow %g', Qs(th == max(th)));
for a = 1:nQ
    for b = a + 1:nQ
        for L = [1 10 100]
            rho = max(abs(eig(Md{a}^L * Md{b}^L)))^(1 / (2 * L));
            per(end + 1) = struct('a', Qs(a), 'b', Qs(b), 'L', L, 'rho', rho); %#ok<AGROW>
            if rho > best, best = rho; bestTxt = sprintf('%g and %g alternating every %d y', Qs(a), Qs(b), L); end
        end
    end
end
say(lg, 'joint spectral radius: at least %.12f (%s); at most %.12f (smaller Bellman eigenvalue); largest single flow %.12f\n', best, bestTxt, min(thC, thR), max(th));
% random sequences against the envelopes
nR = 300; capR = zeros(nA, nR);
for rr = 1:nR
    blk = [1 5 20 50 200]; L = blk(ceil(rand * numel(blk))); g = v; capR(1, rr) = g' * eb; a = ceil(rand * nQ);
    for m = 2:nA
        if mod(m - 2, L) == 0, a = ceil(rand * nQ); end
        g = Md{a}' * g; capR(m, rr) = g' * eb;
    end
end
capRmax = max(capR, [], 2); capQmax = max(capQ, [], 2);
worstSplit = max(capRmax ./ capSplit); worstBack = max(capRmax ./ capBack); worstFwd = max(capRmax ./ capFwd); worstSingle = max(capRmax ./ capQmax);
say(lg, 'random sequences (%d, ages 0 to %d y): largest ratio of their relic part to the split envelope %.6f, to the backward envelope %.6f, to the forward envelope %.6f; to the largest single-flow cap %.4f\n', ...
    nR, ages(end), worstSplit, worstBack, worstFwd, worstSingle);
say(lg, 'largest increase of the forward envelope between consecutive years %.2e; of the split envelope %.2e\n', monoF, monoS);
ix = [1 51 101 201 301 401 601 1001 1501 2001];
say(lg, 'caps at %s y:\n   backward       %s\n   forward        %s\n   split          %s (split at %s)\n   random (max)   %s\n', mat2str(ages(ix)), ...
    mat2str(capBack(ix)', 4), mat2str(capFwd(ix)', 4), mat2str(capSplit(ix)', 4), mat2str(jbest(ix)'), mat2str(capRmax(ix)', 4));
for a = 1:nQ, say(lg, '   inflow %-5g   %s\n', Qs(a), mat2str(capQ(ix, a)', 4)); end
Tst = zeros(1, nQ); for a = 1:nQ, Tst(a) = ages(find(capQ(:, a) >= GR, 1, 'last')); end
Trob = ages(find(capSplit >= GR, 1, 'last')); Tback = ages(find(capBack >= GR, 1, 'last')); Tfwd = ages(find(capFwd >= GR, 1, 'last'));
Trand = ages(find(capRmax >= GR, 1, 'last'));
say(lg, 'age bound of the relic part of the truth (%.5f): single flows %s y; robust: split %d y, backward %d y, forward %d y; oldest random sequence %d y; true age %d y\n', ...
    GR, mat2str(Tst), Trob, Tback, Tfwd, Trand, P.age);

% ---------------------------------------------------------------- (2) age-structured envelope (a shoreline that moved)
ws = [2.5 5 10 25]; agest = struct('w', num2cell(ws));
for j = 1:numel(ws)
    mi = min(round(B.xs / ws(j)), ages(end));              % cell i has been free of the sea for x_i / w years
    bi = zeros(N, 1); for i = 1:N, bi(i) = max(GB(i, mi(i) + 1:end)); end
    agest(j).bound = bi' * eb; agest(j).young = capBack(1); agest(j).ageMin = min(mi); agest(j).ageMax = max(mi);
    agest(j).uniform = max(capBack(round(median(mi)) + 1:end));
    wr = 0; fr = 0;                                        % progressive emplacements under random sequences
    for rr = 1:40
        r = zeros(N, 1); a = ceil(rand * nQ); e = rand(N, 1) .* eb;
        for age = max(mi):-1:1
            r(mi == age) = r(mi == age) + e(mi == age);
            if mod(age, 20) == 0, a = ceil(rand * nQ); end
            r = Md{a} * r;
        end
        r(mi == 0) = r(mi == 0) + e(mi == 0);
        wr = max(wr, (v' * r) / (bi' * e)); fr = max(fr, v' * r);
    end
    agest(j).check = wr; agest(j).found = fr;
    say(lg, 'shoreline retreating at %.1f m/y (cell ages %d to %d y): bound of the relic part %.5f (age zero everywhere: %.5f; every cell as old as the median: %.5f); largest ratio of a progressive emplacement to its bound %.4f\n', ...
        ws(j), min(mi), max(mi), agest(j).bound, agest(j).young, agest(j).uniform, wr);
end

shore.w = logspace(0, 2, 41); shore.bound = zeros(1, numel(shore.w));   % the bound alone, for the figure
for j = 1:numel(shore.w)
    mi = min(round(B.xs / shore.w(j)), ages(end)); bi = zeros(N, 1); for i = 1:N, bi(i) = max(GB(i, mi(i) + 1:end)); end
    shore.bound(j) = bi' * eb;
end

% ---------------------------------------------------------------- (3) island certificate (Theorem 3 of Paper II)
BR = rg_base(P.QR); eR = zeros(N, 1); eR(BR.low) = 1 - BR.cn(BR.low);
runs = {B, T.e0, P.age, 'truth'; BR, T.a1 * eR, P.ageR, 'relic dominated'};
isl = struct('name', {}, 'start', {}, 'sample', {}, 'G', {}, 'old', {}, 'bestC', {}, 'box', {}, 'viol', {}, 'nSets', {}, 'bestZ', {});
core = zeros(N, 1); kc = find(B.low & abs(B.xs - 2050) < 60 & abs(B.zs - 62) < 3, 1); core(kc) = 1;
for q = 1:size(runs, 1)
    Bq = runs{q, 1}; H = rg_history(Bq, runs{q, 2}, runs{q, 3}, nS, P.dty); n = H.n;
    Apat = spones(H.A{1}); for k = 2:n, Apat = spones(Apat + spones(H.A{k})); end
    starts = [0, H.nAge]; stName = {'emplacement', 'onset of pumping (1965)'};
    smp = {Bq.o / sum(Bq.o), core}; smpName = {'pumped water', 'point in the slow zone'};
    % candidate sets: everything inland of a line, and boxes that reach the base
    sets = {}; lab = {};
    for xB = 300:100:3000, sets{end + 1} = Bq.xs >= xB; lab{end + 1} = sprintf('x >= %d m', xB); end %#ok<AGROW>
    for x1 = [300 500 700 900 1000 1200], for x2 = [1800 2200 3000 3200 3600], for z1 = [0 20 32 40 48]
        sets{end + 1} = Bq.xs >= x1 & Bq.xs <= x2 & Bq.zs >= z1; lab{end + 1} = sprintf('%d-%d m, below %d m', x1, x2, z1); %#ok<AGROW>
    end, end, end
    for st = 1:2
        k0 = starts(st); if k0 == 0, cst = H.c0; else, cst = H.C(:, k0); end
        viol = -Inf; bestC = -Inf * ones(1, 2); bestZ = bestC; box = {'', ''}; old = zeros(1, 2); Gq = zeros(1, 2);
        for j = 1:numel(sets)
            I = sets{j}; idx = find(~I); bd = idx(any(Apat(I, ~I), 1));
            % z: the salt that has entered I since the start (zero inside I at the start, chloride outside)
            z = cst; z(I) = 0; zmaxB = 0; cmaxB = 0;
            for k = k0 + 1:n
                z = H.A{k} \ (H.St(:, k) .* z + H.b(:, k));
                zmaxB = max(zmaxB, max(z(bd))); cmaxB = max(cmaxB, max(H.C(bd, k)));
            end
            viol = max(viol, max(z(I)) - zmaxB);
            for a = 1:2
                w = smp{a}; if ~all(I(w > 0)), continue; end
                Gq(a) = w' * H.C(:, n); old(a) = w' * (H.C(:, n) - z);
                if Gq(a) - cmaxB > bestC(a), bestC(a) = Gq(a) - cmaxB; box{a} = lab{j}; bestZ(a) = Gq(a) - zmaxB; end
            end
        end
        for a = 1:2
            isl(end + 1) = struct('name', runs{q, 4}, 'start', stName{st}, 'sample', smpName{a}, 'G', Gq(a), 'old', old(a), 'bestC', bestC(a), 'box', box{a}, 'viol', viol, 'nSets', numel(sets), 'bestZ', bestZ(a)); %#ok<AGROW>
            say(lg, 'island certificate, %s, start at the %s, %s: chloride %.5f; best certificate %.5f (set: %s; with the label on the border %.5f); largest violation over %d sets %.1e\n', ...
                runs{q, 4}, stName{st}, smpName{a}, Gq(a), bestC(a), box{a}, bestZ(a), numel(sets), viol);
        end
    end
end
agesR = ages; xs = B.xs; zs = B.zs; low = B.low; cfg = B.cfg; capRq = quantile(capR, [0.5 0.95], 2); %#ok<NASGU>
save('-v7', fullfile(out, 'rg_robust.mat'), 'P', 'Qs', 'th', 'ef', 'thC', 'thR', 'loC', 'hiC', 'loR', 'hiR', 'evC', 'evR', 'shareC', 'shareR', 'best', 'bestTxt', 'per', ...
     'capBack', 'capFwd', 'capSplit', 'jbest', 'capQ', 'capRq', 'capRmax', 'agesR', 'Tst', 'Trob', 'Tback', 'Tfwd', 'Trand', 'GR', 'worstSplit', 'worstBack', 'worstFwd', 'worstSingle', ...
     'monoF', 'monoS', 'rowMax', 'colMax', 'agest', 'isl', 'xs', 'zs', 'low', 'cfg', 'itC', 'itR', 'nR', 'iaC', 'iaR', 'psi', 'xi', 'shore');
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function [th, lo, hi, it, x, ia] = bellman(Md, x, kind)
%BELLMAN Eigenvalue of x -> max_a M_a' x ('col') or max_a M_a x ('row') by normalised iteration with brackets.
nQ = numel(Md); N = numel(x); x = x / max(x); lo = 0; hi = Inf; ia = ones(N, 1);
for it = 1:100000
    c = zeros(N, nQ);
    for a = 1:nQ, if kind(1) == 'c', c(:, a) = Md{a}' * x; else, c(:, a) = Md{a} * x; end, end
    [xn, ia] = max(c, [], 2); r = xn ./ x; lo = max(lo, min(r)); hi = min(hi, max(r)); x = xn / max(xn);
    if hi - lo < 1e-12, break; end
end
th = 0.5 * (lo + hi);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
