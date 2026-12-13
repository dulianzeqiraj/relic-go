function rg_exp_family(part, nparts)
%RG_EXP_FAMILY Synthetic test, third part: the inflow is not known. For every inflow of the family (rg_par) the
%   natural state, the slowest flushing mode, the pumped flow without relic, the weights of the 1965 field on the
%   sample and on the later sample, and their ageing by the natural flow. RG_EXP_FAMILY(part, nparts) computes
%   every nparts-th inflow starting at part (for several processes) and writes out/rg_family_<part>.mat;
%   RG_EXP_FAMILY('collect') joins the parts, forms the identified set of the relic share against the least age of
%   the relic (Proposition 3 of Paper I) and writes out/rg_family.mat and out/log_family.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
if ischar(part), collect(out, P); return; end
if nargin < 2, nparts = 1; end
idx = part:nparts:numel(P.Qfam); Fm = [];
for i = idx
    t0 = tic; Q = P.Qfam(i);
    B = rg_base(Q); s = B.s; op = B.op; cn = B.cn; o = B.o; nS = B.nS; nF = B.nF;
    Fy = rg_frozen(s, op, cn, 0, P.dty); E = rg_principal(Fy.T, op.store, 0);
    R0 = rg_pumped(B, cn, [nS nF], cn);
    G = rg_aged(Fy, R0.W, P.ages);
    eb = [1 - cn, (1 - cn) .* B.low];
    f = struct(); f.Q = Q; f.mS = o' * R0.C(:, nS); f.mF = o' * R0.C(:, nF); f.efold = E.efold; f.nat = o' * cn;
    f.capS = squeeze(G(:, 1, :))' * eb; f.capF = squeeze(G(:, 2, :))' * eb;            % nA x 2 (anywhere, slow zone)
    f.lo = zeros(numel(P.ages), 1); f.hi = f.lo;
    for k = 1:numel(P.ages), [~, f.lo(k), f.hi(k)] = rg_hilbert(G(:, 2, k), G(:, 1, k)); end
    f.limFS = (R0.W(:, 2)' * E.phi) / (R0.W(:, 1)' * E.phi); f.time = toc(t0);
    f.gS = squeeze(G(:, 1, [1 101 201 301])); f.gF = squeeze(G(:, 2, [1 101 201 301])); f.eb = eb;
    if isempty(Fm), Fm = f; else, Fm(end + 1) = f; end %#ok<AGROW>
    fprintf('inflow %.2f: no-relic sample %.5f, later %.5f, e-folding %.1f y, cap(0, 100, 300 y) %.4f %.4f %.4f, %.0f s\n', ...
        Q, f.mS, f.mF, f.efold, f.capS(1, 1), f.capS(101, 1), f.capS(301, 1), f.time);
end
save('-v7', fullfile(out, sprintf('rg_family_%d.mat', part)), 'Fm');
end

function collect(out, P)
lg = fopen(fullfile(out, 'log_family.txt'), 'w');
d = dir(fullfile(out, 'rg_family_*.mat')); Fm = [];
for k = 1:numel(d), L = load(fullfile(out, d(k).name)); Fm = [Fm, L.Fm]; end %#ok<AGROW>
[~, ord] = sort([Fm.Q]); Fm = Fm(ord); nQ = numel(Fm);
Tr = load(fullfile(out, 'rg_truth.mat'), 'truth', 'QM'); Gs = Tr.truth.G; ages = P.ages;
say(lg, 'sample of the truth %.5f; relic share of the truth %.4f; seawater-only inflow %.5f m2/d\n', Gs, Tr.truth.share, Tr.QM);
% for every inflow: the relic part that the sample requires and the largest age that can supply it
need = Gs - [Fm.mS]; Tmax = nan(nQ, 2);
for i = 1:nQ
    for c = 1:2
        if need(i) < 0, continue; end
        cm = cummax(Fm(i).capS(end:-1:1, c)); cm = cm(end:-1:1);          % relic at least T years old
        k = find(cm >= need(i), 1, 'last'); if ~isempty(k), Tmax(i, c) = ages(k); end
    end
    say(lg, 'inflow %.2f: modern part %.5f (%.1f %% of the sample), relic needed %.5f, e-folding %.1f y, largest age: %g y (anywhere), %g y (slow zone)\n', ...
        Fm(i).Q, Fm(i).mS, 100 * Fm(i).mS / Gs, need(i), Fm(i).efold, Tmax(i, 1), Tmax(i, 2));
end
% identified set of the relic share against the least age; the seawater-only inflow closes the family from below
share = max(need, 0) / Gs; setS = nan(numel(P.minAges), 2, 2); nfeas = zeros(numel(P.minAges), 2);
for c = 1:2
    for j = 1:numel(P.minAges)
        ok = need >= 0 & Tmax(:, c)' >= P.minAges(j);
        nfeas(j, c) = sum(ok);
        lo = 0; if P.minAges(j) > 0 && any(ok), lo = 0; end                 % no relic at all (seawater only) is always admissible
        if any(ok), setS(j, :, c) = [lo, max(share(ok))]; else, setS(j, :, c) = [0 0]; end
    end
end
for j = 1:numel(P.minAges)
    say(lg, 'relic at least %4d y old: relic share in [%.3f, %.3f] (anywhere, %d inflows), [%.3f, %.3f] (slow zone, %d inflows)\n', P.minAges(j), ...
        setS(j, 1, 1), setS(j, 2, 1), nfeas(j, 1), setS(j, 1, 2), setS(j, 2, 2), nfeas(j, 2));
end
% bounds of the later sample over the family: relic of age >= T, sample reproduced
fut = nan(numel(P.minAges), 2);
kA = [1 101 201 301]; aA = [0 100 200 300];
for j = 1:numel(aA)
    lo = Inf; hi = -Inf;
    for i = 1:nQ
        if need(i) < 0 || need(i) > Fm(i).gS(:, j)' * Fm(i).eb(:, 1), continue; end
        vh = rg_knap(Fm(i).gF(:, j), Fm(i).gS(:, j), need(i), Fm(i).eb(:, 1), 'max');
        vl = rg_knap(Fm(i).gF(:, j), Fm(i).gS(:, j), need(i), Fm(i).eb(:, 1), 'min');
        lo = min(lo, Fm(i).mF + vl); hi = max(hi, Fm(i).mF + vh);
    end
    say(lg, 'chloride of mid-2026 over the family, relic emplaced %d y before 1965: [%.5f, %.5f]\n', aA(j), lo, hi);
    fut(j, :) = [lo hi];
end
Qs = [Fm.Q]; mS = [Fm.mS]; mF = [Fm.mF]; efold = [Fm.efold]; capS = cat(3, Fm.capS); capF = cat(3, Fm.capF); %#ok<NASGU>
lims = [Fm.limFS]; los = [Fm.lo]; his = [Fm.hi]; %#ok<NASGU>
save('-v7', fullfile(out, 'rg_family.mat'), 'Qs', 'mS', 'mF', 'efold', 'capS', 'capF', 'need', 'Tmax', 'share', 'setS', 'nfeas', 'fut', 'aA', 'Gs', 'lims', 'los', 'his');
fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
