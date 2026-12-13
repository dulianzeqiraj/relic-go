function R = rg_exp_mcx()
%RG_EXP_MCX Sodium with four exchanging cations against the single pair of Theorem 2 of Paper I, in a column,
%   with the end-members of Fushe-Kuqe (well 193 and Adriatic seawater).
%   A column of 2000 m in 100 cells carries water at 1 m/d with a dispersivity of 10 m (implicit upwind steps of
%   10 days, 200 steps per pore volume). After each transport step every cell is brought to exchange equilibrium:
%     pair   Na against the lumped other cations M = K + Ca + Mg, Gaines-Thomas with K = 0.45 (Section 5.4),
%     four   Na, K, Ca and Mg, Gaines-Thomas with the constants of Parkhurst and Appelo (2013): log K 0, 0.7, 0.8,
%            0.6 for NaX, KX, CaX2 and MgX2,
%   for exchange capacities of 20, 60, 200 and 600 meq per litre of pore water. Four histories:
%     rise       fresh column, seawater enters (chloride only rises)
%     fall       column of seawater, fresh water enters (chloride only falls)
%     rise-fall  fresh column, seawater for 1 pore volume, then fresh water for 3
%     fall-rise  column of seawater, fresh water for 5 pore volumes, then seawater for 1: seawater that enters
%                ground that an earlier salinity loaded with sodium and that fresh water has partly flushed
%   The sodium deviation d = Na - [Na_f + c (Na_s - Na_f)] (meq/L), c the seawater fraction from chloride, and
%   d / [c (Na_s - Na_f)], the deviation over the marine sodium, are recorded in every cell after every step.
%   In addition, one cell in equilibrium with each saline sample's mixture loses the normality that the sample
%   lost against mixing (res_fk/fk_rev.json), as one cation at a time, and the change of dissolved sodium is
%   recorded. Writes res_fk/fk_mcx.json.
%   usage: rg_exp_mcx
here = fileparts(fileparts(mfilename('fullpath')));
rf = fullfile(here, 'res_fk');
C = fkcl_config(); D = fkcl_read_data(C); Xh = fkcl_hydrochem(C, D);
ch = D.chem; sw = Xh.sw; i0 = find(strcmp(ch.well, '193'));
ions = {'Na', 'K', 'Ca', 'Mg'}; z = [1 1 2 2]; logk = [0 0.7 0.8 0.6];
meq = @(ion, mg) mg / C.molar.(ion) * C.charge.(ion);
wf = cellfun(@(i) meq(i, ch.(i)(i0)), ions); ws = cellfun(@(i) meq(i, sw.(i)), ions);
clf_ = meq('Cl', ch.Cl(i0)); cls = meq('Cl', sw.Cl);
Kgt = 0.45; logk2 = [0, -2 * log10(Kgt)];                     % pair: NaX and MX2 with Na/sqrt(M) coefficient K
caps = [20 60 200 600];
% ---------------------------------------------------------------- column
L = 2000; N = 100; dx = L / N; v = 1; aL = 10; Dd = aL * v; dt = 10; ppv = round(L / v / dt);
e = ones(N, 1);
A = spdiags([-(v / dx + Dd / dx ^ 2) * e, (1 / dt + v / dx + 2 * Dd / dx ^ 2) * e, -(Dd / dx ^ 2) * e], -1:1, N, N);
A(1, 1) = 1 / dt + v / dx + Dd / dx ^ 2 + 2 * Dd / dx ^ 2;     % inlet face at dx/2 from the first centre
A(N, N) = 1 / dt + v / dx + Dd / dx ^ 2;                       % outlet: no dispersive flux
bin = zeros(N, 1); bin(1) = v / dx + 2 * Dd / dx ^ 2;
[Lf, Uf, Pf, Qf] = lu(A);
solve = @(rhs) Qf * (Uf \ (Lf \ (Pf * rhs)));
H = struct('name', {'rise', 'fall', 'rise-fall', 'fall-rise'}, ...
           'init', {'f', 's', 'f', 's'}, 'seq', {{'s', 3}, {'f', 20}, {'s', 1; 'f', 3}, {'f', 5; 's', 1}});
R = struct(); R.column = struct('L', L, 'N', N, 'v', v, 'aL', aL, 'dt', dt, 'steps_per_pv', ppv);
R.par = mcx_par();                                    % thresholds of the comparison (compare below)
R.fall_rise_pv = [H(4).seq{1, 2}, H(4).seq{2, 2}];    % pore volumes of fresh water, then of seawater
R.K = Kgt; R.logk = logk; R.caps = caps;
R.fresh = wf; R.sea = ws;
for h = 1:numel(H)
    for q = 1:numel(caps)
        X = caps(q);
        out = struct();
        for model = 1:2
            if model == 1, w0f = wf; w0s = ws; lk = logk; zz = z;
            else, w0f = [wf(1), sum(wf(2:4))]; w0s = [ws(1), sum(ws(2:4))]; lk = logk2; zz = [1 2];
            end
            w0 = ifelse(H(h).init == 'f', w0f, w0s); cl0 = ifelse(H(h).init == 'f', clf_, cls);
            cdis = repmat(w0, N, 1); s = repmat(sorbedOf(w0, X, lk, zz), N, 1); cl = cl0 * e; x = [];
            stat = struct('dmax', -Inf, 'dmin', Inf, 'rmax', -Inf, 'rmin', Inf, 'D', [], 'C', []);
            for p = 1:size(H(h).seq, 1)
                win = ifelse(H(h).seq{p, 1} == 'f', w0f, w0s); clin = ifelse(H(h).seq{p, 1} == 'f', clf_, cls);
                for k = 1:H(h).seq{p, 2} * ppv
                    cdis = solve(cdis / dt + bin * win); cl = solve(cl / dt + bin * clin);
                    [cdis, s, x] = rg_mcx_eq(cdis + s, X, lk, zz, x);
                    c = (cl - clf_) / (cls - clf_);
                    d = cdis(:, 1) - (wf(1) + c * (ws(1) - wf(1)));
                    stat = record(stat, d, c, ws(1) - wf(1), mod(k, 5) == 0);
                end
            end
            out.(ifelse(model == 1, 'four', 'pair')) = stat;
        end
        R.(field(H(h).name)).(sprintf('X%d', X)) = compare(out, H(h).name, ws(1) - wf(1));
    end
end
% ---------------------------------------------------------------- one cell that loses normality
Vr = jsondecode(fileread(fullfile(rf, 'fk_rev.json')));
cell_ = struct();
for k = 1:numel(Vr.deviations)
    if iscell(Vr.deviations), dv = Vr.deviations{k}; else, dv = Vr.deviations(k); end
    f = (meq('Cl', ch.Cl(strcmp(ch.well, dv.well))) - clf_) / (cls - clf_);
    wmix = wf + f * (ws - wf); loss = -dv.dCat;
    r = zeros(numel(caps), 4);
    for q = 1:numel(caps)
        s0 = sorbedOf(wmix, caps(q), logk, z);
        for j = 1:4
            T = wmix + s0; T(j) = T(j) - loss;                     % the lost equivalents leave as cation j
            c1 = rg_mcx_eq(T, caps(q), logk, z);
            r(q, j) = c1(1) - wmix(1);                             % change of dissolved sodium (meq/L)
        end
    end
    cell_.(['w' dv.well]) = struct('loss', loss, 'dNa_obs', dv.dNa, 'change', r, 'maxratio', max(abs(r(:))) / loss);
end
R.normality = cell_;
rg_json(R, fullfile(rf, 'fk_mcx.json'));
fprintf('column and one-cell checks written to res_fk/fk_mcx.json\n');
end

% ---------------------------------------------------------------- helpers
function s = sorbedOf(w, X, logk, z)
% held amounts (meq/L of pore water) in equilibrium with the water w (meq/L), at the capacity X
k = 10 .^ logk ./ (1000 * z);
f = @(lx) sum(k .* w .* exp(lx * z)) - 1;
lx = fzero(f, [-60 60]);
s = X * k .* w .* exp(lx * z);
end

function stat = record(stat, d, c, dNa, keep)
% extremes of the deviation, and the deviation over the marine sodium where the seawater fraction is 0.001 or more
stat.dmax = max(stat.dmax, max(d)); stat.dmin = min(stat.dmin, min(d));
m = c >= 1e-3;
if any(m)
    rel = d(m) ./ (c(m) * dNa); stat.rmax = max(stat.rmax, max(rel)); stat.rmin = min(stat.rmin, min(rel));
end
if keep, stat.D = [stat.D, d]; stat.C = [stat.C, c]; end
end

function o = compare(out, name, dNa)
% the two models side by side: extremes, agreement of the signs and ratio of the magnitudes
P = out.pair; F = out.four;
o = struct('pair_dmax', P.dmax, 'pair_dmin', P.dmin, 'four_dmax', F.dmax, 'four_dmin', F.dmin, ...
           'pair_rmax', P.rmax, 'pair_rmin', P.rmin, 'four_rmax', F.rmax, 'four_rmin', F.rmin);
% signs are compared where the seawater fraction is 0.001 or more and either model deviates by more than 1% of
% the marine sodium of the cell; elsewhere the deviation is round-off or too small to be read
mp = mcx_par();
m = P.C >= 1e-3;
sig = m & (abs(P.D) > mp.sig * P.C * dNa | abs(F.D) > mp.sig * F.C * dNa);
o.npoints = nnz(sig);
o.same_sign = nnz(sign(P.D(sig)) == sign(F.D(sig))) / max(nnz(sig), 1);
both = abs(P.D) > 1e-3 & abs(F.D) > 1e-3 & sign(P.D) == sign(F.D);
rat = F.D(both) ./ P.D(both);
if isempty(rat), rat = NaN; end
o.ratio = [min(rat) median(rat) max(rat)];
if strcmp(name, 'fall-rise')
    % deviation over the marine sodium where the seawater fraction is 1.5% to 2.5% (well 340 holds 1.86%)
    m = P.C >= mp.near(1) & P.C <= mp.near(2); mf = F.C >= mp.near(1) & F.C <= mp.near(2);
    o.near340_pair = [min(P.D(m) ./ (P.C(m) * dNa)) max(P.D(m) ./ (P.C(m) * dNa))];
    o.near340_four = [min(F.D(mf) ./ (F.C(mf) * dNa)) max(F.D(mf) ./ (F.C(mf) * dNa))];
end
end

function P = mcx_par()
% sig: share of the marine sodium of a cell above which a deviation is read; near: band of seawater fraction
% around well 340 (1.86%)
P = struct('sig', 0.01, 'near', [0.015 0.025]);
end

function k = field(name)
k = strrep(name, '-', '_');
end

function v = ifelse(t, a, b)
if t, v = a; else, v = b; end
end
