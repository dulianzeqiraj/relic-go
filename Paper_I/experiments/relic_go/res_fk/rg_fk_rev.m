function V = rg_fk_rev()
%RG_FK_REV The four analyses in full, their ion balances, the deviation of every major ion from conservative
%   mixing, the sodium of well 340 against the choice of the fresh end-member, the grid numbers of the sections
%   and the sections that meet the documented transmissivity (Sections 5.1, 5.3 and 5.4 of Paper I).
%   Reads the workbook (fkcl_read_data), res_fk/ens_sections.json, res_fk/fk3_secens_el.json and _eo.json and the
%   grid of the median section (out/fk_section_p50.mat), and writes res_fk/fk_rev.json:
%     seawater       the seawater end-member (mg/L) and the salinity and density used to scale it
%     analyses       per well: position, T, pH, major ions and TDS as published (mg/L), the sums of cations and
%                    anions (meq/L), the ion balance (%), the seawater fraction, BEX and its deviation from mixing,
%                    the TDS of the ions with bicarbonate counted in full and as carbonate (dry residue), the ionic
%                    strength and the saturation indices of calcite and dolomite (upper bounds, no ion pairs)
%     deviations     per saline well: deviation of Na, K, Ca, Mg, HCO3, SO4 and NO3 from mixing (meq/L), their
%                    sums over the cations and over the anions, and the sodium deviation over the marine sodium
%     endmember      the sodium deviation of each saline well against the sodium Naf of the fresh end-member, the
%                    sodium at which it changes sign, the sodium of a Na-HCO3 water of 300 to 500 mg/L, the
%                    deviation of well 340 at its ends, the share of such a water in the fresh component that
%                    cancels the excess, the sodium share of the cations above which condition (18) fails, and the
%                    limit of (18) with activity coefficients at the ionic strength of the mixture (act)
%     grid           column width, layer thickness, dispersivities, grid Peclet numbers, numerical dispersivities
%     ens            per reading of the sea boundary: the sections within 4000 to 8000 m2/d, their head before
%                    pumping and the depth at which they reach the observed fraction of well 340
%   usage: rg_fk_rev
here = fileparts(fileparts(mfilename('fullpath')));
rf = fullfile(here, 'res_fk');
C = fkcl_config(); D = fkcl_read_data(C); X = fkcl_hydrochem(C, D);
ch = D.chem; sw = X.sw; i0 = find(strcmp(ch.well, '193')); n = numel(ch.well);
mol = C.molar; mol.NO3 = 62.004; zc = C.charge; zc.NO3 = 1;
meq = @(ion, mg) mg / mol.(ion) * zc.(ion);
r = @(x, k) str2double(sprintf('%.*f', k, x));
cats = {'Na', 'K', 'Ca', 'Mg'}; an = {'Cl', 'HCO3', 'SO4', 'NO3'};
sw.NO3 = 0;

% ---------------------------------------------------------------- seawater end-member
V.seawater = struct('Cl', r(sw.Cl, 0), 'Na', r(sw.Na, 0), 'Mg', r(sw.Mg, 0), 'Ca', r(sw.Ca, 0), 'K', r(sw.K, 0), ...
                    'SO4', r(sw.SO4, 0), 'HCO3', r(sw.HCO3, 0), 'Br', r(sw.Br, 1), 'S', C.S_adr, 'rho', C.rho_sw, ...
                    'ClBr', r(sw.Cl / sw.Br, 1), 'NaCl', r(meq('Na', sw.Na) / meq('Cl', sw.Cl), 3));

% ---------------------------------------------------------------- the analyses in full
A = cell(1, n);
for k = 1:n
    sc = 0; sa = 0;
    for q = 1:numel(cats), sc = sc + meq(cats{q}, ch.(cats{q})(k)); end
    for q = 1:numel(an), v = ch.(an{q})(k); if isfinite(v), sa = sa + meq(an{q}, v); end, end
    ions = ch.Na(k) + ch.K(k) + ch.Ca(k) + ch.Mg(k) + ch.Cl(k) + ch.HCO3(k) + ch.SO4(k) + max(ch.NO3(k), 0);
    a = struct('well', ch.well{k}, 'position', ch.position{k}, 'T', ch.T(k), 'pH', ch.pH(k), ...
               'HCO3', ch.HCO3(k), 'SO4', ch.SO4(k), 'Cl', ch.Cl(k), 'NO3', ch.NO3(k), 'Ca', ch.Ca(k), ...
               'Mg', ch.Mg(k), 'Na', ch.Na(k), 'K', ch.K(k), 'TDS', ch.TDS(k), ...
               'cat', r(sc, 2), 'an', r(sa, 2), 'balance', r(100 * (sc - sa) / (sc + sa), 1), ...
               'f', r(100 * X.f(k), 2), 'BEX', r(X.BEX(k), 2), 'dBEX', r(X.dBEX(k), 2), ...
               'tds_ions', r(ions, 0), 'tds_dry', r(ions - ch.HCO3(k) * (1 - 30.008 / 61.017), 0));
    [a.SIcal, a.SIdol, a.I] = satidx(ch, k, meq, mol);
    a.SIcal = r(a.SIcal, 2); a.SIdol = r(a.SIdol, 2); a.I = r(a.I, 4);
    A{k} = a;
end
V.analyses = A;
% bromide assumed by the chloride study: Cl/Br of the fresh water (by mass) and smallest Cl/Br of halite
V.clbr = struct('fresh', C.clbr_fresh, 'halite', C.clbr_halite);

% ---------------------------------------------------------------- deviations of every major ion from mixing
Dv = {};
ions = [cats, {'HCO3', 'SO4', 'NO3'}];
for k = 1:n
    if k == i0, continue, end
    f = X.f(k); d = struct('well', ch.well{k});
    sC = 0; sA = 0;
    for q = 1:numel(ions)
        ion = ions{q}; x0 = ch.(ion)(i0); xk = ch.(ion)(k);
        if ~isfinite(x0), x0 = 0; end
        if ~isfinite(xk), xk = 0; end
        dv = meq(ion, xk) - meq(ion, x0 + f * (sw.(ion) - x0));
        d.(['d' ion]) = r(dv, 2);
        if any(strcmp(ion, cats)), sC = sC + dv; else, sA = sA + dv; end
    end
    d.dCat = r(sC, 2); d.dAn = r(sA, 2);
    dNa = meq('Na', sw.Na) - meq('Na', ch.Na(i0));
    d.relNa = r((meq('Na', ch.Na(k)) - meq('Na', ch.Na(i0) + f * (sw.Na - ch.Na(i0)))) / (f * dNa), 3);
    d.lossK = r(100 * (1 - (ch.K(k) - ch.K(i0)) / (f * (sw.K - ch.K(i0)))), 0);
    d.lossMg = r(100 * (1 - (ch.Mg(k) - ch.Mg(i0)) / (f * (sw.Mg - ch.Mg(i0)))), 0);
    Dv{end + 1} = d; %#ok<AGROW>
end
V.deviations = Dv;

% ---------------------------------------------------------------- sodium against the fresh end-member
NaSw = meq('Na', sw.Na); Naf0 = meq('Na', ch.Na(i0));
grid = 0:0.05:10; E = struct();
E.Naf = grid; E.Naf193 = r(Naf0, 2);
saline = setdiff(1:n, i0);
for k = saline
    f = X.f(k); Nao = meq('Na', ch.Na(k));
    rel = (Nao - (grid + f * (NaSw - grid))) ./ (f * (NaSw - grid));
    zero = (Nao - f * NaSw) / (1 - f);                             % the fresh sodium that makes the deviation vanish
    E.(['w' ch.well{k}]) = struct('rel', round(rel * 1000) / 1000, 'zero', r(zero, 2), ...
                                  'zero_mg', r(zero * mol.Na, 0), 'rel193', r((Nao - (Naf0 + f * (NaSw - Naf0))) / ...
                                  (f * (NaSw - Naf0)), 3));
end
% sodium of a Na-HCO3 water of 300 to 500 mg/L in which sodium is a share s of the cations (equivalents): Cl, SO4,
% NO3 and K as in well 193, Ca and Mg in the ratio of well 193, bicarbonate balances; TDS of the ions with
% bicarbonate counted in full or as carbonate
fixed_an = meq('Cl', ch.Cl(i0)) + meq('SO4', ch.SO4(i0)) + meq('NO3', max(ch.NO3(i0), 0));
fixed_mg = ch.Cl(i0) + ch.SO4(i0) + max(ch.NO3(i0), 0) + ch.K(i0);
Kq = meq('K', ch.K(i0)); caf = meq('Ca', ch.Ca(i0)) / (meq('Ca', ch.Ca(i0)) + meq('Mg', ch.Mg(i0)));
mgPerMeqM = caf * mol.Ca / 2 + (1 - caf) * mol.Mg / 2;
shares = [0.5 1]; tdsv = [300 500]; hco3w = [1, 30.008 / 61.017];
NaR = zeros(2, 2, 2);
for a = 1:2, for b = 1:2, for cnv = 1:2
    s = shares(a);
    % total cations Z (meq/L): Na = s Z, M = (1 - s) Z - K (not below 0), HCO3 = Z - fixed anions
    tds = @(Z) s * Z * mol.Na + max((1 - s) * Z - Kq, 0) * mgPerMeqM + fixed_mg + hco3w(cnv) * (Z - fixed_an) * mol.HCO3;
    Z = fzero(@(Z) tds(Z) - tdsv(b), [fixed_an + 1e-6, 100]);
    NaR(a, b, cnv) = s * Z;
end, end, end
E.loc_full = [r(min(min(NaR(:, :, 1))), 2) r(max(max(NaR(:, :, 1))), 2)];
E.loc_dry = [r(min(min(NaR(:, :, 2))), 2) r(max(max(NaR(:, :, 2))), 2)];
E.loc = [r(min(NaR(:)), 2) r(max(NaR(:)), 2)];
k = find(strcmp(ch.well, '340')); f = X.f(k); Nao = meq('Na', ch.Na(k));
relAt = @(Naf) (Nao - (Naf + f * (NaSw - Naf))) ./ (f * (NaSw - Naf));
E.rel340_loc = [r(relAt(E.loc(1)), 3) r(relAt(E.loc(2)), 3)];
exc = Nao - (Naf0 + f * (NaSw - Naf0));                             % excess against well 193 (meq/L)
E.excess340 = r(exc, 2);
E.share_cancel = [r(min(1, exc / ((1 - f) * (E.loc(2) - Naf0))), 2) r(min(1, exc / ((1 - f) * (E.loc(1) - Naf0))), 2)];
% condition (18) for a fresh water whose sodium is a share s of the cations, K as in well 193
Ms = meq('Ca', sw.Ca) + meq('Mg', sw.Mg); Mf0 = meq('Ca', ch.Ca(i0)) + meq('Mg', ch.Mg(i0));
lim = 2 * (NaSw - Naf0) / (Ms - Mf0);
E.limit18 = r(lim, 1); E.ratio193 = r(Naf0 / Mf0, 2);
E.share18 = r(lim / (1 + lim), 2);                                  % Na / (Na + M) at which Na/M equals the limit
% the same condition with activity coefficients (Davies, A = 0.50 near 15 degrees C) at the ionic strength of the
% mixture: (E2) holds if Na/sqrt(M), each times its activity coefficient, does not decrease along the mixing line.
% The fresh water is that of well 193 with its sodium changed (balanced by a monovalent anion)
ionI = @(w) 0.5e-3 * (meq('Na', w.Na) + meq('K', w.K) + 2 * meq('Ca', w.Ca) + 2 * meq('Mg', w.Mg) + ...
                      meq('Cl', w.Cl) + meq('HCO3', w.HCO3) + 2 * meq('SO4', w.SO4));
w0 = struct('Na', ch.Na(i0), 'K', ch.K(i0), 'Ca', ch.Ca(i0), 'Mg', ch.Mg(i0), 'Cl', ch.Cl(i0), ...
            'HCO3', ch.HCO3(i0), 'SO4', ch.SO4(i0));
I0 = ionI(w0); Is = ionI(sw);
davies = @(I, z) 10 .^ (-0.50 * z ^ 2 * (sqrt(I) ./ (1 + sqrt(I)) - 0.3 * I));
cg = linspace(0, 1, 4001);
rises = @(Naf, act) all(diff(lnratio(Naf, Mf0, NaSw, Ms, I0 + 1e-3 * (Naf - Naf0), Is, cg, davies, act)) >= -1e-12);
lims = zeros(1, 2);
for act = 0:1
    lo = 0; hi = 60 * Mf0;
    for it = 1:60, mid = (lo + hi) / 2; if rises(mid, act), lo = mid; else, hi = mid; end, end
    lims(act + 1) = lo / Mf0;
end
E.act = struct('I_fresh', r(I0, 4), 'I_sea', r(Is, 3), 'gNa_sea', r(davies(Is, 1), 2), 'gM_sea', r(davies(Is, 2), 2), ...
               'limit_ideal', r(lims(1), 1), 'limit_davies', r(lims(2), 1), 'holds193', rises(Naf0, 1));
V.endmember = E;

% ---------------------------------------------------------------- grid of the sections
Z = load(fullfile(here, 'out', 'fk_section_p50.mat'), 'xe', 'ze');
dx = median(diff(Z.xe(:))); dz = median(abs(diff(Z.ze(:))));
V.grid = struct('dx', r(dx, 1), 'dz', r(dz, 2), 'aL', C.secAL, 'aT', C.secAT, 'Pe_x', r(dx / C.secAL, 1), ...
                'Pe_z', r(dz / C.secAT, 1), 'anum_x', r(dx / 2, 1), 'anum_z', r(dz / 2, 2), 'Dm', C.secDm);

% ---------------------------------------------------------------- sections within the documented transmissivity
ES = jsondecode(fileread(fullfile(rf, 'ens_sections.json')));
sets = {'lagoon', 'el'; 'open', 'eo'}; Tdoc = [4000 8000];
for q = 1:2
    L = ES.(sets{q, 1}); if isstruct(L), L = num2cell(L); end
    S = jsondecode(fileread(fullfile(rf, ['fk3_secens_' sets{q, 2} '.json'])));
    T = cellfun(@(x) x.T, L); tags = cellfun(@(x) x.tag, L, 'UniformOutput', false);
    head = cellfun(@(t) one(S.mem.(t).head), tags); zob = cellfun(@(t) one(S.mem.(t).zObs), tags);
    in = find(T >= Tdoc(1) & T <= Tdoc(2));
    G = struct('n', numel(L), 'n_in', numel(in), 'tags', {tags(in)}, 'T', round(T(in)), ...
               'head', round(head(in) * 10) / 10, 'zObs', round(zob(in)), 'head_max', r(max(head), 1), ...
               'n_head6', nnz(head >= 6), 'T_min', round(min(T)), 'T_max', round(max(T)));
    V.ens.(sets{q, 1}) = G;
end

rg_json(V, fullfile(rf, 'fk_rev.json'));
fprintf('analyses, deviations, end-member, grid and sections written to res_fk/fk_rev.json\n');
end

function [sic, sid, I] = satidx(ch, k, meq, mol)
% saturation indices of calcite and dolomite from the temperature, the pH and the major ions of one analysis:
% activities by the equation of Davies (A = 0.50), no ion pairs (which makes both indices upper bounds), constants
% of the PHREEQC database (phreeqc.dat): analytic expressions for calcite and HCO3-, van 't Hoff for dolomite
TK = ch.T(k) + 273.15; L = log10(TK);
lkcal = -171.9065 - 0.077993 * TK + 2839.319 / TK + 71.595 * L;
lkhco3 = 107.8871 + 0.03252849 * TK - 5151.79 / TK - 38.92561 * L + 563713.9 / TK ^ 2;   % CO3-2 + H+ = HCO3-
lkdol = -17.09 - (-9.436 * 4184) / (8.314 * log(10)) * (1 / TK - 1 / 298.15);
no3 = max(ch.NO3(k), 0); if ~isfinite(no3), no3 = 0; end
I = 0.5e-3 * (meq('Na', ch.Na(k)) + meq('K', ch.K(k)) + 2 * meq('Ca', ch.Ca(k)) + 2 * meq('Mg', ch.Mg(k)) + ...
              meq('Cl', ch.Cl(k)) + meq('HCO3', ch.HCO3(k)) + 2 * meq('SO4', ch.SO4(k)) + no3 / 62.004);
g = @(z) 10 ^ (-0.50 * z ^ 2 * (sqrt(I) / (1 + sqrt(I)) - 0.3 * I));
aCa = g(2) * ch.Ca(k) / mol.Ca * 1e-3; aMg = g(2) * ch.Mg(k) / mol.Mg * 1e-3;
aCO3 = g(1) * ch.HCO3(k) / mol.HCO3 * 1e-3 * 10 ^ (ch.pH(k)) / 10 ^ lkhco3;
sic = log10(aCa * aCO3) - lkcal;
sid = log10(aCa * aMg * aCO3 ^ 2) - lkdol;
end

function la = lnratio(Naf, Mf, NaSw, Ms, If, Is, c, davies, act)
% log of the Gaines-Thomas ratio a along the mixing line, up to a constant; act = 1 with activity coefficients
Na = Naf + c * (NaSw - Naf); M = Mf + c * (Ms - Mf); I = If + c * (Is - If);
la = log(Na) - 0.5 * log(M);
if act, la = la + log(davies(I, 1)) - 0.5 * log(davies(I, 2)); end
end

function v = one(x)
% a scalar from a JSON value that may be empty (null) or hold one value per band
if isempty(x), v = NaN; else, v = x(1); end
end
