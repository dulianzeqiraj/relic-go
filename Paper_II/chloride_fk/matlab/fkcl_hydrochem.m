function H = fkcl_hydrochem(C, D)
%FKCL_HYDROCHEM  Seawater fractions and ion-exchange indicators of the four analyses.
%
%   H = FKCL_HYDROCHEM(C, D) uses the conservative mixing of the freshest sample
%   (well 193) with Adriatic seawater (standard seawater scaled to S = 38.3):
%       f       = (Cl - Cl_f) / (Cl_sw - Cl_f)                       seawater fraction
%       dX      = X_obs - [X_f + f (X_sw - X_f)]   in meq/L          ion-exchange deviation
%       Na/Cl   molar ratio (seawater 0.86)
%       Revelle = Cl / HCO3 in meq/L (Revelle 1941)
%       BEX     = Na + K + Mg - 1.0716 Cl in meq/L (Stuyfzand 2008)
%       BEXmix  = BEX of the conservative mixture (same chloride as the sample)
%       dBEX    = BEX - BEXmix = dNa + dK + dMg: < 0 salinization, > 0 freshening,
%                 whatever the BEX of the fresh end-member (well 193: +2.45 meq/L)
%       gainNa, gainCl = concentration minus that of well 193, in meq/L; gainOtherMax = largest
%                 absolute gain of Ca, Mg, K, SO4 and HCO3
%       ClBr_marine = Cl/Br (by mass) predicted if the chloride is marine,
%                 Br = Br_f + f (Br_sw - Br_f), with Br_f = Cl_f / [100 200] (Davis et al. 1998)
%       ClBr_halite = smallest Cl/Br predicted if the gained chloride is dissolved halite (Cl/Br 1000 or more)
%   and the chloride trend of wells 341 and 503 (1984-2001).

    sw = struct();
    fn = fieldnames(C.sw35);
    for q = 1:numel(fn), sw.(fn{q}) = C.sw35.(fn{q}) * C.S_adr / 35 * C.rho_sw; end
    ch = D.chem;
    ifr = find(strcmp(ch.well, '193'));
    meq = @(ion, mg) mg / C.molar.(ion) * C.charge.(ion);
    bex = @(na, k, mg, cl) meq('Na', na) + meq('K', k) + meq('Mg', mg) - 1.0716 * meq('Cl', cl);
    n = numel(ch.well);
    H.well = ch.well; H.position = ch.position; H.sw = sw;
    H.f = (ch.Cl - ch.Cl(ifr)) / (sw.Cl - ch.Cl(ifr));
    ions = {'Na', 'Ca', 'Mg', 'K', 'SO4'};
    mix = struct();
    for q = 1:numel(ions)
        ion = ions{q};
        mix.(ion) = ch.(ion)(ifr) + H.f * (sw.(ion) - ch.(ion)(ifr));
        H.(['d' ion]) = meq(ion, ch.(ion)) - meq(ion, mix.(ion));
    end
    H.NaCl = (ch.Na / C.molar.Na) ./ (ch.Cl / C.molar.Cl);
    H.revelle = meq('Cl', ch.Cl) ./ meq('HCO3', ch.HCO3);
    H.BEX = bex(ch.Na, ch.K, ch.Mg, ch.Cl);
    H.BEXmix = bex(mix.Na, mix.K, mix.Mg, ch.Cl);
    H.dBEX = H.BEX - H.BEXmix;
    H.BEXsw = bex(sw.Na, sw.K, sw.Mg, sw.Cl);
    H.gainNa = meq('Na', ch.Na) - meq('Na', ch.Na(ifr));
    H.gainCl = meq('Cl', ch.Cl) - meq('Cl', ch.Cl(ifr));
    oth = {'Ca', 'Mg', 'K', 'SO4', 'HCO3'}; H.gainOtherMax = zeros(n, 1);
    for q = 1:numel(oth)
        H.gainOtherMax = max(H.gainOtherMax, abs(meq(oth{q}, ch.(oth{q})) - meq(oth{q}, ch.(oth{q})(ifr))));
    end
    % Cl/Br predicted for a marine and for a halite origin of the chloride above that of well 193
    brf = ch.Cl(ifr) ./ C.clbr_fresh;                               % bromide of the fresh water, mg/L (high, low)
    H.ClBr_sw = sw.Cl / sw.Br;
    H.ClBr_marine = NaN(n, 2); H.ClBr_halite = NaN(n, 1);
    for k = 1:n
        if H.f(k) > 0
            r = ch.Cl(k) ./ (brf + H.f(k) * (sw.Br - brf));
            H.ClBr_marine(k, :) = [min(r) max(r)];
            H.ClBr_halite(k) = ch.Cl(k) / ((ch.Cl(k) - ch.Cl(ifr)) / C.clbr_halite + max(brf));
        end
    end
    H.TDS = ch.TDS; H.Cl = ch.Cl; H.sw_pct_source = ch.sw_pct;
    H.class = cell(n, 1);
    for k = 1:n
        if H.f(k) < 1e-6, H.class{k} = 'fresh (end-member)';
        elseif H.dBEX(k) < 0, H.class{k} = 'salinization (reverse cation exchange)';
        else, H.class{k} = 'sodium excess: freshening or non-marine NaCl';
        end
    end
    % chloride trend
    H.trend = D.trend;
    H.trend.rate = (D.trend.Cl(:, end) - D.trend.Cl(:, 1)) / (D.trend.years(end) - D.trend.years(1));
end
