function H = rg_fk_chem()
%RG_FK_CHEM Hydrochemistry of the four analyses of Cenameri and Beqiraj (2016) for the field code.
%   Reads the workbook (fkcl_read_data), computes the seawater fraction and the deviations from conservative
%   mixing with the chloride study (fkcl_hydrochem) and writes res_fk/hydrochem.json:
%     seawater_mgL   Adriatic seawater (standard seawater at S = 38.3), mg/L, one decimal
%     fresh_mgL      the fresh end member, well 193, as analysed (mg/L)
%     seawater_BEX, seawater_ClBr
%     wells          per analysis: deviations dNa, dCa, dMg, dK, dSO4 (meq/L), seawater fraction f, Cl, Na, TDS,
%                    Na/Cl, Revelle index, BEX, BEX of the mixture, their difference, gains against well 193,
%                    and the Cl/Br expected for marine and for halite chloride; four decimals, as published
%   usage: rg_fk_chem
here = fileparts(fileparts(mfilename('fullpath')));
C = fkcl_config(); D = fkcl_read_data(C); X = fkcl_hydrochem(C, D);
r = @(x, n) str2double(sprintf('%.*f', n, x));         % rounding of the published table
sw = X.sw; ch = D.chem; i0 = find(strcmp(ch.well, '193'));
H = struct();
H.seawater_mgL = struct('Cl', r(sw.Cl, 1), 'Na', r(sw.Na, 1), 'Mg', r(sw.Mg, 1), 'Ca', r(sw.Ca, 1), 'K', r(sw.K, 1), ...
                        'SO4', r(sw.SO4, 1), 'HCO3', r(sw.HCO3, 1), 'Br', r(sw.Br, 1));
H.fresh_mgL = struct('Cl', ch.Cl(i0), 'Na', ch.Na(i0), 'K', ch.K(i0), 'Ca', ch.Ca(i0), 'Mg', ch.Mg(i0), ...
                     'SO4', ch.SO4(i0), 'HCO3', ch.HCO3(i0));
H.seawater_BEX = r(X.BEXsw, 4); H.seawater_ClBr = r(X.ClBr_sw, 1);
W = cell(1, numel(X.well));
for k = 1:numel(X.well)
    w = struct('dNa', r(X.dNa(k), 4), 'dCa', r(X.dCa(k), 4), 'dMg', r(X.dMg(k), 4), 'dK', r(X.dK(k), 4), ...
               'dSO4', r(X.dSO4(k), 4), 'well', X.well{k}, 'f', r(X.f(k), 4), 'Cl', ch.Cl(k), 'Na', ch.Na(k), ...
               'TDS', ch.TDS(k), 'NaCl', r(X.NaCl(k), 4), 'revelle', r(X.revelle(k), 4), 'BEX', r(X.BEX(k), 4), ...
               'BEX_mix', r(X.BEXmix(k), 4), 'dBEX', r(X.dBEX(k), 4), 'gain_Na', r(X.gainNa(k), 4), ...
               'gain_Cl', r(X.gainCl(k), 4), 'gain_other_max', r(X.gainOtherMax(k), 4));
    if k ~= i0
        w.ClBr_marine = [r(X.ClBr_marine(k, 1), 1) r(X.ClBr_marine(k, 2), 1)];
        w.ClBr_halite_min = r(X.ClBr_halite(k), 1);
    end
    w.state = X.class{k};
    if k == i0, w.state = 'fresh end-member'; end
    W{k} = w;
end
H.wells = W;
rg_json(H, fullfile(here, 'res_fk', 'hydrochem.json'));
fprintf('hydrochemistry of %d analyses written to res_fk/hydrochem.json\n', numel(W));
end
