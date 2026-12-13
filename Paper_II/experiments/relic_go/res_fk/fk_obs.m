function O = fk_obs()
%FK_OBS Measured inputs of the field site, read from the files that hold them. The only values typed here
%   are a quoted chloride trend, the atomic masses and two parameters of the exchange model.
%   res_fk/hydrochem.json   (rg_fk_chem.m) seawater (mg/L), the fresh end member (well 193, mg/L) and, for
%                           wells 340, 503 and 341, the seawater fraction f of the sample of 2001 and the deviation
%                           dNa of sodium from mixing (meq/L)
%   res_fk/fk_maps.json     TDS class of well 275 (no analysis; the upper limit of its class is used)
%   Fields: CLS, CLF   chloride of seawater and of the fresh end member (mg/L)
%           SALT       sea salt without bicarbonate and bromide (mg/L)
%           G.w340, G.w503, G.w341, G.w275   seawater fraction of the sample (for 275, the most its TDS class allows
%                      when all the salt is sea salt without bicarbonate)
%           dNa.w340 ...  sodium deviations (meq/L); relObs.w340 ... the same as a share of the marine sodium of the
%                      sample, dNa / (f (Nas - Naf))
%           ex         inputs of the Gaines-Thomas exchange (meq/L): sodium of the fresh end member and of seawater
%                      (Naf, Nas), their totals of sodium, calcium and magnesium (Nf, Ns), selectivity K, capacity cec
%           trend.w503, trend.w341   chloride of 1984, 1999 and 2001 (mg/L) quoted from Cenameri and Beqiraj (2016)
here = rg_setup();
H = jsondecode(fileread(fullfile(here, 'res_fk', 'hydrochem.json')));
M = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_maps.json')));
mNa = 22.98977; mCa = 40.078; mMg = 24.305;                 % g/mol
sw = H.seawater_mgL; fw = H.fresh_mgL;
O.CLS = sw.Cl; O.CLF = fw.Cl;
O.ex = struct('Naf', fw.Na / mNa, 'Nas', sw.Na / mNa, 'Nf', fw.Na / mNa + 2 * fw.Ca / mCa + 2 * fw.Mg / mMg, ...
              'Ns', sw.Na / mNa + 2 * sw.Ca / mCa + 2 * sw.Mg / mMg, ...
              'K', 0.45, ...       % Ca/Na and Mg/Na selectivities of the common databases are about 0.4 and 0.5
              'cec', 60);          % central exchange capacity (meq per litre of pore water); the scans use 20 to 600
wl = H.wells; if ~iscell(wl), wl = num2cell(wl); end
for k = 1:numel(wl)
    w = wl{k}; n = ['w', w.well];
    if isfield(w, 'dNa') && ~strcmp(w.well, '193')
        O.G.(n) = w.f; O.dNa.(n) = w.dNa; O.relObs.(n) = w.dNa / (w.f * (O.ex.Nas - O.ex.Naf));
    end
end
salt = sw.Cl + sw.Na + sw.K + sw.Ca + sw.Mg + sw.SO4;     % sea salt without bicarbonate and bromide (mg/L)
O.SALT = salt;
cls = M.wells.x275{3}; tmax = str2double(cls(find(cls == '-', 1) + 1:end));
O.G.w275 = (tmax * sw.Cl / salt - O.CLF) / (O.CLS - O.CLF);
O.trend = struct('w503', [961 1070 1048], 'w341', [1136 1008 1037]);
end
