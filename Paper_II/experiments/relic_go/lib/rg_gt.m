function [q, qu, bet] = rg_gt(u, c, ex)
%RG_GT Sorbed sodium in the binary Gaines-Thomas exchange of Na+ against the lumped divalent cations M2+.
%   [q, qu, bet] = RG_GT(u, c, ex). u: sodium scaled between the fresh inflow (0) and seawater (1); c: seawater
%   fraction, which fixes the total cation normality N(c) = Nf + c (Ns - Nf) because the anions are conservative.
%   ex.Naf, ex.Nas  sodium of the fresh inflow and of seawater (meq/L)
%   ex.Nf, ex.Ns    cation normality Na + M of the fresh inflow and of seawater (meq/L)
%   ex.K            Gaines-Thomas coefficient of Na+ + 1/2 M-X2 = Na-X + 1/2 M2+ on the molar scale (mol/L)
%   ex.cec          exchange capacity per litre of pore water (meq/L), scalar or one value per cell
%   The equivalent fraction bet of sodium on the exchanger solves bet / sqrt(1 - bet) = K [Na] / sqrt([M]).
%   q = cec * bet / (Nas - Naf) is the sorbed sodium per unit pore volume on the scale of u, qu = dq/du at fixed c.
%   Outside the admissible interval 0 <= Na <= N(c) the isotherm is continued by constants (qu = 0 there).
dNa = ex.Nas - ex.Naf;
Ntot = ex.Nf + c .* (ex.Ns - ex.Nf);
Na = ex.Naf + u .* dNa;
lo = Na <= 0; hi = Na >= Ntot;
Na = min(max(Na, 0), Ntot);
Meq = max(Ntot - Na, 0);
sM = sqrt(max(Meq, realmin) / 2000);                      % sqrt of the molar concentration of M2+ (mol/L)
a = ex.K .* (Na / 1000) ./ sM;
r = sqrt(a .^ 2 + 4);
bet = 2 * a ./ (a + r);                                   % stable form of a (sqrt(a^2 + 4) - a) / 2
bet(hi) = 1; bet(lo) = 0;
q = ex.cec .* bet / dNa;
if nargout > 1
    dbda = 8 ./ (r .* (a + r) .^ 2);
    dadu = ex.K .* dNa / 1000 ./ sM .* (1 + Na ./ (2 * max(Meq, realmin)));
    qu = ex.cec .* dbda .* dadu / dNa;
    qu(lo | hi) = 0;
end
end
