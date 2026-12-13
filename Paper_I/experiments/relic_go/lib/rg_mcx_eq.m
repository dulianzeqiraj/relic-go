function [c, s, x] = rg_mcx_eq(T, X, logk, z, x0)
%RG_MCX_EQ Equilibrium of a cation exchanger with the water of each cell, several cations, Gaines-Thomas.
%   [c, s, x] = RG_MCX_EQ(T, X, logk, z, x0). T (N x m): total of each cation in a cell, dissolved plus held,
%   in meq per litre of pore water; X: exchange capacity (meq per litre of pore water, scalar or N x 1);
%   logk (1 x m): log10 of the constants of  I(z+) + z X-  =  I X_z  (Na 0, K 0.7, Ca 0.8, Mg 0.6 in the
%   database of Parkhurst and Appelo, 2013); z (1 x m): charges. The equivalent fraction of cation i on the
%   exchanger is  beta_i = 10^logk_i [I_i] x^z_i  with [I] the molar concentration (ideal water) and x the
%   activity of the free site, fixed by  sum_i beta_i = 1. The mass balance  c_i + X beta_i = T_i  gives
%       c_i = T_i / (1 + X 10^logk_i x^z_i / (1000 z_i)),
%   and sum_i beta_i = (sum_i T_i - sum_i c_i) / X increases with x, so x is found by safeguarded Newton steps
%   on log x. c (N x m) dissolved and s = T - c held (meq/L), x (N x 1). x0 (optional) is a first guess.
N = size(T, 1); X = X .* ones(N, 1);
k = 10 .^ logk(:)' ./ (1000 * z(:)');
if nargin < 5 || isempty(x0), x0 = ones(N, 1); end
g = @(lx) sum(T, 2) - sum(T ./ (1 + X .* k .* exp(lx * z(:)')), 2) - X;     % zero at equilibrium
lo = -60 * ones(N, 1); hi = 60 * ones(N, 1);
lx = log(max(x0, 1e-300)); lx = min(max(lx, lo + 1), hi - 1);
for it = 1:200
    e = exp(lx * z(:)'); den = 1 + X .* k .* e;
    G = sum(T, 2) - sum(T ./ den, 2) - X;
    dG = sum(T .* (X .* k .* e .* z(:)') ./ den .^ 2, 2);              % dG / dlx > 0
    lo(G < 0) = lx(G < 0); hi(G > 0) = lx(G > 0);
    step = -G ./ max(dG, realmin);
    nl = lx + step;
    bad = ~(nl > lo & nl < hi) | ~isfinite(nl);
    nl(bad) = 0.5 * (lo(bad) + hi(bad));                                  % bisection where Newton leaves the bracket
    if max(abs(nl - lx)) < 1e-13, lx = nl; break, end
    lx = nl;
end
x = exp(lx);
c = T ./ (1 + X .* k .* exp(lx * z(:)'));
s = T - c;
if max(abs(g(lx)) ./ max(X, 1)) > 1e-10
    error('rg:mcx', 'exchange equilibrium did not converge (residual %.2e)', max(abs(g(lx)) ./ X));
end
end
