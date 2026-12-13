function [v, x, lam, kfrac] = rg_knap(p, a, G, xbar, sense)
%RG_KNAP Sharp bound of a linear target over all bounded fields that reproduce one datum (continuous knapsack).
%   [v, x, lam] = RG_KNAP(p, a, G, xbar, 'max') solves  max p'x  subject to  a'x = G,  0 <= x <= xbar  (a > 0,
%   xbar >= 0). The optimal field is bang-bang: x_i = xbar_i where p_i/a_i > lam, 0 where p_i/a_i < lam, with at
%   most one cell in between (kfrac). 'min' gives the lower bound. v = NaN if G > a'xbar (no admissible field).
if nargin < 5, sense = 'max'; end
p = p(:); a = a(:); xbar = xbar(:); x = zeros(size(p)); lam = NaN; kfrac = 0;
if G > a' * xbar * (1 + 1e-12) || G < 0, v = NaN; return; end
r = p ./ a;
if strcmp(sense, 'max'), [~, ord] = sort(r, 'descend'); else, [~, ord] = sort(r, 'ascend'); end
ord = ord(xbar(ord) > 0);
cum = cumsum(a(ord) .* xbar(ord));
k = find(cum >= G * (1 - 1e-14), 1, 'first');
if isempty(k), k = numel(ord); end
x(ord(1:k - 1)) = xbar(ord(1:k - 1));
prev = 0; if k > 1, prev = cum(k - 1); end
x(ord(k)) = min(xbar(ord(k)), max(0, (G - prev) / a(ord(k))));
lam = r(ord(k)); kfrac = ord(k);
v = p' * x;
end
