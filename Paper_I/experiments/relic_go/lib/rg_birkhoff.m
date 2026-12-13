function [tau, Delta] = rg_birkhoff(Pm)
%RG_BIRKHOFF Birkhoff contraction coefficient of a positive matrix in Hilbert's projective metric.
%   Delta = max over (i, j, k, l) of log(P_ik P_jl / (P_jk P_il)) (projective diameter of the image of the cone),
%   tau = tanh(Delta / 4): d_H(P x, P y) <= tau d_H(x, y) for all positive x, y (Birkhoff, 1957; Hopf, 1963).
%   The diameter of P and of P' coincide. Cost O(N^3): for N up to about two thousand.
if any(Pm(:) <= 0), tau = 1; Delta = Inf; return; end
Lg = log(Pm); N = size(Pm, 2); Delta = 0;
for k = 1:N
    D = bsxfun(@minus, Lg, Lg(:, k));          % log(P_il / P_ik) for all i, l
    Delta = max(Delta, max(max(D, [], 1) - min(D, [], 1)));
end
tau = tanh(Delta / 4);
end
