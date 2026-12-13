function [E, Ek, who] = rg_cap(c0, C, ex)
%RG_CAP Upper bound on the sodium deviation that holds for every flow (Corollary 5(a) of Paper I).
%   [E, Ek, who] = RG_CAP(c0, C, ex). c0 (N x 1) the chloride before the history, C (N x n) the chloride after every
%   step, ex the exchange parameters of rg_gt. With Phi_i(E; c) = E + q_i(c + E; c), the bound is E^0 = 0 and
%       E^k = max(0, max_i Phi_i^(-1)(Phi_i(E^(k-1); c_i^(k-1)); c_i^k)),
%   and u^k <= c^k + E^k in every cell whatever the transport operators of the steps, provided they meet (A1)-(A4).
%   E is E^n, Ek the whole sequence (1 x n), who the cell that sets E^k at each step (0 where E^k = 0).
[N, n] = size(C); if isscalar(ex.cec), ex.cec = ex.cec * ones(N, 1); end
Ek = zeros(1, n); who = zeros(1, n); e = 0; cp = c0(:);
for k = 1:n
    c = C(:, k);
    t = e + rg_gt(cp + e, cp, ex);                 % Phi(E^(k-1); c^(k-1)), cell by cell
    t0 = rg_gt(c, c, ex);                          % Phi(0; c^k) = q*(c^k)
    act = t > t0;                                  % cells whose constraint needs E > 0
    if any(act)
        ca = c(act); ta = t(act); exa = ex; exa.cec = ex.cec(act);
        lo = zeros(size(ca)); hi = max(ta, 1e-12);                     % Phi(E) >= E, so E <= t
        for it = 1:200
            mid = (lo + hi) / 2; f = mid + rg_gt(ca + mid, ca, exa) - ta;
            up = f >= 0; hi(up) = mid(up); lo(~up) = mid(~up);
            if max(hi - lo) < 1e-15, break; end
        end
        [e, j] = max(hi); ia = find(act); who(k) = ia(j);
    else
        e = 0;
    end
    Ek(k) = e; cp = c;
end
E = e;
end
