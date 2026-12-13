function E = rg_principal(T, store, nmore)
%RG_PRINCIPAL Slowest flushing mode of a transport operator: T phi = nu S phi and T' psi = nu S psi.
%   E = RG_PRINCIPAL(T, store) returns the smallest eigenvalue nu (1/d) of the pencil (T, S), S = diag(store), with
%   its right vector phi (the shape that every old relic tends to) and its left vector psi (the survival potential:
%   the weight with which salt at a cell counts in the long run), both positive, by inverse iteration on T and T'.
%   Normalisation: max(phi) = 1 and sum(store .* psi .* phi) = 1. E.efold = 1/nu in years. With nmore > 0 the
%   nmore eigenvalues of smallest modulus are added in E.nus (dense eig; use for N up to a few thousand).
N = size(T, 1);
[L, U, P, Q] = lu(T);                          % P T Q = L U
phi = ones(N, 1); psi = ones(N, 1); nu = 0; nup = 0;
for it = 1:5000
    y = Q * (U \ (L \ (P * (store .* phi))));
    nu = (phi' * (store .* phi)) / (phi' * (store .* y));
    y = y / max(abs(y));
    d1 = max(abs(y - phi)); phi = y;
    z = P' * (L' \ (U' \ (Q' * (store .* psi))));
    nup = (psi' * (store .* psi)) / (psi' * (store .* z));
    z = z / max(abs(z));
    d2 = max(abs(z - psi)); psi = z;
    if max(d1, d2) < 1e-13, break; end
end
psi = psi / sum(store .* psi .* phi);
E.nu = nu; E.nuLeft = nup; E.phi = phi; E.psi = psi; E.iter = it; E.efold = 1 / nu / 365.25;
E.resRight = max(abs(T * phi - nu * store .* phi)) / max(abs(nu * store .* phi));
E.resLeft = max(abs(T' * psi - nu * store .* psi)) / max(abs(nu * store .* psi));
if nargin > 2 && nmore > 0
    ev = eig(full(T), diag(store));
    [~, k] = sort(abs(ev)); E.nus = ev(k(1:min(nmore, N)));
end
end
