function M = rg_marker(B, H, mk, o)
%RG_MARKER A non-conservative marker along a realised history, and the operator-contrast identity (Theorem 1 of Paper I).
%   M = RG_MARKER(B, H, mk, o): H from rg_history (step operators of chloride along the realised flow). The marker
%   has the advection and the mechanical dispersion of chloride and, per cell or scalar,
%       mk.R    retardation factor (storage R S; linear exchange or sorption),
%       mk.lam  first-order loss rate (1/d),
%       mk.eps  relative deficit of its molecular diffusion coefficient (the heavy chlorine isotope),
%   the marine ratio (one) in the sea and in the initial water, so that its deviation from chloride comes from the
%   operators alone. o: sample functional at the last step.
%   M.d (N x 1) deviation u - c at the last step; M.direct = o' d from the march; M.adjoint the same number from
%   the identity, M.terms its three parts (retardation, loss, diffusion contrast), M.step (n x 3) their
%   contributions step by step; M.minAdj the smallest adjoint weight (non-negative when eps = 0);
%   M.dmin, M.dmax the range of the deviation over the cells at the last step.
s = B.s; op = B.op; N = op.N; n = H.n; store = op.store;
Rf = getf(mk, 'R', 1) .* ones(N, 1); lam = getf(mk, 'lam', 0) .* ones(N, 1); ep = getf(mk, 'eps', 0);
Au = cell(1, n); u = H.c0; KD = cell(1, n); bD = zeros(N, n);
for k = 1:n
    Au{k} = H.A{k} + spdiags((Rf - 1) .* H.St(:, k) + lam .* store, 0, N, N);
    rhs = Rf .* H.St(:, k) .* u + H.b(:, k);
    if ep ~= 0
        [KD{k}, bD(:, k)] = rg_moldiff(s, op, H.q(:, k));
        Au{k} = Au{k} - ep * KD{k}; rhs = rhs - ep * bD(:, k);
    end
    u = Au{k} \ rhs;
end
M.u = u; M.d = u - H.C(:, n); M.direct = o' * M.d; M.dmin = min(M.d); M.dmax = max(M.d);
g = Au{n}' \ o; M.step = zeros(n, 3); M.minAdj = Inf;
for k = n:-1:1
    if k == 1, cp = H.c0; else, cp = H.C(:, k - 1); end
    M.step(k, 1) = -g' * ((Rf - 1) .* H.St(:, k) .* (H.C(:, k) - cp));
    M.step(k, 2) = -g' * (lam .* store .* H.C(:, k));
    if ep ~= 0, M.step(k, 3) = ep * (g' * (KD{k} * H.C(:, k) - bD(:, k))); end
    M.minAdj = min(M.minAdj, min(g));
    if k > 1, g = Au{k - 1}' \ (Rf .* H.St(:, k) .* g); end
end
M.terms = sum(M.step, 1); M.adjoint = sum(M.terms); M.sample = o' * H.C(:, n);
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
