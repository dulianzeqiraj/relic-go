function M = rg_exchange(B, H, ex, o, opt)
%RG_EXCHANGE Sodium with non-linear cation exchange along a realised history, and the secant identity (Theorem 2 of Paper I).
%   M = RG_EXCHANGE(B, H, ex, o): H from rg_history or a struct with the fields A (cell of step operators), St
%   (storage over dt, N x n), b (sea source, N x n), C (chloride after every step, N x n), c0, n. ex: exchange
%   parameters of rg_gt (ex.cec scalar or per cell). The sodium u, scaled between the fresh inflow and seawater,
%   obeys in every step
%       S_k [u + q(u; c^k)] + T_k u = S_k [u_old + q(u_old; c^(k-1))] + b_k,
%   and starts on the mixing line (u = c) with the exchanger in equilibrium. Each step is solved by Newton's
%   method; its Jacobian A_k + diag(S_k dq/du) is an M-matrix.
%   M.U (N x n) the sodium, M.d = u - c at the last step, M.direct = o' d (march), M.adjoint the same number from
%   the secant identity  o' d^n = - sum_k mu_k' S_k [q*(c^k) - q*(c^(k-1))],  q*(c) = q(c; c),
%   M.err their relative difference, M.minLam, M.maxLam the range of the secant slopes (effective retardation
%   minus one), M.minPi the smallest secant slope of q* along the mixing line met in the history, M.minAdj the
%   smallest adjoint weight, M.budget = [left right] of the bound
%       sum_i s_i (1 + Lam_i) |d_i^n|  <=  sum_k sum_i s_i |q*(c_i^k) - q*(c_i^(k-1))|,
%   M.newton the largest number of Newton iterations of a step, M.res the largest residual after the solve.
%   M.fall (n x nO) the part of each step that comes from cells in which the equilibrium loading fell,
%   mu_k' S_k [q*(c^(k-1)) - q*(c^k)]^+, and M.fallBound its sum, an upper bound of M.adjoint (Corollary 5(b) of Paper I).
%   opt.keep = false drops M.U (large runs). o may have several columns (several samples).
if nargin < 5, opt = struct(); end
keep = ~isfield(opt, 'keep') || opt.keep;
op = B.op; N = op.N; n = H.n; store = op.store;
cec = ex.cec .* ones(N, 1); ex.cec = cec;
u = H.c0; cp = H.c0; U = zeros(N, n); Lam = zeros(N, n); dq = zeros(N, n); Lam0 = lamOf(u, cp, ex);
newton = 0; res = 0; minPi = Inf; tiny = 1e-13;
for k = 1:n
    c = H.C(:, k); St = H.St(:, k); A = H.A{k};
    rhs = St .* rg_gt(u, cp, ex) + St .* u + H.b(:, k);
    v = u + (c - cp);                                      % first guess: the deviation of the last step
    ok = false;
    for it = 1:60
        [q, qu] = rg_gt(v, c, ex);
        F = A * v + St .* q - rhs;
        dv = -((A + spdiags(St .* qu, 0, N, N)) \ F);
        % damping: the step must not raise the residual
        w = 1; f0 = max(abs(F));
        for ls = 1:30
            vn = v + w * dv; Fn = A * vn + St .* rg_gt(vn, c, ex) - rhs;
            if max(abs(Fn)) <= f0 * (1 + 1e-12) || max(abs(w * dv)) < 1e-15, break; end
            w = w / 2;
        end
        v = vn;
        if max(abs(w * dv)) < 1e-13, ok = true; break; end
    end
    if ~ok, error('rg:exchange', 'step %d of the exchange march did not converge', k); end
    newton = max(newton, it); res = max(res, max(abs(A * v + St .* rg_gt(v, c, ex) - rhs)) / max(St));
    qs = rg_gt(c, c, ex); qsp = rg_gt(cp, cp, ex);
    dq(:, k) = qs - qsp;                                   % change of the equilibrium sorbed sodium of the mixture
    dc = c - cp; big = abs(dc) > 1e-9;
    if any(big), minPi = min(minPi, min(dq(big, k) ./ dc(big))); end
    Lam(:, k) = lamOf(v, c, ex);
    u = v; cp = c;
    if keep, U(:, k) = u; end
end
d = u - H.C(:, n);
M.d = d; M.direct = o' * d; M.dmin = min(d); M.dmax = max(d); M.sample = o' * H.C(:, n);
% ---- secant identity by one backward sweep
nO = size(o, 2); adj = zeros(1, nO); minAdj = Inf; M.step = zeros(n, nO); M.fall = zeros(n, nO);
g = (H.A{n} + spdiags(H.St(:, n) .* Lam(:, n), 0, N, N))' \ o;
for k = n:-1:1
    M.step(k, :) = -(g' * (H.St(:, k) .* dq(:, k)))';
    M.fall(k, :) = (g' * (H.St(:, k) .* max(-dq(:, k), 0)))';
    minAdj = min(minAdj, min(g(:)));
    if k > 1
        g = (H.A{k - 1} + spdiags(H.St(:, k - 1) .* Lam(:, k - 1), 0, N, N))' \ bsxfun(@times, H.St(:, k) .* (1 + Lam(:, k - 1)), g);
    end
end
adj = sum(M.step, 1); %#ok<NASGU>
M.adjoint = sum(M.step, 1); M.err = abs(M.direct(:)' - M.adjoint) ./ max(abs(M.direct(:)'), 1e-300);
M.minAdj = minAdj; M.minLam = min([Lam(:); Lam0]); M.maxLam = max(Lam(:)); M.minPi = minPi;
M.budget = [sum(store .* (1 + Lam(:, n)) .* abs(d)), sum(sum(bsxfun(@times, store, abs(dq))))];
M.newton = newton; M.res = res; M.Lam = Lam(:, n); M.cum = cumsum(M.step, 1); M.fallBound = sum(M.fall, 1);
if keep, M.U = U; end
M.tiny = tiny;
end

function L = lamOf(u, c, ex)
%LAMOF Secant slope of q(.; c) between u and c (the derivative where they coincide).
[qu0, dqu] = rg_gt(c, c, ex);
d = u - c; L = dqu; k = abs(d) > 1e-10;
if any(k)
    q1 = rg_gt(u, c, ex);
    L(k) = (q1(k) - qu0(k)) ./ d(k);
end
end
