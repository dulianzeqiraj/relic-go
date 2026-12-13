function [lo, hi, ok] = rg_lp(w, Am, Ap, y, sig)
%RG_LP Sharp bounds of a linear function of the shares of several origins (Theorem 4 of Paper I).
%   Origins j = 1..J with shares rho >= 0 that sum to one; markers k = 1..K whose value in the sample is
%   sum_j rho_j a_kj with signatures a_kj in [Am(k, j), Ap(k, j)]; readings y(k) with error bounds sig(k).
%   The shares that the readings admit form the polytope
%       Am rho - sig <= y <= Ap rho + sig,   rho >= 0,   sum(rho) = 1,
%   and [lo, hi] is the range of w' rho over it (two linear programmes). ok = false if the polytope is empty.
J = size(Am, 2); K = size(Am, 1); y = y(:); sig = sig(:); w = w(:);
A = [Am; -Ap]; b = [y + sig; -(y - sig)];
if exist('OCTAVE_VERSION', 'builtin')
    ct = [repmat('U', 1, 2 * K), 'S']; vt = repmat('C', 1, J); par.msglev = 0;
    [~, f1, e1] = glpk(w, [A; ones(1, J)], [b; 1], zeros(J, 1), ones(J, 1), ct, vt, 1, par);
    [~, f2, e2] = glpk(w, [A; ones(1, J)], [b; 1], zeros(J, 1), ones(J, 1), ct, vt, -1, par);
    ok = e1 == 0 && e2 == 0 && ~isnan(f1) && ~isnan(f2);
    if ok
        % glpk reports an empty polytope through the status of the solution
        [x1, ~, ~, ex1] = glpk(w, [A; ones(1, J)], [b; 1], zeros(J, 1), ones(J, 1), ct, vt, 1, par);
        ok = ex1.status == 5 && all(A * x1 <= b + 1e-9);
    end
    lo = f1; hi = f2;
else
    op = optimoptions('linprog', 'Display', 'none');
    [~, f1, e1] = linprog(w, A, b, ones(1, J), 1, zeros(J, 1), ones(J, 1), op);
    [~, f2, e2] = linprog(-w, A, b, ones(1, J), 1, zeros(J, 1), ones(J, 1), op);
    ok = e1 == 1 && e2 == 1; lo = f1; hi = -f2;
end
if ~ok, lo = NaN; hi = NaN; end
end
