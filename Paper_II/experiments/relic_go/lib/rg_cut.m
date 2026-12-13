function R = rg_cut(T, xs, j0, b)
%RG_CUT Slices of a column grid for Proposition 4 of Paper II: what every cell passes to its neighbours, and the return fraction.
%   R = RG_CUT(T, xs) takes the transport matrix T of a flow (N x N, off-diagonal entries non-positive: -T(l,i) is
%   the rate at which cell l receives water from cell i, by flow and by dispersion) and the distance xs of every
%   cell from the sea (N x 1; the cells of one column share it). The columns are the slices S_1, S_2, ... Fields:
%     x       distance of the slices (nc x 1);   col  slice of every cell (N x 1);
%     pm, pp  rate at which each cell passes water to the slice on its seaward and on its landward side (N x 1);
%     eta     largest ratio pp/pm over the cells of each slice (nc x 1; Inf where a cell passes water landward and
%             none seaward; NaN for the first and the last slice);   etaMin  the smallest ratio;
%     P, Pp   sums of pm and of pp over each slice (nc x 1);
%     Wm, Wp  sparse nc x N: Wm * c is the seaward transfer of every slice (sum of pm c), Wp * c what it passes landward;
%     Lm      sparse nc x N: row j marks the cells landward of slice j;
%     qm, qp  rate at which each cell receives water from the slice on its seaward and on its landward side (N x 1);
%     skip    largest link between slices that are not neighbours (zero on a column grid).
%   R = RG_CUT(T, xs, j0) adds the return fraction of the cells landward of slice j0 (N x 1, NaN elsewhere),
%     h = T_II^{-1} (-T_IS 1),
%   the largest part of a concentration on slice j0 that the flow holds in a cell. With the sea source b (N x 1,
%   zero landward of the slice), R = RG_CUT(T, xs, j0, b) adds hf = 1 - T_II^{-1} f_I from the fresh inflow
%   f = T 1 - b of the rows; the two agree when T 1 = b + f. With b (j0 may be empty) it also returns
%     zeta    return ratio of every cell (N x 1), the smaller root of qp r^2 - (f + qp + qm) r + qm = 0:
%             zeta = 2 qm / (F + sqrt(F^2 - 4 qp qm)), F = f + qp + qm. It lies in [0, 1]; it equals qm / qp
%             where no fresh water enters the cell and qm <= qp, and qm / (qm + f) in a cell without landward link;
%     zetaMax largest ratio of each slice (nc x 1);   zetaHat  largest ratio of the slice and of those landward of it.
N = size(T, 1); idx = (1:N)'; xs = xs(:);
Ta = abs(T - spdiags(diag(T), 0, N, N));
xo = sort(xs); xu = xo([true; diff(xo) > 1e-6 * max(abs(xo))]); nc = numel(xu);
col = interp1(xu, (1:nc)', xs, 'nearest');
C = sparse(col, idx, 1, nc, N); G = C * Ta;                       % G(j, i): what cell i passes to slice j
pm = zeros(N, 1); k = col > 1; pm(k) = full(G(sub2ind([nc N], col(k) - 1, idx(k))));
pp = zeros(N, 1); k = col < nc; pp(k) = full(G(sub2ind([nc N], col(k) + 1, idx(k))));
H = Ta * C';                                                      % H(i, j): what cell i receives from slice j
qm = zeros(N, 1); k = col > 1; qm(k) = full(H(sub2ind([N nc], idx(k), col(k) - 1)));
qp = zeros(N, 1); k = col < nc; qp(k) = full(H(sub2ind([N nc], idx(k), col(k) + 1)));
R.qm = qm; R.qp = qp;
[jg, ig, vg] = find(G); far = abs(jg - col(ig)) > 1;
R.skip = max([0; vg(far)]);
r = pp ./ pm; r(pp == 0) = 0;                                     % 0/0 -> 0; x/0 -> Inf
R.x = xu; R.col = col; R.pm = pm; R.pp = pp;
R.eta = accumarray(col, r, [nc 1], @max); R.etaMin = accumarray(col, r, [nc 1], @min);
R.eta([1 nc]) = NaN; R.etaMin([1 nc]) = NaN;
R.P = accumarray(col, pm, [nc 1]); R.Pp = accumarray(col, pp, [nc 1]);
R.Wm = sparse(col, idx, pm, nc, N); R.Wp = sparse(col, idx, pp, nc, N);
[jj, ii] = find(bsxfun(@gt, col', (1:nc)')); R.Lm = sparse(jj, ii, 1, nc, N);
if nargin >= 4 && ~isempty(b)
    f = full(sum(T, 2)) - b; Fs = max(f, 0) + qp + qm;
    z = 2 * qm ./ (Fs + sqrt(max(Fs .^ 2 - 4 * qp .* qm, 0))); z(qm == 0) = 0; R.f = f; R.zeta = z;
    R.zetaMax = accumarray(col, z, [nc 1], @max); R.zetaHat = flipud(cummax(flipud(R.zetaMax)));
end
if nargin >= 3 && ~isempty(j0)
    I = col > j0; S = col == j0;
    h = nan(N, 1); h(I) = T(I, I) \ full(sum(Ta(I, S), 2)); R.h = h; R.j0 = j0;
    if nargin >= 4 && ~isempty(b)
        hf = nan(N, 1); hf(I) = 1 - T(I, I) \ f(I); R.hf = hf;
        R.bLand = max(abs(b(I)));
    end
end
end
