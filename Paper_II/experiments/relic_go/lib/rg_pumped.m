function R = rg_pumped(B, c0, steps, X0)
%RG_PUMPED Coupled march over the pumping history with exact labels and the adjoint weights of the samples.
%   R = RG_PUMPED(B, c0, steps, X0) marches the variable-density model from the state c0 at the onset of pumping
%   over the first max(steps) steps of B, and carries the labels X0 (N x nl, non-negative parts of c0) along the
%   realised flow, together with the label of the seawater that enters after the onset.
%   R.C      concentrations after every step (N x n)
%   R.X      labels at the steps asked for (N x nl x numel(steps)); R.new (N x numel(steps)) the new seawater
%   R.W      adjoint weights (N x numel(steps)): W(:, j)' x0 is the part of the sample at steps(j) carried by a field
%            x0 present at the onset, along the realised flow (the ledger of the sample on the initial field)
%   R.gap    largest difference between the concentration and the sum of its labels (round-off)
op = B.op; s = B.s; N = op.N; n = max(steps); o = B.o;
C = vdt_march(s, op, c0, B.dts(1:n), B.Qws(1:n));
nl = size(X0, 2); X = X0; xn = zeros(N, 1); cp = c0;
R.X = zeros(N, nl, numel(steps)); R.new = zeros(N, numel(steps)); R.W = zeros(N, numel(steps));
A = cell(1, n); St = zeros(N, n); gap = 0;
for k = 1:n
    F = rg_frozen(s, op, C(:, k), B.Qws(k), B.dts(k));
    A{k} = F.A; St(:, k) = F.S;
    X = F.A \ bsxfun(@times, F.S, X);
    xn = F.A \ (F.S .* xn + F.b);
    if size(X0, 2) > 0 && abs(sum(X0(:)) - sum(c0)) < 1e-9 * max(1, sum(c0))
        gap = max(gap, max(abs(C(:, k) - sum(X, 2) - xn)));
    end
    j = find(steps == k);
    if ~isempty(j), R.X(:, :, j) = X; R.new(:, j) = xn; end
    cp = C(:, k); %#ok<NASGU>
end
for j = 1:numel(steps)
    g = o;
    for k = steps(j):-1:1
        g = A{k}' \ g;
        g = St(:, k) .* g;
    end
    R.W(:, j) = g;
end
R.C = C; R.gap = gap; R.A = A; R.St = St; R.steps = steps;
end
