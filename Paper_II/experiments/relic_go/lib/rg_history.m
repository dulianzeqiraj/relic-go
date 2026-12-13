function H = rg_history(B, e0, years, nEnd, dty)
%RG_HISTORY One complete history of the coupled model with the step operators kept: a relic e0 emplaced YEARS
%   before the onset of pumping, flushed by the natural flow, then the pumping history of B up to step nEnd.
%   H.A{k}, H.St(:, k), H.b(:, k): operator, storage over dt and sea source of step k (rg_frozen) along the
%   realised flow; H.C(:, k) the chloride after step k; H.c0 the initial field; H.dt(k) step lengths (d);
%   H.q(:, k) the face fluxes; H.nAge the number of ageing steps; H.r, H.w, H.new the labels at the end (relic, wedge salt of the natural
%   state, seawater entered since the emplacement); H.linres: largest residual of the chloride in its own
%   linear step (round-off: the frozen operators reproduce the coupled march).
if nargin < 5 || isempty(dty), dty = 365.25; end
s = B.s; op = B.op; N = op.N;
nA = round(years * 365.25 / dty); n = nA + nEnd;
dt = [dty * ones(1, nA), B.dts(1:nEnd)]; Qw = [zeros(1, nA), B.Qws(1:nEnd)];
H.A = cell(1, n); H.St = zeros(N, n); H.b = zeros(N, n); H.C = zeros(N, n); H.q = zeros(op.nq, n);
c = B.cn + e0; H.c0 = c; r = e0; w = B.cn; nw = zeros(N, 1); linres = 0;
for k = 1:n
    cold = c;
    [c, in] = vdt_step(s, op, cold, dt(k), Qw(k), cold);
    if ~in.ok, error('rg:history', 'step %d did not converge', k); end
    F = rg_frozen(s, op, c, Qw(k), dt(k));
    H.A{k} = F.A; H.St(:, k) = F.S; H.b(:, k) = F.b; H.C(:, k) = c; H.q(:, k) = F.q;
    linres = max(linres, max(abs(F.A * c - F.S .* cold - F.b)));
    r = F.A \ (F.S .* r); w = F.A \ (F.S .* w); nw = F.A \ (F.S .* nw + F.b);
end
H.dt = dt; H.Qw = Qw; H.nAge = nA; H.n = n; H.r = r; H.w = w; H.new = nw; H.linres = linres;
H.gap = max(abs(c - r - w - nw));
end
