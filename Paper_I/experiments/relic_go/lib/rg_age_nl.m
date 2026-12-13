function [c, r, hist] = rg_age_nl(B, e0, years, dty, track)
%RG_AGE_NL Natural flushing of a relic by the coupled variable-density model, with its exact label.
%   [c, r] = RG_AGE_NL(B, e0, years) starts from the natural state plus the relic e0 (N x 1, non-negative), takes
%   implicit steps of dty days (default one year) without pumping for the given number of years and carries the
%   relic label r along the realised flow. c = state after the ageing, r = what is left of the relic (r <= c).
%   hist (optional, track = N x nt functionals): hist.t years, hist.c and hist.r = track' * c and track' * r, and
%   the relic mass left hist.mass.
if nargin < 4 || isempty(dty), dty = 365.25; end
if nargin < 5, track = zeros(B.op.N, 0); end
s = B.s; op = B.op; c = B.cn + e0; r = e0; n = round(years * 365.25 / dty);
hist.t = (0:n) * dty / 365.25; hist.c = zeros(size(track, 2), n + 1); hist.r = hist.c; hist.mass = zeros(1, n + 1);
hist.c(:, 1) = track' * c; hist.r(:, 1) = track' * r; hist.mass(1) = sum(op.store .* r);
for k = 1:n
    cold = c;
    [c, in] = vdt_step(s, op, cold, dty, 0, cold);
    if ~in.ok
        % two half steps if the full step fails
        [ch, in1] = vdt_step(s, op, cold, dty / 2, 0, cold);
        F = rg_frozen(s, op, ch, 0, dty / 2); r = F.A \ (F.S .* r);
        [c, in2] = vdt_step(s, op, ch, dty / 2, 0, ch);
        if ~(in1.ok && in2.ok), error('rg:age', 'ageing step %d did not converge', k); end
        F = rg_frozen(s, op, c, 0, dty / 2); r = F.A \ (F.S .* r);
    else
        F = rg_frozen(s, op, c, 0, dty); r = F.A \ (F.S .* r);
    end
    hist.c(:, k + 1) = track' * c; hist.r(:, k + 1) = track' * r; hist.mass(k + 1) = sum(op.store .* r);
end
end
