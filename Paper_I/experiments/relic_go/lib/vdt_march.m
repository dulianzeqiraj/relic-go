function [C, H, info] = vdt_march(s, op, c0, dts, Qws, opt)
%VDT_MARCH Implicit Euler march from c0 over the steps dts (d) with pumping Qws (m2/d per step).
%   C (N x nt) concentrations and H (N x nt) heads after every step.
if nargin < 6, opt = struct(); end
nt = numel(dts); C = zeros(op.N, nt); H = zeros(op.N, nt);
c = c0(:); info.it = zeros(1, nt); info.res = zeros(1, nt); info.picard = zeros(1, nt);
for n = 1:nt
    [c, in] = vdt_step(s, op, c, dts(n), Qws(n), c, opt);
    if ~in.ok, error('vdt:march', 'step %d did not converge', n); end
    C(:, n) = c; H(:, n) = vdt_flux(op, c, Qws(n));
    info.it(n) = in.it; info.res(n) = in.res; info.picard(n) = in.picard;
end
end
