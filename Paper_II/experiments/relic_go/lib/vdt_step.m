function [c, info] = vdt_step(s, op, cold, dt, Qw, cinit, opt)
%VDT_STEP One fully implicit step (dt = Inf: the steady state) of the coupled flow and transport, by Newton's
%   method on the concentrations with the head eliminated through the bordered system
%       [Jc + Cq E, Cq B; -G, Af] [dc; dh] = [-R; 0].
%   Falls back to damped Picard iterations if Newton has not converged after opt.maxNewton iterations.
if nargin < 6 || isempty(cinit), cinit = cold; end
if nargin < 7, opt = struct(); end
tol = getd(opt, 'tol', 1e-10); maxN = getd(opt, 'maxNewton', 25);
N = op.N; c = cinit; info.ok = false; info.it = 0; info.picard = 0;
for it = 1:maxN
    [~, q] = vdt_flux(op, c, Qw);
    [R, Jc, Cq] = vdt_res(s, op, c, q, cold, dt, Qw);
    K = [Jc + Cq * op.E, Cq * op.B; -op.G, op.Af];
    z = K \ [-R; zeros(N, 1)];
    dc = z(1:N);
    c = c + dc;
    info.it = it;
    if max(abs(dc)) < tol
        info.ok = true;
        break
    end
end
if ~info.ok
    for it = 1:500
        [~, q] = vdt_flux(op, c, Qw);
        [R, Jc] = vdt_res(s, op, c, q, cold, dt, Qw);
        dc = -(Jc \ R);
        c = c + dc;
        info.picard = it;
        if max(abs(dc)) < tol, info.ok = true; break; end
    end
end
[~, q] = vdt_flux(op, c, Qw);
info.res = max(abs(vdt_res(s, op, c, q, cold, dt, Qw)));
end

function v = getd(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
