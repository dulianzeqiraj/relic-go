function F = rg_frozen(s, op, c, Qw, dt)
%RG_FROZEN Transport operator of one implicit step along the flow realised by the state c and the pumping Qw.
%   F = RG_FROZEN(s, op, c, Qw, dt) computes the face fluxes of the variable-density flow for the concentration c
%   and the pumping Qw (m2/d) and assembles, at these fluxes, the linear operator that carries every conservative
%   label over one implicit Euler step of length dt (d):
%       (diag(F.S) + F.T) x_new = F.S .* x_old + F.b * (label of the sea),
%   F.T  transport matrix (upwind advection, dispersion, outflow to the sea and to the wells), N x N sparse;
%   F.b  salt entering through the sea face per unit time for a sea concentration of one (N x 1);
%   F.S  pore volume over dt (N x 1; zeros for dt = Inf);  F.A = diag(F.S) + F.T;  F.q face fluxes.
%   The operator is exact for labels: it does not depend on the label carried.
[~, q] = vdt_flux(op, c, Qw);
z = zeros(op.N, 1);
[R0, A] = vdt_res(s, op, z, q, z, dt, Qw);
if isfinite(dt), S = op.store / dt; else, S = z; end
F.S = S; F.A = A; F.T = A - spdiags(S, 0, op.N, op.N); F.b = -R0; F.q = q;
end
