function [h, q] = vdt_flux(op, c, Qw)
%VDT_FLUX Head and face fluxes for the concentration c and the pumping Qw (m2/d): q = B h + E c + qb.
h = op.Af \ (op.G * c + op.f0 - Qw * op.w);
q = op.B * h + op.E * c + op.qb;
end
