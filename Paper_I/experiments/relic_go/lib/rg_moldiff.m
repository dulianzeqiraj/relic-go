function [KD, bD] = rg_moldiff(s, op, q)
%RG_MOLDIFF Molecular-diffusion part of the transport operator (the part that separates the chlorine isotopes).
%   KD (N x N, symmetric, non-negative definite): two-point diffusion with the coefficient phi Dm on every face,
%   plus the diffusive exchange with the sea on the faces where seawater enters (as in vdt_res); bD its sea source.
%   KD * c - bD is the net loss of chloride of every cell by molecular diffusion.
N = op.N; pDm = s.phi * s.Dm;
gx = pDm * op.Ax ./ s.dxf; gz = pDm * op.Az ./ s.dzf;
a = s.a; b = s.b; u = s.u; d = s.d;
KD = sparse([a; a; b; b; u; u; d; d], [a; b; a; b; u; d; u; d], [gx; -gx; -gx; gx; gz; -gz; -gz; gz], N, N);
nfx = op.nfx; nfz = op.nfz; qs = q(nfx + nfz + 1:nfx + nfz + op.ns);
in = qs .* op.As > 0; td = pDm * op.As / (0.5 * s.dx(1));
bD = accumarray(s.s0(in), td(in), [N 1]);
KD = KD + spdiags(bD, 0, N, N);
end
