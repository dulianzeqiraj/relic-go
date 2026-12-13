function [B, Fy, opt, inL] = rg_aqsection(P)
%RG_AQSECTION The synthetic section with a 16 m layer of very low permeability between two gravel layers.
%   The same construction as in rg_exp_aquitard (part 2): the layer exchanges with the gravel by molecular
%   diffusion and by the small flow through it only. B: section of rg_base with the modified operators and the
%   natural state B.cn; Fy: frozen natural flow with yearly steps; opt.low = [x1 x2 z1 z2] of the layer; inL: its cells.
opt = struct('Klow', 1e-5, 'low', [2000 4500 32 48], 'dz', 0.5);
B = rg_base(P.QA, opt); s = B.s; op = B.op;
inL = B.low > 0; fxL = inL(s.a) | inL(s.b); fzL = inL(s.u) | inL(s.d);
op.Mzx(fxL, :) = 0; op.Mxz(fzL, :) = 0;                       % no mechanical dispersion on the faces of the layer
ix = xor(inL(s.a), inL(s.b)); iz = xor(inL(s.u), inL(s.d));
s.dxf(ix) = s.dxf(ix) / 2; s.dzf(iz) = s.dzf(iz) / 2;         % diffusive path: the half cell of the layer
B.s = s; B.op = op; B.cn = rg_sec_natural(s, op);
Fy = rg_frozen(s, op, B.cn, 0, P.dty);
end
