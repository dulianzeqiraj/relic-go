function [R, Jc, Cq, parts] = vdt_res(s, op, c, q, cold, dt, Qw)
%VDT_RES Transport residual of one implicit Euler step (dt = Inf: steady) at given face fluxes q.
%   R = phi vol (c - cold)/dt + upwind advection + diagonal velocity-dependent dispersion + sea face + well sink,
%   the discretisation of fkcl_vd_transport ('field' mode) without its clamp to [0, 1]. Jc = dR/dc at fixed q;
%   Cq = dR/dq at fixed c (N x nq), so that the Jacobian of the coupled step is Jc + Cq (B Af^-1 G + E).
%   parts (N x 6): the residual split into its terms, advection, dispersion, sea face, lateral exchange, wells,
%   storage (sum(parts, 2) = R).
N = op.N; nfx = op.nfx; nfz = op.nfz;
a = s.a; b = s.b; u = s.u; d = s.d;
ns = op.ns;
qx = q(1:nfx); qz = q(nfx + 1:nfx + nfz); qs = q(nfx + nfz + 1:nfx + nfz + ns); ql = q(nfx + nfz + ns + 1:end);
want = nargout > 1 && nargout < 4;
R = zeros(N, 1); parts = zeros(N, 6);
Jc = []; Cq = [];
I = []; J = []; V = []; CI = []; CJ = []; CV = [];
% advection (upwind)
for f = 1:2
    if f == 1, p = a; r = b; F = qx .* op.Ax; A = op.Ax; off = 0; else, p = u; r = d; F = qz .* op.Az; A = op.Az; off = nfx; end
    pos = F > 0;
    up = r; up(pos) = p(pos);
    cup = c(up);
    R = R + accumarray(p, F .* cup, [N 1]) - accumarray(r, F .* cup, [N 1]);
    if want
        I = [I; p; r]; J = [J; up; up]; V = [V; F; -F]; %#ok<AGROW>
        k = off + (1:numel(F))';
        CI = [CI; p; r]; CJ = [CJ; k; k]; CV = [CV; cup .* A; -cup .* A]; %#ok<AGROW>
    end
end
parts(:, 1) = R - sum(parts(:, 1:0), 2);
% dispersion: x faces (own qx, cross qzx) and z faces (own qz, cross qxz)
pDm = s.phi * s.Dm; aL = s.aL; aT = s.aT;
qzx = op.Mzx * qz; vx = sqrt(qx.^2 + qzx.^2) + 1e-30;
Dx = pDm + (aL * qx.^2 + aT * qzx.^2) ./ vx;
qxz = op.Mxz * qx; vz = sqrt(qxz.^2 + qz.^2) + 1e-30;
Dz = pDm + (aT * qxz.^2 + aL * qz.^2) ./ vz;
gx = op.Ax ./ s.dxf; gz = op.Az ./ s.dzf;
dcx = c(a) - c(b); dcz = c(u) - c(d);
R = R + accumarray(a, Dx .* gx .* dcx, [N 1]) - accumarray(b, Dx .* gx .* dcx, [N 1]) ...
      + accumarray(u, Dz .* gz .* dcz, [N 1]) - accumarray(d, Dz .* gz .* dcz, [N 1]);
if want
    tdx = Dx .* gx; tdz = Dz .* gz;
    I = [I; a; a; b; b; u; u; d; d]; J = [J; a; b; a; b; u; d; u; d];
    V = [V; tdx; -tdx; -tdx; tdx; tdz; -tdz; -tdz; tdz];
    dDx_qx = qx .* (aL * qx.^2 + (2 * aL - aT) * qzx.^2) ./ vx.^3;
    dDx_qzx = qzx .* (aT * qzx.^2 + (2 * aT - aL) * qx.^2) ./ vx.^3;
    dDz_qz = qz .* (aL * qz.^2 + (2 * aL - aT) * qxz.^2) ./ vz.^3;
    dDz_qxz = qxz .* (aT * qxz.^2 + (2 * aT - aL) * qz.^2) ./ vz.^3;
    kx = (1:nfx)'; kz = nfx + (1:nfz)';
    wx = gx .* dcx .* dDx_qx; wz = gz .* dcz .* dDz_qz;
    CI = [CI; a; b; u; d]; CJ = [CJ; kx; kx; kz; kz]; CV = [CV; wx; -wx; wz; -wz];
end
parts(:, 2) = R - sum(parts(:, 1:1), 2);
% sea face
Fs = qs .* op.As; in = Fs > 0; s0 = s.s0;
Kd = op.As / (0.5 * s.dx(1));
td = (pDm + aL * abs(qs)) .* Kd;
cs = c(s0);
Rs = -Fs .* cs;
Rs(in) = -Fs(in) + td(in) .* (cs(in) - 1);
R = R + accumarray(s0, Rs, [N 1]);
if want
    dg = -Fs; dg(in) = td(in);
    I = [I; s0]; J = [J; s0]; V = [V; dg];
    ks = nfx + nfz + (1:numel(qs))';
    dq = -op.As .* cs;
    dq(in) = -op.As(in) + (cs(in) - 1) .* aL .* Kd(in);
    CI = [CI; s0]; CJ = [CJ; ks]; CV = [CV; dq];
end
parts(:, 3) = R - sum(parts(:, 1:2), 2);
% lateral exchange: inflow brings cext, outflow carries the cell concentration
if op.nl > 0
    lc = op.lc; out = ql < 0;
    cl = op.cext(lc); cl(out) = c(lc(out));
    R = R + accumarray(lc, -ql .* cl, [N 1]);
    if want
        I = [I; lc(out)]; J = [J; lc(out)]; V = [V; -ql(out)];
        kl = nfx + nfz + ns + (1:op.nl)';
        CI = [CI; lc]; CJ = [CJ; kl]; CV = [CV; -cl];
    end
end
parts(:, 4) = R - sum(parts(:, 1:3), 2);
% well sink and storage
if Qw ~= 0
    R = R + Qw * op.w .* c;
end
parts(:, 5) = R - sum(parts(:, 1:4), 2);
if isfinite(dt)
    St = op.store / dt;
    R = R + St .* (c - cold);
end
parts(:, 6) = R - sum(parts(:, 1:5), 2);
if want
    dgl = Qw * op.w;
    if isfinite(dt), dgl = dgl + op.store / dt; end
    Jc = sparse(I, J, V, N, N) + spdiags(dgl, 0, N, N);
    Cq = sparse(CI, CJ, CV, N, op.nq);
    % cross terms of the dispersion through the cell-averaged fluxes
    Xa = sparse(1:nfx, 1:nfx, gx .* dcx .* dDx_qzx, nfx, nfx) * op.Mzx;      % d(td_x dc)/d qz, nfx x nfz
    Xz = sparse(1:nfz, 1:nfz, gz .* dcz .* dDz_qxz, nfz, nfz) * op.Mxz;      % d(td_z dc)/d qx, nfz x nfx
    Cq(:, nfx + 1:nfx + nfz) = Cq(:, nfx + 1:nfx + nfz) + (op.Pa - op.Pb) * Xa;
    Cq(:, 1:nfx) = Cq(:, 1:nfx) + (op.Pu - op.Pd) * Xz;
end
end
