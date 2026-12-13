function [s, op, cfg] = rg_sec_grid(cfg)
%RG_SEC_GRID Synthetic confined coastal section with a low-permeability zone and a well field (generic, no site data).
%   cfg fields: L, D, dx, dz, K, Klow, low (x0 x1 z0 z1 of the low-K zone, m), aniso, eps, phi, Dm, aL, aT, Qin,
%   well (x0 x1 z0 z1 of the screens, m).
xe = 0:cfg.dx:cfg.L; ze = (0:cfg.dz:cfg.D)';
nx = numel(xe) - 1;
so = struct('aniso', cfg.aniso, 'eps', cfg.eps, 'phi', cfg.phi, 'Dm', cfg.Dm, 'aL', cfg.aL, 'aT', cfg.aT, ...
            'Qin', cfg.Qin, 'mode', 'field');
s = fkcl_vd_init(xe, ze, zeros(1, nx), cfg.D * ones(1, nx), cfg.K * ones(1, nx), so);
% per-cell conductivity: low-K zone
[X, Z] = meshgrid(s.xc, s.zc);
inLow = X >= cfg.low(1) & X <= cfg.low(2) & Z >= cfg.low(3) & Z <= cfg.low(4);
s.Kx(inLow) = cfg.Klow; s.Kz = s.Kx * cfg.aniso;
nz = s.nz; hm = @(a, b) 2 * a .* b ./ (a + b);
s.Kfx = hm(s.Kx(sub2ind([nz nx], s.fx_j, s.fx_i)), s.Kx(sub2ind([nz nx], s.fx_j, s.fx_i + 1)));
s.Kfz = hm(s.Kz(sub2ind([nz nx], s.fz_j, s.fz_i)), s.Kz(sub2ind([nz nx], s.fz_j + 1, s.fz_i)));
sh = s.Kx(s.in_j, end) .* s.dz(s.in_j);
s.qin = s.Qin * sh / sum(sh) ./ s.dz(s.in_j);
xc = s.xc(s.ii)'; zc = s.zc(s.jj);
cfg.lowCells = find(inLow(s.act));
cfg.wellCells = find(xc >= cfg.well(1) & xc <= cfg.well(2) & zc >= cfg.well(3) & zc <= cfg.well(4));
op = vdt_ops(s, cfg.wellCells);
end
