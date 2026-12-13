function rg_fk_aquifer()
%RG_FK_AQUIFER The aquifer of the chloride study as it is built from the workbook (chloride_fk/data): the polygon
%   of sheet 3_Boundary_Coords and the 43 wells of sheet 2_All_Wells in Gauss-Krueger coordinates, the shoreline
%   and places of fkcl_geo, the grid, conductivity and sea contact of fkcl_model_init, and, over the 2000 members
%   of the calibrated model (boundary at the lagoon shore, fk_ens), the share of members in which the upper and
%   the base screen of a cell hold more chloride than the limit of the study (C.Cl_lim).
%   out/rg_fk_aquifer.mat   the arrays of the map (figure 7 of rg_figs_fk)
%   res_fk/fk_aquifer.json  counts, ranges and areas
here = rg_setup(); out = fullfile(here, 'out'); lg = fopen(fullfile(out, 'log_fk_aquifer.txt'), 'w'); T0 = tic;
C = fkcl_config(); D = fkcl_read_data(C); X = fk_ens('lagoon'); m = X.m; P = X.Pm; n = numel(P.R);
psh = zeros(m.Nc, 1); pdp = psh;
for i = 1:n
    o = fkcl_model_run(m, fkcl_member(P, i));
    psh = psh + (o.Cl_sh > C.Cl_lim); pdp = pdp + (o.Cl_dp > C.Cl_lim);
end
psh = psh / n; pdp = pdp / n; psh(~m.valid) = NaN; pdp(~m.valid) = NaN;
W = D.wells; W.x = (W.X - D.x0) / 1000; W.y = (W.Y - D.y0) / 1000;
B = m.Bk; A = m.area / 1e6; v = m.valid;
cst = D.coast; pl = D.places;
S = struct('nWells', numel(W.id), 'nInsideFlag', sum(W.inside), 'nK', sum(isfinite(W.K)), 'Kmin', min(W.K), 'Kmed', median(W.K(isfinite(W.K))), ...
           'Kmax', max(W.K), 'nVertices', size(D.B, 1), 'polyArea', polyarea(B(:, 1), B(:, 2)), 'Apoly', C.Apoly, 'dx', m.dx, 'Nc', m.Nc, ...
           'Nvalid', sum(v), 'validArea', sum(v) * A, 'nSeaRows', sum(m.sea_row), 'yCut', C.yCut, 'members', n, 'Cl_lim', C.Cl_lim, ...
           'areaSh50', sum(psh(v) >= 0.5) * A, 'areaDp50', sum(pdp(v) >= 0.5) * A, 'areaSh95', sum(psh(v) >= 0.95) * A, 'areaDp95', sum(pdp(v) >= 0.95) * A, ...
           'x0', D.x0, 'y0', D.y0);
save('-v7', fullfile(out, 'rg_fk_aquifer.mat'), 'W', 'B', 'cst', 'pl', 'psh', 'pdp', 'S');
M = struct('xs', m.xs, 'ys', m.ys, 'act', m.act, 'Kidw', m.Kidw, 'valid', m.valid, 'sea_row', m.sea_row, 'west', m.west, 'shore', m.shore, 'nx', m.nx, 'ny', m.ny);
save('-v7', '-append', fullfile(out, 'rg_fk_aquifer.mat'), 'M');
fid = fopen(fullfile(here, 'res_fk', 'fk_aquifer.json'), 'w'); fprintf(fid, '%s', jsonencode(S)); fclose(fid);
fprintf(lg, ['workbook: %d polygon vertices, %d wells (%d marked inside, %d with K from %.1f to %.1f m/d, median %.1f)\n' ...
             'polygon %.2f km2 (study %.2f); grid %.2f km, %d cells, %d in the coastal sector north of %.0f km (%.1f km2), %d sea rows\n' ...
             '%d members: chloride above %d mg/L in at least half of them on %.1f km2 (upper screen) and %.1f km2 (base screen); ' ...
             'in 95 %%: %.1f and %.1f km2\ndone in %.0f s\n'], ...
        S.nVertices, S.nWells, S.nInsideFlag, S.nK, S.Kmin, S.Kmax, S.Kmed, S.polyArea, S.Apoly, S.dx, S.Nc, S.Nvalid, S.yCut, S.validArea, ...
        S.nSeaRows, n, S.Cl_lim, S.areaSh50, S.areaDp50, S.areaSh95, S.areaDp95, toc(T0));
fclose(lg);
end
