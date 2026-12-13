function m = fk_areal(open)
%FK_AREAL Areal chloride model of the chloride study (fkcl_model_init), with the sea boundary at the shore of the
%   Patok lagoon (open = false, the model of the study) or at the open coast (open = true).
%   The study puts its sea boundary where the shoreline of the elevation model lies, the shore of the lagoon. With
%   open = true the boundary is moved to the open coast in the rows of the lagoon (y = 32.25 to 36.5 km): x = 0.3 km,
%   the position of the open coast read from the maps at the latitude of well 340. Only the Robin link between the
%   western edge of the aquifer and the sea becomes longer; the sea rows stay the same.
%   Extra fields: shore_model (shore of the study), rows_open (rows moved), open.
persistent base
if isempty(base)
    C = fkcl_config(); base = fkcl_model_init(C, fkcl_read_data(C));
end
m = base; m.shore_model = m.shore; m.open = logical(open); m.rows_open = [];
if open
    X_OPEN = 0.3; Y0 = 32.25; Y1 = 36.5;
    y = (0:m.ny - 1)' * m.dx;
    rows = y >= Y0 - 1e-9 & y <= Y1 + 1e-9 & m.shore > X_OPEN;
    m.shore(rows) = X_OPEN;
    gap = m.west - m.shore;
    if ~isequal(isfinite(gap) & gap <= m.C.gapMax, m.sea_row), error('fk:areal', 'the sea rows changed'); end
    g = gap; g(g < 0) = 0; m.gap_row = g;
    m.sea_cond = m.dxm ./ (1000 * m.gap_row(m.aj(m.sea_idx)) + 0.5 * m.dxm);
    m.rows_open = find(rows);
end
end
