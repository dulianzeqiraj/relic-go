function G = fkcl_geo(C, outdir)
%FKCL_GEO  Geographic inputs of the model from the coordinates of the workbook.
%
%   G = FKCL_GEO(C, outdir) reads the aquifer polygon (sheet 3_Boundary_Coords, Gauss-Krueger zone 4 on the
%   Krasovsky ellipsoid) and writes to outdir (default C.derived):
%     origin.csv              the origin of the local km coordinates, the south-west corner of the polygon;
%     shoreline_rows.csv      for every 0.25 km row of the plan grid, the easternmost sea point west of the
%                             aquifer, on a 0.1 km grid, from the GLOBE land mask (30 arc seconds);
%     shoreline_polyline.csv  the shoreline of the land mask on the same grid (segments of 20 points or more);
%     places.csv              the places used as map labels.
%   The land mask is read from derived/globe_land_grid.csv and derived/globe_land_crop.csv, the cells of the
%   GLOBE mask (NOAA, public domain) that cover the region. The datum shift from Pulkovo 1942 to WGS 84 is
%   the seven-parameter transformation EPSG:5044 inside its area of use (east of 19.58 E and north of 41.19 N)
%   and EPSG:15865 outside it, the choice that PROJ makes point by point. In the plan coordinates the area of
%   use is the part east of the easting of its south-west corner; the region lies north of 41.19 N.

    if nargin < 2, outdir = C.derived; end
    S3 = fkcl_readcell(C, '3_Boundary_Coords');
    B = cellfun(@num, S3(2:end, 2:3));
    B = B(all(isfinite(B), 2), :);
    x0 = min(B(:, 1)); y0 = min(B(:, 2));
    gr = fkcl_readnum(fullfile(C.derived, 'globe_land_grid.csv'));
    mask = fkcl_readnum(fullfile(C.derived, 'globe_land_crop.csv')) > 0;
    xs = steps(-20.0, 24.0 + 1e-9, 0.1); ys = steps(-4.0, 60.0 + 1e-9, 0.1);
    [GX, GY] = meshgrid(xs, ys);
    [lon, lat] = gk_to_wgs(x0 + 1000 * GX(:), y0 + 1000 * GY(:));
    i = fix((lat - gr(3)) / gr(4)) - gr(1) + 1; j = fix((lon - gr(5)) / gr(6)) - gr(2) + 1;
    if any(i < 1 | i > size(mask, 1) | j < 1 | j > size(mask, 2)), error('fkcl:geo', 'the region leaves the crop of the land mask'); end
    land = reshape(mask(sub2ind(size(mask), i, j)), size(GX));

    % shoreline per model row: easternmost sea point of the nearest row of the 0.1 km grid (of the even one,
    % when two are equally near)
    rows = round(steps(0, (max(B(:, 2)) - y0) / 1000 + C.dx + 1e-9, C.dx) * 1e6) / 1e6;
    shore = nan(numel(rows), 1);
    for k = 1:numel(rows)
        jj = half_even((rows(k) - ys(1)) / 0.1) + 1;
        sea = find(~land(jj, :), 1, 'last');
        if ~isempty(sea), shore(k) = xs(sea); end
    end
    % shoreline polyline: the 0.5 contour of the mask
    M = contourc(xs, ys, double(land), [0.5 0.5]);
    seg = zeros(0, 3); p = 1; k = 0;
    while p < size(M, 2)
        n = M(2, p);
        P = M(:, p + 1:p + n)';
        if n > 1 && isequal(P(1, :), P(end, :))           % a closed loop starts at its lowest point, the western one of a tie
            [~, o] = sortrows(P(1:end - 1, [2 1])); i0 = o(1); P = P([i0:n - 1, 1:i0], :);
        end
        if n >= 20, seg = [seg; k * ones(n, 1), P]; end %#ok<AGROW>
        p = p + n + 1; k = k + 1;
    end
    % places (WGS 84 latitude and longitude)
    pn = {'Lezhë', 'Laç', 'Milot', 'Mamurras', 'Fushë-Krujë', 'Tirana', 'Patok lagoon', 'Durrës'};
    pl = [41.7836 19.6436; 41.6353 19.7131; 41.6833 19.7167; 41.5775 19.6922; 41.4783 19.7178; ...
          41.3275 19.8189; 41.637 19.580; 41.3231 19.4414];
    [PX, PY] = wgs_to_gk(pl(:, 2), pl(:, 1));

    G = struct('x0', x0, 'y0', y0, 'rows', rows(:), 'shore', shore, 'polyline', seg, 'places', {pn}, ...
               'px', PX / 1000 - x0 / 1000, 'py', PY / 1000 - y0 / 1000, 'xs', xs, 'ys', ys, 'land', land);
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    put(fullfile(outdir, 'shoreline_rows.csv'), 'y_km,shore_x_km', '%.3f,%.3f\n', [rows(:), shore]');
    put(fullfile(outdir, 'shoreline_polyline.csv'), 'segment,x_km,y_km', '%.3f,%.3f,%.3f\n', seg');
    fid = fopen(fullfile(outdir, 'places.csv'), 'w', 'n', 'UTF-8'); fprintf(fid, 'name,x_km,y_km\n');
    for k = 1:numel(pn), fprintf(fid, '%s,%.3f,%.3f\n', pn{k}, G.px(k), G.py(k)); end
    fclose(fid);
    put(fullfile(outdir, 'origin.csv'), 'x0_m,y0_m', '%.3f,%.3f\n', [x0; y0]);
end

function put(file, head, fmt, M)
    fid = fopen(file, 'w'); fprintf(fid, '%s\n', head); fprintf(fid, fmt, M); fclose(fid);
end

function r = half_even(v)
    r = floor(v); d = v - r;
    if d > 0.5 || (d == 0.5 && mod(r, 2) == 1), r = r + 1; end
end

function v = num(c)
    if isnumeric(c) && ~isempty(c), v = double(c); elseif ischar(c), v = str2double(c); else, v = NaN; end
end

function x = steps(a, b, d)
% the values of a range of fixed step below the stop: start + k (second - start), k = 0, 1, ...
    n = ceil((b - a) / d); x = a + (0:n - 1) * ((a + d) - a);
end

% ------------------------------------------------------------------------------------------- coordinates
function [lon, lat] = gk_to_wgs(E, N)
    [phi, lam] = tm_inverse(E, N);
    X = cart(phi, lam, krass());
    Emin = tm_forward(41.19 * pi / 180, 19.58 * pi / 180);
    Y = helmert(X, false, E(:)' >= Emin);
    [phi, lam] = geod(Y, wgs84());
    lat = phi * 180 / pi; lon = lam * 180 / pi;
end

function [E, N] = wgs_to_gk(lon, lat)
    X = cart(lat * pi / 180, lon * pi / 180, wgs84());
    Y = helmert(X, true, lon(:)' >= 19.58 & lat(:)' >= 41.19);
    [phi, lam] = geod(Y, krass());
    [E, N] = tm_forward(phi, lam);
end

function e = krass()
    e = struct('a', 6378245.0, 'f', 1 / 298.3);
end

function e = wgs84()
    e = struct('a', 6378137.0, 'f', 1 / 298.257223563);
end

function Y = helmert(X, reverse, in5044)
% Pulkovo 1942 to WGS 84, seven parameters with coordinate frame rotation (rotations in arc seconds, scale
% difference in parts per million, rotation matrix to first order in the angles): EPSG:5044 for the points
% in5044, EPSG:15865 for the others
    Y = zeros(size(X));
    P = {[23.57; -140.95; -79.8], [0 -0.35 -0.79], -0.22; [25; -141; -78.5], [0 -0.35 -0.736], 0};
    for k = 1:2
        c = in5044; if k == 2, c = ~in5044; end
        T = P{k, 1}; r = P{k, 2} * pi / 648000; s = 1 + P{k, 3} * 1e-6;
        R = [1, r(3), -r(2); -r(3), 1, r(1); r(2), -r(1), 1];
        if ~reverse, Y(:, c) = T + s * R * X(:, c); else, Y(:, c) = (R' * (X(:, c) - T)) / s; end
    end
end

function X = cart(phi, lam, el)
    e2 = el.f * (2 - el.f); Nn = el.a ./ sqrt(1 - e2 * sin(phi) .^ 2);
    X = [Nn .* cos(phi) .* cos(lam), Nn .* cos(phi) .* sin(lam), Nn * (1 - e2) .* sin(phi)]';
end

function [phi, lam] = geod(X, el)
    e2 = el.f * (2 - el.f); p = hypot(X(1, :), X(2, :))'; z = X(3, :)';
    lam = atan2(X(2, :), X(1, :))'; phi = atan2(z, p * (1 - e2));
    for it = 1:12
        Nn = el.a ./ sqrt(1 - e2 * sin(phi) .^ 2); h = p ./ cos(phi) - Nn;
        phi = atan2(z, p .* (1 - e2 * Nn ./ (Nn + h)));
    end
end

function [E, N] = tm_forward(phi, lam)
% transverse Mercator of Krueger to sixth order in n (Karney, 2011), zone 4: central meridian 21 E,
% false easting 4 500 000 m, scale 1
    [~, A, al, ~, e] = tm_coef();
    tau = tan(phi); sig = sinh(e * atanh(e * tau ./ sqrt(1 + tau .^ 2)));
    tp = tau .* sqrt(1 + sig .^ 2) - sig .* sqrt(1 + tau .^ 2);
    dl = lam - 21 * pi / 180;
    xi = atan2(tp, cos(dl)); eta = asinh(sin(dl) ./ hypot(tp, cos(dl)));
    x = xi; y = eta;
    for k = 1:6, x = x + al(k) * sin(2 * k * xi) .* cosh(2 * k * eta); y = y + al(k) * cos(2 * k * xi) .* sinh(2 * k * eta); end
    E = 4500000 + A * y; N = A * x;
end

function [phi, lam] = tm_inverse(E, N)
    [~, A, ~, be, e] = tm_coef();
    xi = N / A; eta = (E - 4500000) / A; x = xi; y = eta;
    for k = 1:6, x = x - be(k) * sin(2 * k * xi) .* cosh(2 * k * eta); y = y - be(k) * cos(2 * k * xi) .* sinh(2 * k * eta); end
    tp = sin(x) ./ hypot(sinh(y), cos(x)); lam = 21 * pi / 180 + atan2(sinh(y), cos(x));
    e2 = e ^ 2; tau = tp;
    for it = 1:8                                           % Newton for the latitude from the conformal one
        sig = sinh(e * atanh(e * tau ./ sqrt(1 + tau .^ 2)));
        ti = tau .* sqrt(1 + sig .^ 2) - sig .* sqrt(1 + tau .^ 2);
        tau = tau + (tp - ti) ./ sqrt(1 + ti .^ 2) .* (1 + (1 - e2) * tau .^ 2) ./ ((1 - e2) * sqrt(1 + tau .^ 2));
    end
    phi = atan(tau);
end

function [n, A, al, be, e] = tm_coef()
    el = krass(); f = el.f; n = f / (2 - f); e = sqrt(f * (2 - f));
    A = el.a / (1 + n) * (1 + n ^ 2 / 4 + n ^ 4 / 64 + n ^ 6 / 256);
    al = [n / 2 - 2 * n ^ 2 / 3 + 5 * n ^ 3 / 16 + 41 * n ^ 4 / 180 - 127 * n ^ 5 / 288 + 7891 * n ^ 6 / 37800, ...
          13 * n ^ 2 / 48 - 3 * n ^ 3 / 5 + 557 * n ^ 4 / 1440 + 281 * n ^ 5 / 630 - 1983433 * n ^ 6 / 1935360, ...
          61 * n ^ 3 / 240 - 103 * n ^ 4 / 140 + 15061 * n ^ 5 / 26880 + 167603 * n ^ 6 / 181440, ...
          49561 * n ^ 4 / 161280 - 179 * n ^ 5 / 168 + 6601661 * n ^ 6 / 7257600, ...
          34729 * n ^ 5 / 80640 - 3418889 * n ^ 6 / 1995840, ...
          212378941 * n ^ 6 / 319334400];
    be = [n / 2 - 2 * n ^ 2 / 3 + 37 * n ^ 3 / 96 - n ^ 4 / 360 - 81 * n ^ 5 / 512 + 96199 * n ^ 6 / 604800, ...
          n ^ 2 / 48 + n ^ 3 / 15 - 437 * n ^ 4 / 1440 + 46 * n ^ 5 / 105 - 1118711 * n ^ 6 / 3870720, ...
          17 * n ^ 3 / 480 - 37 * n ^ 4 / 840 - 209 * n ^ 5 / 4480 + 5569 * n ^ 6 / 90720, ...
          4397 * n ^ 4 / 161280 - 11 * n ^ 5 / 504 - 830251 * n ^ 6 / 7257600, ...
          4583 * n ^ 5 / 161280 - 108847 * n ^ 6 / 3991680, ...
          20648693 * n ^ 6 / 638668800];
end
