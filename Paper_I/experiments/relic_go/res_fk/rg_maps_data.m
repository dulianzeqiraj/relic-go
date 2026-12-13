function M = rg_maps_data()
%RG_MAPS_DATA Values read from the four maps of the site, written to res_fk/fk_maps.json.
%   Positions are local km (east, north) from the south-west corner of the aquifer polygon of the chloride study
%   (Gauss-Krueger zone 4: x0 = 4 381 751 m, y0 = 4 576 243.97 m). The readings were taken from the scanned
%   maps, which are not part of the repository; the values are therefore listed here.
%     wells       name: x, y, class of total dissolved solids (mg/L; null where the map gives none), water type
%     profile     hydrogeological profile Adriatic - Mamurras with the chloride of 1999: scales, wells (pixel
%                 position, depth, top and base of the screened gravel, chloride class), class limits along the
%                 profile, end of the clay lens, and columns [x (px), aquifer top, aquifer base, top of the clay
%                 lens (m); null where there is no lens]
%     pwells      wells of transect I-I (positions approximate, from a sketch map): depth and chloride (mg/L)
%     shore       shore of the lagoon and the open coast at the latitude of well 340 (km)
%   usage: rg_maps_data
here = fileparts(fileparts(mfilename('fullpath')));
i = @(v) int32(v);
W = {'176', 7.98, 40.03, '<300', 'Ca-Mg-HCO3';   '196', 3.66, 38.03, '<300', 'Mg-Ca-HCO3';
     '193', 7.36, 38.01, '<300', 'Mg-Ca-HCO3';   '177', 0.65, 37.31, [], 'Na-Cl';
     '342', 3.31, 37.09, '300-400', 'Na-HCO3';   '200', 5.89, 36.81, '<300', 'Mg-Ca-HCO3';
     '344', 4.89, 36.71, '300-400', 'Na-HCO3';   '120', 2.64, 36.49, '300-400', 'Na-HCO3';
     '340', 4.38, 35.55, '900-1500', 'Na-Cl';    '121', 5.23, 34.94, '400-500', 'Na-HCO3';
     '275', 2.18, 34.87, '400-500', 'Na-HCO3';   '347', 7.53, 34.66, '400-500', 'Ca-Mg-HCO3';
     '341', 2.71, 33.64, '>2300', 'Na-Cl';       '503', 1.97, 32.68, '>2300', 'Na-Cl';
     '388', 3.77, 30.61, '500-900', 'Na-HCO3';   '505', 4.61, 30.31, '900-1500', 'Na-HCO3';
     '51', 3.28, 29.61, '500-900', 'Na-HCO3';    '345', 2.00, 29.33, '900-1500', 'Na-Cl'};
wells = rg_omap();
for k = 1:size(W, 1), wells = rg_omap(wells, W{k, 1}, W(k, 2:5)); end
cls = {'<300', '300-400', '400-500', '500-900', '900-1500', '1500-2300', '>2300'};
lim = rg_omap('<300', i([0 300]), '300-400', i([300 400]), '400-500', i([400 500]), '500-900', i([500 900]), ...
              '900-1500', i([900 1500]), '1500-2300', i([1500 2300]), '>2300', {i(2300), []});
georef = struct('map2', struct('m_per_px', [12.313 12.112], 'residual_m', i(13)), ...
                'map3', struct('m_per_px', [12.672 12.473]), 'agreement_m', i([10 40]));
pw = rg_omap('389', struct('px', i(410), 'depth', 82.3, 'top', 82.7, 'base', 115.7, 'cl', '>500'), ...
             '345', struct('px', i(622), 'depth', 109.6, 'top', 72.9, 'base', 104.9, 'cl', '>500', 'xy', [2.00 29.33]), ...
             '388', struct('px', i(943), 'depth', 58.4, 'top', 57.4, 'base', 81.6, 'cl', '400-500', 'xy', [3.77 30.61]), ...
             '505', struct('px', i(1118), 'depth', 62.1, 'top', 35.4, 'base', 60.4, 'cl', '300-400', 'xy', [4.61 30.31]), ...
             '355', struct('px', i(1330), 'depth', 70.5, 'top', 23.6, 'base', 35.8, 'cl', '<200'));
cols = {i(100), 96.5, 138.0, 50.8; i(200), 91.8, 131.6, 51.5; i(300), 88.1, 125.5, 51.5; i(400), 83.7, 117.4, 50.9;
        i(500), 79.6, 111.3, 51.0; i(600), 74.9, 106.6, 47.4; i(700), 69.8, 104.3, 45.9; i(800), 66.8, 98.5, 43.5;
        i(900), 63.1, 88.1, 35.4; i(1000), 52.0, 75.9, 27.7; i(1100), 39.1, 63.4, 25.0; i(1160), 31.7, 57.4, 27.5;
        i(1200), 28.0, 52.6, []; i(1300), 25.6, 40.5, []; i(1400), 29.0, 35.4, []};
profile = struct('year', i(1999), 'px_per_m', 2.964, 'coast_px', i(88), ...
                 'm_per_px', [5.0 6.8], ...   % horizontal scale read two ways: projection on a line, and the true distance of wells 345 and 388
                 'wells', pw, ...
                 'class_limits_px', rg_omap('>500|400-500', i(820), '400-500|300-400', i(1035), '300-400|200-300', i(1147), ...
                                            '200-300|<200', i(1207)), ...
                 'clay_lens_end_px', i(1170), 'cols', {num2cell(cols, 2)'});
pwells = rg_omap('P6', struct('xy', [2.31 37.35], 'depth', 50.0, 'cl', 605.6), ...
                 'P8', struct('xy', [4.21 37.09], 'depth', 50.0, 'cl', 120.14), ...
                 'P10', struct('xy', [5.54 36.22], 'depth', 57.0, 'cl', 128.05), ...
                 'P12', struct('xy', [6.98 36.12], 'depth', 50.0, 'cl', 7.96), ...
                 'P17', struct('xy', [8.47 35.55], 'depth', 50.0, 'cl', 26.705));
shore = struct('lagoon_x_at_340', 2.07, 'open_sea_x_at_340', 0.3, 'globe_dist_340', 2.05, 'section_offset_340', 0.95);
M = struct('wells', wells, 'tds_classes', {cls}, 'tds_limits', lim, 'georef', georef, 'profile', profile, ...
           'pwells', pwells, 'shore', shore);
rg_json(M, fullfile(here, 'res_fk', 'fk_maps.json'));
fprintf('written res_fk/fk_maps.json\n');
end
