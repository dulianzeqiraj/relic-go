function n = rg_figs_fk(k, R, out, lg, H)
%RG_FIGS_FK Figures of the field site in Paper II (figs/rg_fig<k>_*.pdf and .png).
%   11 the site as digitised from the maps (Fig. 6 of the paper)
%   14 ages of a relic and the flow that a clay can feed (Fig. 7 of the paper)
%   15 the two readings of the sea boundary, the wedge behind the shore and a later sample (Fig. 8 of the paper)
%   n = rg_figs_fk() returns the numbers k of the figures; rg_figs_fk(k, R, out, lg, H) draws figure k with the
%   drawing helpers H of rg_figs.m. The arrays come from res_fk/fk_fig.json (rg_fig_data.m);
%   figure 14 also reads out/rg_fk2_<member>.mat; figure 15 also reads res_fk/fk_fig8.json (rg_fig_data8.m).
names = {11, 'rg_fig11_fk_site'; 14, 'rg_fig14_fk_age'; 15, 'rg_fig15_fk_boundary'};
if nargin == 0, n = [names{:, 1}]; return; end
F = jsondecode(fileread(fullfile(R.here, 'res_fk', 'fk_fig.json')));
nm = names{[names{:, 1}] == k, 2};
switch k
    case 11, figSite(F, out, nm, lg, H);
    case 14, figAge(F, R, out, nm, lg, H);
    case 15, figBoundary(R, out, nm, lg, H);
end
if nargout > 0, n = [names{:, 1}]; end
end

% ------------------------------------------------------------------------------------------------ 11 the site
function figSite(F, out, nm, lg, H)
% (a) wells with the class of total dissolved solids and the water type; (b) the profile of 1999 with the
% chloride classes of the gravel layer.
pal = H.palette(); en = H.endash(); W = F.wells; nT = numel(F.tds_classes); ct = [1 1 1; H.sequential(pal, nT)];
fig = H.newFigure(16, 11.3);
% (a) map
u = 0.75; x0 = 0; x1 = 9; y0 = 28.6; y1 = 40.8;
ax = H.newAxes(fig, [1.5, 1.5, (x1 - x0) * u, (y1 - y0) * u]);
S = F.shore;
plot(ax, [S.sea S.x340], [S.y S.y], '--', 'Color', pal.muted, 'LineWidth', 0.7);
plot(ax, S.sea * [1 1], S.y + 0.22 * [-1 1], '-', 'Color', pal.ink, 'LineWidth', 1.0); plot(ax, S.lagoon * [1 1], S.y + 0.22 * [-1 1], '-', 'Color', pal.ink, 'LineWidth', 1.0);
text(S.sea + 0.02, S.y + 0.42, 'Open sea', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2);
text(S.lagoon + 0.28, S.y - 0.4, 'Lagoon shore', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2);
ip = [find(W.name == 345), find(W.name == 388), find(W.name == 505)];
plot(ax, W.x(ip), W.y(ip), '-', 'Color', pal.ink2, 'LineWidth', 0.8);
text(W.x(ip(3)) + 0.3, W.y(ip(3)) - 0.3, 'Profile of 1999', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2);
P = F.pwells; plot(ax, P.x, P.y, ':', 'Color', pal.ink2, 'LineWidth', 0.9);
text(5.0, 37.52, ['Transect I' en 'I'], 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2);
mk = 's^o'; ms = [6.2 6.4 6.2];
for i = 1:numel(W.name)
    plot(ax, W.x(i), W.y(i), 'LineStyle', 'none', 'Marker', mk(W.type(i)), 'MarkerSize', ms(W.type(i)), 'MarkerFaceColor', ct(W.tds(i) + 1, :), 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.7);
    dx = 0.2; dy = 0; ha = 'left';
    switch W.name(i)
        case 342, dx = -0.22; dy = -0.12; ha = 'right';
        case 344, dx = -0.2; dy = -0.3; ha = 'right';
        case {388, 505}, dx = 0; dy = 0.36; ha = 'center';
        case {345, 120, 275}, dx = -0.2; ha = 'right';
    end
    text(W.x(i) + dx, W.y(i) + dy, sprintf('%d', W.name(i)), 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink, 'HorizontalAlignment', ha);
end
for i = 1:numel(P.name)
    plot(ax, P.x(i), P.y(i), 'LineStyle', 'none', 'Marker', 'd', 'MarkerSize', 5.2, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.orange, 'LineWidth', 1.0);
    dx = 0; dy = 0.34; ha = 'center'; if any(P.name(i) == [10 12]), dy = -0.36; end
    text(P.x(i) + dx, P.y(i) + dy, sprintf('P%d', P.name(i)), 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'HorizontalAlignment', ha);
end
set(ax, 'XLim', [x0 x1], 'YLim', [y0 y1], 'XTick', 0:2:8, 'YTick', 30:2:40);
H.finishAxes(ax, 'Local easting (km)', 'Local northing (km)', true); H.panelLabel(ax, 'a', 1.3);
H.say(lg, '%s: (a) %d wells of the maps, %d wells of the transect; well 340 at %.2f km from the lagoon shore and %.2f km from the open sea\n', nm, numel(W.name), numel(P.name), S.dist, S.distSea);
% (b) profile of 1999
Pr = F.profile; cc = H.sequential(pal, 5); xm = Pr.xmax;
ax = H.newAxes(fig, [9.8, 5.9, 5.8, 3.6]);
xg = linspace(0, xm, 300); top = interp1(Pr.x, Pr.top, xg, 'linear', 'extrap'); bas = interp1(Pr.x, Pr.base, xg, 'linear', 'extrap');
top(xg < Pr.x(1)) = Pr.top(1); bas(xg < Pr.x(1)) = Pr.base(1);
okL = ~isnan(Pr.lens); len = interp1(Pr.x(okL), Pr.lens(okL), xg, 'linear', 'extrap'); len(xg < Pr.x(1)) = Pr.lens(1); inL = xg <= Pr.lensEnd; len(~inL) = top(~inL);
patch('Parent', ax, 'XData', [xg, fliplr(xg)], 'YData', [zeros(size(xg)), fliplr(top)], 'FaceColor', [0.945 0.93 0.89], 'EdgeColor', 'none');
patch('Parent', ax, 'XData', [xg(inL), fliplr(xg(inL))], 'YData', [len(inL), fliplr(top(inL))], 'FaceColor', [0.80 0.77 0.70], 'EdgeColor', 'none');
ed = [0, Pr.limx(:)', xm];                                  % classes from the coast inland: > 500 ... < 200 mg/L
for c = 1:5
    in = xg >= ed(c) & xg <= ed(c + 1);
    patch('Parent', ax, 'XData', [xg(in), fliplr(xg(in))], 'YData', [top(in), fliplr(bas(in))], 'FaceColor', cc(6 - c, :), 'EdgeColor', 'none');
end
plot(ax, xg, top, '-', 'Color', pal.ink2, 'LineWidth', 0.6); plot(ax, xg, bas, '-', 'Color', pal.ink2, 'LineWidth', 0.6);
for i = 1:numel(Pr.wname)
    plot(ax, Pr.wx(i) * [1 1], [0 Pr.wdepth(i)], '-', 'Color', pal.ink, 'LineWidth', 1.0);
    text(Pr.wx(i), -5, sprintf('%d', Pr.wname(i)), 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
end
text(0.12, 24, {'Sandy', 'clay'}, 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'VerticalAlignment', 'middle'); text(0.15, 72, 'Clay', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink);
text(0.15, 116, 'Gravel', 'Parent', ax, 'FontSize', H.fs(8), 'Color', 'w');
set(ax, 'YDir', 'reverse', 'XLim', [0 xm], 'YLim', [0 145], 'XTick', 0:1:6, 'YTick', 0:25:125);
H.finishAxes(ax, 'Distance from the coast (km)', 'Depth (m)', true); H.panelLabel(ax, 'b', 1.0);
H.say(lg, '%s: (b) profile drawn with %.1f m per pixel (the second reading is %.1f); wells at %s km; class limits 500, 400, 300, 200 mg/L at %s km; clay lens to %.2f km\n', nm, Pr.mpp(1), Pr.mpp(2), ...
    mat2str(Pr.wx(:)', 3), mat2str(Pr.limx(:)', 4), Pr.lensEnd);
% keys
H.classBar(fig, [9.8 4.0 5.8 0.28], cc, {'200', '300', '400', '500'}, 'Chloride in 1999 (mg/L)', false, true);
H.classBar(fig, [9.8 2.7 5.8 0.28], ct(2:end, :), {'300', '400', '500', '900', '1500', '2300'}, 'TDS at the wells (mg/L)', false, true);
H.drawLegend(fig, [8.7 0.5 7.3 0.9], {H.legendItem('marker', ['Na' en 'Cl water'], 'w', 's', 5.5, pal.ink), H.legendItem('marker', ['Na' en 'HCO_3 water'], 'w', '^', 5.5, pal.ink), ...
    H.legendItem('marker', ['Ca' en 'Mg' en 'HCO_3 water'], 'w', 'o', 5.5, pal.ink), H.legendItem('marker', ['Well of transect I' en 'I'], 'w', 'd', 5, pal.orange)}, 2, [3.4 4.0]);
H.saveFigure(fig, out, nm, lg);
end

% ------------------------------------------------------------------------------------------------ 14 ages and flows
function figAge(F, R, out, nm, lg, H)
% (a) caps of the relic part at the mapped position of well 340 (shallow band); (b) the bound for a shore that moves
% seaward; (c) largest age of a relic in the gravel of the 1999 profile; (d) the flow that a clay can feed.
pal = H.palette(); en = H.endash(); tg = {'p05', 'p50', 'p95'};
cLow = pal.lightBlue; cMed = pal.blue; qn = F.narrow.qm([1 end]); qw = F.wide.p50.qm([1 end]);
fig = H.newFigure(16, 15.1);
% (a) caps
ax = H.newAxes(fig, [1.9, 8.9, 5.8, 4.0]); need = F.shoreBound.need50(1); W5 = F.wide.p50; W0 = F.wide.p05; aMax = 2000;
for j = 1:2
    Z = load(fullfile(R.out, ['rg_fk2_', tg{j}, '.mat']), 'cap', 'ages');
    if j == 1, plot(ax, Z.ages(1:5:end), max(Z.cap(1:5:end, 1), 1e-12)', '-.', 'Color', cLow, 'LineWidth', 1.3); end
    if j == 2, plot(ax, Z.ages(1:5:end), max(Z.cap(1:5:end, 1), 1e-12)', '-', 'Color', cMed, 'LineWidth', 1.3); end
    H.say(lg, '%s: (a) member %s: cap of the shallow band at 0, 100, 200, 500, 1000 y %s\n', nm, tg{j}, mat2str(Z.cap([1 101 201 501 1001], 1)', 3));
end
plot(ax, W0.ages(:)', max(W0.cap(:)', 1e-12), '--', 'Color', cLow, 'LineWidth', 1.7);
plot(ax, F.narrow.ages(:)', max(F.narrow.cap(:)', 1e-12), '-', 'Color', pal.ink, 'LineWidth', 1.8);
plot(ax, W5.ages(:)', max(W5.cap(:)', 1e-12), '--', 'Color', pal.ink, 'LineWidth', 1.3);
plot(ax, [0 aMax], need * [1 1], '-', 'Color', pal.orange, 'LineWidth', 1.0);
set(ax, 'YScale', 'log', 'XLim', [0 aMax], 'YLim', [1e-6 3], 'XTick', 0:500:aMax, 'YTick', 10 .^ (-6:0)); grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
H.finishAxes(ax, 'Age of the relic (years)', {'Largest relic part', ['of the sample (' en ')']}, false); H.panelLabel(ax, 'a', 1.7);
H.drawLegend(fig, [1.9 13.45 13.4 1.2], {H.legendItem('line', 'Low intrusion, calibrated inflow', cLow, '-.', 1.3), H.legendItem('line', 'Median, calibrated inflow', cMed, '-', 1.3), ...
    H.legendItem('line', sprintf('Median, %g to %g times the inflow', qn(1), qn(2)), pal.ink, '-', 1.8), H.legendItem('line', sprintf('Median, %g to %g times the inflow', qw(1), qw(2)), pal.ink, '--', 1.3), ...
    H.legendItem('line', sprintf('Low intrusion, %g to %g times the inflow', W0.qm(1), W0.qm(end)), cLow, '--', 1.7), H.legendItem('line', 'Relic part needed at well 340', pal.orange, '-', 1.0)}, 3, [6.3 6.9]);
H.say(lg, '%s: (a) relic needed %.4f; largest ages: single flows %s y, family %g-%g: %d y, family %g-%g: %d y (median member), %d y (member of low intrusion)\n', nm, need, ...
    mat2str([F.members.p05.Tstar(1), F.members.p50.Tstar(1)]), qn(1), qn(2), F.narrow.Trob(1), qw(1), qw(2), W5.Trob(1), W0.Trob(1));
% (b) a shore that moves
ax = H.newAxes(fig, [9.9, 8.9, 5.7, 4.0]); ws = F.narrow.ws(:)';
patch('Parent', ax, 'XData', [1 100 100 1], 'YData', [1 1 30 30], 'FaceColor', [0.93 0.93 0.93], 'EdgeColor', 'none');
patch('Parent', ax, 'XData', [1.7 5 5 1.7], 'YData', [1e-6 1e-6 1 1], 'FaceColor', [0.985 0.94 0.86], 'EdgeColor', 'none');
plot(ax, ws, W5.shore(:)', '--', 'Color', pal.ink, 'LineWidth', 1.3);
plot(ax, ws, F.narrow.shore(:)', '-', 'Color', pal.ink, 'LineWidth', 1.8);
plot(ax, ws, W0.shore(:)', '--', 'Color', cLow, 'LineWidth', 1.7);
plot(ax, [1 100], need * [1 1], '-', 'Color', pal.orange, 'LineWidth', 1.0);
text(1.15, 4.5, 'No information', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [1 100], 'YLim', [1e-6 30], 'XTick', [1 10 100], 'YTick', 10 .^ (-6:2:0)); grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
H.finishAxes(ax, 'Speed of the shore (m/year)', {'Largest relic part', ['of the sample (' en ')']}, false); H.panelLabel(ax, 'b', 1.7);
H.say(lg, '%s: (b) speeds %s m/y: bound, narrow family %s; wide family %s; member of low intrusion %s; relic needed %.4f and %.4f\n', nm, mat2str(ws), mat2str(F.narrow.shore(:)', 3), mat2str(W5.shore(:)', 3), ...
    mat2str(W0.shore(:)', 3), F.shoreBound.need50(1), F.shoreBound.need05(1));
% (c) relic in the gravel of the thin layer
ax = H.newAxes(fig, [1.9, 1.6, 5.8, 4.0]); Gm = F.geom; i1 = Gm.scale == 5; i2 = ~i1; TT = {Gm.T345, Gm.T388, Gm.T505}; cw = {pal.ink, pal.ink2, pal.muted}; st = {'-', '--', '-.'}; wn = [345 388 505]; itc = cell(1, 3);
for j = 1:3
    plot(ax, Gm.q(i1), TT{j}(i1), 'LineStyle', st{j}, 'Color', cw{j}, 'LineWidth', 1.3, 'Marker', 'o', 'MarkerSize', 4.2, 'MarkerFaceColor', cw{j}, 'MarkerEdgeColor', 'w');
    plot(ax, Gm.q(i2), TT{j}(i2), 'LineStyle', 'none', 'Marker', 's', 'MarkerSize', 4.2, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', cw{j}, 'LineWidth', 0.9);
    itc{j} = H.legendItem('line', sprintf('Well %d', wn(j)), cw{j}, st{j}, 1.3);
end
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [0.006 1.3], 'YLim', [5 3000], 'XTick', [0.02 0.05 0.1 0.2 0.5 1], 'XTickLabel', {'0.02', '0.05', '0.1', '0.2', '0.5', '1'}, 'YTick', [10 100 1000]);
grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
H.finishAxes(ax, ['Share of the calibrated inflow (' en ')'], {'Largest age of a relic', 'in the gravel (years)'}, false); H.panelLabel(ax, 'c', 1.7);
H.drawLegend(fig, [1.9 6.45 5.8 1.2], [itc, {H.legendItem('marker', 'Profile of 6.5 km', pal.ink, 'o', 4.2, 'w'), H.legendItem('marker', 'Profile of 8.9 km', 'w', 's', 4.2, pal.ink)}], 3, [2.4 3.4]);
H.say(lg, '%s: (c) shares %s: largest age at wells 345, 388, 505: %s; %s; %s y (5.0 m/px) and %s; %s; %s y (6.8 m/px)\n', nm, mat2str(Gm.q(i1)'), mat2str(Gm.T345(i1)'), mat2str(Gm.T388(i1)'), mat2str(Gm.T505(i1)'), ...
    mat2str(Gm.T345(i2)'), mat2str(Gm.T388(i2)'), mat2str(Gm.T505(i2)'));
% (d) the flow that a clay can feed (Corollary 2 of Paper II), for the reading of 5.0 m per pixel
ax = H.newAxes(fig, [9.9, 1.6, 5.7, 4.0]); K = F.twosec; ag = logspace(log10(300), 4, 60); sc = {'-.', '-', '--'}; wd = [1.3 1.7 1.3]; cn = {'Clay, low', 'Clay, central', 'Clay, high'}; it = cell(1, 6);
patch('Parent', ax, 'XData', [300 1e4 1e4 300], 'YData', [K.Qmem(1) K.Qmem(1) K.Qmem(3) K.Qmem(3)], 'FaceColor', [0.985 0.94 0.86], 'EdgeColor', 'none');
plot(ax, [300 1e4], K.Qmem(2) * [1 1], '-', 'Color', pal.orange, 'LineWidth', 1.0);
for c = 1:3
    q = 2 * K.nf * K.phic(c) * K.C0 * K.dx(1) / K.dc * sqrt(K.Dp(c) ./ (pi * ag * 365.25));
    plot(ax, ag, q, 'LineStyle', sc{c}, 'Color', pal.aqua, 'LineWidth', wd(c)); it{c} = H.legendItem('line', cn{c}, pal.aqua, sc{c}, wd(c));
end
qs = 2 * K.nf * K.phic(2) * K.C0 * K.dx(1) / K.dc * sqrt(K.Dp(2) ./ (pi * ag * 365.25)) + K.pore(1) ./ (K.dc * ag * 365.25);   % with the stored term of a stretch that held seawater
plot(ax, ag, qs, '-', 'Color', pal.blue, 'LineWidth', 1.0);
plot(ax, [300 1e4], F.ageFlow.Q * [1 1], ':', 'Color', pal.ink, 'LineWidth', 1.2);
it{4} = H.legendItem('line', 'Central case, stored term', pal.blue, '-', 1.0);
it{5} = H.legendItem('patch', 'Calibrated inflows', [0.985 0.94 0.86], '-', 1, pal.orange);
it{6} = H.legendItem('line', sprintf('Water age of %d years', F.ageFlow.age), pal.ink, ':', 1.2);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [300 1e4], 'YLim', [0.01 30], 'XTick', [300 1000 3000 10000], 'XTickLabel', {'300', '1000', '3000', '10000'}, 'YTick', [0.01 0.1 1 10]);
grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
H.finishAxes(ax, {'Time over which the rise', 'has not grown (years)'}, {'Largest flow of', 'the layer (m^2/d)'}, false); H.panelLabel(ax, 'd', 1.7);
H.drawLegend(fig, [8.0 6.45 7.9 1.2], it, 3, [2.9 4.6]);
H.say(lg, '%s: (d) rise of at least %.0f mg/L over %.0f or %.0f m; flow limits at %s y: %s (5.0 m/px, three clays); calibrated inflows %s; flow for an age of %d y: %.4f m2/d\n', nm, K.rise, K.dx(1), K.dx(2), ...
    mat2str(K.ages(:)'), mat2str(squeeze(K.Qlim(1, :, :)), 3), mat2str(K.Qmem(:)', 4), F.ageFlow.age, F.ageFlow.Q);
H.say(lg, '%s: (d) stored term of a stretch that held seawater at these times: %s m2/d\n', nm, mat2str(K.Qstore(1, :), 3));
H.saveFigure(fig, out, nm, lg);
end

% ------------------------------------------------------------------------ 15 the two readings of the sea boundary
function figBoundary(R, out, nm, lg, H)
% (a) seawater at the top of the gravel at wells 275 and 341 in the 25 sections of each reading of the sea boundary;
% (b) number of sections whose wedge reaches the sample of well 340 at or above a depth; (c) the wedge behind the
% advancing shore at well 340 (median member, reported history of the shore); (d) the largest share of its part
% that a relic of a given age keeps after 25 years (Theorem 3 of Paper I). Arrays: res_fk/fk_fig8.json (rg_fig_data8.m).
D = jsondecode(fileread(fullfile(R.here, 'res_fk', 'fk_fig8.json')));
pal = H.palette(); en = H.endash();
fig = H.newFigure(16, 14.0);
% (a) the two wells on the seaward side
ax = H.newAxes(fig, [1.9, 8.5, 5.8, 4.0]); B = D.bound; yl = [3e-5 1];
V = {B.c275.lagoon(:)', B.c275.open(:)', B.c341.lagoon(:)', B.c341.open(:)'};
patch('Parent', ax, 'XData', [2.5 4.5 4.5 2.5], 'YData', yl([1 1 2 2]), 'FaceColor', [0.955 0.95 0.935], 'EdgeColor', 'none');
plot(ax, [0.5 2.5], B.flim * [1 1], '-', 'Color', pal.orange, 'LineWidth', 1.2);
plot(ax, [2.5 4.5], B.g341 * [1 1], '-', 'Color', pal.orange, 'LineWidth', 1.2);
for j = 1:4
    v = sort(V{j}); n = numel(v); xj = j + 0.6 * ((0:n - 1) / (n - 1) - 0.5);
    if mod(j, 2) == 1
        plot(ax, xj, v, 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 3.8, 'MarkerFaceColor', pal.blue, 'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
    else
        plot(ax, xj, v, 'LineStyle', 'none', 'Marker', 's', 'MarkerSize', 3.6, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.8);
    end
    H.say(lg, '%s: (a) column %d: %d sections, %.5f to %.4f, %d above the line\n', nm, j, n, v(1), v(end), sum(v > H.ifelse(j <= 2, B.flim, B.g341)));
end
text(0.58, B.flim / 1.35, 'Limit', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'VerticalAlignment', 'top');
text(2.58, B.g341 / 1.35, 'Sample', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'VerticalAlignment', 'top');
set(ax, 'YScale', 'log', 'XLim', [0.5 4.5], 'YLim', yl, 'XTick', [1.5 3.5], 'XTickLabel', {'275', '341'}, 'YTick', 10 .^ (-4:0));
grid(ax, 'on'); set(ax, 'XGrid', 'off', 'YMinorGrid', 'off', 'XMinorTick', 'off');
H.finishAxes(ax, 'Well', {'Seawater at the top', ['of the gravel (' en ')']}, false); H.panelLabel(ax, 'a', 1.7);
H.drawLegend(fig, [1.9 12.85 10.0 0.8], {H.legendItem('marker', 'Section, sea boundary at the lagoon shore', pal.blue, 'o', 4.2, 'w'), ...
    H.legendItem('marker', 'Section, sea boundary at the open coast', 'w', 's', 4.0, pal.ink), H.legendItem('line', 'Observed', pal.orange, '-', 1.2)}, 2, [7.0 3.0]);
H.say(lg, '%s: (a) limit of well 275 %.4f, sample of well 341 %.4f\n', nm, B.flim, B.g341);
% (b) depth at which the wedge reaches the sample of well 340
ax = H.newAxes(fig, [9.9, 8.5, 5.7, 4.0]); Z = D.depth; zl = sort(Z.lagoon(:)'); zo = sort(Z.open(:)'); zr = [30 210];
wz = Z.wells(:)'; patch('Parent', ax, 'XData', wz([1 2 2 1]), 'YData', [0 0 Z.n Z.n], 'FaceColor', [0.985 0.94 0.86], 'EdgeColor', 'none');
stairs(ax, [zr(1) zl zr(2)], [0 1:numel(zl) numel(zl)], '-', 'Color', pal.blue, 'LineWidth', 1.6);
stairs(ax, [zr(1) zo zr(2)], [0 1:numel(zo) numel(zo)], '--', 'Color', pal.ink, 'LineWidth', 1.3);
text(mean(Z.wells), 23.9, {'Wells of', 'known depth'}, 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
text(151, 22.5, 'Lagoon shore', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.blue);
text(150, 5.6, 'Open coast', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink);
set(ax, 'XLim', zr, 'YLim', [0 Z.n], 'XTick', 50:50:200, 'YTick', 0:5:Z.n); grid(ax, 'on');
H.finishAxes(ax, 'Depth below ground (m)', sprintf('Number of sections (of %d)', Z.n), false); H.panelLabel(ax, 'b', 1.6);
H.say(lg, '%s: (b) sections that reach the sample of well 340 above %.0f m: lagoon shore %d, open coast %d; at any depth: %d and %d of %d\n', nm, Z.wells(2), ...
    sum(zl <= Z.wells(2)), sum(zo <= Z.wells(2)), numel(zl), numel(zo), Z.n);
% (c) the wedge behind the advancing shore
ax = H.newAxes(fig, [1.9, 1.5, 5.8, 4.0]); S = D.shore; t = S.t(:)'; cb = {pal.lightBlue, pal.blue, pal.ink}; st = {'-.', '-', '--'}; wd = [1.5 1.5 1.3]; it = cell(1, 3);
bn = {'Shallow band', 'Middle band', 'Deep band'}; tr = [1800 2030]; yl = [1e-3 0.3]; it = cell(1, 4);
patch('Parent', ax, 'XData', [2001 tr(2) tr(2) 2001], 'YData', yl([1 1 2 2]), 'FaceColor', [0.955 0.95 0.935], 'EdgeColor', 'none');
plot(ax, tr, S.Gobs * [1 1], '-', 'Color', pal.orange, 'LineWidth', 1.0);
for b = 1:3
    plot(ax, tr, S.nat(b) * [1 1], ':', 'Color', cb{b}, 'LineWidth', 1.0);
    plot(ax, t, S.f(b, :), 'LineStyle', st{b}, 'Color', cb{b}, 'LineWidth', wd(b)); it{b} = H.legendItem('line', bn{b}, cb{b}, st{b}, wd(b));
end
text(2026, S.Gobs * 1.5, 'Observed', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'right');
text(2015.5, 0.2, {'Shore', 'at rest'}, 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'center');
set(ax, 'YScale', 'log', 'XLim', tr, 'YLim', yl, 'XTick', 1800:50:2000, 'YTick', [0.001 0.01 0.1]); grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
H.finishAxes(ax, 'Year', {'Seawater fraction', ['at well 340 (' en ')']}, false); H.panelLabel(ax, 'c', 1.7);
it{4} = H.legendItem('line', 'Steady wedge', pal.ink2, ':', 1.0);
H.drawLegend(fig, [1.9 6.3 5.8 0.8], it, 2, [2.9 2.9]);
H.say(lg, '%s: (c) fraction in 2001 %s, in 2026 %s, steady wedge %s\n', nm, mat2str(S.f2001(:)', 3), mat2str(S.f2026(:)', 3), mat2str(S.nat(:)', 3));
% (d) a later sample: the largest share that a relic keeps after 25 years
ax = H.newAxes(fig, [9.9, 1.5, 5.7, 4.0]); G = D.forget; ky = {'p05', 'p50', 'p95', 'layer'}; cc = {pal.lightBlue, pal.blue, pal.ink, pal.aqua}; st = {'-.', '-', '--', '-'};
wd = [1.5 1.5 1.3 1.1]; ln = {'Low intrusion', 'Median', 'High intrusion', 'Thin layer, 2% of inflow'}; it = cell(1, 4); ar = [20 3000];
patch('Parent', ax, 'XData', ar([1 2 2 1]), 'YData', [1 1 100 100], 'FaceColor', [0.955 0.95 0.935], 'EdgeColor', 'none');
for j = 1:4
    c = G.(ky{j}); a = c.ages(:)'; h = c.hi(:)'; ok = a >= ar(1) & isfinite(h);
    plot(ax, a(ok), min(h(ok), 1e3), 'LineStyle', st{j}, 'Color', cc{j}, 'LineWidth', wd(j)); it{j} = H.legendItem('line', ln{j}, cc{j}, st{j}, wd(j));
    H.say(lg, '%s: (d) %s: every relic falls from %g y; limit of the share %.4f\n', nm, ky{j}, c.below1, c.limit);
end
text(2700, 38, 'A relic may still grow', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'right');
text(26, 0.14, 'Every relic falls', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', ar, 'YLim', [0.1 100], 'XTick', [30 100 300 1000 3000], 'XTickLabel', {'30', '100', '300', '1000', '3000'}, 'YTick', [0.1 1 10 100]);
grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
H.finishAxes(ax, 'Age of the relic (years)', {'Largest share left', sprintf('after %d years (%s)', G.lag, en)}, false); H.panelLabel(ax, 'd', 1.7);
H.drawLegend(fig, [8.4 6.3 7.4 0.8], it, 2, [3.0 4.4]);
H.saveFigure(fig, out, nm, lg);
end
