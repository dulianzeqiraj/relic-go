function n = rg_figs_fk(k, R, out, lg, H)
%RG_FIGS_FK Figures of the field site in Paper I (figs/rg_fig<k>_*.pdf and .png).
%   11 the site as digitised from the maps (Fig. 6 of the paper)
%   12 what the present wedge supplies (Fig. 7 of the paper)
%   13 sodium: observed and predicted (Fig. 8 of the paper)
%   16 chloride along the profile of 1999 from 1965 to 2035, with the two animations (Fig. 9 of the paper)
%   17 the aquifer as built from the workbook (not in the paper)
%   n = rg_figs_fk() returns the numbers k of the figures; rg_figs_fk(k, R, out, lg, H) draws figure k with the
%   drawing helpers H of rg_figs.m. The arrays come from res_fk/fk_fig.json (rg_fig_data.m);
%   figure 12 also reads res_fk/fk_wellsec.json and out/rg_fk2_p50.mat; figure 16 also reads res_fk/profile2035.json
%   and out/rg_profile2035.mat (rg_exp_profile2035.m); figure 17 also reads out/rg_fk_aquifer.mat (rg_fk_aquifer.m).
names = {11, 'rg_fig11_fk_site'; 12, 'rg_fig12_fk_wedge'; 13, 'rg_fig13_fk_sodium'; 16, 'rg_fig16_fk_2035'; 17, 'rg_fig17_fk_aquifer'};
if nargin == 0, n = [names{:, 1}]; return; end
F = jsondecode(fileread(fullfile(R.here, 'res_fk', 'fk_fig.json')));
nm = names{[names{:, 1}] == k, 2};
switch k
    case 11, figSite(F, out, nm, lg, H);
    case 12, figWedge(F, R, out, nm, lg, H);
    case 13, figSodium(F, out, nm, lg, H);
    case 16, fig2035(F, R, out, nm, lg, H); anim2035(F, R, out, lg, H);
    case 17, figAquifer(F, R, out, nm, lg, H);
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

% ------------------------------------------------------------------------------------------------ 12 the wedge
function figWedge(F, R, out, nm, lg, H)
% (a) natural seawater fraction of the median member with the three screen bands at the mapped position;
% (b) the fraction against depth in the column of the well: three members and the ensemble; (c) chloride of the
% wells of transect I-I against the ensemble and the three sections; (d) toe of the wedge in the layer of the 1999 profile.
pal = H.palette(); en = H.endash();
Z = load(fullfile(R.out, 'rg_fk2_p50.mat')); s = H.fkGrid(Z); g0 = Z.R.ground; s.zc = s.zc + g0;
lev = [0 1e-4 1e-3 Z.R.Gobs 0.1 0.5 1]; cmap = [1 1 1; H.sequential(pal, numel(lev) - 2)];
fig = H.newFigure(16, 15.2);
ax = H.newAxes(fig, [1.7, 11.0, 13.9, 3.0]); Lk = max(Z.xe) / 1000;
patch('Parent', ax, 'XData', [0 Lk Lk 0], 'YData', [0 0 225 225], 'FaceColor', [0.955 0.95 0.935], 'EdgeColor', 'none');
H.drawField(ax, s, Z.cn, lev, cmap);
xc = 0.5 * (Z.xe(1:end - 1) + Z.xe(2:end)) / 1000;
plot(ax, xc, Z.top + g0, '-', 'Color', pal.ink2, 'LineWidth', 0.7); plot(ax, xc, Z.bot + g0, '-', 'Color', pal.ink2, 'LineWidth', 0.7);
xb = (Z.R.xw + Z.R.hw * [-1 1]) / 1000; bl = {'Shallow', 'Middle', 'Deep'};
for b = 1:3
    zb = Z.R.bands(b, :); plot(ax, xb([1 2 2 1 1]), zb([1 1 2 2 1]), '-', 'Color', pal.orange, 'LineWidth', 1.2);
    plot(ax, [xb(2) 3.42], mean(zb) * [1 1], '-', 'Color', pal.ink, 'LineWidth', 0.5);
    text(3.48, mean(zb), [bl{b} ' band'], 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink);
end
set(ax, 'YDir', 'reverse', 'XLim', [0 Lk], 'YLim', [0 225], 'XTick', 0:1:8, 'YTick', 0:50:200);
H.finishAxes(ax, 'Distance from the shore of the model (km)', 'Depth (m)', true);
H.ttl(ax, sprintf('Median member, before pumping: inflow %.2f m^2/d', Z.R.Qin)); H.panelLabel(ax, 'a', 1.5);
H.classBar(fig, [9.2 14.45 6.4 0.26], cmap, {'0.0001', '0.001', sprintf('%.4f', Z.R.Gobs), '0.1', '0.5'}, ['Seawater fraction (' en ')'], false, true);
H.say(lg, '%s: (a) median member: natural fraction at the screens %s; the observed fraction is reached at %.0f m, one half at %.0f m below ground\n', nm, mat2str(Z.R.nat, 3), Z.R.zObs, Z.R.zHalf);
% (b) depth profile
ax = H.newAxes(fig, [1.7, 1.5, 4.2, 5.6]); D = F.deep340; lo = 1e-6;
patch('Parent', ax, 'XData', [max(D.q05(:)', lo), fliplr(max(D.q95(:)', lo))], 'YData', [D.z(:)', fliplr(D.z(:)')], 'FaceColor', [0.88 0.88 0.86], 'EdgeColor', 'none');
for b = 1:3, plot(ax, [lo 1], Z.R.bands(b, 1) * [1 1], '-', 'Color', pal.muted, 'LineWidth', 0.4); end
plot(ax, [lo 1], Z.R.bands(3, 2) * [1 1], '-', 'Color', pal.muted, 'LineWidth', 0.4);
plot(ax, max(D.q50(:)', lo), D.z(:)', ':', 'Color', pal.ink2, 'LineWidth', 1.2);
tg = {'p05', 'p50', 'p95'}; sty = {'-.', '-', '--'}; cm = {pal.lightBlue, pal.blue, pal.darkBlue}; lw = [1.3 1.6 1.3];
for j = 1:3
    Mj = F.members.(tg{j}); plot(ax, max(Mj.prof(:)', lo), Mj.zz(:)', 'LineStyle', sty{j}, 'Color', cm{j}, 'LineWidth', lw(j));
    H.say(lg, '%s: (b) member %s: inflow %.3f m2/d, fraction at the screens %s, observed fraction reached at %.0f m\n', nm, tg{j}, Mj.Qin, mat2str(Mj.nat(:)', 3), Mj.zObs);
end
plot(ax, Z.R.Gobs * [1 1], [30 210], '-', 'Color', pal.orange, 'LineWidth', 1.0);
set(ax, 'XScale', 'log', 'YDir', 'reverse', 'XLim', [lo 1], 'YLim', [30 210], 'XTick', 10 .^ (-6:2:0), 'YTick', [40 60 90 120 160 200]); grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off', 'YGrid', 'off');
H.finishAxes(ax, ['Seawater fraction (' en ')'], 'Depth below ground (m)', false); H.panelLabel(ax, 'b', 1.5);
H.drawLegend(fig, [1.3 7.75 6.7 1.2], {H.legendItem('line', 'Low intrusion', cm{1}, sty{1}, lw(1)), H.legendItem('line', 'Median member', cm{2}, sty{2}, lw(2)), ...
    H.legendItem('line', 'High intrusion', cm{3}, sty{3}, lw(3)), H.legendItem('patch', ['Ensemble, 5' en '95%'], [0.88 0.88 0.86], '-', 1), ...
    H.legendItem('line', 'Ensemble, median', pal.ink2, ':', 1.2), H.legendItem('line', 'Observed, well 340', pal.orange, '-', 1.0)}, 3, [3.1 3.6]);
H.say(lg, '%s: (b) ensemble at well 340 (%.2f km): median at depths %s m: %s; probability of the observed fraction %s\n', nm, D.dist, mat2str(D.z(:)'), mat2str(D.q50(:)', 3), mat2str(D.P186(:)', 3));
% (c) transect I-I: measured chloride, the interface model of the ensemble and the three sections
ax = H.newAxes(fig, [7.5, 1.5, 3.9, 5.6]); P = F.pwells; gr = [0.62 0.62 0.60]; off = 0.19;
WS = jsondecode(fileread(fullfile(R.here, 'res_fk', 'fk_wellsec.json'))); assert(isequal(WS.names(1:5)', {'P6', 'P8', 'P10', 'P12', 'P17'}));
vs = [WS.p05.clMean(1, 1:5); WS.p50.clMean(1, 1:5); WS.p95.clMean(1, 1:5)];
for i = 1:numel(P.name)
    plot(ax, (P.dist(i) - off) * [1 1], [P.q05(i) P.q95(i)], '-', 'Color', gr, 'LineWidth', 2.2);
    plot(ax, P.dist(i) - off + 0.14 * [-1 1], P.q50(i) * [1 1], '-', 'Color', pal.ink2, 'LineWidth', 1.2);
    plot(ax, (P.dist(i) + off) * [1 1], [min(vs(:, i)) max(vs(:, i))], '-', 'Color', pal.blue, 'LineWidth', 0.6);
    for j = 1:3, plot(ax, P.dist(i) + off, vs(j, i), 'd', 'MarkerSize', 4.4, 'MarkerFaceColor', cm{j}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.4); end
    text(P.dist(i), 1.55 * max([P.cl(i), P.q95(i), max(vs(:, i))]), sprintf('P%d', P.name(i)), 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'center');
end
plot(ax, P.dist, P.cl, 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', pal.orange, 'MarkerEdgeColor', 'w');
set(ax, 'YScale', 'log', 'XLim', [0 7], 'YLim', [5 5000], 'XTick', 0:1:7, 'YTick', [10 100 1000]); grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
H.finishAxes(ax, 'Distance from the shore (km)', 'Chloride (mg/L)', false); H.panelLabel(ax, 'c', 1.4);
H.drawLegend(fig, [8.05 7.75 4.6 1.2], {H.legendItem('marker', 'Measured in the wells', pal.orange, 'o', 5.5, 'w'), H.legendItem('line', ['Ensemble, 5' en '95%, median'], gr, '-', 2.2), ...
    H.legendItem('marker', 'Three sections, as in (b)', pal.blue, 'd', 4.8, 'w')}, 3, 4.6);
H.say(lg, '%s: (c) transect I-I: distance %s km; measured %s mg/L; ensemble 5%% %s, median %s, 95%% %s; probability that the ensemble reaches the measured value %s\n', nm, mat2str(P.dist(:)', 3), ...
    mat2str(P.cl(:)', 4), mat2str(P.q05(:)', 3), mat2str(P.q50(:)', 3), mat2str(P.q95(:)', 3), mat2str(P.Pge(:)', 3));
H.say(lg, '%s: (c) sections, mean over the depth of the well (mg/L): low %s, median %s, high %s\n', nm, mat2str(round(vs(1, :))), mat2str(round(vs(2, :))), mat2str(round(vs(3, :))));
% (d) the thin layer of the 1999 profile
ax = H.newAxes(fig, [12.7, 1.5, 2.8, 5.6]); Gm = F.geom; i1 = Gm.scale == 5; i2 = ~i1; Pr = F.profile;
for i = 1:4
    plot(ax, [0.015 1.3], Pr.wx(i) * [1 1], '-', 'Color', pal.muted, 'LineWidth', 0.5);
    text(1.2, Pr.wx(i) - 0.17, sprintf('Well %d', Pr.wname(i)), 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'right');
end
plot(ax, Gm.q(i1), Gm.toe(i1) / 1000, '-o', 'Color', pal.blue, 'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerFaceColor', pal.blue, 'MarkerEdgeColor', 'w');
plot(ax, Gm.q(i2), Gm.toe(i2) / 1000, '--s', 'Color', pal.orange, 'LineWidth', 1.4, 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.orange);
set(ax, 'XScale', 'log', 'XLim', [0.015 1.3], 'YLim', [0 6], 'XTick', [0.02 0.1 1], 'XTickLabel', {'0.02', '0.1', '1'}, 'YTick', 0:1:6); grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off', 'YGrid', 'off');
H.finishAxes(ax, {'Share of the', ['calibrated inflow (' en ')']}, 'Distance from the coast (km)', false); H.panelLabel(ax, 'd', 1.3);
H.drawLegend(fig, [12.75 8.15 3.2 0.8], {H.legendItem('line', 'Profile, 6.5 km', pal.blue, '-', 1.4), H.legendItem('line', 'Profile, 8.9 km', pal.orange, '--', 1.4)}, 2, 3.2);
H.say(lg, '%s: (d) toe of the wedge in the thin layer for the shares %s of the calibrated inflow (%.3f m2/d): %s m (5.0 m/px), %s m (6.8 m/px); wells at %s km\n', nm, mat2str(Gm.q(i1)'), Gm.Qcal, ...
    mat2str(Gm.toe(i1)'), mat2str(Gm.toe(i2)'), mat2str(Pr.wx(1:4)', 3));
H.saveFigure(fig, out, nm, lg);
end

% ------------------------------------------------------------------------------------------------ 13 sodium
function figSodium(F, out, nm, lg, H)
% (a) deviations of sodium, calcium and magnesium from conservative mixing in the three analyses; (b) the sodium
% deviation that pumping alone gives at the mapped position, against the exchange capacity, and the observations.
pal = H.palette(); en = H.endash(); C = F.chem;
fig = H.newFigure(16, 8.9);
ax = H.newAxes(fig, [1.7, 1.5, 5.4, 5.3]); V = [C.dNa(:), C.dCa(:), C.dMg(:)]; cb = {pal.blue, pal.orange, pal.aqua}; w = 0.24;
plot(ax, [0.4 3.6], [0 0], '-', 'Color', pal.muted, 'LineWidth', 0.5);
for i = 1:3
    for j = 1:3
        xq = i + (j - 2) * (w + 0.03); v = V(i, j);
        patch('Parent', ax, 'XData', xq + w / 2 * [-1 1 1 -1], 'YData', [0 0 v v], 'FaceColor', cb{j}, 'EdgeColor', 'none');
        va = 'bottom'; yo = 0.25; if v < 0, va = 'top'; yo = -0.25; end
        xt = xq; ha = 'center';                             % a longer bar of the same sign to the right: label flush right
        if j < 3 && sign(V(i, j + 1)) == sign(v) && abs(V(i, j + 1)) > abs(v), xt = xq + w / 2; ha = 'right'; end
        text(xt, v + yo, strrep(sprintf('%.1f', v), '-', H.minusSign()), 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink, 'HorizontalAlignment', ha, 'VerticalAlignment', va);
    end
end
set(ax, 'XLim', [0.4 3.6], 'YLim', [-13 8], 'XTick', 1:3, 'XTickLabel', {'503', '341', '340'}, 'YTick', -12:4:8); grid(ax, 'on'); set(ax, 'XGrid', 'off');
H.finishAxes(ax, 'Well', 'Deviation from mixing (meq/L)', false); H.panelLabel(ax, 'a', 1.5);
H.drawLegend(fig, [4.3 1.85 1.9 1.2], {H.legendItem('patch', 'Sodium', cb{1}, '-', 1), H.legendItem('patch', 'Calcium', cb{2}, '-', 1), H.legendItem('patch', 'Magnesium', cb{3}, '-', 1)}, 3, 1.9);
H.say(lg, '%s: (a) wells %s: seawater fraction %s; deviations Na %s, Ca %s, Mg %s meq/L; sodium deviation over the seawater sodium of the sample %s\n', nm, mat2str(C.well(:)'), mat2str(C.f(:)', 3), ...
    mat2str(C.dNa(:)', 4), mat2str(C.dCa(:)', 4), mat2str(C.dMg(:)', 4), mat2str(C.relNa(:)', 3));
% (b) pumping alone
ax = H.newAxes(fig, [9.0, 1.5, 6.6, 5.3]); cec = F.cecs(:)'; lo = Inf; hi = -Inf; xl = [15 1700];
plot(ax, xl, [0 0], '-', 'Color', pal.muted, 'LineWidth', 0.5);
for i = 1:numel(F.pumpProf), plot(ax, cec, F.pumpProf(i).rel(:)', ':', 'Color', pal.muted, 'LineWidth', 1.3); end
for i = 1:numel(F.pump)
    r = F.pump(i).rel(:)'; lo = min(lo, min(r)); hi = max(hi, max(r));
    if F.pump(i).stopped, plot(ax, cec, r, '--', 'Color', pal.orange, 'LineWidth', 1.2); else, plot(ax, cec, r, '-', 'Color', pal.blue, 'LineWidth', 1.2); end
end
rr = C.relNa(:)'; wl = C.well(:)'; rr(wl == 340) = F.relObs;
for i = 1:numel(wl)
    plot(ax, xl, rr(i) * [1 1], '-', 'Color', pal.ink, 'LineWidth', 1.4);
    text(1600, rr(i) + 0.045, sprintf('Well %d', wl(i)), 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink, 'HorizontalAlignment', 'right');
end
set(ax, 'XScale', 'log', 'XLim', xl, 'YLim', [-1.05 0.35], 'XTick', cec, 'XTickLabel', arrayfun(@(v) sprintf('%g', v), cec, 'UniformOutput', false), 'YTick', -1:0.2:0.2);
grid(ax, 'on'); set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
H.finishAxes(ax, {'Exchange capacity', '(meq per litre of pore water)'}, {'Sodium deviation over', ['seawater sodium (' en ')']}, false); H.panelLabel(ax, 'b', 1.7);
H.drawLegend(fig, [8.4 7.0 7.2 1.6], {H.legendItem('line', 'Observed in the wells', pal.ink, '-', 1.4), H.legendItem('line', 'Calibrated sections, pumping constant', pal.blue, '-', 1.2), ...
    H.legendItem('line', 'Calibrated sections, pumping stopped in 1990', pal.orange, '--', 1.2), H.legendItem('line', 'Thin layer of the 1999 profile, pumping constant', pal.muted, ':', 1.3)}, 4, 7.2);
H.say(lg, '%s: (b) %d cases in the calibrated sections: deviation %.4f to %.4f; %d cases in the thin layer: %.3f to %.3f; observed %+.4f\n', nm, numel(F.pump), lo, hi, numel(F.pumpProf), ...
    min(arrayfun(@(q) min(q.rel), F.pumpProf)), max(arrayfun(@(q) max(q.rel), F.pumpProf)), F.relObs);
H.saveFigure(fig, out, nm, lg);
end

% ------------------------------------------------------------------------ 16 the profile of 1999 until 2035
function fig2035(F, R, out, nm, lg, H)
% (a)-(f) mean chloride of every column of the gravel layer, year by year from 1965 to 2035, for the three
% histories (pumping kept; pumping stopped in 1999; the salt of the map of 1999 taken as a relic under the natural
% flow) and the two through-flows, with the columns of 500 and 200 mg/L; scale of 5.0 m per pixel.
% (g)-(i) chloride at wells 345, 388 and 505: the band spans the four runs (two readings of the scale of the map,
% two through-flows), the lines are the two runs at 5.0 m per pixel, the bar at 1999 is the class of the well on the map.
J = jsondecode(fileread(fullfile(R.here, 'res_fk', 'profile2035.json')));
pal = H.palette(); en = H.endash(); Pr = F.profile; cs = J.cases; yrs = J.years(:)'; i99 = find(yrs == 1999); bg = [0.955 0.95 0.935];
[ed, cc, el] = chlorideClasses(pal, H); hc = {pal.orange, pal.blue, pal.aqua};
hn = {'Pumping kept', 'Pumping stopped in 1999', 'Salt of 1999 as a relic'}; tm = char([195 151]);
qn = {['Through-flow ' tm '1'], ['Through-flow ' tm '0.2']};
sel = [find([cs.scale] == 5 & [cs.q] == 1), find([cs.scale] == 5 & [cs.q] == 0.2)];
x0 = 1.95; w = 4.0; g = 0.2; hh = 3.25; yr = [10.55 7.05]; Yl = [1964.5 2035.5];
fig = H.newFigure(16, 15.0); lab = 'abcdefghi'; hk = 'PSR';
for r = 1:2
    c = cs(sel(r)); xc = c.xc(:)'; xe = H.cellEdges(xc); L = xe(end);
    for h = 1:3
        ax = H.newAxes(fig, [x0 + (w + g) * (h - 1), yr(r), w, hh]);
        switch h
            case 1, V = c.colP; Y = yrs;
            case 2, V = [c.colP(1:i99 - 1, :); c.colS]; Y = yrs;
            case 3, V = c.colR; Y = yrs(i99:end);
        end
        if h == 3
            hatch(ax, [0 L], [Yl(1) 1998.5], L / w, diff(Yl) / hh, bg, pal.refGray);
            text(L / 2, 1981.5, {'Starts from', 'the map of 1999'}, 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'BackgroundColor', bg, 'Margin', 2);
        end
        H.drawCells(ax, xe, [Y - 0.5, Y(end) + 0.5], classOf(V, ed), cc);
        casedContour(ax, xc, Y, V, 500, '-'); casedContour(ax, xc, Y, V, 200, '--');
        plot(ax, [0 L], [1999 1999], '-', 'Color', 'w', 'LineWidth', 1.8); plot(ax, [0 L], [1999 1999], ':', 'Color', pal.ink, 'LineWidth', 1.0);
        set(ax, 'YDir', 'normal', 'XLim', [0 L], 'YLim', Yl, 'XTick', 0:1:6, 'YTick', 1970:10:2030);
        set(ax, 'XTickLabel', H.ifelse(r == 2, {'0', '1', '2', '3', '4', '5', '6'}, {}), 'YTickLabel', H.ifelse(h == 1, {'', '1980', '', '2000', '', '2020', ''}, {}));
        H.finishAxes(ax, H.ifelse(r == 2 && h == 2, 'Distance from the coast (km)', ''), H.ifelse(h == 1, 'Year', ''), true);
        for k = 1:5
            plot(ax, Pr.wx(k) * [1 1], Yl, '-', 'Color', [1 1 1], 'LineWidth', 0.3);
            plot(ax, Pr.wx(k) * [1 1], Yl + [0.08 -0.08] * diff(Yl) / hh, ':', 'Color', pal.ink2, 'LineWidth', 0.6);
        end
        if r == 1
            for k = 1:5
                plot(ax, Pr.wx(k), Yl(2) + 0.12 * diff(Yl) / hh, 'v', 'MarkerSize', 4.5, 'MarkerFaceColor', pal.ink, 'MarkerEdgeColor', 'none', 'Clipping', 'off');
                text(Pr.wx(k), Yl(2) + 0.2 * diff(Yl) / hh, sprintf('%d', Pr.wname(k)), 'Parent', ax, 'FontSize', 8, 'Color', pal.ink2, ...
                     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
            end
            colTitle(ax, hn{h}, hc{h}, 0.62, H);
        end
        if h == 1
            text('Parent', ax, 'Units', 'normalized', 'Position', [-1.6 / w, 0.5, 0], 'String', qn{r}, 'Rotation', 90, 'FontSize', H.fs(8), 'FontWeight', 'bold', ...
                 'Color', pal.ink, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Clipping', 'off');
        end
        insideLabel(ax, lab(3 * (r - 1) + h), 'right', H);
        fr = c.(['fr' hk(h)]); Yf = H.ifelse(h == 3, yrs(i99:end), yrs);
        if h == 2, fr = [c.frP(:, 1:i99 - 1), c.frS]; end
        H.say(lg, '%s: (%s) %s, %s: 500 mg/L reaches %.2f km in 1999 and %.2f km in 2035; 200 mg/L %.2f and %.2f km\n', nm, lab(3 * (r - 1) + h), ...
              hn{h}, qn{r}, fr(1, Yf == 1999), fr(1, end), fr(2, Yf == 1999), fr(2, end));
    end
end
vClassBar(fig, [14.6, yr(2), 0.3, yr(1) + hh - yr(2)], cc, el, {'Chloride', '(mg/L)'}, [find(ed == 200) - 1, find(ed == 500) - 1], H);
% (g)-(i) chloride at three wells
lw = [2 3 4]; lim = Pr.limx(:)'; low = [500 400 300 200 NaN]; hi = [Inf 500 400 300 200]; yb = [10 3e4];
for j = 1:3
    k = lw(j); ax = H.newAxes(fig, [x0 + (w + g) * (j - 1), 1.0, w, 3.0]);
    plot(ax, [1999 1999], yb, '-', 'Color', pal.grid, 'LineWidth', 0.8);
    for h = 1:3
        switch h
            case 1, M = [cs.clP]; M = M(:, k:5:end); Y = yrs;
            case 2, M = [cs.clS]; M = M(:, k:5:end); Y = yrs(i99:end);
            case 3, M = [cs.clR]; M = M(:, k:5:end); Y = yrs(i99:end);
        end
        patch('Parent', ax, 'XData', [Y, fliplr(Y)], 'YData', [min(M, [], 2)', fliplr(max(M, [], 2)')], 'FaceColor', tint(hc{h}, 0.2), ...
              'EdgeColor', tint(hc{h}, 0.55), 'LineWidth', 0.4);
    end
    ic = 1 + sum(Pr.wx(k) >= lim); b = [low(ic) min(hi(ic), yb(2))]; if isnan(b(1)), b(1) = yb(1); end
    patch('Parent', ax, 'XData', 1999 + 0.7 * [-1 1 1 -1], 'YData', b([1 1 2 2]), 'FaceColor', pal.ink2, 'EdgeColor', 'w', 'LineWidth', 0.6);
    st = {'-', '--'};
    for r = 1:2
        c = cs(sel(r));
        plot(ax, yrs, c.clP(:, k), 'LineStyle', st{r}, 'Color', hc{1}, 'LineWidth', 1.4);
        plot(ax, yrs(i99:end), c.clS(:, k), 'LineStyle', st{r}, 'Color', hc{2}, 'LineWidth', 1.4);
        plot(ax, yrs(i99:end), c.clR(:, k), 'LineStyle', st{r}, 'Color', hc{3}, 'LineWidth', 1.4);
        H.say(lg, '%s: (%s) well %s, %s: 1999 %.0f mg/L; 2035 pumping kept %.0f, stopped %.0f, relic %.0f (relic in 1999 %.0f)\n', nm, lab(6 + j), ...
              J.wells{k}, qn{r}, c.clP(i99, k), c.clP(end, k), c.clS(end, k), c.clR(end, k), c.clR(1, k));
    end
    set(ax, 'YScale', 'log', 'XLim', Yl, 'YLim', yb, 'XTick', 1970:10:2030, 'YTick', [10 100 1000 10000], ...
        'XTickLabel', {'', '1980', '', '2000', '', '2020', ''});
    grid(ax, 'on'); set(ax, 'XGrid', 'off', 'YMinorGrid', 'off', 'XMinorTick', 'off', 'YMinorTick', 'on');
    if j > 1, set(ax, 'YTickLabel', {}); end
    H.finishAxes(ax, H.ifelse(j == 2, 'Year', ''), H.ifelse(j == 1, 'Chloride (mg/L)', ''), false);
    insideLabel(ax, lab(6 + j), 'left', H);
    text('Parent', ax, 'Units', 'normalized', 'Position', [0, 1 + 0.12 / 3.0, 0], 'String', sprintf('Well %s, at %.2f km', J.wells{k}, Pr.wx(k)), 'FontSize', H.fs(8), ...
         'Color', pal.ink, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
end
items = {struct('kind', 'line', 'label', hn{1}, 'color', hc{1}, 'style', '-'), struct('kind', 'line', 'label', hn{2}, 'color', hc{2}, 'style', '-'), ...
         struct('kind', 'line', 'label', hn{3}, 'color', hc{3}, 'style', '-'), struct('kind', 'line', 'label', qn{1}, 'color', pal.ink, 'style', '-'), ...
         struct('kind', 'line', 'label', qn{2}, 'color', pal.ink, 'style', '--'), struct('kind', 'band', 'label', 'Range of the four runs', 'color', pal.muted, 'style', '-'), ...
         struct('kind', 'cased', 'label', 'Column mean of 500 mg/L', 'color', pal.ink, 'style', '-'), struct('kind', 'cased', 'label', 'Column mean of 200 mg/L', 'color', pal.ink, 'style', '--'), ...
         struct('kind', 'bar', 'label', 'Class on the map of 1999', 'color', pal.ink2, 'style', '-')};
legend2(fig, [x0, 4.75, 13.8, 1.05], items, 3, [4.6 4.5 4.7], H, cc(6, :));
H.saveFigure(fig, out, nm, lg);
end

function [ed, cc, el] = chlorideClasses(pal, H)
% Classes of chloride (mg/L) for the profile: the limits of the map of 1999 (200 to 500) inside a logarithmic ladder.
ed = [0 50 100 200 300 400 500 1000 2000 5000 10000];
cc = H.sequential(pal, numel(ed)); el = arrayfun(@(v) sprintf('%d', v), ed(2:end), 'UniformOutput', false);
end

function k = classOf(V, ed)
k = 1 + sum(V >= reshape(ed(2:end), 1, 1, []), 3); k(isnan(V)) = NaN;
end

function t = tint(c, a)
% Colour c laid at opacity a over white.
t = 1 - a * (1 - c);
end

function casedContour(ax, x, y, V, lev, style)
% Line of one level, black over a white casing, legible on pale and on dark cells.
if ~(any(V(:) >= lev) && any(V(:) < lev)), return; end
C = contourc(x, y, V, [lev lev]); P = zeros(2, 0); k = 1;
while k < size(C, 2)
    n = C(2, k); P = [P, C(:, k + 1:k + n), [NaN; NaN]]; k = k + n + 1; %#ok<AGROW>
end
plot(ax, P(1, :), P(2, :), '-', 'Color', 'w', 'LineWidth', 2.2);
plot(ax, P(1, :), P(2, :), style, 'Color', [0.05 0.05 0.05], 'LineWidth', 1.0);
end

function hatch(ax, xl, yl, sx, sy, bg, col)
% Rectangle xl by yl in the colour bg, hatched at 45 degrees on the page; sx and sy are data units per design unit.
patch('Parent', ax, 'XData', xl([1 2 2 1]), 'YData', yl([1 1 2 2]), 'FaceColor', bg, 'EdgeColor', 'none');
X0 = xl(1) / sx; X1 = xl(2) / sx; Yh = diff(yl) / sy; P = zeros(2, 0);
for c = X0 - Yh:0.16:X1
    a = max(0, X0 - c); b = min(Yh, X1 - c);
    if b > a, P = [P, [(c + [a b]) * sx, NaN; yl(1) + [a b] * sy, NaN]]; end %#ok<AGROW>
end
plot(ax, P(1, :), P(2, :), '-', 'Color', col, 'LineWidth', 0.4);
end

function colTitle(ax, s, col, up, H)
% Title of a column of panels, with a short line in the colour of its history; up is the height above the axes
% in design units.
pos = get(ax, 'Position') / H.scl(); xl = get(ax, 'XLim'); yl = get(ax, 'YLim'); pal = H.palette();
y = yl(2) + up * diff(yl) / pos(4); dx = diff(xl) / pos(3);
if strcmp(get(ax, 'YDir'), 'reverse'), y = yl(1) - up * diff(yl) / pos(4); end
plot(ax, xl(1) + [0 0.45] * dx, [y y], '-', 'Color', col, 'LineWidth', 2.6, 'Clipping', 'off');
text(xl(1) + 0.6 * dx, y, s, 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink, ...
     'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Clipping', 'off');
end

function insideLabel(ax, s, side, H)
% Panel label "(a)" inside an upper corner of the axes, on a white ground.
x = H.ifelse(strcmp(side, 'right'), 0.975, 0.025); pal = H.palette();
text('Parent', ax, 'Units', 'normalized', 'Position', [x, 0.965, 0], 'String', ['(' s ')'], 'FontSize', 11, 'FontWeight', 'bold', 'Color', pal.ink, ...
     'HorizontalAlignment', side, 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 1.5);
end

function vClassBar(fig, pos, cmap, labels, ttlStr, marks, H)
% Vertical colour key with equal boxes; the labels stand at the edges between boxes; the edges in marks carry
% the levels of the lines drawn on the panels (solid, then dashed).
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * H.scl()); hold(ax, 'on'); n = size(cmap, 1);
for k = 1:n
    patch('Parent', ax, 'XData', [0 1 1 0], 'YData', [k - 1, k - 1, k, k], 'FaceColor', cmap(k, :), 'EdgeColor', 'none');
end
plot(ax, [0 1 1 0 0], [0 0 n n 0], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.4);
for k = 1:numel(labels)
    plot(ax, [1 1.25], [k k], '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.5, 'Clipping', 'off');
    text(1.45, k, labels{k}, 'Parent', ax, 'FontName', H.fontName(), 'FontSize', H.fs(8), 'VerticalAlignment', 'middle', 'Clipping', 'off');
end
st = {'-', '--'};
for j = 1:numel(marks)
    plot(ax, [-0.35 1], marks(end + 1 - j) * [1 1], '-', 'Color', 'w', 'LineWidth', 2.2, 'Clipping', 'off');
    plot(ax, [-0.35 1], marks(end + 1 - j) * [1 1], st{j}, 'Color', [0.05 0.05 0.05], 'LineWidth', 1.0, 'Clipping', 'off');
end
text(-0.2, n + 0.25, ttlStr, 'Parent', ax, 'FontName', H.fontName(), 'FontSize', H.fs(8), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
set(ax, 'XLim', [0 1], 'YLim', [0 n], 'Visible', 'off');
end

function legend2(fig, pos, items, nRows, colWidths, H, field)
% Legend without a frame, filled column by column; symbols: line, cased line (drawn on a cell of colour field), band, bar.
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * H.scl()); hold(ax, 'on');
x0s = [0, cumsum(colWidths)]; rowH = pos(4) / nRows;
for k = 1:numel(items)
    it = items{k}; x0 = x0s(floor((k - 1) / nRows) + 1); y0 = pos(4) - (mod(k - 1, nRows) + 0.5) * rowH;
    switch it.kind
        case 'line', lw = 1.4; if isfield(it, 'width'), lw = it.width; end
            plot(ax, x0 + [0.05 0.75], [y0 y0], it.style, 'Color', it.color, 'LineWidth', lw);
        case 'marker', plot(ax, x0 + 0.4, y0, 'LineStyle', 'none', 'Marker', it.style, 'MarkerSize', it.width, 'MarkerFaceColor', it.color, ...
                            'MarkerEdgeColor', it.edge, 'LineWidth', 0.6);
        case 'cased'
            patch('Parent', ax, 'XData', x0 + [0.05 0.75 0.75 0.05], 'YData', y0 + 0.13 * [-1 -1 1 1], 'FaceColor', field, 'EdgeColor', 'none');
            plot(ax, x0 + [0.05 0.75], [y0 y0], '-', 'Color', 'w', 'LineWidth', 2.2);
            plot(ax, x0 + [0.05 0.75], [y0 y0], it.style, 'Color', it.color, 'LineWidth', 1.0);
        case 'band', patch('Parent', ax, 'XData', x0 + [0.05 0.75 0.75 0.05], 'YData', y0 + 0.1 * [-1 -1 1 1], 'FaceColor', tint(it.color, 0.25), ...
                           'EdgeColor', tint(it.color, 0.6), 'LineWidth', 0.4);
        case 'bar', patch('Parent', ax, 'XData', x0 + 0.4 + 0.07 * [-1 1 1 -1], 'YData', y0 + 0.13 * [-1 -1 1 1], 'FaceColor', it.color, 'EdgeColor', 'none');
    end
    text(x0 + 0.9, y0, it.label, 'Parent', ax, 'FontName', H.fontName(), 'FontSize', H.fs(8), 'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'middle', 'Clipping', 'off');
end
set(ax, 'XLim', [0 pos(3)], 'YLim', [0 pos(4)], 'Visible', 'off');
end

function anim2035(F, R, out, lg, H)
% Animations of the gravel layer of the profile from 1965 to 2035, one frame a year, for the two through-flows
% (figs/rg_anim_fk_2035_q100.gif and figs/rg_anim_fk_2035_q20.gif): the three histories one above the other in
% the classes of figure 6, with the levels of 500 and 200 mg/L and the screens of the wells, and the chloride at
% well 345 drawn up to the year of the frame.
Z = load(fullfile(R.out, 'rg_profile2035.mat')); pal = H.palette(); Pr = F.profile; bg = [0.955 0.95 0.935];
[ed, cc, el] = chlorideClasses(pal, H); hc = {pal.orange, pal.blue, pal.aqua}; tm = char([195 151]);
yrs = Z.years(:)'; i99 = find(yrs == 1999); tags = {'s50_q100', 's50_q20'}; qv = [1 0.2];
hn = {'Pumping kept (line of wells at 345)', 'Pumping stopped in 1999', 'Salt of the map of 1999 as a relic, natural flow'};
for t = 1:2
    K = Z.keep.(tags{t}); c = Z.cases([Z.cases.scale] == 5 & [Z.cases.q] == qv(t)); dx = 100; dz = 2; z0 = min(K.zs) - dz / 2;
    ix = round((K.xs - dx / 2) / dx) + 1; iz = round((K.zs - z0 - dz / 2) / dz) + 1; nx = max(ix); nz = max(iz);
    lin = sub2ind([nz nx], iz, ix); xg = ((1:nx) - 0.5) * dx / 1000; zg = z0 + ((1:nz) - 0.5) * dz; zl = [z0, z0 + nz * dz];
    xs = H.cellEdges(xg); ttlq = sprintf('Through-flow %s%g of the calibrated one, map read at 5.0 m per pixel', tm, qv(t));
    gif = fullfile(out, sprintf('rg_anim_fk_2035_%s.gif', tags{t}(5:end))); tmp = [tempname() '.png'];
    W = [c.clP(:, 2), [c.clP(1:i99 - 1, 2); c.clS(:, 2)], [NaN(i99 - 1, 1); c.clR(:, 2)]];
    for y = 1:numel(yrs)
        fig = H.newFigure(14, 11.0);
        for h = 1:3
            switch h
                case 1, v = K.yearP(:, y);
                case 2, if y < i99, v = K.yearP(:, y); else, v = K.yearS(:, y - i99 + 1); end
                case 3, if y < i99, v = []; else, v = K.yearR(:, y - i99 + 1); end
            end
            ax = H.newAxes(fig, [1.5, 7.2 - 2.7 * (h - 1), 8.5, 2.0]);
            patch('Parent', ax, 'XData', [0 xs(end) xs(end) 0], 'YData', zl([1 1 2 2]), 'FaceColor', bg, 'EdgeColor', 'none');
            if isempty(v)
                hatch(ax, [0 xs(end)], zl, xs(end) / 8.5, diff(zl) / 2.0, bg, pal.refGray);
                text(xs(end) / 2, mean(zl), 'Starts from the map of 1999', 'Parent', ax, 'FontSize', H.fs(8), 'Color', pal.ink2, ...
                     'HorizontalAlignment', 'center', 'BackgroundColor', bg, 'Margin', 2);
            else
                V = NaN(nz, nx); V(lin) = v; H.drawCells(ax, xs, H.cellEdges(zg), classOf(V, ed), cc);
                casedContour(ax, xg, zg, V, 500, '-'); casedContour(ax, xg, zg, V, 200, '--');
            end
            stairs(ax, K.xe(:) / 1000, [K.top(:); K.top(end)], '-', 'Color', pal.ink2, 'LineWidth', 0.6);
            stairs(ax, K.xe(:) / 1000, [K.bot(:); K.bot(end)], '-', 'Color', pal.ink2, 'LineWidth', 0.6);
            for k = 1:5
                plot(ax, Pr.wx(k) * [1 1], [Pr.wtop(k) Pr.wbase(k)], '-', 'Color', 'w', 'LineWidth', 3.4);
                plot(ax, Pr.wx(k) * [1 1], [Pr.wtop(k) Pr.wbase(k)], '-', 'Color', pal.ink, 'LineWidth', 1.8);
            end
            set(ax, 'YDir', 'reverse', 'XLim', [0 xs(end)], 'YLim', zl, 'XTick', 0:1:6, 'YTick', 25:25:125);
            if h < 3, set(ax, 'XTickLabel', {}); end
            H.finishAxes(ax, H.ifelse(h == 3, 'Distance from the coast (km)', ''), 'Depth (m)', true);
            colTitle(ax, hn{h}, hc{h}, H.ifelse(h == 1, 0.5, 0.22), H);
            if h == 1
                for k = 1:5, text(Pr.wx(k), zl(1) - 0.04 * diff(zl), sprintf('%d', Pr.wname(k)), 'Parent', ax, 'FontSize', 8, 'Color', pal.ink2, ...
                                  'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off'); end
            end
        end
        vClassBar(fig, [10.75, 4.5, 0.28, 4.7], cc, el, {'Chloride', '(mg/L)'}, [find(ed == 200) - 1, find(ed == 500) - 1], H);
        ax = H.newAxes(fig, [11.3, 1.5, 2.5, 2.0]);
        for h = 1:3
            plot(ax, yrs, W(:, h), '-', 'Color', tint(hc{h}, 0.3), 'LineWidth', 1.0);
            plot(ax, yrs(1:y), W(1:y, h), '-', 'Color', hc{h}, 'LineWidth', 1.5);
            if ~isnan(W(y, h)), plot(ax, yrs(y), W(y, h), 'o', 'MarkerSize', 4, 'MarkerFaceColor', hc{h}, 'MarkerEdgeColor', 'w'); end
        end
        plot(ax, yrs(y) * [1 1], [10 3e4], '-', 'Color', pal.muted, 'LineWidth', 0.5);
        set(ax, 'YScale', 'log', 'XLim', [1964.5 2035.5], 'YLim', [10 3e4], 'XTick', [1970 2000 2030], 'YTick', [10 100 1000 10000]);
        H.finishAxes(ax, '', '', false); set(ax, 'FontSize', 8);
        text('Parent', ax, 'Units', 'normalized', 'Position', [0, 1.06, 0], 'String', 'Well 345 (mg/L)', 'FontSize', H.fs(8), 'FontWeight', 'bold', ...
             'VerticalAlignment', 'bottom', 'Clipping', 'off');
        ov = axes('Parent', fig, 'Units', 'normalized', 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
        text(0.985, 0.62, sprintf('%d', yrs(y)), 'Parent', ov, 'FontSize', 26, 'FontWeight', 'bold', 'Color', pal.ink, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
        text(0.025, 0.975, 'Chloride in the gravel layer along the profile of 1999', 'Parent', ov, 'FontSize', 12, 'FontWeight', 'bold', 'Color', pal.ink, ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
        text(0.025, 0.93, ttlq, 'Parent', ov, 'FontSize', 9, 'Color', pal.ink2, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
        print(fig, '-dpng', '-r100', tmp); close(fig); A = imread(tmp);
        dl = 0.22; if yrs(y) == 1999, dl = 1.5; elseif y == numel(yrs), dl = 3.0; end
        if y == 1, imwrite(A, gif, 'gif', 'DelayTime', dl, 'LoopCount', Inf);
        else, imwrite(A, gif, 'gif', 'WriteMode', 'append', 'DelayTime', dl); end
    end
    delete(tmp);
    if exist('OCTAVE_VERSION', 'builtin') ~= 0 && ~ispc           % GNU Octave stores every frame whole; keep only the changes
        system(sprintf('convert "%s" -layers Optimize "%s" 2>/dev/null', gif, gif));
    end
    H.say(lg, 'saved %s (%d frames, %d to %d)\n', gif, numel(yrs), yrs(1), yrs(end));
end
end

function figAquifer(F, R, out, nm, lg, H)
% The aquifer of the chloride study as it is built from the workbook, in Gauss-Krueger coordinates (zone 4).
% (a) the polygon of sheet 3, the wells of sheet 2 (those with a conductivity in its class), the shoreline of the
% GLOBE mask, the rows of the model open to the sea and the places; (b) conductivity of the 0.25 km grid (weights
% of inverse squared distance to the wells with a value); (c) share of the 2000 calibrated members in which the base
% screen of a cell holds more than 250 mg/L of chloride, with the line where half of them do so in the upper screen.
Z = load(fullfile(R.out, 'rg_fk_aquifer.mat')); M = Z.M; S = Z.S; W = Z.W; B = Z.B; pal = H.palette(); en = H.endash();
bg = [0.955 0.95 0.935]; sea = pal.blue; xl = [-4 21.5]; yl = [-1.5 54]; w = 4.3; h = diff(yl) * w / diff(xl); y0 = 4.6;
px = [1.7, 6.55, 11.4]; lab = 'abc';
kE = [50 75 100 125 150 175]; kc = ramp(pal.aqua, numel(kE)); pE = [0 0.05 0.25 0.5 0.75 0.95]; pc = ramp(pal.orange, numel(pE));
tl = {'The workbook', 'Conductivity of the grid', ['Base screen above ' sprintf('%d', S.Cl_lim) ' mg/L']};
ex = H.cellEdges(M.xs); ey = H.cellEdges(M.ys); dx = S.dx; kw = isfinite(W.K);
fig = H.newFigure(16, y0 + h + 0.95);
for p = 1:3
    ax = H.newAxes(fig, [px(p), y0, w, h]);
    patch('Parent', ax, 'XData', B(:, 1), 'YData', B(:, 2), 'FaceColor', bg, 'EdgeColor', 'none');
    G = NaN(M.ny, M.nx);
    switch p
        case 2, G(M.act) = classOf(M.Kidw, kE); H.drawCells(ax, ex, ey, G, kc);
        case 3
            v = M.valid; G(M.act(v)) = classOf(Z.pdp(v), pE); H.drawCells(ax, ex, ey, G, pc);
            Gs = NaN(M.ny, M.nx); Gs(M.act) = Z.psh; casedContour(ax, M.xs, M.ys, Gs, 0.5, '-');
    end
    for k = unique(Z.cst(:, 1))'
        c = Z.cst(Z.cst(:, 1) == k, 2:3); plot(ax, c(:, 1), c(:, 2), '-', 'Color', pal.lightBlue, 'LineWidth', 0.7);
    end
    plot(ax, B([1:end 1], 1), B([1:end 1], 2), '-', 'Color', pal.ink2, 'LineWidth', 0.6);
    if p ~= 2
        j = find(M.sea_row); yr = M.ys(j); xw = M.west(j) - dx / 2;
        for i = 1:4:numel(j), plot(ax, [M.shore(j(i)), xw(i)], yr(i) * [1 1], '-', 'Color', tint(sea, 0.45), 'LineWidth', 0.4); end
        P = zeros(2, 0); for i = 1:numel(j), P = [P, [xw(i) xw(i) NaN; yr(i) - dx / 2, yr(i) + dx / 2, NaN]]; end %#ok<AGROW>
        plot(ax, P(1, :), P(2, :), '-', 'Color', pal.darkBlue, 'LineWidth', 2.6);
        in = B(:, 2) >= S.yCut; xc = [min(B(in, 1)), max(B(in, 1))];
        plot(ax, xc, S.yCut * [1 1], '--', 'Color', pal.ink, 'LineWidth', 0.7);
    end
    switch p
        case 1
            plot(ax, W.x(~kw), W.y(~kw), 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 2.2, 'MarkerFaceColor', pal.ink2, 'MarkerEdgeColor', 'none');
            k = classOf(W.K(kw), kE); xk = W.x(kw); yk = W.y(kw);
            for i = 1:numel(xk)
                plot(ax, xk(i), yk(i), 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 4.6, 'MarkerFaceColor', kc(k(i), :), 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.5);
            end
            pl = Z.pl; ok = pl.x >= xl(1) & pl.x <= xl(2) & pl.y >= yl(1) & pl.y <= yl(2);
            for i = find(ok(:))'
                if strcmp(pl.name{i}, 'Patok lagoon')
                    text(pl.x(i) - 0.6, pl.y(i), 'Patok', 'Parent', ax, 'FontSize', 8, 'FontAngle', 'italic', 'Color', sea, 'HorizontalAlignment', 'right');
                    continue
                end
                plot(ax, pl.x(i), pl.y(i), 's', 'MarkerSize', 3.6, 'MarkerFaceColor', pal.ink, 'MarkerEdgeColor', 'w', 'LineWidth', 0.4);
                if pl.x(i) > 15                                    % at the south-eastern corner: the name under the mark
                    text(pl.x(i), pl.y(i) - 0.8, pl.name{i}, 'Parent', ax, 'FontSize', 8, 'Color', pal.ink, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
                else
                    text(pl.x(i) + 0.7, pl.y(i), pl.name{i}, 'Parent', ax, 'FontSize', 8, 'Color', pal.ink, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
                end
            end
            text(-2.6, 14, 'Adriatic Sea', 'Parent', ax, 'FontSize', 8, 'FontAngle', 'italic', 'Color', sea, 'Rotation', 90, 'HorizontalAlignment', 'center');
            plot(ax, [19.6 19.6], [47.6 51.6], '-', 'Color', pal.ink, 'LineWidth', 1.0);
            patch('Parent', ax, 'XData', 19.6 + [-0.7 0 0.7], 'YData', [50.6 52.2 50.6], 'FaceColor', pal.ink, 'EdgeColor', 'none');
            text(19.6, 46.9, 'N', 'Parent', ax, 'FontSize', 9, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
            for i = 0:1, patch('Parent', ax, 'XData', -3.2 + 2.5 * i + [0 2.5 2.5 0], 'YData', 0.2 + [0 0 0.45 0.45], 'FaceColor', H.ifelse(i == 0, pal.ink, 'w'), 'EdgeColor', pal.ink, 'LineWidth', 0.5); end
            text(-3.2, 0.85, '0', 'Parent', ax, 'FontSize', 8, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
            text(1.8, 0.85, '5 km', 'Parent', ax, 'FontSize', 8, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        case 2
            plot(ax, W.x(kw), W.y(kw), 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 2.6, 'MarkerFaceColor', pal.ink, 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
        case 3
            Wm = F.wells; ip = arrayfun(@(n) find(Wm.name == n), [345 388 505]);
            plot(ax, Wm.x(ip), Wm.y(ip), '-', 'Color', pal.ink, 'LineWidth', 1.0);
            plot(ax, Wm.x(ip), Wm.y(ip), 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 2.6, 'MarkerFaceColor', pal.ink, 'MarkerEdgeColor', 'w', 'LineWidth', 0.3);
    end
    xt = 4380:10:4400; yt = 4580:10:4630;
    set(ax, 'XLim', xl, 'YLim', yl, 'XTick', xt - S.x0 / 1000, 'YTick', yt - S.y0 / 1000, ...
        'XTickLabel', arrayfun(@(v) sprintf('%d', v), xt, 'UniformOutput', false), ...
        'YTickLabel', H.ifelse(p == 1, arrayfun(@(v) sprintf('%d', v), yt, 'UniformOutput', false), {}));
    H.finishAxes(ax, H.ifelse(p == 2, 'Easting (km)', ''), H.ifelse(p == 1, 'Northing (km)', ''), true);
    insideLabel(ax, lab(p), 'right', H); H.ttl(ax, tl{p});
end
H.classBar(fig, [px(1), 2.75, 6.0, 0.26], kc, {'75', '100', '125', '150', '175'}, 'Conductivity (m/d)', false, true);
H.classBar(fig, [px(3), 2.75, 4.3, 0.26], pc, {'0.05', '0.25', '0.5', '0.75', '0.95'}, 'Share of the 2000 members', false, true);
items = {struct('kind', 'marker', 'label', 'Well with a conductivity', 'color', kc(4, :), 'style', 'o', 'width', 4.6, 'edge', pal.ink), ...
         struct('kind', 'marker', 'label', 'Other well of the workbook', 'color', pal.ink2, 'style', 'o', 'width', 2.2, 'edge', 'none'), ...
         struct('kind', 'line', 'label', 'Shoreline of the GLOBE mask', 'color', pal.lightBlue, 'style', '-', 'width', 0.7), ...
         struct('kind', 'line', 'label', 'Rows of the model open to the sea', 'color', pal.darkBlue, 'style', '-', 'width', 2.6), ...
         struct('kind', 'line', 'label', 'Southern limit of the model', 'color', pal.ink, 'style', '--', 'width', 0.7), ...
         struct('kind', 'line', 'label', 'Profile of 1999', 'color', pal.ink, 'style', '-', 'width', 1.0), ...
         struct('kind', 'cased', 'label', ['Upper screen above ' sprintf('%d', S.Cl_lim) ' mg/L in half of the members'], 'color', pal.ink, 'style', '-'), ...
         struct('kind', 'marker', 'label', 'Place', 'color', pal.ink, 'style', 's', 'width', 3.6, 'edge', 'w')};
legend2(fig, [px(1), 0.2, 14.0, 1.75], items, 4, [5.6 8.4], H, pc(3, :));
H.say(lg, '%s: %d vertices, %d wells (%d with K), %d cells, %d sea rows; base above %d mg/L in half of the members on %.1f km2, upper %.1f km2\n', nm, ...
      S.nVertices, S.nWells, S.nK, S.Nc, S.nSeaRows, S.Cl_lim, S.areaDp50, S.areaSh50);
H.saveFigure(fig, out, nm, lg);
end

function cmap = ramp(c, n)
% n classes of one hue, from a pale tint to a dark shade of c.
a = linspace(0, 1, n)'; lo = tint(c, 0.1); hi = 0.62 * c;
cmap = (1 - a) * lo + a * hi;
end
