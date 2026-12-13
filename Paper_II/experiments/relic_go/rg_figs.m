function rg_figs(which)
%RG_FIGS Figures of Paper II of RELIC-GO from the result files of the experiments (out/rg_*.mat, res_fk/*.json).
%   paper     k   file (figs/)            what it shows
%   Fig. 1    3   rg_fig3_survival        survival cap (Theorem 1)
%   Fig. 2    5   rg_fig5_layer           low-permeability layer (Proposition 3)
%   Fig. 3    7   rg_fig7_robust          flows that change (Theorem 2)
%   Fig. 4    8   rg_fig8_tail            salt held against the flow (Proposition 4)
%   Fig. 5    9   rg_fig9_between         two sections, residual signature (Corollary 2)
%   Fig. 6   11   rg_fig11_fk_site        the site as digitised from the maps
%   Fig. 7   14   rg_fig14_fk_age         ages of a relic and the flow that a clay can feed
%   Fig. 8   15   rg_fig15_fk_boundary    the two readings of the sea boundary, the wedge behind the shore and a later sample
%   RG_FIGS draws them all; RG_FIGS(which) draws those whose numbers k are in which. The figures of the field
%   site (k > 10) are drawn by res_fk/rg_figs_fk.m with the helpers of this file.
%   GNU Octave without a display: xvfb-run -a octave --no-gui --eval "addpath('res_fk'); rg_figs"
%
%   Artwork: 190 mm wide (double column), Arial 10 pt (axis titles 11 pt, panel labels 12 pt bold), lines of at
%   least 0.5 pt, colours of Okabe and Ito doubled by line style or marker. Written to figs/ as PDF (vector,
%   fonts embedded), PNG at 600 dpi (figs/hires) and PNG at 300 dpi for the manuscript. Positions in the figure
%   functions are in design units: the canvas is 16 units wide and one unit is 190/16 mm. Every number drawn
%   is printed to figs/log_figs.txt.
here = rg_setup(); out = fullfile(here, 'figs'); if ~exist(out, 'dir'), mkdir(out); end
if ~exist(fullfile(out, 'hires'), 'dir'), mkdir(fullfile(out, 'hires')); end
figs = {3, 'rg_fig3_survival', @figSurvival; 5, 'rg_fig5_layer', @figLayer; 7, 'rg_fig7_robust', @figRobust; ...
        8, 'rg_fig8_tail', @figTail; 9, 'rg_fig9_between', @figBetween};
num = [figs{:, 1}]; fk = [];
if exist('rg_figs_fk', 'file') == 2, fk = rg_figs_fk(); end
if nargin < 1, which = [num, fk]; end
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    warning('off', 'Octave:print:figure-too-large');
    if any(strcmp(available_graphics_toolkits(), 'qt')), graphics_toolkit('qt'); end
end
lg = fopen(fullfile(out, 'log_figs.txt'), ifelse(nargin < 1, 'w', 'a'));
R.out = fullfile(here, 'out'); R.P = rg_par(); R.here = here;
for k = which(:)'
    try
        i = find(num == k);
        if ~isempty(i)
            figs{i, 3}(R, out, figs{i, 2}, lg);
        elseif any(fk == k)
            rg_figs_fk(k, R, out, lg, helpers());
        else
            say(lg, 'no figure %d in this paper\n', k);
        end
    catch err
        say(lg, 'SKIPPED figure %d: %s (%s line %d)\n', k, err.message, err.stack(1).name, err.stack(1).line);
        close all;
    end
end
fclose(lg);
end

% ---------------------------------------------------------------------------------------------------- figures
function figSurvival(R, out, nm, lg)
% Theorem 1 of Paper II: (a) the cap of the relic part against the age of the relic, its asymptote and the coupled model;
% (b, c) the weight of every cell of a relic emplaced 100 and 300 years before the pumping on the sample of mid-2001.
S = load(fullfile(R.out, 'rg_survival.mat')); pal = palette(); s = boxGrid(S.cfg);
fig = newFigure(16, 15.4);
ax = newAxes(fig, [1.8, 9.9, 13.7, 4.9]); a = S.ages(:)';
plot(ax, a, S.cap(:, 1, 1)', '-.', 'Color', pal.aqua, 'LineWidth', 1.3);
plot(ax, a, S.cap(:, 2, 1)', '-', 'Color', pal.blue, 'LineWidth', 1.6);
plot(ax, a, S.cap(:, 2, 2)', '--', 'Color', pal.blue, 'LineWidth', 1.3);
plot(ax, a, S.asy(:, 2, 1)', ':', 'Color', pal.ink2, 'LineWidth', 1.1);
plot(ax, [0 1000], S.GR * [1 1], '-', 'Color', pal.orange, 'LineWidth', 0.9);
for c = 1:2, plot(ax, S.Tstar(c) * [1 1], [1e-6 S.GR], '-', 'Color', pal.orange, 'LineWidth', 0.8); end
vd = S.vd; am = [vd.amp];
k1 = find(am == 1); plot(ax, [vd(k1).age], [vd(k1).nl], 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', pal.ink, 'MarkerEdgeColor', 'w');
k2 = find(am == 0.1); plot(ax, [vd(k2).age], [vd(k2).nl] / 0.1, 's', 'MarkerSize', 5.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.9);
set(ax, 'YScale', 'log', 'XLim', [0 1000], 'YLim', [1e-5 1.5], 'YTick', 10 .^ (-5:0), 'XTick', 0:100:1000, 'YMinorGrid', 'off'); grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'XMinorGrid', 'off');
text(S.Tstar(1) + 8, 2.2e-5, sprintf('%d years', S.Tstar(1)), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2);
text(S.Tstar(2) - 8, 2.2e-5, sprintf('%d years', S.Tstar(2)), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'right');
finishAxes(ax, 'Age of the relic at the onset of pumping (years)', ['Largest relic part of the sample (' endash() ')'], false); panelLabel(ax, 'a', 1.6);
drawLegend(fig, [1.8 6.75 13.7 1.6], {legendItem('line', 'Cap, sample of mid-2001, relic anywhere', pal.blue, '-', 1.6), ...
    legendItem('line', 'Cap, same sample, relic in the slow zone only', pal.blue, '--', 1.3), legendItem('line', 'Cap, wells before pumping, relic anywhere', pal.aqua, '-.', 1.3), ...
    legendItem('line', 'Asymptote of the cap of the sample (Theorem 1c)', pal.ink2, ':', 1.1), legendItem('line', 'Relic part of the truth and its age bounds', pal.orange, '-', 0.9), ...
    legendItem('marker', 'Coupled model, seawater in the slow zone', pal.ink, 'o', 5, 'w'), legendItem('marker', ['Coupled model, 10% seawater (' char([195 151]) '10)'], 'w', 's', 5, pal.ink)}, 4, [7.0 6.7]);
say(lg, '%s: caps of the sample at 0, 100, 300, 600, 1000 y: anywhere %s, slow zone %s; age bounds %d and %d y\n', nm, mat2str(S.cap([1 101 301 601 1001], 2, 1)', 4), ...
    mat2str(S.cap([1 101 301 601 1001], 2, 2)', 4), S.Tstar(1), S.Tstar(2));
lev = [0 1e-5 1e-4 1e-3 1e-2 1e-1 1]; cmap = [1 1 1; sequential(pal, numel(lev) - 2)];
G = {S.gS100, S.gS300}; tl = {'Relic emplaced 100 years before 1965', 'Relic emplaced 300 years before 1965'};
for k = 1:2
    ax = newAxes(fig, [1.8 + (k - 1) * 7.2, 2.3, 6.5, 3.4]);
    w = G{k} / max(G{k});
    drawField(ax, s, w, lev, cmap); drawBoxes(ax, S.cfg, pal);
    set(ax, 'YDir', 'reverse', 'XLim', [0 S.cfg.L / 1000], 'YLim', [0 S.cfg.D], 'YTick', 0:20:80);
    if k == 2, set(ax, 'YTickLabel', {}); end
    finishAxes(ax, 'Distance from the shore (km)', ifelse(k == 1, 'Depth (m)', ''), true); ttl(ax, tl{k}); panelLabel(ax, char('a' + k), ifelse(k == 1, 1.4, 0.8));
    say(lg, '%s: weights of the sample, panel %s: largest %.3e, share of the weight in the slow zone %.3f\n', nm, char('a' + k), max(G{k}), sum(G{k}(S.low > 0)) / sum(G{k}));
end
classBar(fig, [6.4 0.6 7.6 0.3], cmap, {'10^{-5}', '10^{-4}', '10^{-3}', '10^{-2}', '10^{-1}'}, ['Weight over the largest weight (' endash() ')']);
saveFigure(fig, out, nm, lg);
end

function figLayer(R, out, nm, lg)
% Proposition 3 of Paper II: (a) release of a layer through one face against the series and the half-space bound; (b) relic in
% the water of the gravel above the layer in the section against the closed forms; (c) delta 37Cl of that water.
A = load(fullfile(R.out, 'rg_aquitard.mat')); pal = palette(); y = 365.25;
fig = newFigure(16, 13.2);
ax = newAxes(fig, [1.8, 7.8, 5.9, 4.6]);
tg = logspace(0, log10(A.tJ(end)), 160);                    % even spacing on the logarithmic axis
plot(ax, tg, interp1(A.tJ, A.Js, tg) * 1e6, '-', 'Color', pal.lightBlue, 'LineWidth', 3.2);
plot(ax, tg, interp1(A.tJ, A.J1, tg) * 1e6, '-', 'Color', pal.ink, 'LineWidth', 0.9);
plot(ax, tg, interp1(A.tJ, A.Jb, tg) * 1e6, '--', 'Color', pal.orange, 'LineWidth', 1.4);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [1 3000], 'YLim', [0.03 100], 'XTick', [1 10 100 1000], 'XTickLabel', {'1', '10', '100', '1000'}, 'YTick', [0.1 1 10 100], 'YTickLabel', {'0.1', '1', '10', '100'});
grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'XMinorGrid', 'off');
finishAxes(ax, 'Time with fresh faces (years)', 'Release per face (10^{-6} m/d)', false); panelLabel(ax, 'a', 1.6);
drawLegend(fig, [2.0 8.0 4.6 1.2], {legendItem('line', 'Numerical (cells of 5 cm)', pal.ink, '-', 0.9), legendItem('line', 'Series of the layer', pal.lightBlue, '-', 3.2), legendItem('line', 'Half-space bound', pal.orange, '--', 1.4)}, 3, 4.6);
% (b) section
ax = newAxes(fig, [9.7, 7.8, 5.9, 4.6]);
bL = A.opt.low(4) - A.opt.low(3); De = A.cfg.phi * A.cfg.Dm; Bg = A.opt.low(3); tL = A.tLy * y; af = logspace(log10(20), log10(3000), 240) * y;
Sa = rg_slab(af, bL, De, A.cfg.phi); Sb = rg_slab(max(af - tL, 1e-9), bL, De, A.cfg.phi); Sb.cum(af <= tL) = 0; Sb.cumHalf(af <= tL) = 0;
plot(ax, af / y, (Sa.cumHalf - Sb.cumHalf) / (A.cfg.phi * Bg), '--', 'Color', pal.orange, 'LineWidth', 1.4);
plot(ax, af / y, (Sa.cum - Sb.cum) / (A.cfg.phi * Bg), '-', 'Color', pal.blue, 'LineWidth', 1.5);
plot(ax, af / y, Sa.J * A.Lup / A.Qup, ':', 'Color', pal.ink2, 'LineWidth', 1.1);
plot(ax, A.agesA(2:end), A.capq(2:end), 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', pal.ink, 'MarkerEdgeColor', 'w');
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [20 3000], 'YLim', [1e-5 0.1], 'XTick', [30 100 300 1000 3000], 'XTickLabel', {'30', '100', '300', '1000', '3000'}, 'YTick', [1e-5 1e-4 1e-3 1e-2 1e-1]);
grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'XMinorGrid', 'off');
finishAxes(ax, 'Age of the relic (years)', ['Relic in the gravel water (' endash() ')'], false); panelLabel(ax, 'b', 1.7);
drawLegend(fig, [9.9 7.95 5.2 1.45], {legendItem('marker', 'Section (operator powers)', pal.ink, 'o', 5, 'w'), legendItem('line', 'Plug-flow closed form', pal.blue, '-', 1.5), ...
    legendItem('line', 'Quasi-steady closed form', pal.ink2, ':', 1.1), legendItem('line', 'Half-space bound', pal.orange, '--', 1.4)}, 4, 5.2);
say(lg, '%s: section, ages %s: operator %s, plug flow %s\n', nm, mat2str(A.agesA(2:end)), mat2str(A.capq(2:end)', 3), mat2str(A.closed(2:end)', 3));
% (c) isotopes
ax = newAxes(fig, [1.8, 1.5, 13.8, 4.6]);
plot(ax, [10 3000], [0 0], '-', 'Color', pal.muted, 'LineWidth', 0.5);
plot(ax, [10 3000], A.slab.deltaEarly * [1 1], '--', 'Color', pal.orange, 'LineWidth', 1.2);
tt = logspace(log10(200), log10(3000), 100); plot(ax, tt, 1000 * (-A.ep + A.ep * tt / A.tauSec), ':', 'Color', pal.ink2, 'LineWidth', 1.1);
tg = logspace(1, log10(A.tJ(end)), 160); plot(ax, tg, interp1(A.tJ, A.dJ, tg), '-', 'Color', pal.blue, 'LineWidth', 1.5);
plot(ax, A.agesA(2:end), A.dl(2:end), 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', pal.ink, 'MarkerEdgeColor', 'w');
plot(ax, A.tauSec * [1 1], [-2 7], '-', 'Color', pal.muted, 'LineWidth', 0.5);
text(A.tauSec / 1.04, 2.5, 'Time constant of the layer', 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'right');
set(ax, 'XScale', 'log', 'XLim', [10 3000], 'YLim', [-2 7], 'XTick', [10 30 100 300 1000 3000], 'XTickLabel', {'10', '30', '100', '300', '1000', '3000'}, 'YTick', -2:1:7);
grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'XMinorGrid', 'off');
finishAxes(ax, 'Age of the relic (years)', ['\delta^{37}Cl (' permil() ')'], false); panelLabel(ax, 'c', 1.6);
drawLegend(fig, [2.1 3.9 6.6 2.1], {legendItem('line', 'Layer alone: chloride leaving a face', pal.blue, '-', 1.5), legendItem('marker', 'Section: water of the gravel above the layer', pal.ink, 'o', 5, 'w'), ...
    legendItem('line', ['Early value, 1000 [(1 ' minusSign() ' \epsilon)^{1/2} ' minusSign() ' 1]'], pal.orange, '--', 1.2), legendItem('line', ['Late line, 1000 \epsilon (t/\tau ' minusSign() ' 1)'], pal.ink2, ':', 1.1)}, 4, 6.6);
say(lg, '%s: delta 37Cl, section %s; early value %.3f\n', nm, mat2str(A.dl(2:end)', 3), A.slab.deltaEarly);
saveFigure(fig, out, nm, lg);
end

function figRobust(R, out, nm, lg)
% Theorem 2 and Corollary 1 of Paper II: (a) caps of the relic part of the sample against the age for single flows, for
% random sequences and for every sequence of the family; (b) e-folding times; (c) the flow that the backward
% operator selects in every cell at its eigenvector; (d) the bound for a shore that moves.
S = load(fullfile(R.out, 'rg_robust.mat')); pal = palette(); s = boxGrid(S.cfg); a = S.agesR(:)'; nQ = numel(S.Qs);
idx = round(linspace(13, 3, nQ)); cq = pal.ramp(idx, :);               % slowest flow darkest
fig = newFigure(16, 15.0);
% (a) caps
ax = newAxes(fig, [1.9, 8.1, 7.5, 4.7]);
for q = nQ:-1:1, plot(ax, a, max(S.capQ(:, q), 1e-12), '-', 'Color', cq(q, :), 'LineWidth', 1.0); end
plot(ax, a, max(S.capRmax, 1e-12), '-', 'Color', pal.muted, 'LineWidth', 1.0);
plot(ax, a, S.capBack, '--', 'Color', pal.orange, 'LineWidth', 1.3);
plot(ax, a, S.capFwd, '-.', 'Color', pal.aqua, 'LineWidth', 1.3);
plot(ax, a, S.capSplit, '-', 'Color', pal.ink, 'LineWidth', 1.7);
plot(ax, [0 2000], S.GR * [1 1], '-', 'Color', pal.ink2, 'LineWidth', 0.6);
tb = [S.Tst(1), S.Trob];
for c = 1:2, plot(ax, tb(c) * [1 1], [1e-6 S.GR], '-', 'Color', pal.ink2, 'LineWidth', 0.6); end
text(tb(1) - 14, 2.2e-6, sprintf('%d', tb(1)), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'right');
text(tb(2) + 14, 2.2e-6, sprintf('%d', tb(2)), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2);
text(1980, S.GR * 1.7, 'Relic part of the truth', 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'right');
set(ax, 'YScale', 'log', 'XLim', [0 2000], 'YLim', [1e-6 3], 'XTick', 0:250:2000, 'YTick', 10 .^ (-6:0)); grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'XMinorGrid', 'off');
finishAxes(ax, 'Age of the relic (years)', {'Largest relic part', ['of the sample (' endash() ')']}, false); panelLabel(ax, 'a', 1.7);
drawLegend(fig, [1.9 13.4 13.0 1.25], {legendItem('line', 'Cap of the family (Theorem 2)', pal.ink, '-', 1.7), legendItem('line', 'Backward envelope', pal.orange, '--', 1.3), ...
    legendItem('line', 'Forward envelope', pal.aqua, '-.', 1.3), legendItem('line', sprintf('Single flows, %g to %g m^2/d (dark to light)', S.Qs(1), S.Qs(end)), cq(2, :), '-', 1.0), ...
    legendItem('line', sprintf('Largest of %d random sequences', S.nR), pal.muted, '-', 1.0)}, 3, [5.6 7.3]);
say(lg, '%s: (a) caps at 0, 300, 600, 1000, 2000 y: family %s; backward %s; forward %s; random %s; age bounds %d (slowest flow) and %d y (family)\n', nm, mat2str(S.capSplit([1 301 601 1001 2001])', 4), ...
    mat2str(S.capBack([1 301 601 1001 2001])', 4), mat2str(S.capFwd([1 301 601 1001 2001])', 4), mat2str(S.capRmax([1 301 601 1001 2001])', 4), tb(1), tb(2));
% (b) e-folding times
ax = newAxes(fig, [12.3, 8.1, 3.2, 4.7]); efC = -1 / log(S.thC); efR = -1 / log(S.thR); efLo = -1 / log(S.best); efHi = -1 / log(min(S.thC, S.thR));
lab = cell(1, nQ + 3);
for q = 1:nQ
    yq = nQ + 4 - q; patch('Parent', ax, 'XData', [0 S.ef(q) S.ef(q) 0], 'YData', yq + 0.3 * [-1 -1 1 1], 'FaceColor', cq(q, :), 'EdgeColor', 'none');
    text(S.ef(q) + 8, yq, sprintf('%.0f', S.ef(q)), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink);
    lab{yq} = sprintf('%g m^2/d', S.Qs(q));
end
plot(ax, [efLo efHi], [3 3], '-', 'Color', pal.ink, 'LineWidth', 1.7);
plot(ax, [efLo efLo], 3 + 0.22 * [-1 1], '-', 'Color', pal.ink, 'LineWidth', 1.0); plot(ax, [efHi efHi], 3 + 0.22 * [-1 1], '-', 'Color', pal.ink, 'LineWidth', 1.0);
text(efLo - 8, 3, sprintf('%.0f', efLo), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink, 'HorizontalAlignment', 'right');
text(efHi + 8, 3, sprintf('%.0f', efHi), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink);
patch('Parent', ax, 'XData', [0 efC efC 0], 'YData', 2 + 0.3 * [-1 -1 1 1], 'FaceColor', pal.orange, 'EdgeColor', 'none'); text(efC + 8, 2, sprintf('%.0f', efC), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink);
patch('Parent', ax, 'XData', [0 efR efR 0], 'YData', 1 + 0.3 * [-1 -1 1 1], 'FaceColor', pal.aqua, 'EdgeColor', 'none'); text(efR + 8, 1, sprintf('%.0f', efR), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink);
lab{3} = 'Any sequence'; lab{2} = 'Backward'; lab{1} = 'Forward';
set(ax, 'XLim', [0 440], 'YLim', [0.4 nQ + 3.6], 'XTick', 0:100:400, 'YTick', 1:nQ + 3, 'YTickLabel', lab); grid(ax, 'on'); set(ax, 'YGrid', 'off');
finishAxes(ax, 'E-folding time (years)', '', false); panelLabel(ax, 'b', 2.5);
say(lg, '%s: (b) e-folding times: single flows %s y; any sequence between %.1f and %.1f y; backward envelope %.1f y; forward envelope %.1f y\n', nm, mat2str(S.ef, 4), efLo, efHi, efC, efR);
% (c) selection of the backward operator
ax = newAxes(fig, [1.9, 2.2, 7.5, 3.2]);
drawField(ax, s, S.iaC, 0.5:1:nQ + 0.5, cq); drawBoxes(ax, S.cfg, pal);
set(ax, 'YDir', 'reverse', 'XLim', [0 S.cfg.L / 1000], 'YLim', [0 S.cfg.D], 'YTick', 0:20:80);
finishAxes(ax, 'Distance from the shore (km)', 'Depth (m)', true); ttl(ax, 'Flow that the backward operator selects in each cell'); panelLabel(ax, 'c', 1.6);
ql = cell(1, nQ); for q = 1:nQ, ql{q} = sprintf('%g', S.Qs(q)); end
classBar(fig, [4.6 0.55 4.6 0.28], cq, ql, 'Inflow (m^2/d)', true);
say(lg, '%s: (c) share of the cells per flow %s\n', nm, mat2str(accumarray(S.iaC, 1, [nQ 1])' / numel(S.iaC), 3));
% (d) a shore that moves
ax = newAxes(fig, [11.7, 2.2, 3.9, 3.2]);
patch('Parent', ax, 'XData', [1 100 100 1], 'YData', [1 1 30 30], 'FaceColor', [0.93 0.93 0.93], 'EdgeColor', 'none');
plot(ax, S.shore.w, S.shore.bound, '-', 'Color', pal.blue, 'LineWidth', 1.5);
plot(ax, [S.agest.w], [S.agest.found], 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.9);
text(1.15, 4.5, 'No information', 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [1 100], 'YLim', [1e-4 30], 'XTick', [1 10 100], 'YTick', 10 .^ (-4:1)); grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'XMinorGrid', 'off');
finishAxes(ax, 'Speed of the shore (m/year)', {'Relic part of', ['the sample (' endash() ')']}, false); panelLabel(ax, 'd', 1.7);
drawLegend(fig, [11.0 5.75 4.9 0.85], {legendItem('line', 'Bound (Corollary 1)', pal.blue, '-', 1.5), legendItem('marker', 'Largest part found', 'w', 'o', 5, pal.ink)}, 2, 4.9);
say(lg, '%s: (d) speeds %s m/y: bound %s; largest part found %s\n', nm, mat2str([S.agest.w]), mat2str([S.agest.bound], 4), mat2str([S.agest.found], 3));
saveFigure(fig, out, nm, lg);
end

function figTail(R, out, nm, lg)
% Proposition 4 of Paper II on the natural flow of the test section: (a) return fraction of the slices landward of the cut,
% exact, as the product of the running maxima of the return ratios, in the closed form of layered flow on the
% grid and in its limit for a fine grid; (b) seawater fraction of the slices, weighted by the water that each
% cell passes seaward, for the steady wedge and for the chloride with a draining relic at three ages; (c) the
% sample of the wells, its part that was landward of the cut at the start, and the certified part.
D = load(fullfile(R.out, 'rg_tail.mat')); t = D.tail; pal = palette();
fig = newFigure(16, 7.6);
% (a) return fraction
ax = newAxes(fig, [1.6, 1.4, 3.6, 4.2]); xk = t.xh / 1000; n = numel(xk); zl = 1 / (1 + t.dx / t.dL); yl = [1e-16 1];
xf = linspace(0, 1.6, 200);
plot(ax, xf, max(exp(-1000 * xf / t.dL), yl(1) / 10), '-.', 'Color', pal.muted, 'LineWidth', 1.2);
plot(ax, xk, 10 .^ t.logPin, '--', 'Color', pal.orange, 'LineWidth', 1.5);
plot(ax, xk, t.hbar, '-', 'Color', pal.blue, 'LineWidth', 1.5);
js = 1:2:min(n, 16);
plot(ax, xk(js), zl .^ js, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.9);
set(ax, 'XLim', [0 1.6], 'YScale', 'log', 'YLim', yl, 'XTick', 0:0.4:1.6, 'YTick', 10 .^ (-16:4:0)); grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'YMinorTick', 'off');
finishAxes(ax, 'Distance landward of the cut (km)', ['Return fraction (' endash() ')'], false); panelLabel(ax, 'a', 1.4);
drawLegend(fig, [1.2 5.95 4.6 1.55], {legendItem('line', 'Exact (one solve)', pal.blue, '-', 1.5), legendItem('line', 'Product of the ratios', pal.orange, '--', 1.5), ...
    legendItem('marker', 'Layered flow, on the grid', 'w', 'o', 4.5, pal.ink), legendItem('line', 'Layered flow, fine grid', pal.muted, '-.', 1.2)}, 4, 4.6);
say(lg, '%s: (a) return fraction of the first slices %s; product of the running maxima %s; closed form on the grid %.4f per slice (dispersion length %.2f m, slices of %g m)\n', ...
    nm, mat2str(t.hbar(1:4), 3), mat2str(10 .^ t.logPin(1:4), 3), zl, t.dL, t.dx);
% (b) profiles along the flow
ax = newAxes(fig, [6.9, 1.4, 3.6, 4.2]); xs = t.x / 1000; yl = [1e-8 1]; st = {'-', '--', ':'}; cs = [pal.orange; pal.purple; pal.aqua];
plot(ax, t.x0 / 1000 * [1 1], yl, '--', 'Color', pal.muted, 'LineWidth', 0.7);
k2 = 2:numel(xs);                                             % the first slice passes nothing seaward within the grid
plot(ax, xs(k2), max(t.cbar(k2), yl(1) / 10), '-', 'Color', pal.blue, 'LineWidth', 1.5);
for a = 1:3, plot(ax, xs(k2), max(t.profile(a, k2), yl(1) / 10), st{a}, 'Color', cs(a, :), 'LineWidth', 1.5); end
set(ax, 'XLim', [0 5], 'YScale', 'log', 'YLim', yl, 'XTick', 0:1:5, 'YTick', 10 .^ (-8:2:0)); grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'YMinorTick', 'off');
finishAxes(ax, 'Distance from the sea (km)', {'Seawater fraction', ['of the slice (' endash() ')']}, false); panelLabel(ax, 'b', 1.4);
drawLegend(fig, [6.5 5.95 4.6 1.55], {legendItem('line', 'Steady wedge', pal.blue, '-', 1.5), legendItem('line', sprintf('With a relic, %d years', t.ages(1)), cs(1, :), st{1}, 1.5), ...
    legendItem('line', sprintf('With a relic, %d years', t.ages(2)), cs(2, :), st{2}, 1.5), legendItem('line', sprintf('With a relic, %d years', t.ages(3)), cs(3, :), st{3}, 1.5)}, 4, 4.6);
k0 = t.j0 + (1:8);
say(lg, '%s: (b) cut at %g m; steady wedge landward of it %s; with the relic after %d years %s\n', nm, t.x0, mat2str(t.cbar(k0), 3), t.ages(1), mat2str(t.profile(1, k0), 3));
% (c) certificates for the wells
ax = newAxes(fig, [12.2, 1.4, 3.4, 4.2]); cb = [pal.barGray; pal.lightBlue; pal.blue]; w = 0.24;
for a = 1:3
    c = t.cert(a).wells; v = [c.G, c.inside, max(c.cert6h, 0)];
    for q = 1:3
        x0 = a + (q - 2) * (w + 0.03);
        patch('Parent', ax, 'XData', x0 + w / 2 * [-1 1 1 -1], 'YData', [0 0 v(q) v(q)], 'FaceColor', cb(q, :), 'EdgeColor', pal.ink, 'LineWidth', 0.5);
    end
    if c.cert6h <= 0, text(a + w + 0.03, 0.0015, 'none', 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'left', 'Rotation', 90, 'VerticalAlignment', 'middle'); end
    say(lg, '%s: (c) age %d y: sample %.5f, part from the set %.5f, certified with the return fraction %.5f, by Theorem 3 of Paper II %.5f\n', nm, t.ages(a), c.G, c.inside, c.cert6h, c.cert6);
end
set(ax, 'XLim', [0.4 3.6], 'YLim', [0 0.08], 'XTick', 1:3, 'XTickLabel', arrayfun(@(v) sprintf('%d', v), t.ages(1:3), 'UniformOutput', false), 'YTick', 0:0.02:0.08); grid(ax, 'on'); set(ax, 'XGrid', 'off');
finishAxes(ax, 'Age of the relic (years)', {'Seawater fraction', ['of the sample (' endash() ')']}, false); panelLabel(ax, 'c', 1.4);
drawLegend(fig, [11.5 6.34 4.4 1.16], {legendItem('patch', 'Sample of the wells', cb(1, :), '-', 1, pal.ink), legendItem('patch', 'Part from the set', cb(2, :), '-', 1, pal.ink), ...
    legendItem('patch', 'Certified (Proposition 4)', cb(3, :), '-', 1, pal.ink)}, 3, 4.4);
saveFigure(fig, out, nm, lg);
end

function figBetween(R, out, nm, lg)
% Corollary 2 and Proposition 3(d) of Paper II: (a) the flow limit of the solved form over the true flow, counted from the
% maximum of the rise, for a relic in the layer only and for a section filled with relic, and the release term
% alone for the filled section; (b) isotope signature of the chloride left in a layer and of the
% chloride being released, numerical against the closed forms; (c) the residual relation for five ratios of the
% diffusion coefficients, with the range reported for one argillite.
D = load(fullfile(R.out, 'rg_decide.mat')); pal = palette(); ep = R.P.eps37;
fig = newFigure(16, 7.6);
% (a) two sections
ax = newAxes(fig, [1.6, 1.4, 3.6, 4.2]); r1 = D.two.run(1); r2 = D.two.run(2); yl = [0.05 200];
patch('Parent', ax, 'XData', [1 3000 3000 1], 'YData', [yl(1) yl(1) 1 1], 'FaceColor', [0.93 0.93 0.93], 'EdgeColor', 'none');
onLog = @(r, v, x) exp(interp1(log(r.T), log(v), log(x)));          % even spacing on the logarithmic axis
x1 = logspace(0, log10(r1.T(end)), 160); x2 = logspace(0, log10(r2.T(end)), 160);
plot(ax, x2, onLog(r2, r2.limFace, x2), '-.', 'Color', pal.ink2, 'LineWidth', 1.2);
plot(ax, x1, onLog(r1, r1.lim, x1), '-', 'Color', pal.blue, 'LineWidth', 1.5);
plot(ax, x2, onLog(r2, r2.lim, x2), '--', 'Color', pal.orange, 'LineWidth', 1.5);
set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [1 3000], 'YLim', yl, 'XTick', [1 10 100 1000], 'YTick', 10 .^ (-1:2), 'YTickLabel', {'0.1', '1', '10', '100'}); grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'XMinorGrid', 'off');
text(1.25, 0.075, 'Below the true flow', 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink2);
finishAxes(ax, 'Time since the largest rise (years)', ['Flow limit over true flow (' endash() ')'], false); panelLabel(ax, 'a', 1.4);
drawLegend(fig, [1.2 6.25 4.6 1.25], {legendItem('line', 'Relic in the layer only', pal.blue, '-', 1.5), legendItem('line', 'Section filled with relic', pal.orange, '--', 1.5), ...
    legendItem('line', 'Filled, release term only', pal.ink2, '-.', 1.2)}, 3, 4.6);
say(lg, '%s: (a) flow limit over the true flow, counted from the maximum of the rise: smallest %.4f (layer only, %d y after), %.4f (filled, %d y after); release term alone in the filled run: smallest %.4f, below one from %g to %g y after; plotted range %.3g to %.3g\n', ...
    nm, r1.limMin, r1.limMinT, r2.limMin, r2.limMinT, r2.faceMin, r2.faceBelow, min([r1.lim, r2.lim, r2.limFace]), max([r1.lim, r2.lim, r2.limFace]));
% (b) the signature in time
ax = newAxes(fig, [6.9, 1.4, 3.6, 4.2]); ts = D.res.ts; kk = 0:60;
dRel = zeros(size(ts)); for j = 1:numel(ts), dRel(j) = 1000 * ((1 - ep) * sum(exp(-(2 * kk + 1) .^ 2 * (1 - ep) * ts(j))) / sum(exp(-(2 * kk + 1) .^ 2 * ts(j))) - 1); end
plot(ax, [0 6], [0 0], '-', 'Color', pal.muted, 'LineWidth', 0.5);
tg = linspace(ts(1), 6, 150);
plot(ax, tg, interp1(ts, D.res.dCentreS, tg), '-', 'Color', pal.blue, 'LineWidth', 1.5);
plot(ax, tg, interp1(ts, D.res.dOutS, tg), '-', 'Color', pal.orange, 'LineWidth', 1.5);
late = ts >= 1; js = find(late); js = js(1:round(numel(js) / 9):end);
plot(ax, ts(js), 1000 * ((4 ./ (pi * D.res.CmaxS(js))) .^ ep - 1), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.9);
ja = 1:round(numel(ts) / 11):numel(ts);
plot(ax, ts(ja), dRel(ja), 's', 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.9);
set(ax, 'XLim', [0 6], 'YLim', [-2 13], 'XTick', 0:1:6, 'YTick', -2:2:12); grid(ax, 'on');
finishAxes(ax, ['Time over the time constant (' endash() ')'], ['\delta^{37}Cl (' permil() ')'], false); panelLabel(ax, 'b', 1.4);
drawLegend(fig, [6.5 6.25 4.6 1.25], {legendItem('line', 'Chloride left at the centre', pal.blue, '-', 1.5), legendItem('line', 'Chloride being released', pal.orange, '-', 1.5), ...
    legendItem('marker', 'Closed forms', 'w', 'os', 4.5, pal.ink)}, 3, 4.6);
say(lg, '%s: (b) largest difference between the numerical release and the series: %.2e per mil; between the centre and the residual relation for t >= tau: %.2e per mil\n', nm, ...
    max(abs(dRel - D.res.dOutS)), max(abs(D.res.dCentreS(late) - 1000 * ((4 ./ (pi * D.res.CmaxS(late))) .^ ep - 1))));
% (c) the residual relation and one published profile
ax = newAxes(fig, [12.2, 1.4, 3.4, 4.2]); al = D.pub.alpha; nA = numel(al); ca = pal.ramp(round(linspace(4, 13, nA)), :); x = logspace(-2, log10(4 / pi * exp(-1)), 120);
xo = D.pub.Cmax([1 end]) / D.pub.C0;
patch('Parent', ax, 'XData', xo([1 2 2 1]), 'YData', D.pub.obs([1 1 2 2]), 'FaceColor', [0.98 0.86 0.76], 'EdgeColor', pal.orange, 'LineWidth', 0.9);
for j = 1:nA
    e = 1 - 1 / al(j); plot(ax, x, 1000 * ((4 ./ (pi * x)) .^ e - 1), '-', 'Color', ca(j, :), 'LineWidth', 1.2);
    text(0.0092, 1000 * ((4 / (pi * 0.01)) ^ e - 1), sprintf('%.4f', al(j)), 'Parent', ax, 'FontSize', fs(8), 'Color', pal.ink, 'HorizontalAlignment', 'right');
end
set(ax, 'XScale', 'log', 'XLim', [0.0012 0.6], 'YLim', [0 14], 'XTick', [0.01 0.1], 'XTickLabel', {'0.01', '0.1'}, 'YTick', 0:2:14); grid(ax, 'on'); set(ax, 'YMinorGrid', 'off', 'XMinorGrid', 'off');
finishAxes(ax, {'Remaining share,', ['C_{max}/C_0 (' endash() ')']}, {'\delta^{37}Cl of the', ['remaining chloride (' permil() ')']}, false); panelLabel(ax, 'c', 1.4);
drawLegend(fig, [11.5 6.25 4.4 0.85], {legendItem('line', 'Isotope diffusion ratio', ca(3, :), '-', 1.2), legendItem('patch', 'Tournemire argillite', [0.98 0.86 0.76], '-', 1, pal.orange)}, 2, 4.4);
say(lg, '%s: (c) ratios %s; published range: %.4f to %.4f of C0, %g to %g per mil; ratio that fits %.4f to %.4f\n', nm, mat2str(al), xo(1), xo(2), D.pub.obs(1), D.pub.obs(2), D.pub.alphaObsAll(1), D.pub.alphaObsAll(2));
saveFigure(fig, out, nm, lg);
end

% ---------------------------------------------------------------------------------------------------- helpers
function H = helpers()
% Handles of the drawing helpers, for the figure script of the field site.
H = struct('newFigure', @newFigure, 'newAxes', @newAxes, 'finishAxes', @finishAxes, 'panelLabel', @panelLabel, ...
           'legendItem', @legendItem, 'drawLegend', @drawLegend, 'classBar', @classBar, 'palette', @palette, ...
           'sequential', @sequential, 'saveFigure', @saveFigure, 'say', @say, 'fs', @fs, 'endash', @endash, ...
           'ifelse', @ifelse);
end

function s = boxGrid(cfg)
% Grid description of the rectangular synthetic section for the map helpers.
s.nx = round(cfg.L / cfg.dx); s.nz = round(cfg.D / cfg.dz); s.act = true(s.nz, s.nx);
s.xc = ((1:s.nx) - 0.5) * cfg.dx; s.zc = ((1:s.nz)' - 0.5) * cfg.dz;
end

function drawBoxes(ax, cfg, pal)
% Outline of the slow zone (dashed) and of the screens of the wells (solid).
lw = cfg.low; wb = cfg.well;
plot(ax, [lw(1) lw(2) lw(2) lw(1) lw(1)] / 1000, [lw(3) lw(3) lw(4) lw(4) lw(3)], '--', 'Color', pal.ink, 'LineWidth', 0.8);
plot(ax, [wb(1) wb(2) wb(2) wb(1) wb(1)] / 1000, [wb(3) wb(3) wb(4) wb(4) wb(3)], '-', 'Color', pal.orange, 'LineWidth', 1.3);
end

function classBar(fig, pos, cmap, labels, title, centred, above)
% Colour key with equal boxes. The labels stand under the edges between two boxes, or under the boxes (centred);
% the title stands to the left of the key, or above its left end (above).
if nargin < 6, centred = false; end
if nargin < 7, above = false; end
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * scl()); hold(ax, 'on'); n = size(cmap, 1);
for k = 1:n
    patch('Parent', ax, 'XData', [k - 1, k, k, k - 1], 'YData', [0 0 1 1], 'FaceColor', cmap(k, :), 'EdgeColor', [0.6 0.6 0.6], 'LineWidth', 0.3);
end
for k = 1:numel(labels)
    text(k - 0.5 * centred, -0.3, trueMinus(labels{k}), 'Parent', ax, 'FontName', fontName(), 'FontSize', fs(8), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Clipping', 'off');
end
if above
    text(0, 1.3, title, 'Parent', ax, 'FontName', fontName(), 'FontSize', fs(8), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
else
    text(-0.15, 0.5, title, 'Parent', ax, 'FontName', fontName(), 'FontSize', fs(8), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Clipping', 'off');
end
set(ax, 'XLim', [0 n], 'YLim', [0 1], 'Visible', 'off');
end

function ttl(ax, s)
% Title of a panel, left-aligned above the axes.
pal = palette(); pos = get(ax, 'Position');
text('Parent', ax, 'Units', 'normalized', 'Position', [0.0, 1 + 0.08 * scl() / pos(4), 0], 'String', s, 'FontName', fontName(), 'FontSize', fs(8), 'Color', pal.ink, ...
     'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left', 'Clipping', 'off');
end

function F = toGrid(s, v)
F = NaN(s.nz, s.nx); F(s.act) = v;
end

function drawField(ax, s, v, lev, cmap)
% Field of cell values in classes: class k holds lev(k) <= v < lev(k + 1), the last class is open above; cells
% below lev(1) are white and cells outside the layer take the colour of the ground.
k = binIndex(toGrid(s, v), [lev(1:end - 1), Inf]); n = size(cmap, 1);
k(isnan(k) & s.act) = n + 1; k(~s.act) = n + 2;
drawCells(ax, cellEdges(s.xc / 1000), cellEdges(s.zc), k, [cmap; 1 1 1; 0.955 0.95 0.935]);
end

function drawCells(ax, xe, ye, K, cmap)
% Cells as vector patches, so that the PDF keeps them: cell (i, j) spans xe(j) to xe(j + 1) and ye(i) to ye(i + 1)
% and takes the colour cmap(K(i, j), :); NaN cells are left out. Cells of one class form rectangles (runs along a
% row, joined over rows with the same run) that tile the field without overlapping (overlapping polygons make the
% depth sorting of the PDF printer split them without end); an edge in the colour of the face hides the seams.
xe = xe(:); ye = ye(:); nr = size(K, 1);
for c = unique(K(~isnan(K)))'
    D = diff([zeros(nr, 1), K == c, zeros(nr, 1)], 1, 2);
    [r1, j1] = find(D == 1); [r2, j2] = find(D == -1);
    A = sortrows([r1 j1]); B = sortrows([r2 j2]);
    T = sortrows([A(:, 2), B(:, 2), A(:, 1)]);                   % start, end, row
    nb = [true; any(diff(T(:, 1:2), 1, 1) ~= 0, 2) | diff(T(:, 3)) ~= 1];
    s = T(nb, 1); e = T(nb, 2); r0 = T(nb, 3); r1 = T([nb(2:end); true], 3);  % a group ends where the next one starts
    x0 = xe(s); x1 = xe(e); y0 = ye(r0); y1 = ye(r1 + 1); n = numel(s);
    patch('Parent', ax, 'Faces', reshape(1:4 * n, n, 4), 'Vertices', [x0 y0; x1 y0; x1 y1; x0 y1], ...
          'FaceColor', cmap(c, :), 'EdgeColor', cmap(c, :), 'LineWidth', 0.6);
end
end

function e = cellEdges(c)
% Edges of cells from their centres (uniform or slowly varying spacing).
c = c(:)'; m = 0.5 * (c(1:end - 1) + c(2:end));
e = [2 * c(1) - m(1), m, 2 * c(end) - m(end)];
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end

function pal = palette()
% Categorical colours after Okabe and Ito (blue, vermillion, bluish green, reddish purple, orange, sky blue);
% one sequential blue ramp for magnitudes; neutral inks.
pal.blue = [0 114 178] / 255; pal.orange = [213 94 0] / 255; pal.aqua = [0 158 115] / 255; pal.purple = [204 121 167] / 255;
pal.yellow = [230 159 0] / 255; pal.lightBlue = [86 180 233] / 255; pal.darkBlue = [24 79 149] / 255; pal.red = pal.orange;
pal.ink = [11 11 11] / 255; pal.ink2 = [82 81 78] / 255; pal.muted = [137 135 129] / 255;
pal.refGray = [178 177 170] / 255; pal.barGray = [195 194 183] / 255; pal.grid = [225 224 217] / 255;
pal.ramp = [205 226 251; 183 211 246; 158 197 244; 134 182 239; 109 167 236; 85 152 231; 57 135 229; ...
            42 120 214; 37 106 191; 28 92 171; 24 79 149; 16 66 129; 13 54 107] / 255;
end

function cmap = sequential(pal, n)
cmap = interp1(linspace(0, 1, size(pal.ramp, 1)).', pal.ramp, linspace(0, 1, n).');
end

function v = scl()
% Centimetres per design unit: a canvas of 16 units is 190 mm wide.
v = 19 / 16;
end

function f = fontName()
f = 'Arial';
end

function m = minusSign()
m = char([226 136 146]);                                   % U+2212 in UTF-8
end

function d = endash()
d = char([226 128 147]);                                   % U+2013
end

function p = permil()
p = char([226 128 176]);                                   % U+2030
end

function s = trueMinus(s)
% Hyphens that stand for a minus sign (before a digit or a decimal point) become the minus sign.
s = regexprep(s, '-(?=[\d.])', minusSign());
end

function fig = newFigure(w, h)
w = w * scl(); h = h * scl();
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 w h], ...
             'PaperUnits', 'centimeters', 'PaperSize', [w h], 'PaperPosition', [0 0 w h], ...
             'PaperPositionMode', 'manual', 'InvertHardcopy', 'off', ...
             'DefaultAxesFontName', fontName(), 'DefaultAxesFontSize', fs(9), ...
             'DefaultTextFontName', fontName(), 'DefaultTextFontSize', fs(9), ...
             'DefaultAxesLineWidth', 0.5, 'DefaultLineLineWidth', 1.0, 'DefaultAxesTickDir', 'out', ...
             'DefaultAxesXColor', [0.15 0.15 0.15], 'DefaultAxesYColor', [0.15 0.15 0.15], ...
             'DefaultTextColor', [0.1 0.1 0.1]);
end

function ax = newAxes(fig, pos)
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * scl());
hold(ax, 'on');
end

function finishAxes(ax, xl, yl, isMap)
% Common style of all axes; tick labels are rebuilt with true minus signs and without exponents on the axis.
pal = palette();
set(ax, 'FontName', fontName(), 'FontSize', fs(9), 'TickDir', 'out', 'LineWidth', 0.5, ...
    'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], 'Color', 'w', 'GridColor', pal.grid, ...
    'GridAlpha', 1, 'GridLineStyle', '-', 'TickLength', [0.012 0.012]);
set(ax, 'Box', 'off', 'Layer', ifelse(isMap, 'top', 'bottom'));
if isMap                                                   % frame without ticks on the upper and right sides
    xb = get(ax, 'XLim'); yb = get(ax, 'YLim'); if strcmp(get(ax, 'YDir'), 'reverse'), yb = fliplr(yb); end
    plot(ax, [xb(1) xb(2) xb(2)], [yb(2) yb(2) yb(1)], '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 0.5, 'Clipping', 'off');
end
for a = 'XY'
    if strcmp(get(ax, [a 'TickLabelMode']), 'manual')
        L = get(ax, [a 'TickLabel']); if ischar(L), L = cellstr(L); end
        for k = 1:numel(L), L{k} = trueMinus(L{k}); end
    else
        t = get(ax, [a 'Tick']);
        if strcmp(get(ax, [a 'Scale']), 'log'), L = logLabels(t); else, L = linLabels(t); end
    end
    set(ax, [a 'TickLabel'], L);
end
if ~isempty(xl), xlabel(ax, trueMinus(xl), 'FontName', fontName(), 'FontSize', fs(10), 'Color', [0.1 0.1 0.1]); end
if ~isempty(yl), ylabel(ax, trueMinus(yl), 'FontName', fontName(), 'FontSize', fs(10), 'Color', [0.1 0.1 0.1]); end
end

function L = linLabels(t)
% Labels of a linear axis with the smallest common number of decimals.
d = 0; while d < 6 && any(abs(t * 10 ^ d - round(t * 10 ^ d)) > 1e-6 * max(1, max(abs(t)) * 10 ^ d)), d = d + 1; end
L = cell(1, numel(t));
for k = 1:numel(t)
    v = round(t(k) * 10 ^ d) / 10 ^ d; if v == 0, v = 0; end
    L{k} = trueMinus(sprintf('%.*f', d, v));
end
end

function L = logLabels(t)
% Labels of a logarithmic axis in one notation: plain numbers while all ticks lie between 0.001 and 10000;
% otherwise every decade is written as a power of ten (1 and 10 stay plain).
L = cell(1, numel(t)); e = log10(t); dec = abs(e - round(e)) < 1e-9;
pw = any(t < 0.001 * (1 - 1e-9) | t > 10000 * (1 + 1e-9));
for k = 1:numel(t)
    if pw && dec(k) && round(e(k)) ~= 0 && round(e(k)) ~= 1, L{k} = trueMinus(sprintf('10^{%d}', round(e(k))));
    else, L{k} = trueMinus(sprintf('%g', t(k))); end
end
end

function panelLabel(ax, s, offset)
% Panel label "(a)", bold, above the upper left corner; the offset to the left is in design units.
pos = get(ax, 'Position');
text('Parent', ax, 'Units', 'normalized', 'Position', [-offset * scl() / pos(3), 1 + 0.1 * scl() / pos(4), 0], 'String', ['(' s ')'], ...
     'FontName', fontName(), 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
     'VerticalAlignment', 'bottom', 'Clipping', 'off');
end

function it = legendItem(kind, label, color, style, width, edge)
if nargin < 6, edge = 'none'; end
it = struct('kind', kind, 'label', label, 'color', color, 'style', style, 'width', width);
it.edge = edge;
end

function drawLegend(fig, pos, items, nRows, colWidths)
% Legend without a frame: entries fill the columns from top to bottom; positions and widths in design units.
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * scl());
hold(ax, 'on');
x0s = [0, cumsum(colWidths)];
rowH = pos(4) / nRows;
for k = 1:numel(items)
    it = items{k};
    col = floor((k - 1) / nRows) + 1; row = mod(k - 1, nRows) + 1;
    x0 = x0s(col); y0 = pos(4) - (row - 0.5) * rowH;
    if strcmp(it.kind, 'none'), continue; end
    switch it.kind
        case 'line'
            plot(ax, x0 + [0.05 0.75], [y0 y0], 'Color', it.color, 'LineStyle', it.style, 'LineWidth', it.width);
        case 'marker'                                          % one marker, or two side by side (style 'os')
            xm = x0 + 0.4; if numel(it.style) == 2, xm = x0 + [0.22 0.58]; end
            for j = 1:numel(it.style)
                plot(ax, xm(j), y0, 'LineStyle', 'none', 'Marker', it.style(j), 'MarkerSize', it.width, ...
                     'MarkerFaceColor', it.color, 'MarkerEdgeColor', it.edge, 'LineWidth', 0.9);
            end
        case 'patch'
            patch('Parent', ax, 'XData', x0 + [0.1 0.7 0.7 0.1], 'YData', y0 + 0.12 * [-1 -1 1 1], ...
                  'FaceColor', it.color, 'EdgeColor', it.edge);
    end
    text(x0 + 0.9, y0, it.label, 'Parent', ax, 'FontName', fontName(), 'FontSize', fs(8), ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Clipping', 'off');
end
set(ax, 'XLim', [0 pos(3)], 'YLim', [0 pos(4)], 'Visible', 'off');
end

function saveFigure(fig, out, name, lg)
% Vector PDF with embedded fonts, PNG at 600 dpi (figs/hires) and a copy at 300 dpi for the manuscript.
png = fullfile(out, [name, '.png']); big = fullfile(out, 'hires', [name, '.png']); pdf = fullfile(out, [name, '.pdf']);
print(fig, '-dpng', '-r600', big);
print(fig, '-dpdf', '-painters', pdf);
ok = 1;
if exist('OCTAVE_VERSION', 'builtin') ~= 0 && ~ispc               % ImageMagick; on Windows convert.exe is another program
    system(sprintf('mogrify -units PixelsPerInch -density 600 "%s" 2>/dev/null', big));
    ok = system(sprintf('convert "%s" -filter Lanczos -resize 50%% -units PixelsPerInch -density 300 "%s" 2>/dev/null', big, png));
end
if ok ~= 0, print(fig, '-dpng', '-r300', png); end
say(lg, 'saved %s\n', png);
close(fig);
end

function say(lg, varargin)
fprintf(1, varargin{:});
if lg > 0, fprintf(lg, varargin{:}); end
end

function v = fs(n)
% Type sizes in points at the printed width: 11 for axis titles (called with 10), 10 for everything else.
if n >= 10, v = 11; else, v = 10; end
end

function k = binIndex(x, edges)
% Bin of every element of X between consecutive EDGES (NaN outside), as discretize (missing in GNU Octave).
k = NaN(size(x));
for j = 1:numel(edges) - 1
    k(x >= edges(j) & x < edges(j + 1)) = j;
end
end
