function out = rg_fig_data8()
%RG_FIG_DATA8 Arrays for the figure of the two readings of the sea boundary. Reads the result files of the six
%   further computations and writes res_fk/fk_fig8.json with plain arrays. Values taken from files that JSONENCODE
%   wrote keep its number style (pl, rg_json).
%   usage: rg_fig_data8
here = fileparts(mfilename('fullpath'));
J = @(name) jsondecode(fileread(fullfile(here, name)));
pl = @(v) struct('rg_plain_', {v});
fig = J('fk_fig.json'); en = J('ens_open.json');
sec.lagoon = J('fk3_secens_el.json'); sec.open = J('fk3_secens_eo.json'); key = struct('lagoon', 'el', 'open', 'eo');
nm = {'lagoon', 'open'};

% ------------------------------------------------------------------ (a) seawater at the top of the gravel at wells 275 and 341
for a = 1:2
    k = nm{a};
    for i = 1:25, mem.(k){i} = sec.(k).mem.(sprintf('%s%02d', key.(k), i)); end
end
flim = en.lagoon.members.extra.x275.flim;                % all dissolved solids of well 275 taken as sea salt
cs = J('fk3_coast_p05_q100.json'); g341 = cs.w341.G;     % seawater fraction of the sample of well 341
for a = 1:2
    k = nm{a};
    c275.(k) = cellfun(@(m) m.ctop(3), mem.(k)); c341.(k) = cellfun(@(m) m.ctop(2), mem.(k));
end
out.bound = struct('flim', flim, 'g341', pl(g341), 'c275', pl(c275), 'c341', pl(c341));

% ------------------------------------------------------------------ (b) depth at which the wedge reaches the sample of well 340
wd = [fig.pwells.depth(1:3); fig.profile.wdepth(:)];
zl = sort(cellfun(@(m) zval(m.zObs), mem.lagoon)); zo = sort(cellfun(@(m) zval(m.zObs), mem.open));
out.depth = struct('lagoon', pl(zl), 'open', pl(zo(~isnan(zo))), 'n', int32(25), 'wells', [min(wd) max(wd)]);

% ------------------------------------------------------------------ (c) the wedge behind the advancing shore (median member)
sh = J('fk3_shore_p50_r4.json'); R = lst(sh.res);
r = R{find(cellfun(@(x) strcmp(x.scen, 'balla'), R), 1)};
out.shore = pl(struct('t', r.t, 'f', r.f, 'nat', sh.natF, 'Gobs', sh.Gobs, 'bands', sh.bands, 'f2001', r.f2001, 'f2026', r.f2026));

% ------------------------------------------------------------------ (d) a later sample (Theorem 3 of Paper I), shallow band and well 345
fg = J('fk3_forget.json'); S = lst(fg.sections); L = lst(fg.layer);
pick = @(C, f, v, q) C{find(cellfun(@(x) isequal(x.(f), v) && x.q == q, C), 1)};
fo = struct('lag', fg.lag, 'p05', curve(pick(S, 'tag', 'p05', 1)), 'p50', curve(pick(S, 'tag', 'p50', 1)), ...
            'p95', curve(pick(S, 'tag', 'p95', 1)), 'layer', curve(pick(L, 'scale', 5, 0.02)));
out.forget = pl(fo);
rg_json(out, fullfile(here, 'fk_fig8.json'));
fprintf('well 275: limit %.4f; lagoon %.3f to %.3f, open coast %.4f to %.3f\n', flim, min(c275.lagoon), max(c275.lagoon), ...
        min(c275.open), max(c275.open));
fprintf('well 341: sample %.4f; lagoon %.3f to %.3f, open coast %.5f to %.3f\n', g341, min(c341.lagoon), max(c341.lagoon), ...
        min(c341.open), max(c341.open));
fprintf('depths: lagoon %d sections, %.0f to %.0f m; open coast %d sections, %.0f to %.0f m; wells %.0f to %.0f m\n', ...
        numel(zl), zl(1), zl(end), nnz(~isnan(zo)), min(zo), max(zo), min(wd), max(wd));
end

function c = curve(x)
% the upper end is not defined at age zero
k = find(~isnan(x.curveHi(:, 1)));
c = struct('ages', x.curveAges(k), 'hi', x.curveHi(k, 1), 'lo', x.curveLo(k, 1), 'limit', x.limit, 'below1', x.ageBelow1(1));
end

function v = zval(z)
if isempty(z), v = NaN; else, v = z; end
end

function L = lst(v)
% a decoded JSON list of objects as a cell array (JSONDECODE gives a struct array when the objects share fields)
if iscell(v), L = v(:)'; else, L = num2cell(v(:)'); end
end
