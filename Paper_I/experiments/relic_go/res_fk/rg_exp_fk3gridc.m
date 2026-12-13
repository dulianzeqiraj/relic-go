function rg_exp_fk3gridc(tags, label)
%RG_EXP_FK3GRIDC Fushe-Kuqe, section A-A': sensitivity of the natural state at the coastal wells to the
%   grid. As rg_exp_fk3grid (columns of the first 3.1 km split into four, then the layers halved as well), for the
%   members given in tags. For each member and grid: the seawater fraction of the natural state in the uppermost
%   5 m of the gravel within 150 m of the mapped distances of wells 275, 341 and 503 from the lagoon shore, the
%   smallest fraction of the column there, and the quantities at the central well.
%   Writes res_fk/fk3_gridc_<label>.json and out/log_fk3gridc_<label>.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par(); C = fkcl_config();
lg = fopen(fullfile(out, ['log_fk3gridc_', label, '.txt']), 'w'); T0 = tic;
xc = [110 400 1050]; names = {'275', '341', '503'};
Gobs = P.G340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
grids = [1 1; 4 1; 4 2]; ng = size(grids, 1);
R = struct('tags', {tags}, 'grids', grids, 'bands', bands, 'Gobs', Gobs, 'xc', xc, 'names', {names});
for t = 1:numel(tags)
    tag = tags{t}; Z = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z.ground;
    so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'Qin', Z.Qin, 'mode', 'field');
    xe0 = Z.xe(:)'; nref = find(xe0 >= 3100, 1) - 1; ze0 = Z.ze(:);
    nat = zeros(ng, nb); zObs = nan(1, ng); head = zeros(1, ng); toe = zeros(1, ng); Ncell = zeros(1, ng); ctop = zeros(ng, 3); cmin = zeros(ng, 3);
    for ig = 1:ng
        rx = grids(ig, 1); rz = grids(ig, 2);
        xe = []; for j = 1:nref, xe = [xe, xe0(j) + (0:rx - 1) * (xe0(j + 1) - xe0(j)) / rx]; end %#ok<AGROW>
        xe = [xe, xe0(nref + 1:end)];
        rep = @(v) [kron(v(1:nref), ones(1, rx)), v(nref + 1:end)];
        ze = []; for j = 1:numel(ze0) - 1, ze = [ze; ze0(j) + (0:rz - 1)' * (ze0(j + 1) - ze0(j)) / rz]; end %#ok<AGROW>
        ze = [ze; ze0(end)];
        s = fkcl_vd_init(xe, ze, rep(Z.top(:)'), rep(Z.bot(:)'), rep(Z.Kcol(:)'), so);
        xs = reshape(s.xc(s.ii), [], 1); zs = reshape(s.zc(s.jj), [], 1); zc = zs + g0;
        wc = find(xs >= xw - hw & xs <= xw + hw & zc >= bands(2, 1) & zc <= bands(2, 2)); op = vdt_ops(s, wc);
        if rx == 1 && rz == 1
            c0 = Z.c(s.act); c = steady(s, op, min(max(c0(:), 0), 1), 1e5);
        else
            c = steady(s, op, zeros(s.N, 1), 10);
        end
        for b = 1:nb, k = xs >= xw - hw & xs <= xw + hw & zc >= bands(b, 1) & zc <= bands(b, 2); nat(ig, b) = mean(c(k)); end
        col = abs(xs - xw) <= hw; zz = unique(zs(col)); prof = zeros(size(zz));
        for i = 1:numel(zz), prof(i) = mean(c(col & zs == zz(i))); end
        k = find(prof >= Gobs, 1, 'first');
        if ~isempty(k)
            if k == 1, zObs(ig) = zz(1) + g0; else
                zObs(ig) = g0 + zz(k - 1) + (zz(k) - zz(k - 1)) * (log(Gobs) - log(max(prof(k - 1), 1e-300))) / (log(prof(k)) - log(max(prof(k - 1), 1e-300)));
            end
        end
        topv = reshape(rep(Z.top(:)'), 1, []); tc = topv(s.ii(:))';
        topc = find(col & zs - tc < 5 / rz); h = vdt_flux(op, c, 0); head(ig) = mean(h(topc));
        for i = 1:3
            kc = abs(xs - xc(i)) <= hw; ctop(ig, i) = mean(c(kc & zs - tc < 5));
            zq = unique(zs(kc)); pq = zeros(size(zq)); for q = 1:numel(zq), pq(q) = mean(c(kc & zs == zq(q))); end
            cmin(ig, i) = min(pq);
        end
        half = xs(c >= 0.5); if ~isempty(half), toe(ig) = max(half); end
        Ncell(ig) = s.N;
        say(lg, 'member %s, columns of %.0f m in the first 3.1 km, layers of %.1f m (%d cells): top 5 m of the gravel at wells 275, 341, 503 %s; smallest of the column %s; at the central well %s, reaches %.4f at %.0f m; toe %.0f m (%.0f s)\n', ...
            tag, (xe0(2) - xe0(1)) / rx, (ze0(2) - ze0(1)) / rz, s.N, mat2str(ctop(ig, :), 4), mat2str(cmin(ig, :), 4), mat2str(nat(ig, :), 4), Gobs, zObs(ig), toe(ig), toc(T0));
    end
    R.(tag) = struct('nat', nat, 'zObs', zObs, 'head', head, 'toe', toe, 'N', Ncell, 'ctop', ctop, 'cmin', cmin);
    fid = fopen(fullfile(here, 'res_fk', ['fk3_gridc_', label, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
end
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function c = steady(s, op, c, dt)
%STEADY Steady state by implicit steps of growing length and a final Newton solve.
k = 0;
while dt < 3e8 && k < 800
    [c1, in] = vdt_step(s, op, c, dt, 0, c); k = k + 1;
    if in.ok && all(isfinite(c1)), c = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
    if dt < 1e-2, error('rg:fk3', 'no steady state'); end
end
[c1, in] = vdt_step(s, op, c, Inf, 0, c);
if ~in.ok, error('rg:fk3', 'steady Newton solve failed'); end
c = min(max(c1, 0), 1);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
