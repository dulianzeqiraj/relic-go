function rg_ens_depth()
%RG_ENS_DEPTH The 2000 members of the calibrated chloride model (boundary at the lagoon shore, fk_ens) at the
%   mapped wells (positions in res_fk/fk_maps.json), at their depths.
%   res_fk/ens_depth.json
%     prof_<well>  wells 345, 388 and 505 of the 1999 profile: seawater fraction averaged over the gravel interval
%                  drawn in the profile, as chloride (mg/L), against the class of the profile
%     deep_<well>  point seawater fraction against depth below ground at well 340 and at the wells near the lagoon
%                  shore, with the probability of reaching the fraction of the sample of well 340
%     pw_<well>    P wells of transect I-I (positions approximate): screen average, as chloride, against the sample
%   res_fk/ens_far.json    well 340 at its mapped position ('near') and moved east by the difference between the
%                          distances to the open coast (4.08 km) and to the lagoon shore (2.05 km) ('far')
%   res_fk/ens_shift.json  the P wells moved by -1, -0.5, 0, 0.5 and 1 km in easting (negative: towards the shore)
%   usage: rg_ens_depth
here = fileparts(fileparts(mfilename('fullpath')));
O = fk_obs(); X = fk_ens('lagoon'); m = X.m; P = X.Pm; n = numel(P.R);
Mp = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_maps.json')));
ZS = [40 50 60 70 80 100 120 150 200]; SH = [-1 -0.5 0 0.5 1];
prn = {'345', '388', '505'}; dpn = {'340', '275', '120', '341', '503', '342'}; pwn = fieldnames(Mp.pwells)';
wxy = @(w) [Mp.wells.(['x' w]){1} Mp.wells.(['x' w]){2}];
cp = cellfun(@(k) fk_cell(m, Mp.profile.wells.(['x' k]).xy(:)'), prn);
cd = cellfun(@(k) fk_cell(m, wxy(k)), dpn);
cw = cellfun(@(k) fk_cell(m, Mp.pwells.(k).xy(:)'), pwn);
cs = zeros(numel(pwn), numel(SH));
for a = 1:numel(pwn)
    xy = Mp.pwells.(pwn{a}).xy(:)';
    for b = 1:numel(SH), cs(a, b) = fk_cell(m, [xy(1) + SH(b), xy(2)]); end
end
x340 = wxy('340'); cf = [fk_cell(m, x340), fk_cell(m, [x340(1) + 2.03, x340(2)])];
Fp = zeros(n, 3); Fz = zeros(n, 9, 6); Zt = zeros(n, 6); Dd = Zt; Bb = Zt; Fw = zeros(n, numel(pwn));
Fs = zeros(n, numel(pwn), numel(SH)); Gz = zeros(n, 9, 2); Gt = zeros(n, 2); Gd = Gt; Gb = Gt;
tic;
for i = 1:n
    p = fkcl_member(P, i); o = fkcl_model_run(m, p); w = p.w; g = p.ground;
    for a = 1:3
        W = Mp.profile.wells.(['x' prn{a}]); c = cp(a);
        Fp(i, a) = fk_saverage(W.top - g, W.base - g, o.zeta(c), w);
    end
    for a = 1:6
        c = cd(a); Fz(i, :, a) = fk_ncdf((ZS - g - o.zeta(c)) / w); Zt(i, a) = o.zeta(c); Dd(i, a) = o.d(c); Bb(i, a) = o.B(c);
    end
    for a = 1:numel(pwn)
        z2 = Mp.pwells.(pwn{a}).depth - g;
        c = cw(a); Fw(i, a) = fk_saverage(min(o.d(c), z2 - 10), z2, o.zeta(c), w);
        for b = 1:numel(SH)
            c = cs(a, b); Fs(i, a, b) = fk_saverage(min(o.d(c), z2 - 10), z2, o.zeta(c), w);
        end
    end
    for a = 1:2
        c = cf(a); Gz(i, :, a) = fk_ncdf((ZS - g - o.zeta(c)) / w); Gt(i, a) = o.zeta(c); Gd(i, a) = o.d(c); Gb(i, a) = o.B(c);
    end
end
fprintf('run %.0f s\n', toc);
qv = @(x, q) reshape(fkcl_quantile(x(:), q), 1, []); q3 = @(x) qv(x, [0.05 0.5 0.95]);
qc = @(A, q) reshape(fkcl_quantile(A, q), 1, []);
g340 = O.G.w340;
% ens_depth.json
out = rg_omap();
for a = 1:3
    W = Mp.profile.wells.(['x' prn{a}]); cl = O.CLF + Fp(:, a) * (O.CLS - O.CLF);
    e = struct('z1', W.top, 'z2', W.base, 'cls', W.cl, 'dist', m.dist(cp(a)), 'q', q3(cl), ...
               'P300', mean(cl >= 300), 'P400', mean(cl >= 400), 'P500', mean(cl >= 500));
    out = rg_omap(out, ['prof_' prn{a}], e);
    fprintf('  %s  dist %.2f km  interval %.1f-%.1f m  class %s  model Cl q05/q50/q95 = %.0f / %.0f / %.0f mg/L\n', ...
            prn{a}, e.dist, e.z1, e.z2, e.cls, e.q);
end
for a = 1:6
    A = Fz(:, :, a);
    e = struct('z', ZS, 'q05', qc(A, 0.05), 'q50', qc(A, 0.5), 'q95', qc(A, 0.95), 'P186', mean(A >= g340, 1), ...
               'zeta', q3(Zt(:, a)), 'd', qv(Dd(:, a), 0.5), 'B', qv(Bb(:, a), 0.5), 'dist', m.dist(cd(a)));
    out = rg_omap(out, ['deep_' dpn{a}], e);
    fprintf('  %s dist %.2f  interface depth q05/q50/q95 = %.0f / %.0f / %.0f m\n', dpn{a}, e.dist, e.zeta);
end
for a = 1:numel(pwn)
    W = Mp.pwells.(pwn{a}); cl = O.CLF + Fw(:, a) * (O.CLS - O.CLF);
    e = struct('xy', W.xy(:)', 'depth', W.depth, 'obs', W.cl, 'dist', m.dist(cw(a)), 'q', q3(cl), 'Pge', mean(cl >= W.cl));
    out = rg_omap(out, ['pw_' pwn{a}], e);
    fprintf('  %s dist %.2f km  observed %.1f mg/L  model q05/q50/q95 = %.0f / %.0f / %.0f  P(model >= observed) %.3f\n', ...
            pwn{a}, e.dist, e.obs, e.q, e.Pge);
end
rg_json(out, fullfile(here, 'res_fk', 'ens_depth.json'));
% ens_far.json
out = rg_omap(); nm = {'near', 'far'};
for a = 1:2
    A = Gz(:, :, a); Fb = fk_ncdf((Gd(:, a) + Gb(:, a) - Gt(:, a)) ./ P.w(:));
    e = struct('dist', m.dist(cf(a)), 'z', ZS, 'q50', qc(A, 0.5), 'q95', qc(A, 0.95), 'P186', mean(A >= g340, 1), ...
               'zeta', q3(Gt(:, a)), 'top', qv(Gd(:, a), 0.5), 'base', qv(Gd(:, a) + Gb(:, a), 0.5), ...
               'baseP186', mean(Fb >= g340), 'baseQ', q3(Fb));
    out = rg_omap(out, nm{a}, e);
    fprintf('%s dist %.2f km, aquifer %.0f-%.0f m, at the base P %.4f\n', nm{a}, e.dist, e.top, e.base, e.baseP186);
end
rg_json(out, fullfile(here, 'res_fk', 'ens_far.json'));
% ens_shift.json
out = rg_omap(); out = rg_omap(out, 'shift', SH);
for a = 1:numel(pwn)
    W = Mp.pwells.(pwn{a}); rows = cell(1, numel(SH));
    for b = 1:numel(SH)
        cl = O.CLF + Fs(:, a, b) * (O.CLS - O.CLF);
        rows{b} = struct('shift', SH(b), 'dist', m.dist(cs(a, b)), 'q', q3(cl), 'Pge', mean(cl >= W.cl));
        fprintf('%4s shift %+.1f km  dist %.2f km  observed %.1f  model q05/q50/q95 = %.1f / %.1f / %.1f  P %.4f\n', ...
                pwn{a}, SH(b), rows{b}.dist, W.cl, rows{b}.q, rows{b}.Pge);
    end
    out = rg_omap(out, pwn{a}, struct('obs', W.cl, 'depth', W.depth, 'rows', {rows}));
end
rg_json(out, fullfile(here, 'res_fk', 'ens_shift.json'));
end
