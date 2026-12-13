function F = fk_members(E)
%FK_MEMBERS Forward runs of the 2000 members of an ensemble (fk_ens) and their state at the mapped wells.
%   F.wa        area of the deep wedge (km2)
%   F.f340      seawater fraction at well 340 at the depths ZS (m below ground); zeta340, h340: interface depth
%               and head there; base340: fraction at the base of the aquifer
%   F.f341, f503   screen averages of the upper, middle and base screens of the model at wells 341 and 503;
%               z341, z503: fraction against depth there
%   F.pw        screen average of the wells of transect I-I (from 10 m above the screen bottom, or from the aquifer
%               top when it is deeper, to the stated depth)
%   F.pr        mean over the screened gravel of the wells 345, 388 and 505 of the profile of 1999
%   F.ex, extop    fraction against depth, and top of the aquifer below ground, at wells 275 and 120
%   F.hlit      median head of the littoral band of the calibration
%   F.ZS, F.names   depths and names of the wells
here = fileparts(fileparts(mfilename('fullpath')));
Mp = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_maps.json')));
ZS = [40 50 60 70 80 100 120 150 200];
m = E.m; P = E.Pm; n = numel(P.R);
pos = @(w) [Mp.wells.(['x' w]){1} Mp.wells.(['x' w]){2}];
c340 = fk_cell(m, pos('340')); c341 = fk_cell(m, pos('341')); c503 = fk_cell(m, pos('503'));
pwn = fieldnames(Mp.pwells); cw = zeros(1, numel(pwn));
for a = 1:numel(pwn), cw(a) = fk_cell(m, Mp.pwells.(pwn{a}).xy(:)'); end
prn = {'345', '388', '505'}; cp = zeros(1, 3); ptop = cp; pbase = cp;
for a = 1:3
    w = Mp.profile.wells.(['x' prn{a}]); cp(a) = fk_cell(m, w.xy(:)'); ptop(a) = w.top; pbase(a) = w.base;
end
exn = {'275', '120'}; cx = [fk_cell(m, pos('275')) fk_cell(m, pos('120'))];
[~, ~, mk] = fkcl_summaries(m, fkcl_model_run(m, fkcl_member(P, 1)));
F = struct('wa', zeros(n, 1), 'f340', zeros(n, 9), 'zeta340', zeros(n, 1), 'h340', zeros(n, 1), ...
           'base340', zeros(n, 1), 'f341', zeros(n, 3), 'f503', zeros(n, 3), 'z341', zeros(n, 9), 'z503', zeros(n, 9), ...
           'pw', zeros(n, numel(pwn)), 'pr', zeros(n, 3), 'hlit', zeros(n, 1), 'ex', zeros(n, 2, 9), 'extop', zeros(n, 2));
for r = 1:n
    p = fkcl_member(P, r); o = fkcl_model_run(m, p); w = p.w; g = p.ground;
    F.wa(r) = sum(o.zeta < o.d + o.B & m.valid) * m.area / 1e6;
    F.f340(r, :) = fk_ncdf((ZS - g - o.zeta(c340)) / w); F.zeta340(r) = o.zeta(c340); F.h340(r) = o.h(c340);
    F.base340(r) = fk_ncdf((o.d(c340) + o.B(c340) - o.zeta(c340)) / w);
    F.f341(r, :) = [o.f_sh(c341) o.f_mid(c341) o.f_dp(c341)]; F.f503(r, :) = [o.f_sh(c503) o.f_mid(c503) o.f_dp(c503)];
    F.z341(r, :) = fk_ncdf((ZS - g - o.zeta(c341)) / w); F.z503(r, :) = fk_ncdf((ZS - g - o.zeta(c503)) / w);
    for a = 1:numel(pwn)
        c = cw(a); z2 = Mp.pwells.(pwn{a}).depth - g; z1 = min(o.d(c), z2 - 10);
        F.pw(r, a) = fk_saverage(z1, z2, o.zeta(c), w);
    end
    for a = 1:3, F.pr(r, a) = fk_saverage(ptop(a) - g, pbase(a) - g, o.zeta(cp(a)), w); end
    for a = 1:2
        F.ex(r, a, :) = reshape(fk_ncdf((ZS - g - o.zeta(cx(a))) / w), 1, 1, 9); F.extop(r, a) = o.d(cx(a)) + g;
    end
    F.hlit(r) = median(o.h(mk.sw));
end
F.ZS = ZS; F.pwells = pwn'; F.prof = prn; F.extra = exn;
end
