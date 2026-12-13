function out = rg_ens_sections()
%RG_ENS_SECTIONS Inputs of variable-density sections for members spread evenly over the posterior, for both sea
%   boundaries. The chloride study cut its section A-A' for three members of the posterior, at the 5th, 50th and
%   95th percentile of the area of the deep wedge. Here 25 members are taken from each calibration (boundary at the
%   lagoon shore, and boundary at the open coast, fk_ens), at the percentiles 2, 6, ..., 98 of that area among the
%   2000 resampled members, and the inputs of the section along the same row are written for each of them
%   (fk_secin). The members are listed in res_fk/members.json (lagoon_el, open_eo); members of equal area are
%   ordered there as in the study, and the function checks that every listed member has the area of its
%   percentile. The steady states are computed by rg_exp_fk3secens.m.
%   Output:  out/fk_section_el01.mat ... el25.mat (lagoon shore), eo01.mat ... eo25.mat (open coast)
%            res_fk/ens_sections.json (members, percentiles, inflows; check of the section builder against the
%            section of the median member written by rg_fk_export)
%   usage: rg_ens_sections
here = fileparts(fileparts(mfilename('fullpath')));
Mp = jsondecode(fileread(fullfile(here, 'res_fk', 'members.json')));
NSEC = 25;
out = rg_omap();
out = rg_omap(out, 'N', int32(20000)); out = rg_omap(out, 'nsec', int32(NSEC));
out = rg_omap(out, 'percent', int32(2 + 4 * (0:NSEC - 1)));
ens = {'lagoon', 'el', Mp.lagoon_el; 'open', 'eo', Mp.open_eo};
for a = 1:2
    X = fk_ens(ens{a, 1}); j = round(36.5 / X.m.dx) + 1;
    if a == 1
        % check of the section builder: the section of the median member written by rg_fk_export (fkcl_section)
        ref = load(fullfile(here, 'out', 'fk_section_p50.mat'));
        sec = fk_secin(X.m, fkcl_member(X.P, ref.index + 1), X.m.shore(j));
        chk = rg_omap();
        chk = rg_omap(chk, 'Qin', abs(sec.Qin / ref.Qin - 1));
        chk = rg_omap(chk, 'top', max(abs(sec.top(:) - ref.top(:))));
        chk = rg_omap(chk, 'bot', max(abs(sec.bot(:) - ref.bot(:))));
        chk = rg_omap(chk, 'K', max(abs(sec.Kcol(:) ./ ref.Kcol(:) - 1)));
        chk = rg_omap(chk, 'L', abs(sec.L - ref.L));
        chk = rg_omap(chk, 'nx', int32(numel(sec.top) - numel(ref.top)));
        chk = rg_omap(chk, 'member', int32(ref.index));
        v = chk.omap_vals_;
        fprintf('section builder against the median section (member %d): relative difference of the inflow %.1e, top %.1e m, base %.1e m, conductivity %.1e, length %.1e m\n', ...
                ref.index, v{1}, v{2}, v{3}, v{4}, v{5});
        if any([v{1:5}] > 1e-6) || v{6} ~= 0, error('rg:sections', 'the section builder does not reproduce fk_section_p50.mat'); end
        out = rg_omap(out, 'check', chk);
    end
    F = fk_members(X); sorted = sort(F.wa); draws = ens{a, 3}; rows = cell(1, NSEC);
    for k = 1:NSEC
        d = draws(k); r = find(X.idx == d, 1);
        pos = floor((0.02 + 0.04 * (k - 1)) * 2000) + 1;   % as int() in the study
        if isempty(r) || F.wa(r) ~= sorted(pos)
            error('rg:sections', 'draw %d is not at the %d-th percentile of the wedge area (%s)', d, 2 + 4 * (k - 1), ens{a, 1});
        end
        p = fkcl_member(X.P, d); sec = fk_secin(X.m, p, X.m.shore(j));
        tag = sprintf('%s%02d', ens{a, 2}, k);
        fn = fullfile(here, 'out', ['fk_section_' tag '.mat']);
        if ~exist(fn, 'file')                    % an existing file may hold the converged state (rg_exp_fk3secens)
            S = sec; S.index = d - 1; save('-v7', fn, '-struct', 'S');
        end
        rw = rg_omap();
        rw = rg_omap(rw, 'tag', tag); rw = rg_omap(rw, 'member', int32(d - 1)); rw = rg_omap(rw, 'wedge_area', F.wa(r));
        rw = rg_omap(rw, 'Qin', sec.Qin); rw = rg_omap(rw, 'L', sec.L); rw = rg_omap(rw, 'K', mean(sec.Kcol));
        rw = rg_omap(rw, 'T', mean(sec.Kcol(:) .* (sec.bot(:) - sec.top(:))));
        rw = rg_omap(rw, 'R', sec.R); rw = rg_omap(rw, 'eta', sec.eta); rw = rg_omap(rw, 'w', sec.w);
        rw = rg_omap(rw, 'ground', sec.ground); rw = rg_omap(rw, 'toe_strack', sec.toe_strack);
        rows{k} = rw;
    end
    out = rg_omap(out, ens{a, 1}, rows);
    Q = cellfun(@(r) r.omap_vals_{4}, rows); K = cellfun(@(r) r.omap_vals_{6}, rows); T = cellfun(@(r) r.omap_vals_{7}, rows);
    fprintf('%s: %d sections written; inflow %.2f to %.2f m2/d, mean conductivity %.0f to %.0f m/d, transmissivity %.0f to %.0f m2/d\n', ...
            ens{a, 1}, NSEC, min(Q), max(Q), min(K), max(K), min(T), max(T));
end
rg_json(out, fullfile(here, 'res_fk', 'ens_sections.json'));
end
