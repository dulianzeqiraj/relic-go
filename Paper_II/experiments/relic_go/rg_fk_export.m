function rg_fk_export(force)
%RG_FK_EXPORT Section A-A' of the Fushe-Kuqe chloride study for the three members of the lagoon posterior at the
%   5th, 50th and 95th percentile of the deep-wedge area (res_fk/members.json, lagoon_p). For each member the
%   variable-density section is solved from the shoreline to the inland margin by fkcl_section (a transient march
%   to steady state from the sharp interface of the member) and out/fk_section_<tag>.mat is written with the
%   inputs of the section (column and layer edges, aquifer top and bottom, horizontal conductivity of every
%   column, freshwater inflow, length), the solved state c and h on the nz x nx grid (NaN outside the aquifer),
%   the member's parameters and the variable-density toe toe_vd (m from the shore). The files are derived from
%   the data workbook and are not committed. RG_FK_EXPORT(true) solves the sections again when the files exist.
here = fileparts(mfilename('fullpath'));
if nargin < 1, force = false; end
J = jsondecode(fileread(fullfile(here, 'res_fk', 'members.json')));
m = fk_areal(false);
X = struct('P', fkcl_prior(m, 20000, 'stored'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
tags = {'p05', 'p50', 'p95'};
for t = 1:3
    fn = fullfile(here, 'out', ['fk_section_' tags{t} '.mat']);
    if exist(fn, 'file') && ~force, fprintf('%s: kept %s\n', tags{t}, fn); continue; end
    d = J.lagoon_p.(tags{t});
    p = fkcl_member(X.P, d);
    tic; R = fkcl_section(m, p); s = R.s;
    S = struct('xe', s.xe(:)', 'ze', s.ze(:), 'top', R.top(:)', 'bot', R.bot(:)', 'Kcol', s.Kx(1, :), ...
               'Qin', R.Qin, 'L', R.L, 'c', fkcl_vd_field(s, s.c), 'h', fkcl_vd_field(s, s.h), 'index', d - 1, ...
               'eta', p.eta, 'b_c', p.b_c, 'R', p.R, 'w', p.w, 'ground', p.ground, 'Cl_s', p.Cl_s, 'toe_vd', R.toe_vd);
    save('-v7', fn, '-struct', 'S');
    fprintf('%s: draw %d, Qin %.4f m2/d, L %.0f m, %d columns, K %.1f-%.1f m/d, eta %.3f, ground %.2f m, toe %.0f m, %d steps, gap %.1e, %.0f s\n', ...
            tags{t}, d, R.Qin, R.L, s.nx, min(S.Kcol), max(S.Kcol), p.eta, p.ground, R.toe_vd, s.steps, s.gap, toc);
end
end
