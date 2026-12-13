function B = rg_fk_section(tag, wellBox, qmult)
%RG_FK_SECTION Variable-density section A-A' of the Fushe-Kuqe chloride study for one posterior member.
%   B = RG_FK_SECTION(tag) with tag 'p05', 'p50' or 'p95' reads out/fk_section_<tag>.mat (written by
%   rg_fk_export.m), builds the masked grid (fkcl_vd_init), the operators (vdt_ops) and the steady state of the
%   member: the state solved by fkcl_section (rg_fk_export.m), converged again by Newton's method with the
%   transport library used here. wellBox = [x0 x1 z0 z1] (m from the shore, m below ground) marks the cells of
%   a sample or of a line of wells (default: 4000-6000 m, mid-depth 40 m screen). qmult (default 1) multiplies
%   the freshwater inflow of the member; the natural state of the changed inflow is reached from the stored one by
%   implicit steps of growing length before the steady Newton solve.
%   Fields: s, op, cn (steady state), Z (file contents), xs, zs (cell centres), Qin, gapStored, gapNewton.
here = fileparts(fileparts(mfilename('fullpath')));
Z = load(fullfile(here, 'out', ['fk_section_', tag, '.mat']));
if nargin < 3 || isempty(qmult), qmult = 1; end
C = fkcl_config();
so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, ...
            'Qin', qmult * Z.Qin, 'mode', 'field');
s = fkcl_vd_init(Z.xe(:)', Z.ze(:), Z.top(:)', Z.bot(:)', Z.Kcol(:)', so);
xs = reshape(s.xc(s.ii), [], 1); zs = reshape(s.zc(s.jj), [], 1);
top = reshape(Z.top(s.ii), [], 1); bot = reshape(Z.bot(s.ii), [], 1);
if nargin < 2 || isempty(wellBox)
    mid = 0.5 * (top + bot);
    wc = find(xs >= 4000 & xs <= 6000 & abs(zs - mid) <= 20);
else
    wc = find(xs >= wellBox(1) & xs <= wellBox(2) & zs >= wellBox(3) & zs <= wellBox(4));
end
op = vdt_ops(s, wc);
c0 = Z.c(s.act); c0 = min(max(c0(:), 0), 1);
[~, q] = vdt_flux(op, c0, 0);
gapStored = max(abs(vdt_res(s, op, c0, q, c0, Inf, 0)));
if qmult ~= 1
    dt = 30; k = 0;
    while dt < 3e7 && k < 400
        [c1, in] = vdt_step(s, op, c0, dt, 0, c0); k = k + 1;
        if in.ok && all(isfinite(c1)), c0 = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
        if dt < 1e-2, error('rg:fk', 'continuation to the inflow multiple %g failed', qmult); end
    end
end
[cn, in] = vdt_step(s, op, c0, Inf, 0, c0);
if ~in.ok, error('rg:fk', 'steady state of member %s did not converge', tag); end
B = struct('s', s, 'op', op, 'cn', cn, 'Z', Z, 'xs', xs, 'zs', zs, 'top', top, 'bot', bot, 'tag', tag, 'Qin', qmult * Z.Qin, ...
           'gapStored', gapStored, 'gapNewton', in.res, 'dStored', max(abs(cn - c0)), 'o', op.w);
end
