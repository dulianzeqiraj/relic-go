function rg_exp_fk3shore(tag, scens, ref, doNa)
%RG_EXP_FK3SHORE Fushe-Kuqe, section A-A', one posterior member: coupled variable-density run with a
%   shore that advances seaward. The section of the member is kept; the columns seaward of the shore of the time
%   are sea and are added to the model, filled with seawater and with an exchanger in equilibrium with it, when
%   the shore passes their centre. The columns of the first 3.1 km are split into ref columns each (ref = 4:
%   25 m), which keeps the geometry and makes the steps of the shore small against the lag of the wedge.
%   scens: cell of scenario names, 'w17', 'w26', 'w50' (constant advance of 1.7, 2.6 or 5 m/y until 2001) or
%   'balla' (2.6 m/y until 1957, 5 m/y until 1985, standstill afterwards). Every run starts from the steady
%   state with the shore 3.1 km landward of its present position, runs to 2001 and 25 years further with a
%   standing shore. Sampled in the three depth bands at the mapped distance of the central well: seawater
%   fraction and, with doNa, the sodium deviation for four exchange capacities (Gaines-Thomas exchange, marched
%   with the step operators of the realised flow as in rg_exchange).
%   Writes res_fk/fk3_shore_<tag>_r<ref>.json and out/log_fk3shore_<tag>_r<ref>.txt.
if nargin < 3 || isempty(ref), ref = 4; end
if nargin < 4, doNa = true; end
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par(); C = fkcl_config();
lab = sprintf('%s_r%d', tag, ref);
lg = fopen(fullfile(out, ['log_fk3shore_', lab, '.txt']), 'w'); T0 = tic;
Sobs = fk_obs(); Gobs = Sobs.G.w340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
ex0 = Sobs.ex; cecs = [20 60 200 600]; nC = numel(cecs);
Z = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z.ground;
xe0 = Z.xe(:)'; nref = find(xe0 >= 3100, 1) - 1; x0 = xe0(nref + 1);
xe = []; for j = 1:nref, xe = [xe, xe0(j) + (0:ref - 1) * (xe0(j + 1) - xe0(j)) / ref]; end %#ok<AGROW>
xe = [xe, xe0(nref + 1:end)];
rep = @(v) [kron(v(1:nref), ones(1, ref)), v(nref + 1:end)];
top = rep(Z.top(:)'); bot = rep(Z.bot(:)'); Kc = rep(Z.Kcol(:)'); nx = numel(top); nfine = nref * ref;
so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'Qin', Z.Qin, 'mode', 'field');
% ---- the present shore: steady state of the refined grid
[sF, opF, OF] = build(1); NF = sF.N;
cF = steady(sF, opF, zeros(NF, 1)); natF = (OF' * cF)';
B0 = rg_fk_section(tag); k0 = cell(1, nb); nat0 = zeros(1, nb);
for b = 1:nb, k0{b} = find(B0.xs >= xw - hw & B0.xs <= xw + hw & B0.zs >= bands(b, 1) - g0 & B0.zs <= bands(b, 2) - g0); nat0(b) = mean(B0.cn(k0{b})); end
say(lg, 'member %s: %d columns (%d of %.1f m, the rest %.1f m), %d cells; steady state at the present shore: %s (grid of 100 m: %s)\n', ...
    tag, nx, nfine, xe(2) - xe(1), xe0(end) - xe0(end - 1), NF, mat2str(natF, 4), mat2str(nat0, 4));
% steady profile along x in the three bands (for the lag expressed as a distance)
xcF = 0.5 * (xe(1:end - 1) + xe(2:end)); zsF = reshape(sF.zc(sF.jj), [], 1); iiF = sF.ii(:);
profF = nan(nb, nx); for b = 1:nb, for i = 1:nx, k = iiF == i & zsF >= bands(b, 1) - g0 & zsF <= bands(b, 2) - g0; if any(k), profF(b, i) = mean(cF(k)); end, end, end
R = struct('tag', tag, 'ref', ref, 'N', NF, 'natF', natF, 'nat0', nat0, 'Gobs', Gobs, 'bands', bands, 'cecs', cecs, 'xstart', x0, 'xc', xcF(1:nfine), 'prof', profF(:, 1:nfine));
res = struct('scen', {}, 'tStart', {}, 'f2001', {}, 'f2026', {}, 'f1976', {}, 'lag', {}, 'lagDist', {}, 'fall', {}, 'fallBefore', {}, 'rel2001', {}, 'rel2026', {}, ...
             't', {}, 'f', {}, 'rel', {}, 'xs', {}, 'steps', {}, 'halved', {}, 'newton', {}, 'prof2001', {});
for is = 1:numel(scens)
    scen = scens{is}; shore = shoreFun(scen);
    tA = fzero(@(t) shore(t) - x0, [-20000 2001]); tA = floor(tA);            % start: the shore at the landward end of the refined part
    mid = 0.5 * (xe(1:nfine) + xe(2:nfine + 1)); tAct = zeros(1, nfine);
    for j = 1:nfine, if shore(2001.5) >= mid(j), tAct(j) = Inf; else, tAct(j) = fzero(@(t) shore(t) - mid(j), [tA - 1, 2001.5]); end, end
    kc = nfine + 1; [s, op, O] = build(kc); N = s.N;
    c = steady(s, op, zeros(N, 1));
    u = repmat(c, 1, nC); cp = c;
    years = tA:2025; nY = numel(years); f = zeros(nb, nY); rel = nan(nb, nC, nY); xsS = zeros(1, nY); halved = 0; newt = 0;
    for iy = 1:nY
        t = years(iy);                                                        % the step runs from t to t + 1
        knew = kc; while knew > 1 && tAct(knew - 1) <= t + 0.5, knew = knew - 1; end
        if knew < kc
            [s, op, O] = build(knew); nadd = s.N - N; N = s.N;
            c = [ones(nadd, 1); c]; u = [ones(nadd, nC); u]; cp = [ones(nadd, 1); cp]; kc = knew; %#ok<AGROW>
        end
        % one year by the coupled model (halved where Newton fails), exchange marched on every sub-step
        left = 365.25; dt = 365.25;
        while left > 1e-6
            dt = min(dt, left);
            [c1, in] = vdt_step(s, op, c, dt, 0, c);
            if ~(in.ok && all(isfinite(c1)))
                dt = dt / 2; halved = halved + 1;
                if dt < 0.05, error('rg:fk3', 'scenario %s: step failed in year %d', scen, t); end
                continue
            end
            newt = max(newt, in.it); c1 = min(max(c1, 0), 1);
            if doNa
                F = rg_frozen(s, op, c1, 0, dt);
                for a = 1:nC, ex = ex0; ex.cec = cecs(a); u(:, a) = exStep(F.A, F.S, F.b, u(:, a), cp, c1, ex); end
            end
            cp = c1; c = c1; left = left - dt;
        end
        f(:, iy) = O' * c; xsS(iy) = shore(t + 1);
        if doNa, for a = 1:nC, rel(:, a, iy) = (O' * (u(:, a) - c)) ./ max(f(:, iy), 1e-300); end, end
        if t + 1 == 2001
            zs = reshape(s.zc(s.jj), [], 1); ii = s.ii(:); p2001 = nan(nb, nfine);
            for b = 1:nb, for i = 1:nfine - kc + 1, k = ii == i & zs >= bands(b, 1) - g0 & zs <= bands(b, 2) - g0; if any(k), p2001(b, kc - 1 + i) = mean(c(k)); end, end, end
        end
        if mod(iy, 200) == 0, fprintf('   %s %s: year %d, shore at %.0f m, bands %s (%.0f s)\n', tag, scen, t + 1, xsS(iy), mat2str(f(:, iy)', 3), toc(T0)); end
    end
    i01 = find(years + 1 == 2001); i26 = find(years + 1 == 2026); i76 = find(years + 1 == 1976);
    r = struct('scen', scen, 'tStart', tA, 'f2001', f(:, i01)', 'f2026', f(:, i26)', 'f1976', f(:, i76)', 'lag', f(:, i01)' ./ natF - 1, 'lagDist', nan(1, nb), ...
               'fall', 1 - f(:, i26)' ./ f(:, i01)', 'fallBefore', 1 - f(:, i01)' ./ f(:, i76)', 'rel2001', reshape(rel(:, :, i01), nb, nC), 'rel2026', reshape(rel(:, :, i26), nb, nC), ...
               't', years(max(1, nY - 400):end) + 1, 'f', f(:, max(1, nY - 400):end), 'rel', reshape(rel(:, 2, max(1, nY - 400):end), nb, []), 'xs', xsS(max(1, nY - 400):end), ...
               'steps', nY, 'halved', halved, 'newton', newt, 'prof2001', p2001);
    % the lag as a distance: how far seaward the steady profile holds the value found at the well
    for b = 1:nb
        pr = profF(b, 1:nfine); ok = isfinite(pr) & xcF(1:nfine) <= xw;
        xx = xcF(ok); pp = pr(ok); [pp, iu] = unique(pp); xx = xx(iu);
        if numel(pp) > 1 && r.f2001(b) <= max(pp) && r.f2001(b) >= min(pp), r.lagDist(b) = xw - interp1(log(pp), xx, log(r.f2001(b))); end
    end
    res(end + 1) = r; %#ok<AGROW>
    say(lg, 'scenario %s (start in the year %d, %d yearly steps, %d halved, at most %d Newton iterations):\n   2001: %s of seawater in the three bands, steady state %s, excess %s, equal to a wedge %s m farther inland\n   1976: %s; fall 1976-2001 %s; 2026 with a standing shore: %s, fall 2001-2026 %s\n', ...
        scen, tA, nY, halved, newt, mat2str(r.f2001, 4), mat2str(natF, 4), mat2str(r.lag, 3), mat2str(round(r.lagDist)), mat2str(r.f1976, 4), mat2str(r.fallBefore, 3), mat2str(r.f2026, 4), mat2str(r.fall, 3));
    if doNa
        for b = 1:nb, say(lg, '   band %d-%d m: sodium deviation over marine sodium in 2001 for %s meq/L: %s; in 2026: %s\n', bands(b, 1), bands(b, 2), mat2str(cecs), mat2str(r.rel2001(b, :), 3), mat2str(r.rel2026(b, :), 3)); end
    end
    say(lg, '   (%.0f s)\n', toc(T0));
    R.res = res; fid = fopen(fullfile(here, 'res_fk', ['fk3_shore_', lab, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
end
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);

    function [s, op, O] = build(kc)
        % model with the shore at the seaward edge of column kc
        s = fkcl_vd_init(xe(kc:end) - xe(kc), Z.ze(:), top(kc:end), bot(kc:end), Kc(kc:end), so);
        xs = reshape(s.xc(s.ii), [], 1) + xe(kc); zs = reshape(s.zc(s.jj), [], 1);
        O = zeros(s.N, nb);
        for bb = 1:nb, kk = find(xs >= xw - hw & xs <= xw + hw & zs >= bands(bb, 1) - g0 & zs <= bands(bb, 2) - g0); O(kk, bb) = 1 / max(numel(kk), 1); end
        op = vdt_ops(s, find(O(:, 2) > 0));
    end
end

function fn = shoreFun(scen)
%SHOREFUN Distance of the shore of the year t from its position of 2001 (m, positive landward).
switch scen
    case 'w17', fn = @(t) 1.7 * max(2001 - t, 0);
    case 'w26', fn = @(t) 2.6 * max(2001 - t, 0);
    case 'w50', fn = @(t) 5.0 * max(2001 - t, 0);
    case 'balla', fn = @(t) 5.0 * min(max(1985 - t, 0), 28) + 2.6 * max(1957 - t, 0);
    otherwise, error('rg:fk3', 'unknown scenario %s', scen);
end
end

function c = steady(s, op, c)
%STEADY Steady state by implicit steps of growing length and a final Newton solve.
dt = 10; k = 0;
while dt < 3e8 && k < 800
    [c1, in] = vdt_step(s, op, c, dt, 0, c); k = k + 1;
    if in.ok && all(isfinite(c1)), c = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
    if dt < 1e-2, error('rg:fk3', 'no steady state'); end
end
[c1, in] = vdt_step(s, op, c, Inf, 0, c);
if ~in.ok, error('rg:fk3', 'steady Newton solve failed'); end
c = min(max(c1, 0), 1);
end

function v = exStep(A, St, b, u, cp, c, ex)
%EXSTEP One step of sodium with Gaines-Thomas exchange (the step of rg_exchange):
%   A v + St q(v; c) = St [u + q(u; cp)] + b.
N = numel(u); rhs = St .* rg_gt(u, cp, ex) + St .* u + b; v = u + (c - cp); ok = false;
for it = 1:80
    [q, qu] = rg_gt(v, c, ex);
    F = A * v + St .* q - rhs;
    dv = -((A + spdiags(St .* qu, 0, N, N)) \ F);
    w = 1; f0 = max(abs(F));
    for ls = 1:30
        vn = v + w * dv; Fn = A * vn + St .* rg_gt(vn, c, ex) - rhs;
        if max(abs(Fn)) <= f0 * (1 + 1e-12) || max(abs(w * dv)) < 1e-15, break; end
        w = w / 2;
    end
    v = vn;
    if max(abs(w * dv)) < 1e-12, ok = true; break; end
end
if ~ok, error('rg:fk3', 'exchange step did not converge'); end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
