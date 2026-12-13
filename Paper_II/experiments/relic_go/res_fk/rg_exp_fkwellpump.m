function rg_exp_fkwellpump(tag)
%RG_EXP_FKWELLPUMP Fushe-Kuqe, section A-A', one posterior member: pumping alone at the wells of the
%   1999 profile. A line of wells at the mapped distance of wells 345, 388 and 505 pumps from the depth interval of
%   the first gravel layer at a constant rate from 1965 to 1999. For each well: the rate that brings the lower limit
%   of the chloride class of 1999 to the pumped water, the head at the top of the aquifer, and the response to the
%   rates of the scan. Writes res_fk/fk_wellpump_<tag>.json and out/log_fkwellpump_<tag>.txt.
here = rg_setup(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, ['log_fkwellpump_', tag, '.txt']), 'w'); T0 = tic;
F = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
names = {'345', '388', '505'}; k3 = [2 3 4]; dist = 1000 * F.profEns.dist(:)'; ztop = F.profile.wtop(k3)'; zbot = F.profile.wbase(k3)';
Sobs = fk_obs(); CLS = Sobs.CLS; CLF = Sobs.CLF; lim = [500 400 300]; Gt = (lim - CLF) / (CLS - CLF); hw = 150;
Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
n = 136; dts = 365.25 / 4 * ones(1, n); mgrid = [0.1 0.2 0.4 0.8 1.6 3.2 6.4];
res = struct('name', {}, 'dist', {}, 'ztop', {}, 'zbot', {}, 'target', {}, 'nat', {}, 'mult', {}, 'Qw', {}, 'sample', {}, 'h0', {}, 'hMin', {}, 'hEnd', {}, ...
    'grid', {}, 'gridSample', {}, 'gridHead', {}, 'evals', {}, 'Qin', {});
for w = 1:numel(names)
    B = rg_fk_section(tag, [dist(w) - hw, dist(w) + hw, ztop(w) - g0, zbot(w) - g0]); cn = B.cn; o = B.o; Qin = B.Z.Qin;
    topc = find(abs(B.xs - dist(w)) <= hw & B.zs - B.top < 5); h0 = vdt_flux(B.op, cn, 0); h0 = mean(h0(topc));
    nat = o' * cn; gs = nan(1, numel(mgrid)); gh = nan(1, numel(mgrid));
    r = struct('name', names{w}, 'dist', dist(w), 'ztop', ztop(w), 'zbot', zbot(w), 'target', Gt(w), 'nat', nat, 'mult', 0, 'Qw', 0, 'sample', nat, 'h0', h0, ...
        'hMin', h0, 'hEnd', h0, 'grid', mgrid, 'gridSample', gs, 'gridHead', gh, 'evals', 0, 'Qin', Qin);
    if nat < Gt(w)
        a = 0; fa = nat; b = NaN; fb = NaN; ne = 0;
        for i = 1:numel(mgrid)
            [v, hm] = marchHead(B, cn, dts, mgrid(i) * Qin, o, topc); ne = ne + 1; gs(i) = v; gh(i) = hm;
            if ~isfinite(v), break; end
            if v >= Gt(w), b = mgrid(i); fb = v; break; else, a = mgrid(i); fa = v; end
        end
        m = NaN;
        if isfinite(b)
            best = b; dbest = abs(log(fb / Gt(w)));
            for it = 1:12
                t = (log(Gt(w)) - log(max(fa, 1e-300))) / (log(fb) - log(max(fa, 1e-300))); t = min(max(t, 0.1), 0.9);
                if mod(it, 3) == 0, t = 0.5; end
                x = a + t * (b - a); v = marchHead(B, cn, dts, x * Qin, o, topc); ne = ne + 1;
                if ~isfinite(v), break; end
                if abs(log(v / Gt(w))) < dbest, best = x; dbest = abs(log(v / Gt(w))); end
                if abs(v - Gt(w)) < 5e-3 * Gt(w), break; end
                if v >= Gt(w), b = x; fb = v; else, a = x; fa = v; end
            end
            m = best; [v, hm, he] = marchHead(B, cn, dts, m * Qin, o, topc); r.sample = v; r.hMin = hm; r.hEnd = he;
        else
            r.sample = NaN; r.hMin = NaN; r.hEnd = NaN;
        end
        r.mult = m; r.Qw = m * Qin; r.evals = ne; r.gridSample = gs; r.gridHead = gh;
    end
    res(end + 1) = r; %#ok<AGROW>
    say(lg, 'member %s, well %s at %.0f m, %.1f-%.1f m below ground: natural %.3e, target %.5f (%d mg/L); pumping %.3f of the inflow (%.2f m2/d) gives %.5f by 1999; head at the top %.2f m naturally, lowest %.2f, in 1999 %.2f; %d marches\n   scan %s: samples %s; lowest heads %s\n', ...
        tag, names{w}, dist(w), ztop(w), zbot(w), nat, Gt(w), lim(w), r.mult, r.Qw, r.sample, h0, r.hMin, r.hEnd, r.evals, mat2str(mgrid), mat2str(gs, 3), mat2str(gh, 3));
end
J = struct('tag', tag, 'res', res, 'lim', lim, 'Gt', Gt);
fid = fopen(fullfile(here, 'res_fk', ['fk_wellpump_', tag, '.json']), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function [v, hm, he] = marchHead(B, cn, dts, Qw, o, topc)
%MARCHHEAD Coupled march from the natural state at a constant pumping rate: sample at the end, lowest and last head.
v = NaN; hm = NaN; he = NaN; c = cn; hh = zeros(1, numel(dts));
try
    for k = 1:numel(dts)
        cold = c; [c, in] = vdt_step(B.s, B.op, cold, dts(k), Qw, cold);
        if ~in.ok || any(~isfinite(c)), return; end
        h = vdt_flux(B.op, c, Qw); hh(k) = mean(h(topc));
    end
    v = o' * c; hm = min(hh); he = hh(end);
catch
    v = NaN;
end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
