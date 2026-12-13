function rg_exp_fk3flushq(tag, qm, label)
%RG_EXP_FK3FLUSHQ Fushe-Kuqe, section A-A', one posterior member: natural flushing by the coupled
%   variable-density model at a constant inflow that is a multiple qm of the calibrated one, from an aquifer filled
%   with seawater, against the frozen cap of the same flow. Sampled in the three depth bands at the mapped distance
%   of the central well. For every multiple: the natural state, the cap of the frozen flow (envelope: seawater on
%   top of the natural state of that flow), the excess of the coupled run over the natural state, and the times at
%   which each falls below the part that the calibrated wedge leaves open and below fixed levels.
%   Writes res_fk/fk3_flushq_<tag>_<label>.json and out/log_fk3flushq_<tag>_<label>.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, ['log_fk3flushq_', tag, '_', label, '.txt']), 'w'); T0 = tic;
Gobs = P.G340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
J0 = jsondecode(fileread(fullfile(here, 'res_fk', ['fk2_', tag, '.json'])));
nat0 = J0.nat(:)'; need = max(Gobs - nat0, 0);
levels = [1e-2 3e-3 1e-3]; ages = 0:4000; nA = numel(ages);
R = struct('tag', tag, 'qm', qm, 'need', need, 'levels', levels, 'bands', bands);
res = struct('q', {}, 'Qin', {}, 'nat', {}, 'efold', {}, 'Tf', {}, 'Tc', {}, 'over', {}, 'TfL', {}, 'TcL', {}, 'overL', {}, 'steps', {}, 'fails', {}, 'years', {}, 't', {}, 'ex', {}, 'capAt', {});
for a = 1:numel(qm)
    B = rg_fk_section(tag, [xw - hw, xw + hw, bands(2, 1) - g0, bands(2, 2) - g0], qm(a));
    s = B.s; op = B.op; N = op.N; cn = B.cn;
    O = zeros(N, nb);
    for b = 1:nb, k = find(B.xs >= xw - hw & B.xs <= xw + hw & B.zs >= bands(b, 1) - g0 & B.zs <= bands(b, 2) - g0); O(k, b) = 1 / numel(k); end
    nat = (O' * cn)';
    F = rg_frozen(s, op, cn, 0, P.dty); E = rg_principal(F.T, op.store, 0);
    G = rg_aged(F, O, ages); cap = zeros(nA, nb); eb = 1 - cn;
    for b = 1:nb, cap(:, b) = squeeze(G(:, b, :))' * eb; end
    [tt, cc, info] = flush(s, op, ones(N, 1), O, nat, min([need(need > 0), levels]) / 2, 4000);
    ex = cc - nat(:);                                         % excess over the natural state of this flow
    r = struct('q', qm(a), 'Qin', B.Qin, 'nat', nat, 'efold', E.efold, 'Tf', nan(1, nb), 'Tc', nan(1, nb), 'over', nan(1, nb), ...
               'TfL', nan(numel(levels), nb), 'TcL', nan(numel(levels), nb), 'overL', nan(numel(levels), nb), ...
               'steps', info.steps, 'fails', info.fails, 'years', tt(end), 't', tt(1:5:end), 'ex', ex(:, 1:5:end), 'capAt', cap([1 51 101 201 301 501 1001], :));
    for b = 1:nb
        if need(b) > 0
            r.Tf(b) = lastAbove(ages, cap(:, b)', need(b)); r.Tc(b) = lastAbove(tt, ex(b, :), need(b)); r.over(b) = r.Tc(b) / r.Tf(b) - 1;
        end
        for l = 1:numel(levels)
            r.TfL(l, b) = lastAbove(ages, cap(:, b)', levels(l)); r.TcL(l, b) = lastAbove(tt, ex(b, :), levels(l)); r.overL(l, b) = r.TcL(l, b) / r.TfL(l, b) - 1;
        end
    end
    res(end + 1) = r; %#ok<AGROW>
    say(lg, 'member %s, inflow %.2f of the calibrated one (%.3f m2/d): natural %s, e-folding time %.1f y\n   part left open by the calibrated wedge %s: frozen cap of this flow %s y, coupled run %s y, longer by %s\n', ...
        tag, qm(a), B.Qin, mat2str(nat, 3), E.efold, mat2str(need, 3), mat2str(r.Tf), mat2str(round(r.Tc)), mat2str(r.over, 3));
    for l = 1:numel(levels)
        say(lg, '   level %.0e: frozen %s y, coupled %s y, longer by %s\n', levels(l), mat2str(r.TfL(l, :)), mat2str(round(r.TcL(l, :))), mat2str(r.overL(l, :), 3));
    end
    say(lg, '   %d steps, %d halved, %.0f y simulated (%.0f s so far)\n', info.steps, info.fails, tt(end), toc(T0));
end
R.res = res;
fid = fopen(fullfile(here, 'res_fk', ['fk3_flushq_', tag, '_', label, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function T = lastAbove(t, v, level)
%LASTABOVE Time after which the series stays below the level (linear interpolation in the logarithm of the value).
k = find(v >= level, 1, 'last');
if isempty(k), T = 0; elseif k == numel(t), T = Inf;
else
    a = log(max(v(k), 1e-300)); b = log(max(v(k + 1), 1e-300)); f = (a - log(level)) / max(a - b, 1e-300);
    T = t(k) + min(max(f, 0), 1) * (t(k + 1) - t(k));
end
end

function [tt, cc, info] = flush(s, op, c, O, nat, stopAt, tmax)
%FLUSH Natural flushing by the coupled model from the state c; time steps grow to one year (two after 400 years,
%   five after 1500). Stops when the excess over the natural state is below stopAt in every band.
t = 0; dt = 5; k = 0; fails = 0; tt = 0; cc = O' * c;
while t < tmax * 365.25
    [c1, in] = vdt_step(s, op, c, dt, 0, c);
    if in.ok && all(isfinite(c1))
        c = c1; t = t + dt; k = k + 1; tt(end + 1) = t / 365.25; cc(:, end + 1) = O' * c; %#ok<AGROW>
        cap = 365.25; if t > 400 * 365.25, cap = 2 * 365.25; end, if t > 1500 * 365.25, cap = 5 * 365.25; end
        dt = min(dt * 1.3, cap);
        if all(cc(:, end) - nat(:) < stopAt), break; end
    else
        dt = dt / 2; fails = fails + 1;
        if dt < 1e-3, error('rg:fk3', 'flushing step failed at %.1f y', t / 365.25); end
    end
end
info.steps = k; info.fails = fails;
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
