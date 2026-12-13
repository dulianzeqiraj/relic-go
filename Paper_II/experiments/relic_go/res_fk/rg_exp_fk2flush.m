function rg_exp_fk2flush()
%RG_EXP_FK2FLUSH Fushe-Kuqe, section A-A', three posterior members (the position is read from the maps).
%   Natural flushing by the coupled variable-density model from an aquifer filled with seawater, sampled in the
%   three depth bands at the mapped distance of the central well, against the frozen caps of rg_exp_fk2:
%   how much longer than the cap the observed fraction persists when the relic is dense.
%   Writes res_fk/fk2_flush.json and out/log_fk2flush.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_fk2flush.txt'), 'w'); T0 = tic;
Gobs = P.G340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1); tags = {'p05', 'p50', 'p95'};
R = struct('Gobs', Gobs, 'xw', xw, 'hw', hw, 'bands', bands, 'tags', {tags});
for m = 1:numel(tags)
    tag = tags{m}; Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
    J = jsondecode(fileread(fullfile(here, 'res_fk', ['fk2_', tag, '.json'])));
    for b = 1:nb
        Bb = rg_fk_section(tag, [xw - hw, xw + hw, bands(b, 1) - g0, bands(b, 2) - g0]);
        if b == 1, B = Bb; O = zeros(B.op.N, nb); nat = zeros(1, nb); end
        O(:, b) = Bb.o; nat(b) = Bb.o' * Bb.cn;
    end
    assert(max(abs(nat(:) - J.nat(:))) < 1e-12, 'screens differ from those of rg_exp_fk2');
    frozen = nan(1, nb); for b = 1:nb, v = J.Tstar(b); if iscell(v), v = v{1}; end, if ~isempty(v) && isfinite(v), frozen(b) = v; end, end
    watch = nat < Gobs; r = struct('nat', nat, 'frozen', frozen, 'coupled', nan(1, nb), 'over', nan(1, nb), 'steps', 0, 'fails', 0, 'years', 0, 'tail', nan(1, nb));
    if any(watch)
        [tt, cc, info] = flush(B.s, B.op, ones(B.op.N, 1), O, watch, Gobs, 3000);
        r.steps = info.steps; r.fails = info.fails; r.years = tt(end);
        for b = find(watch)
            k = find(cc(b, :) >= Gobs, 1, 'last');
            if isempty(k), r.coupled(b) = 0; elseif k == numel(tt), r.coupled(b) = Inf; else, r.coupled(b) = tt(k + 1); end
            r.over(b) = r.coupled(b) / frozen(b) - 1; r.tail(b) = cc(b, end);
        end
        r.t = tt(1:4:end); r.c = cc(:, 1:4:end);
    end
    R.(tag) = r;
    say(lg, 'member %s: natural %s; frozen cap %s y; coupled, from an aquifer filled with seawater %s y (%d steps, %d halved, %.0f y simulated; last values %s); longer by %s\n', ...
        tag, mat2str(nat, 3), mat2str(frozen), mat2str(round(r.coupled)), r.steps, r.fails, r.years, mat2str(r.tail, 3), mat2str(r.over, 3));
end
fid = fopen(fullfile(here, 'res_fk', 'fk2_flush.json'), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function [tt, cc, info] = flush(s, op, c, O, watch, Gobs, tmax)
%FLUSH Natural flushing by the coupled model from the state c; time steps grow to one year (two after 300 years,
%   five after 1500). Stops 150 years after the last watched screen has fallen below the observed fraction.
t = 0; dt = 5; k = 0; fails = 0; tt = 0; cc = O' * c; tlast = 0;
while t < tmax * 365.25
    [c1, in] = vdt_step(s, op, c, dt, 0, c);
    if in.ok && all(isfinite(c1))
        c = c1; t = t + dt; k = k + 1; tt(end + 1) = t / 365.25; cc(:, end + 1) = O' * c; %#ok<AGROW>
        if any(cc(watch, end) >= Gobs), tlast = tt(end); end
        cap = 365.25; if t > 300 * 365.25, cap = 2 * 365.25; end, if t > 1500 * 365.25, cap = 5 * 365.25; end
        dt = min(dt * 1.3, cap);
        if tt(end) > tlast + 150, break; end
    else
        dt = dt / 2; fails = fails + 1;
        if dt < 1e-3, error('rg:fk2', 'flushing step failed at %.1f y', t / 365.25); end
    end
end
info.steps = k; info.fails = fails;
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
