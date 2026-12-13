function rg_exp_fkwells()
%RG_EXP_FKWELLS Fushe-Kuqe: the natural state of the three sections at the wells of the transect and
%   of the 1999 profile (positions and depths read from the maps), for comparison with the measured chloride.
%   For each well: mean seawater fraction over the depth interval and its largest value there, within 150 m of
%   the mapped distance; the same with the well moved 500 and 1000 m towards the shore, and with the sea boundary
%   at the open coast (the well then lies farther from the boundary by the distance between the two shores).
%   Writes res_fk/fk_wellsec.json and out/log_fkwells.txt.
here = rg_setup(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, 'log_fkwells.txt'), 'w');
F = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
names = {'P6', 'P8', 'P10', 'P12', 'P17', '345', '388', '505'}; nw = numel(names);
dist = 1000 * [F.pwells.dist(:)', F.profEns.dist(:)'];
k3 = [2 3 4];                                                   % wells 345, 388, 505 in the profile arrays
ztop = [nan(1, 5), F.profile.wtop(k3)']; zbot = [F.pwells.depth(:)', F.profile.wbase(k3)'];
obs = [F.pwells.cl(:)', 500 400 300];                           % measured chloride, or lower class limit (mg/L)
Sobs = fk_obs(); CLS = Sobs.CLS; CLF = Sobs.CLF; hw = 150; tags = {'p05', 'p50', 'p95'};
far = round(1000 * (F.shore.distSea - F.shore.dist)); shifts = [0 500 1000 -far];   % the last: boundary at the open coast
J = struct('names', {names}, 'dist', dist, 'obs', obs, 'shifts', shifts, 'zbot', zbot);
for t = 1:3
    Z0 = load(fullfile(out, ['fk_section_', tags{t}, '.mat'])); g0 = Z0.ground;
    B = rg_fk_section(tags{t}); cn = B.cn; vol = B.op.store; zc = B.zs + g0;      % depth below ground of the cell centres
    mean_ = nan(numel(shifts), nw); max_ = mean_; top_ = nan(1, nw);
    for w = 1:nw
        for sft = 1:numel(shifts)
            xw = dist(w) - shifts(sft); col = abs(B.xs - xw) <= hw;
            if ~any(col), continue; end
            if sft == 1, top_(w) = mean(B.top(col)) + g0; end
            z0 = ztop(w); if isnan(z0), z0 = mean(B.top(col)) + g0; end
            k = col & zc >= z0 - 2.5 & zc <= zbot(w) + 2.5;
            if ~any(k), continue; end
            mean_(sft, w) = sum(vol(k) .* cn(k)) / sum(vol(k)); max_(sft, w) = max(cn(k));
        end
    end
    J.(tags{t}) = struct('mean', mean_, 'max', max_, 'top', top_, 'clMean', CLF + mean_ * (CLS - CLF), 'clMax', CLF + max_ * (CLS - CLF));
    fprintf(lg, 'member %s (top of the aquifer at the wells %s m below ground)\n', tags{t}, mat2str(top_, 3));
    for sft = 1:numel(shifts)
        fprintf(lg, '   moved %5d m towards the shore: chloride (mg/L), mean over the interval %s; largest %s\n', shifts(sft), ...
            mat2str(round(CLF + mean_(sft, :) * (CLS - CLF))), mat2str(round(CLF + max_(sft, :) * (CLS - CLF))));
    end
end
fprintf(lg, 'wells %s at %s m from the model shore; measured or lower class limit %s mg/L\n', strjoin(names, ', '), mat2str(round(dist)), mat2str(obs));
fid = fopen(fullfile(here, 'res_fk', 'fk_wellsec.json'), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid); fclose(lg);
end
