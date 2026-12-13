function rg_exp_fkshift()
%RG_EXP_FKSHIFT Fushe-Kuqe: the natural state of the three sections in the three depth bands against the
%   distance from the model shore. Used for the size of the lag of a wedge behind a shore that moves: with the
%   shore a distance d farther inland, a steady wedge would hold at the well what the present one holds at the
%   distance 2050 - d. Writes res_fk/fk_shift.json and out/log_fkshift.txt.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_fkshift.txt'), 'w'); T0 = tic;
tags = {'p05', 'p50', 'p95'}; bands = [40 60; 60 90; 90 120]; xw = 2050; hw = 150; xd = 350:100:2050;
J = struct('xd', xd, 'bands', bands, 'xw', xw, 'hw', hw, 'Gobs', P.G340);
for t = 1:3
    Z0 = load(fullfile(out, ['fk_section_', tags{t}, '.mat'])); g0 = Z0.ground;
    B = rg_fk_section(tags{t}); cn = B.cn; f = zeros(numel(xd), 3); vol = B.op.store;
    for b = 1:3
        for i = 1:numel(xd)
            k = abs(B.xs - xd(i)) <= hw & B.zs + g0 >= bands(b, 1) & B.zs + g0 <= bands(b, 2);
            if any(k), f(i, b) = sum(vol(k) .* cn(k)) / sum(vol(k)); else, f(i, b) = NaN; end
        end
    end
    % velocity of the pore water: inflow over the saturated thickness and the porosity at the well columns
    col = abs(B.xs - xw) <= hw; thick = mean(B.bot(col) - B.top(col));
    J.(tags{t}) = struct('f', f, 'Qin', B.Qin, 'thick', thick);
    fprintf(lg, 'member %s: inflow %.3f m2/d, thickness at the well %.0f m\n', tags{t}, B.Qin, thick);
    for b = 1:3, fprintf(lg, '   band %d-%d m: natural fraction at %s m from the shore: %s\n', bands(b, 1), bands(b, 2), mat2str(xd), mat2str(f(:, b)', 3)); end
    fprintf('member %s done (%.0f s)\n', tags{t}, toc(T0));
end
fid = fopen(fullfile(here, 'res_fk', 'fk_shift.json'), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
fprintf(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end
