function rg_exp_fk2rob(tag, qm, label)
%RG_EXP_FK2ROB Fushe-Kuqe, mapped position of the central well: cap of a family of inflows (Theorem 2 of Paper II) and bound for
%   a shore that moved seaward (Corollary 1 of Paper II), for the inflow multiples qm. Writes res_fk/fk2rob_<tag>_<label>.json.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, ['log_fk2rob_', tag, '_', label, '.txt']), 'w'); T0 = tic;
Gobs = P.G340; xw = 2050; hw = 150; bands = [40 60; 60 90; 90 120]; nb = size(bands, 1);
Z0 = load(fullfile(out, ['fk_section_', tag, '.mat'])); g0 = Z0.ground;
Bs = cell(1, nb); nat = zeros(1, nb);
for b = 1:nb, Bs{b} = rg_fk_section(tag, [xw - hw, xw + hw, bands(b, 1) - g0, bands(b, 2) - g0]); nat(b) = Bs{b}.o' * Bs{b}.cn; end
B = Bs{2}; N = B.op.N; cn = B.cn; Qin = B.Z.Qin; store = B.op.store; need = max(Gobs - nat, 0);
O = zeros(N, nb); for b = 1:nb, O(:, b) = Bs{b}.o; end
ages = 0:3000; nA = numel(ages); nQ = numel(qm); LA = cell(nQ, 4); LT = cell(nQ, 4); Sq = zeros(N, nQ); cmin = cn; cmax = cn; ef = zeros(1, nQ); natq = zeros(nQ, nb);
for a = 1:nQ
    if qm(a) == 1, Ba = B; else, Ba = rg_fk_section(tag, [xw - hw, xw + hw, bands(2, 1) - g0, bands(2, 2) - g0], qm(a)); end
    Fa = rg_frozen(Ba.s, Ba.op, Ba.cn, 0, P.dty); Sq(:, a) = Fa.S; cmin = min(cmin, Ba.cn); cmax = max(cmax, Ba.cn); natq(a, :) = (O' * Ba.cn)';
    [LA{a, 1}, LA{a, 2}, LA{a, 3}, LA{a, 4}] = lu(Fa.A); [LT{a, 1}, LT{a, 2}, LT{a, 3}, LT{a, 4}] = lu(Fa.A');
    Ea = rg_principal(Fa.T, store, 0); ef(a) = Ea.efold;
    say(lg, 'inflow %.2f of the member (%.2f m2/d): natural fraction at the screens %s, e-folding time %.1f y\n', qm(a), qm(a) * Qin, mat2str(natq(a, :), 3), ef(a));
end
ebar = 1 - cmin; gB = O; e = ebar; GB = zeros(N, nA, nb); EB = zeros(N, nA); GB(:, 1, :) = O; EB(:, 1) = e;
hiB = nan(nA, nb); loB = nan(nA, nb); hiF = nan(nA, 1);
for m = 2:nA
    cg = zeros(N, nb, nQ); ce = zeros(N, nQ);
    for a = 1:nQ
        cg(:, :, a) = bsxfun(@times, Sq(:, a), LT{a, 4} * (LT{a, 2} \ (LT{a, 1} \ (LT{a, 3} * gB))));
        ce(:, a) = LA{a, 4} * (LA{a, 2} \ (LA{a, 1} \ (LA{a, 3} * (Sq(:, a) .* e))));
    end
    gn = max(cg, [], 3); en = max(ce, [], 2);
    for b = 1:nb, ok = gB(:, b) > 1e-200; hiB(m, b) = max(gn(ok, b) ./ gB(ok, b)); loB(m, b) = min(gn(ok, b) ./ gB(ok, b)); end
    ok = e > 1e-200; hiF(m) = max(en(ok) ./ e(ok));
    gB = gn; e = en; GB(:, m, :) = reshape(gB, N, 1, nb); EB(:, m) = e;
end
capSplit = zeros(nA, nb); Trob = nan(1, nb);
for b = 1:nb
    Cross = GB(:, :, b)' * EB;
    for m = 0:nA - 1, capSplit(m + 1, b) = min(diag(fliplr(Cross(1:m + 1, 1:m + 1)))); end
    if need(b) == 0, Trob(b) = Inf; else, k = find(capSplit(:, b) >= need(b), 1, 'last'); if isempty(k), Trob(b) = 0; elseif k == nA, Trob(b) = Inf; else, Trob(b) = ages(k); end, end
end
ix = [1 51 101 201 301 501 1001 2001 3001];
say(lg, 'family %s: cap at %s y: shallow %s; middle %s; deep %s\n   relic needed %s; largest age for any sequence of the family %s y; yearly factor of the backward envelope within [%s, %s], forward at most %.6f; e-folding time of the envelope at most %s y\n', ...
    mat2str(qm), mat2str(ages(ix)), mat2str(capSplit(ix, 1)', 3), mat2str(capSplit(ix, 2)', 3), mat2str(capSplit(ix, 3)', 3), mat2str(need, 3), mat2str(Trob), ...
    mat2str(loB(end, :), 7), mat2str(hiB(end, :), 7), hiF(end), mat2str(round(-1 ./ log(min(hiB(end, :), 1 - 1e-12)))));
ws = [1 1.7 2.5 2.6 5 10 25 50 100]; shoreB = zeros(numel(ws), nb);
for b = 1:nb
    supG = GB(:, :, b); for m = nA - 1:-1:1, supG(:, m) = max(supG(:, m), supG(:, m + 1)); end
    for i = 1:numel(ws), mi = min(floor(B.xs / ws(i)), nA - 1) + 1; shoreB(i, b) = sum(ebar .* supG(sub2ind([N nA], (1:N)', mi))); end
end
say(lg, 'shore moving seaward at %s m/y: bound of the relic part, shallow %s; middle %s; deep %s\n', mat2str(ws), mat2str(shoreB(:, 1)', 3), mat2str(shoreB(:, 2)', 3), mat2str(shoreB(:, 3)', 3));
J = struct('tag', tag, 'qm', qm, 'ef', ef, 'natq', natq, 'need', need, 'Trob', Trob, 'ages', ages(ix), 'cap', capSplit(ix, :), 'hiB', hiB(end, :), 'loB', loB(end, :), 'hiF', hiF(end), ...
           'ws', ws, 'shore', shoreB, 'capAll', capSplit(1:10:end, :), 'agesAll', ages(1:10:end), 'toeRange', [min(cmin), max(cmax)]);
fid = fopen(fullfile(here, 'res_fk', ['fk2rob_', tag, '_', label, '.json']), 'w'); fprintf(fid, '%s', jsonencode(J)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
