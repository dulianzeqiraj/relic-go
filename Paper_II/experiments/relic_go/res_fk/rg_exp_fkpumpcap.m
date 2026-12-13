function rg_exp_fkpumpcap(tag)
%RG_EXP_FKPUMPCAP Fushe-Kuqe, section A-A', one posterior member: the survival cap of Step 2 with the
%   abstraction that preceded the sample. Theorem 1 pulls the sample back through the flows of every step; here
%   the 36 yearly steps from 1965 to 2001 carry the pumping of the case of Paper I that gives the observed
%   fraction in each band by abstraction alone (constant rate from 1965, res_fk/fk2_<tag>.json), at the frozen
%   natural state, and the steps before 1965 the natural flow. The cap of a relic of the strength of seawater
%   that was emplaced m years before 2001 is compared with that of the natural flow alone, and the largest age
%   at which it still supplies the part that the natural wedge leaves open is given for both.
%   Writes res_fk/fkpumpcap_<tag>.json and out/log_fkpumpcap_<tag>.txt.
here = rg_setup(); P = rg_par(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, ['log_fkpumpcap_', tag, '.txt']), 'w'); T0 = tic;
K = jsondecode(fileread(fullfile(here, 'res_fk', ['fk2_', tag, '.json'])));
xw = K.xw; hw = K.hw; bands = K.bands; nb = size(bands, 1); g0 = K.ground; Gobs = K.Gobs;
nP = 36; ages = 0:3000; R = struct('tag', tag, 'years', nP, 'bands', bands);
mult = nan(1, nb); Tn = nan(1, nb); Tp = Tn; need = Tn; ratio = nan(nb, 4); rAges = [100 200 300 500];
for b = 1:nb
    pm = K.pm(arrayfun(@(r) r.band == b && strcmp(r.shape, 'constant 1965-2001'), K.pm));
    if isempty(pm) || ~pm.needed, continue; end
    B = rg_fk_section(tag, [xw - hw, xw + hw, bands(b, 1) - g0, bands(b, 2) - g0]);
    s = B.s; op = B.op; cn = B.cn; O = B.o; eb = 1 - cn; need(b) = max(Gobs - O' * cn, 0); mult(b) = pm.mult;
    Fn = rg_frozen(s, op, cn, 0, P.dty); Fp = rg_frozen(s, op, cn, pm.mult * B.Qin, P.dty);
    Gn = rg_aged(Fn, O, ages); capN = squeeze(Gn(:, 1, :))' * eb;
    gp = rg_aged(Fp, O, nP); gp = gp(:, 1, end);                  % the sample pulled back through the pumped years
    Gp = rg_aged(Fn, gp, ages(1:end - nP)); capP = [squeeze(rg_aged(Fp, O, 0:nP - 1))' * eb; squeeze(Gp)' * eb];
    k = find(capN >= need(b), 1, 'last'); if ~isempty(k), Tn(b) = ages(k); end
    k = find(capP >= need(b), 1, 'last'); if ~isempty(k), Tp(b) = ages(k); end
    for a = 1:numel(rAges), ratio(b, a) = capP(rAges(a) + 1) / max(capN(rAges(a) + 1), realmin); end
    say(lg, '%s band %d: pumping %.3f of the inflow for %d years; part needed %.5f; largest age natural %g y, with the pumping %g y; cap with pumping over cap without at %s y: %s (%.0f s)\n', ...
        tag, b, pm.mult, nP, need(b), Tn(b), Tp(b), mat2str(rAges), mat2str(ratio(b, :), 3), toc(T0));
end
R.mult = mult; R.need = need; R.Tnat = Tn; R.Tpump = Tp; R.ratioAges = rAges; R.ratio = ratio;
fid = fopen(fullfile(here, 'res_fk', ['fkpumpcap_', tag, '.json']), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
