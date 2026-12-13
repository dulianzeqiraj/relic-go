function rg_exp_capsyn()
%RG_EXP_CAPSYN Synthetic test of Corollary 5 of Paper I: the two bounds on the sodium deviation, along the four
%   histories of rg_exp_exchange. (a) u^k <= c^k + E^k in every cell and step, with E^k from the chloride alone
%   (rg_cap); (b) the deviation in the sample is at most the sum of the falls weighted by the adjoint (rg_exchange).
%   Writes res_fk/syn_cap.json and out/log_capsyn.txt. Needs out/rg_truth.mat.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_capsyn.txt'), 'w'); T0 = tic;
T = load(fullfile(out, 'rg_truth.mat'), 'QM', 'a1');
B = rg_base(P.Q); N = B.op.N; nS = B.nS; ex = P.ex;
e0 = zeros(N, 1); e0(B.low) = P.amp * (1 - B.cn(B.low));
BM = rg_base(T.QM); BR = rg_base(P.QR); eR = zeros(N, 1); eR(BR.low) = 1 - BR.cn(BR.low);
Bs = {BM, B, BR, B};
Hs = {rg_history(BM, zeros(N, 1), 0, nS, P.dty), rg_history(B, e0, P.age, nS, P.dty), ...
      rg_history(BR, T.a1 * eR, P.ageR, nS, P.dty), rg_history(B, e0, P.age, 0, P.dty)};
R.names = {'seawater only', 'truth (mixed)', 'relic dominated', 'freshening only'};
R.viol = zeros(1, 4); R.E = zeros(1, 4); R.dmaxEnd = zeros(1, 4); R.direct = zeros(1, 4); R.fall = zeros(1, 4);
R.sample = zeros(1, 4); R.gapFall = zeros(1, 4);
for h = 1:4
    Bh = Bs{h}; Hh = Hs{h}; exh = ex; exh.cec = ex.cec * ones(N, 1); exh.cec(Bh.low) = P.exCecLow;
    M = rg_exchange(Bh, Hh, exh, Bh.o);
    [E, Ek] = rg_cap(Hh.c0, Hh.C, exh);
    D = M.U - Hh.C;                                         % deviation of every cell after every step
    R.viol(h) = max(max(bsxfun(@minus, D, Ek)));            % largest u - c - E^k: must not be positive
    R.E(h) = E; R.dmaxEnd(h) = max(D(:, end)); R.direct(h) = M.direct; R.fall(h) = M.fallBound; R.sample(h) = M.sample;
    R.gapFall(h) = M.fallBound - M.direct;
    say(lg, '%-16s: (a) largest u - c - E^k over cells and steps %+.2e; E^n %.4e against the largest deviation of a cell %.4e;\n   (b) deviation in the sample %+.4e <= bound by the falls %.4e (%+.4f and %.4f of the seawater sodium of the sample)\n', ...
        R.names{h}, R.viol(h), E, R.dmaxEnd(h), M.direct, M.fallBound, M.direct / M.sample, M.fallBound / M.sample);
end
R.ok = all(R.viol <= 1e-10) && all(R.gapFall >= -1e-12);
fid = fopen(fullfile(here, 'res_fk', 'syn_cap.json'), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
say(lg, 'both bounds hold: %d; done in %.0f s\n', R.ok, toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
