function rg_exp_chord()
%RG_EXP_CHORD Linear model of Corollary 2 of Paper I fitted to the Gaines-Thomas isotherm, for the histories of Table 3 of Paper I.
%   The retardation factor of each zone is 1 plus the chord slope of the isotherm q*(c) over the mixing range
%   0 <= c <= 1, so that the linear model stores the same sodium between fresh water and seawater as the isotherm.
%   The four histories are those of rg_exp_exchange. Writes res_fk/syn_chord.json and out/log_chord.txt.
%   Needs out/rg_truth.mat and out/rg_exchange.mat.
here = rg_setup(); out = fullfile(here, 'out'); P = rg_par();
lg = fopen(fullfile(out, 'log_chord.txt'), 'w'); T0 = tic;
T = load(fullfile(out, 'rg_truth.mat'), 'QM', 'a1');
X = load(fullfile(out, 'rg_exchange.mat'), 'id');
B = rg_base(P.Q); N = B.op.N; nS = B.nS;

% chord slopes of q* over the mixing range, aquifer and slow zone
ex = P.ex; exL = ex; exL.cec = P.exCecLow;
q = rg_gt([0; 1], [0; 1], ex); qL = rg_gt([0; 1], [0; 1], exL);
R.chord = [1 + q(2) - q(1), 1 + qL(2) - qL(1)];

% the four histories of rg_exp_exchange
e0 = zeros(N, 1); e0(B.low) = P.amp * (1 - B.cn(B.low));
BM = rg_base(T.QM); BR = rg_base(P.QR); eR = zeros(N, 1); eR(BR.low) = 1 - BR.cn(BR.low);
Bs = {BM, B, BR, B};
Hs = {rg_history(BM, zeros(N, 1), 0, nS, P.dty), rg_history(B, e0, P.age, nS, P.dty), ...
      rg_history(BR, T.a1 * eR, P.ageR, nS, P.dty), rg_history(B, e0, P.age, 0, P.dty)};
R.names = {'seawater only', 'truth (mixed)', 'relic dominated', 'freshening only'};
R.relChord = zeros(1, 4); R.relLinear = zeros(1, 4); R.rel = zeros(1, 4);
for h = 1:4
    Bh = Bs{h}; Hh = Hs{h};
    Rf = R.chord(1) * ones(N, 1); Rf(Bh.low) = R.chord(2);
    ML = rg_marker(Bh, Hh, struct('R', Rf), Bh.o); R.relChord(h) = ML.direct / ML.sample;
    R.relLinear(h) = X.id(h).relLinear; R.rel(h) = X.id(h).rel;
    say(lg, '%-16s: isotherm %+.5f, linear R = %g/%g %+.5f, linear R from the chord %.3f/%.3f %+.5f of the seawater sodium of the sample\n', ...
        R.names{h}, R.rel(h), P.Rf(1), P.Rf(2), R.relLinear(h), R.chord(1), R.chord(2), R.relChord(h));
end
R.Rf = P.Rf;
fid = fopen(fullfile(here, 'res_fk', 'syn_chord.json'), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
say(lg, 'done in %.0f s\n', toc(T0)); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
