function E = fk_ens(name)
%FK_ENS Calibrated ensemble of the chloride model, with the sea boundary at the shore of the lagoon (name = 'lagoon',
%   the calibration of the chloride study) or at the open coast ('open').
%   The 20 000 prior draws of the chloride study (chloride_fk/results/calib_prior_draws.csv) are run with the areal
%   model (fk_areal), summarised (fkcl_summaries) and weighted by the likelihood of the documented facts
%   (fkcl_loglik). The 2000 members are a systematic resample of the weights: member k is the first draw whose
%   cumulative weight reaches (u + k - 1)/2000. For the lagoon the resample is that of the chloride study
%   (chloride_fk/results/post_idx.csv). The open coast takes the same uniform number u, so that both posteriors are
%   resampled alike (u is kept in res_fk/members.json; the function checks that it reproduces the resample of the
%   study).
%   Fields: m (model), P (draws), S (summaries), names, ll, w (weights), ess, u, uint (interval of u that
%   reproduces the study), idx (members, indices into P), Pm (parameters of the members). The summaries are kept in out/fk_calib_<name>.mat.
here = fileparts(fileparts(mfilename('fullpath')));
C = fkcl_config();
N = 20000; M = 2000;
E.m = fk_areal(strcmp(name, 'open'));
E.P = fkcl_prior(E.m, N, 'stored');
cache = fullfile(here, 'out', ['fk_calib_' name '.mat']);
if exist(cache, 'file')
    Z = load(cache); E.S = Z.S; E.names = Z.names;
else
    mk = [];
    for i = 1:N
        o = fkcl_model_run(E.m, fkcl_member(E.P, i));
        [s, names, mk] = fkcl_summaries(E.m, o, mk);
        if i == 1, S = zeros(N, numel(s)); end
        S(i, :) = s;
    end
    E.S = S; E.names = names;
    if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
    save('-v7', cache, 'S', 'names');
end
E.ll = fkcl_loglik(C, E.S);
w = exp(E.ll - max(E.ll)); E.w = w / sum(w); E.ess = 1 / sum(E.w.^2);
% the uniform of the resample of the chloride study (res_fk/members.json): it must lie in the interval of u that
% reproduces the resample of the study, and the open coast is resampled with it
L = fk_ens_lagoon_w(here, name, E);
c = cumsum(L.w); i0 = L.idx;                                 % 1-based members of the study
lo = max(M * [0; c(i0(i0 > 1) - 1)] - [0; find(i0 > 1) - 1]);
hi = min(M * c(i0) - (0:M - 1)');
lo = max(lo, 0); hi = min(hi, 1 - eps);
J = jsondecode(fileread(fullfile(here, 'res_fk', 'members.json'))); u = J.u;
if ~(lo <= u && u <= hi), error('fk:ens', 'the stored uniform lies outside the interval that reproduces the resample of the study'); end
E.u = u; E.uint = [lo hi];
if ~isequal(systematic(L.w, M, u), i0), error('fk:ens', 'the resample of the chloride study is not reproduced'); end
if strcmp(name, 'lagoon'), E.idx = i0; else, E.idx = systematic(E.w, M, u); end
fn = fieldnames(E.P);
for q = 1:numel(fn), E.Pm.(fn{q}) = E.P.(fn{q})(E.idx, :); end
end

function idx = systematic(w, M, u)
c = cumsum(w); idx = zeros(M, 1); n = numel(c);
for k = 1:M
    j = find(c >= (u + k - 1) / M, 1, 'first');
    if isempty(j), j = n; end
    idx(k) = j;
end
end

function L = fk_ens_lagoon_w(here, name, E)
% weights of the lagoon calibration and the resample of the chloride study
if strcmp(name, 'lagoon')
    L.w = E.w;
else
    Z = load(fullfile(here, 'out', 'fk_calib_lagoon.mat'));
    ll = fkcl_loglik(fkcl_config(), Z.S); w = exp(ll - max(ll)); L.w = w / sum(w);
end
X = fkcl_readnum(fullfile(fileparts(fileparts(here)), 'chloride_fk', 'results', 'post_idx.csv'));
L.idx = X(1:2000);
end
