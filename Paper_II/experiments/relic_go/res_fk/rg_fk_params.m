function rg_fk_params()
%RG_FK_PARAMS Fushe-Kuqe: the parameters of the sections and of their calibration, for the table of
%   parameters of Paper II. Fixed parameters of the sections (fkcl_config.m), the four calibration targets and their
%   spreads (fkcl_config.m, fkcl_loglik.m), the prior of the calibrated parameters (fkcl_prior.m), the size of the
%   prior sample, the effective sample size of the importance weights and the 5th, 50th and 95th percentiles of
%   the posterior, for the sea boundary at the lagoon shore and at the open coast (res_fk/ens_open.json), and the
%   factors by which the ages of a fixed flow change for porosities of 0.15 and 0.35.
%   Writes res_fk/fk_params.json.
here = rg_setup(); C = fkcl_config();
J = jsondecode(fileread(fullfile(here, 'res_fk', 'ens_open.json')));
R = struct();
R.fixed = struct('phi', C.secPhi, 'aniso', C.secAniso, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, 'delta', C.delta, ...
                 'Clf', C.Cl_f);
R.targets = C.obs;
% prior of fkcl_prior.m: R log-normal (median, log sd), eta, b_c, b_e, L_B, ground and Cl_s uniform, w log-normal
R.prior = struct('R_med', 5e-4, 'R_logsd', 0.7, 'eta', [0.3 0.8], 'b_c', [180 200], 'b_e', [5 10], 'L_B', [12 20], ...
                 'ground', [0 5], 'w_med', 20, 'w_logsd', 0.6, 'Cl_s', [20500 22000], 'rhoF', C.rhoF);
P0 = fkcl_prior(struct('Nz', 1, 'Lgam', 1), 20000, 1);          % a draw checks the ranges above
assert(all(P0.eta >= 0.3 & P0.eta <= 0.8) && all(P0.b_c >= 180 & P0.b_c <= 200) && all(P0.L_B >= 12 & P0.L_B <= 20));
R.phiRange = [0.15 0.35];                                    % porosity of gravel and sand, for the scaling of the ages
R.phiScale = R.phiRange / C.secPhi;                         % ages at a fixed flow scale with the porosity
R.N = double(J.N); R.ess = [J.lagoon.ess, J.open.ess];
R.post = J.lagoon.params; R.postOpen = J.open.params; R.postSummary = J.lagoon.post; R.postSummaryOpen = J.open.post;
fid = fopen(fullfile(here, 'res_fk', 'fk_params.json'), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
fprintf('ESS %s of %d\n', mat2str(round(R.ess)), R.N);
end
