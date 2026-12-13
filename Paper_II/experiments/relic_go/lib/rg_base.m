function B = rg_base(Qin, opt)
%RG_BASE Synthetic section of RELIC-GO: grid, operators, natural state, pumping history and sample times.
%   B = RG_BASE(Qin) builds the synthetic confined coastal section (rg_sec_cfg: 5 km x 80 m, cells of
%   100 m x 4 m, a slow zone of 3 m/d inside 30 m/d, wells 1.4-1.6 km from the shore) for the freshwater inflow Qin
%   (m2/d), its natural steady state and the quarterly pumping history from 1965 to 2026.5. The sample is the pumped
%   water of mid-2001 (step B.nS); the later sample of mid-2026 (step B.nF) is the goal of the predictions.
%   opt.Klow, opt.low, opt.dz, opt.Dm change the slow zone, the layer thickness and the diffusion coefficient.
%   Fields: s, op, cfg, cn, dts, Qws, yr, nT, nS, nF, low (logical, slow zone), o (sample functional), xs, zs.
if nargin < 2, opt = struct(); end
cfg = rg_sec_cfg(); cfg.Qin = Qin; cfg.tS = 2026.5;
fn = fieldnames(opt);
for k = 1:numel(fn), cfg.(fn{k}) = opt.(fn{k}); end
B = rg_sec_base(cfg);
B.nS = find(abs(B.yr - 2001.5) < 1e-6); B.nF = find(abs(B.yr - 2026.5) < 1e-6);
B.Cl = @(c) cfg.Clf + (cfg.Cls - cfg.Clf) * c;
end
