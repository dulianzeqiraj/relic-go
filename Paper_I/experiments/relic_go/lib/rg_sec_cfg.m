function cfg = rg_sec_cfg()
%RG_SEC_CFG Parameters of the synthetic section (generic; typical values of a confined coastal sand aquifer).
cfg.L = 5000; cfg.D = 80; cfg.dx = 100; cfg.dz = 4;
cfg.K = 30; cfg.Klow = 3; cfg.low = [1000 3000 40 80];
cfg.aniso = 0.1; cfg.eps = 0.025; cfg.phi = 0.25; cfg.Dm = 1e-4; cfg.aL = 10; cfg.aT = 1;
cfg.Qin = 2.0; cfg.well = [1400 1600 8 28];
cfg.onset = 1965; cfg.dt = 365.25 / 4; cfg.t1 = 2030;
cfg.sched = [1965 0.5; 1975 1.0; 1990 1.6; 2010 0.8];      % pumping from year (m2/d per m of section)
cfg.crelic = 0.5;                                            % seawater fraction of the relic water at the onset
cfg.Cls = 19350; cfg.Clf = 30;                               % chloride of seawater and fresh water (mg/L)
end
