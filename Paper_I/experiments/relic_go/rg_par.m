function P = rg_par()
%RG_PAR Parameters of the synthetic test of RELIC-GO (one place for every number that the experiments share).
P.Q = 0.86;                  % freshwater inflow of the truth (m2/d)
P.amp = 0.3;                 % relic of the truth: seawater fraction of the water left in the slow zone
P.age = 300;                 % years between the emplacement of the relic and the onset of pumping (1965)
P.dty = 365.25;              % step of the natural flushing (d)
P.ages = 0:1000;             % ages for the survival weights (years)
P.amps = [0.02 0.1 0.3 1.0]; % relic strengths of the variable-density check
P.Rf = [2 5];                % retardation factor of the exchanging marker: aquifer, slow zone
P.eps37 = 0.002;             % relative deficit of the diffusion coefficient of 37Cl against 35Cl
P.halfLoss = 200;            % half-life (years) of the first-order loss in the slow zone (a reducing zone)
P.QR = 1.5; P.ageR = 60;     % relic-only alternative: inflow (m2/d) and age (years)
P.Qfam = [0.80 0.83 0.86 0.90 0.95 1.00 1.10 1.20 1.35 1.50 1.75 2.00 2.50 3.00];   % inflow family (m2/d)
P.minAges = [0 25 50 100 150 200 300 400 500 750 1000];
P.QA = 2.0;               % inflow of the section with a layer of very low permeability (m2/d)
P.seed = 20261208;
% sodium with Gaines-Thomas exchange against the lumped divalent cations (Theorem 2 of Paper I): generic fresh water and seawater
P.ex = struct('Naf', 0.5, 'Nas', 470, 'Nf', 5.5, 'Ns', 596.6, 'K', 0.4, 'cec', 60);   % meq/L; K on the molar scale; cec per litre of pore water
P.exCecLow = 300;            % exchange capacity of the slow zone (meq per litre of pore water)
P.exBad = struct('Naf', 8.0, 'Nas', 470, 'Nf', 8.4, 'Ns', 596.6, 'K', 0.4, 'cec', 60);  % soft sodium-rich fresh water: hypothesis (E2) fails
% family of flows of the robust cap (Theorem 2 of Paper II): natural flows for these inflows (m2/d)
P.Qrob = [0.80 0.86 1.00 1.20 1.50];
% silt-clay layers of the Fushe-Kuqe application (Proposition 3 of Paper II): three cases (low, central, generous)
P.clayPhi = [0.34 0.45 0.61];             % porosity (range of silt and clay samples, central value between the two means)
P.clayDp = [1.5e-10 5e-10 1.3e-9] * 86400;   % pore diffusion coefficient of chloride (m2/d); generous = free water at 25 C times porosity^0.9
P.clayAges = [500 2000 6000 10000];       % years since the marine conditions ended
P.clayAlpha = [1.0012 1.0027];            % ratio of the diffusion coefficients of 35Cl and 37Cl (range of field fits)
P.G340 = 0.0186;                          % seawater fraction of the sample of the central well
end
