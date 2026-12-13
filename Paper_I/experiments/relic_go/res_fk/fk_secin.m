function sec = fk_secin(m, p, shore)
%FK_SECIN Inputs of the variable-density section A-A' (y = 36.5 km) for one member p of the areal model m, cut from
%   the shore given (km): column edges xe and layer edges ze (m), aquifer top and bottom of every column (m below
%   ground), horizontal conductivity Kcol (m/d), freshwater inflow Qin (m2/d, the discharge of the areal model to
%   the sea on the rows within 1 km of the section), length L (m), the initial seawater fraction c (the sharp
%   interface of the member smeared by its half-width), h = 0, the member's parameters, and the toe of the deep
%   wedge of the areal model, toe_strack (m from the shore). Columns of 100 m, layers of 5 m, as in the study.
Y_SEC = 36.5; DXS = 100; DZS = 5;
j = round(Y_SEC / m.dx) + 1;
o = fkcl_model_run(m, p); K = p.eta * m.Kidw .* exp(p.theta(m.zone));
rows = find(m.seac & abs(m.cy - Y_SEC) <= 1.0);
sel = ismember(m.sea_idx, rows);
q_sea = K(m.sea_idx(sel)) .* m.sea_cond(sel) .* o.phi(m.sea_idx(sel));
Qin = sum(q_sea) / (numel(rows) * m.dxm);
cells = find(m.valid & m.aj == j);
[~, s] = sort(m.cx(cells)); cells = cells(s);
L = (m.cx(cells(end)) + 0.5 * m.dx - shore) * 1000;
nx = round(L / DXS); xe = linspace(0, L, nx + 1); xc_km = shore + 0.5 * (xe(2:end) + xe(1:end - 1)) / 1000;
left = m.cx(cells) - 0.5 * m.dx;
k = sum(left(:) < xc_km, 1);                             % columns of the areal grid that begin west of each centre
near = cells(min(max(k, 1), numel(cells)));
top = o.d(near)'; bot = o.d(near)' + o.B(near)';
ze = 0:DZS:ceil(max(bot) / DZS) * DZS;
zc = 0.5 * (ze(2:end) + ze(1:end - 1))';
c0 = 0.5 * (1 + erf((zc - o.zeta(near)') / (p.w * sqrt(2))));
wedge = o.wedge(cells);
if any(wedge), toe = (max(m.cx(cells(wedge))) + 0.5 * m.dx - shore) * 1000; else, toe = 0; end
sec = struct('xe', xe, 'ze', ze, 'top', top, 'bot', bot, 'Kcol', K(near)', 'Qin', Qin, 'L', L, 'c', c0, ...
             'h', zeros(size(c0)), 'eta', p.eta, 'b_c', p.b_c, 'R', p.R, 'w', p.w, 'ground', p.ground, ...
             'Cl_s', p.Cl_s, 'toe_strack', toe, 'shore', shore);
end
