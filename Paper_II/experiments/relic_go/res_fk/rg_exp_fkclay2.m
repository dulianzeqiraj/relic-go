function rg_exp_fkclay2()
%RG_EXP_FKCLAY2 Fushe-Kuqe, Step 3 of Paper II: the clay release against the time since the stretch
%   emerged and against a vertical flow through the clay.
%   (A) Corollary 2 on the 1999 profile (wells 355 and 388, short and long scale) for T equal to the time since
%       the sea left well 388 at the long-term rates of the shore, 2.6 and 1.7 m/y: release term for the three
%       clays, stored term of a stretch that held seawater, and both limits as a share of the inflow of the median
%       member. Before that time the stretch lay under the sea and carried no seaward flow.
%   (B) A layer of clay of thickness b between the gravel and the water table, with a head difference dh across
%       it, for vertical conductivities K' of 1e-6, 1e-5 and 1e-4 m/d: Darcy flux q = K' dh / b, the Peclet
%       number of the layer q b / (phi_c D_p), and the ratio of q to the diffusive release velocity
%       phi_c sqrt(D_p / (pi t)) at 2000 years. The release of a half-space that starts at the concentration C0,
%       with c = 0 at the face and a uniform flow of pore velocity u = q / phi_c towards the face (leakage into
%       the gravel, u > 0) or away from it (u < 0),
%           J(t) = phi_c C0 [ sqrt(D/(pi t)) exp(-u^2 t/(4 D)) + (u/2) erfc(-u sqrt(t)/(2 sqrt(D))) ],
%       is integrated over 2000 years and over the time since the stretch emerged, and compared with that of
%       diffusion alone (u = 0).
%   Writes res_fk/fkclay2.json and out/log_fkclay2.txt.
here = rg_setup(); out = fullfile(here, 'out');
lg = fopen(fullfile(out, 'log_fkclay2.txt'), 'w');
F = jsondecode(fileread(fullfile(here, 'res_fk', 'fk_fig.json')));
c = F.twosec; pr = F.profile; YEAR = 365.25;
phic = c.phic(:)'; Dp = c.Dp(:)'; nf = double(c.nf); C0 = 1; dc = c.dc; Qcal = c.Qcal; dx = c.dx(:)'; pore = c.pore(:)';
rates = [2.6 1.7];                                         % m/y, long-term advance of the shore (Section 5.1)
x388 = [pr.wx(pr.wname == 388), pr.wx2(pr.wname == 388)]; x355 = [pr.wx(pr.wname == 355), pr.wx2(pr.wname == 355)];
Tem = 1000 * x388(1) ./ rates; Tem355 = 1000 * x355(1) ./ rates;    % years since the sea left the wells (short scale)
R = struct('rates', rates, 'Tem388', Tem, 'Tem355', Tem355, 'Qcal', Qcal);
% ---------------------------------------------------------------- (A) Corollary 2 at the time since emergence
rel = zeros(2, 3, 2); sto = zeros(2, 2); fresh = rel; sea = rel;       % scale x clay x rate
for a = 1:2
    for r = 1:2
        T = Tem(r) * YEAR; sto(a, r) = pore(a) / (dc * T);
        for k = 1:3
            rel(a, k, r) = 2 * nf * phic(k) * C0 * dx(a) / dc * sqrt(Dp(k) / (pi * T));
            fresh(a, k, r) = rel(a, k, r) / Qcal; sea(a, k, r) = (rel(a, k, r) + sto(a, r)) / Qcal;
        end
    end
end
R.release = rel; R.stored = sto; R.shareFresh = fresh; R.shareSea = sea;
say(lg, '(A) time since the sea left well 388 at %s m/y: %s y (well 355: %s y)\n', mat2str(rates), mat2str(round(Tem)), mat2str(round(Tem355)));
for r = 1:2
    say(lg, '    T = %.0f y, short scale: release %s m2/d, stored %.3f m2/d; limit over the median inflow, fresh stretch %s, stretch with seawater %s\n', ...
        Tem(r), mat2str(squeeze(rel(1, :, r)), 3), sto(1, r), mat2str(squeeze(fresh(1, :, r)), 3), mat2str(squeeze(sea(1, :, r)), 3));
end
% ---------------------------------------------------------------- (B) vertical flow through the clay
Kv = [1e-6 1e-5 1e-4]; dh = 6; b = 35; t2 = 2000;                  % m/d, m, m, y
q = Kv * dh / b;                                                    % m/d
Pe = zeros(3, 3); vr = Pe; ratDown = zeros(3, 3, 2); ratUp = ratDown; Ts = [t2, Tem(1)];
for k = 1:3
    D = Dp(k);
    for i = 1:3
        u = q(i) / phic(k);
        Pe(k, i) = q(i) * b / (phic(k) * D);
        vr(k, i) = q(i) / (phic(k) * sqrt(D / (pi * t2 * YEAR)));
        for j = 1:2
            T = Ts(j) * YEAR; m0 = 2 * phic(k) * C0 * sqrt(D * T / pi);
            ratDown(k, i, j) = relInt(u, D, T, phic(k), C0) / m0;
            ratUp(k, i, j) = relInt(-u, D, T, phic(k), C0) / m0;
        end
    end
end
R.Kv = Kv; R.dh = dh; R.b = b; R.q = q; R.Pe = Pe; R.velRatio = vr; R.T = Ts; R.ratDown = ratDown; R.ratUp = ratUp;
say(lg, '(B) Darcy flux for K'' = %s m/d, %g m across %g m: %s m/d\n', mat2str(Kv), dh, b, mat2str(q, 3));
for k = 1:3
    say(lg, '    clay %d: Peclet of the layer %s; flux over the diffusive release velocity at %g y %s; release over %g y relative to diffusion, leakage into the gravel %s, flow away from it %s; over %.0f y %s and %s\n', ...
        k, mat2str(Pe(k, :), 3), t2, mat2str(vr(k, :), 3), t2, mat2str(squeeze(ratDown(k, :, 1)), 3), mat2str(squeeze(ratUp(k, :, 1)), 3), ...
        Ts(2), mat2str(squeeze(ratDown(k, :, 2)), 3), mat2str(squeeze(ratUp(k, :, 2)), 3));
end
fid = fopen(fullfile(here, 'res_fk', 'fkclay2.json'), 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);
fclose(lg);
end

function m = relInt(u, D, T, phi, C0)
%RELINT Release of the half-space over [0, T] (per unit area): integral of J(t) dt, by the substitution t = s^2.
J = @(s) phi * C0 * (2 * sqrt(D / pi) * exp(-u^2 * s.^2 / (4 * D)) + u * s .* erfc(-u * s / (2 * sqrt(D))));
m = quadgk(J, 0, sqrt(T), 'RelTol', 1e-10, 'AbsTol', 0);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
