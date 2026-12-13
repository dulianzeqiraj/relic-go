function R = rg_slab(t, b, De, phic, nterm)
%RG_SLAB Diffusive release of a relic from a low-permeability layer whose faces are kept fresh.
%   Layer of thickness b (m), storage porosity phic, effective diffusion coefficient De (m2/d; porosity times pore
%   diffusion coefficient), filled at t = 0 with relic water of concentration one; both faces at zero afterwards.
%   R.J      flux through one face (m/d per unit concentration):  (4 De / b) sum_k exp(-(2k+1)^2 t / tau)
%   R.Jhalf  the same for a half-space, sqrt(phic De / (pi t)): an upper bound of R.J at every time
%   R.left   fraction of the relic still in the layer:  (8/pi^2) sum_k exp(-(2k+1)^2 t / tau) / (2k+1)^2
%   R.cum    relic released through one face up to time t (m per unit concentration): phic b (1 - R.left) / 2
%   R.cumHalf  the same for a half-space, 2 sqrt(phic De t / pi): an upper bound of R.cum at every time
%   R.tau    b^2 phic / (pi^2 De), the time constant of the slowest mode (d)
if nargin < 5, nterm = 2000; end
tau = b^2 * phic / (pi^2 * De); t = t(:)'; k = (0:nterm - 1)'; m2 = (2 * k + 1).^2;
E = exp(-m2 * (t / tau));
R.J = (4 * De / b) * sum(E, 1);
R.left = (8 / pi^2) * sum(bsxfun(@rdivide, E, m2), 1);
R.Jhalf = sqrt(phic * De ./ (pi * t));
R.cumHalf = 2 * sqrt(phic * De * t / pi);
R.tau = tau;
% for t << tau the series converges slowly: use the image (half-space) form there
early = t < 0.05 * tau;
if any(early)
    te = t(early); n = (1:50)';
    corr = 1 + 2 * sum(bsxfun(@times, (-1).^n, exp(-bsxfun(@rdivide, (n * b).^2 * phic, 4 * De * te))), 1);
    R.J(early) = sqrt(phic * De ./ (pi * te)) .* corr;
end
R.cum = phic * b * (1 - R.left) / 2;
R.cum(early) = min(R.cum(early), R.cumHalf(early));
end
