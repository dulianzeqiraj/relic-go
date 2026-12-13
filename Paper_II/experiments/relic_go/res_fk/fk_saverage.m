function c = fk_saverage(z1, z2, zeta, w)
%FK_SAVERAGE Mean seawater fraction over a screen from depth z1 to z2 (m below sea level, positive down) for an
%   interface at depth zeta with transition half-width w: the mean of Phi((z - zeta)/w), in closed form
%   (w/L) [G((z2 - zeta)/w) - G((z1 - zeta)/w)] with G(u) = u Phi(u) + phi(u), as in the chloride study.
G = @(u) u .* (0.5 * erfc(-u / sqrt(2))) + exp(-0.5 * u.^2) / sqrt(2 * pi);
L = max(z2 - z1, 1e-9);
c = w ./ L .* (G((z2 - zeta) ./ w) - G((z1 - zeta) ./ w));
end
