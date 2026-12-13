function p = fk_ncdf(u)
%FK_NCDF Standard normal distribution function.
p = 0.5 * erfc(-u / sqrt(2));
end
