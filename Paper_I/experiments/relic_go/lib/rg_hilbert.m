function [d, lo, hi, ilo, ihi] = rg_hilbert(x, y)
%RG_HILBERT Hilbert projective distance of two positive vectors and the range of their ratio.
%   d = log(max(x./y)) - log(min(x./y)); lo, hi = min and max of x./y with the cells ilo, ihi where they occur.
r = x ./ y;
[lo, ilo] = min(r); [hi, ihi] = max(r);
d = log(hi) - log(lo);
end
