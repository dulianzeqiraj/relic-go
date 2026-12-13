function [G, info] = rg_aged(F, O, ages)
%RG_AGED Survival weights: the functionals O pulled back through m steps of a stationary flushing operator.
%   G = RG_AGED(F, O, ages) with F from rg_frozen (finite step) and O (N x nO, columns = non-negative functionals of
%   the field at the end of the ageing) returns G (N x nO x numel(ages)) with G(:, j, k) = (M')^ages(k) O(:, j),
%   M = A^-1 diag(S): the weight of every cell of a field emplaced ages(k) steps earlier. ages: increasing integers.
N = size(O, 1); nO = size(O, 2);
[L, U, P, Q] = lu(F.A');                       % P A' Q = L U
G = zeros(N, nO, numel(ages)); g = O; k = 1; info.min = zeros(1, numel(ages));
for m = 0:ages(end)
    if m == ages(k)
        G(:, :, k) = g; info.min(k) = min(g(:)); k = k + 1;
        if k > numel(ages), break; end
    end
    g = bsxfun(@times, F.S, Q * (U \ (L \ (P * g))));
end
end
