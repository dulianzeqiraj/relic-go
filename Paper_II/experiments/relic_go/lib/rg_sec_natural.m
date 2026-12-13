function c = rg_sec_natural(s, op)
%RG_SEC_NATURAL Steady natural state (no pumping): pseudo-transient march from fresh water, then a steady Newton solve.
c = zeros(op.N, 1);
for k = 1:60
    [c, in] = vdt_step(s, op, c, 3650, 0, c);
    if ~in.ok, error('df:natural', 'pseudo-transient step %d failed', k); end
end
[c, in] = vdt_step(s, op, c, Inf, 0, c);
if ~in.ok, error('df:natural', 'steady solve failed'); end
end
