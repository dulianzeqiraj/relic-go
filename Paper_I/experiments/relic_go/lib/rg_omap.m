function m = rg_omap(varargin)
%RG_OMAP Ordered map for RG_JSON: rg_omap(key1, value1, key2, value2, ...), keys of any text.
%   rg_omap(m, key, value) appends to an existing map (or replaces the value of an existing key).
if nargin >= 1 && isstruct(varargin{1})
    m = varargin{1}; args = varargin(2:end);
else
    m = struct('omap_keys_', {{}}, 'omap_vals_', {{}}); args = varargin;
end
for q = 1:2:numel(args)
    k = find(strcmp(m.omap_keys_, args{q}), 1);
    if isempty(k), m.omap_keys_{end + 1} = args{q}; m.omap_vals_{end + 1} = args{q + 1};
    else, m.omap_vals_{k} = args{q + 1}; end
end
end
