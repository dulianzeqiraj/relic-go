function s = rg_json(v, file, style)
%RG_JSON JSON text of a MATLAB value; with a second argument the text is also written to that file.
%   Unlike JSONENCODE it keeps the order of the keys of an ordered map (RG_OMAP, for keys that are not valid
%   field names, such as well numbers), writes every double to the 17 significant digits that restore it, and
%   tells integers from reals the way the readers expect:
%     double scalar         real number (always with a decimal point or an exponent; NaN and Inf as NaN, Infinity)
%     int32, int64, ...     integer;  logical: true / false;  char: string;  [] : null;  {} : empty list
%     vector                list;  matrix: list of rows;  cell array: list of its elements
%     struct                object with the fields in order;  struct array: list of objects
%   RG_JSON(v, file, 'plain') writes doubles as JSONENCODE does, for files assembled from files that JSONENCODE
%   wrote: a whole number as an integer, NaN and Inf as null. A value wrapped as struct('rg_plain_', {x}) is
%   written that way inside a file written in the default style.
    global RG_JSON_PLAIN_
    if nargin < 1, error('rg_json: no value'); end
    RG_JSON_PLAIN_ = nargin > 2 && strcmp(style, 'plain');
    s = enc(v);
    if nargin > 1 && ~isempty(file)
        fid = fopen(file, 'w', 'n', 'UTF-8'); fprintf(fid, '%s', s); fclose(fid);
    end
end

function s = enc(v)
    global RG_JSON_PLAIN_
    if isstruct(v) && isscalar(v) && isfield(v, 'rg_plain_') && numel(fieldnames(v)) == 1
        was = RG_JSON_PLAIN_; RG_JSON_PLAIN_ = true; s = enc(v.rg_plain_); RG_JSON_PLAIN_ = was; return
    end
    if isstruct(v) && isscalar(v) && isfield(v, 'omap_keys_')
        k = v.omap_keys_; x = v.omap_vals_; p = cell(1, numel(k));
        for q = 1:numel(k), p{q} = [str(k{q}) ': ' enc(x{q})]; end
        s = ['{' strjoin(p, ', ') '}'];
    elseif isstruct(v)
        if numel(v) ~= 1
            p = arrayfun(@(e) enc(e), v, 'UniformOutput', false); s = ['[' strjoin(p(:)', ', ') ']']; return
        end
        f = fieldnames(v); p = cell(1, numel(f));
        for q = 1:numel(f), p{q} = [str(f{q}) ': ' enc(v.(f{q}))]; end
        s = ['{' strjoin(p, ', ') '}'];
    elseif iscell(v)
        p = cellfun(@enc, v(:)', 'UniformOutput', false); s = ['[' strjoin(p, ', ') ']'];
    elseif ischar(v)
        s = str(v);
    elseif isempty(v)
        s = 'null';
    elseif islogical(v)
        t = {'false', 'true'}; s = arr(v, @(x) t{x + 1});
    elseif isinteger(v)
        s = arr(v, @(x) sprintf('%d', x));
    else
        s = arr(double(v), @num);
    end
end

function s = arr(v, f)
    if isscalar(v), s = f(v); return, end
    if isvector(v)
        p = arrayfun(f, v(:)', 'UniformOutput', false); s = ['[' strjoin(p, ', ') ']']; return
    end
    r = cell(1, size(v, 1));
    for i = 1:size(v, 1), r{i} = arr(v(i, :), f); end
    s = ['[' strjoin(r, ', ') ']'];
end

function s = num(x)
    global RG_JSON_PLAIN_
    if RG_JSON_PLAIN_
        if ~isfinite(x), s = 'null'; return, end
        if x == round(x) && abs(x) < 2^53, s = sprintf('%d', x); return, end
    end
    if isnan(x), s = 'NaN'; return, end
    if isinf(x), if x > 0, s = 'Infinity'; else, s = '-Infinity'; end, return, end
    for d = 15:17
        s = sprintf('%.*g', d, x);
        if str2double(s) == x, break, end
    end
    if ~any(s == '.' | s == 'e' | s == 'n' | s == 'N'), s = [s '.0']; end
end

function s = str(t)
    t = strrep(strrep(t, '\', '\\'), '"', '\"');
    t = strrep(strrep(strrep(t, sprintf('\n'), '\n'), sprintf('\r'), '\r'), sprintf('\t'), '\t');
    s = ['"' t '"'];
end
