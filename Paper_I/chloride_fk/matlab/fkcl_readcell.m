function Cc = fkcl_readcell(C, sheet)
%FKCL_READCELL  One worksheet of the Fushe-Kuqe workbook as a cell array.
%
%   Cc = FKCL_READCELL(C, sheet) reads the sheet with READCELL (MATLAB R2019b or
%   newer). Empty cells become [] and text stays char, so the result is the same
%   whichever reader is used. GNU Octave has no READCELL; there FKCL_XLSX reads the sheet from the
%   XML parts of the workbook.

    if exist('readcell', 'file') == 2 || exist('readcell', 'builtin') == 5
        Cc = readcell(C.xlsx, 'Sheet', sheet);
        for k = 1:numel(Cc)
            v = Cc{k};
            if (isobject(v) && ismissing(v)) || (isnumeric(v) && isempty(v))
                Cc{k} = [];
            elseif isstring(v)
                Cc{k} = char(v);
            end
        end
        return
    end
    Cc = fkcl_xlsx(C.xlsx, sheet);
end
