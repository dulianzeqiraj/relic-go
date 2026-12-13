function Cc = fkcl_xlsx(file, sheet)
%FKCL_XLSX  One worksheet of an .xlsx file as a cell array, without READCELL.
%
%   Cc = FKCL_XLSX(file, sheet) reads the sheet called sheet. An .xlsx file is a zip archive of XML parts:
%   xl/workbook.xml names the sheets, xl/_rels/workbook.xml.rels gives the part of each sheet,
%   xl/sharedStrings.xml holds the text, and each worksheet lists its cells as <c r="B3" t="s"><v>..</v></c>.
%   The result starts at cell A1 and ends at the last cell that holds a value. Numbers come back as double,
%   text as char and empty cells as []. Base MATLAB and GNU Octave; used where READCELL is missing.

    persistent cache
    if isempty(cache), cache = struct('file', {}, 'dir', {}); end
    k = find(strcmp({cache.file}, file), 1);
    if isempty(k)
        dirx = tempname(); mkdir(dirx); unzip(file, dirx);
        cache(end + 1) = struct('file', file, 'dir', dirx); k = numel(cache);
    end
    dirx = cache(k).dir;

    wb = fileread(fullfile(dirx, 'xl', 'workbook.xml'));
    tags = regexp(wb, '<sheet\s[^>]*>', 'match');
    rid = '';
    for q = 1:numel(tags)
        if strcmp(xml_text(attr(tags{q}, 'name')), sheet), rid = attr(tags{q}, 'r:id'); break, end
    end
    if isempty(rid), error('fkcl:xlsx', 'sheet %s not found in %s', sheet, file); end
    rel = fileread(fullfile(dirx, 'xl', '_rels', 'workbook.xml.rels'));
    target = '';
    for t = regexp(rel, '<Relationship\s[^>]*>', 'match')
        if strcmp(attr(t{1}, 'Id'), rid), target = attr(t{1}, 'Target'); break, end
    end
    if target(1) == '/', part = fullfile(dirx, target(2:end)); else, part = fullfile(dirx, 'xl', target); end

    sst = {};
    fs = fullfile(dirx, 'xl', 'sharedStrings.xml');
    if exist(fs, 'file')
        si = regexp(fileread(fs), '<si>(.*?)</si>', 'tokens');
        sst = cell(numel(si), 1);
        for q = 1:numel(si)
            parts = regexp(si{q}{1}, '<t(?:\s[^>]*)?>(.*?)</t>', 'tokens');
            sst{q} = xml_text(strjoin(cellfun(@(c) c{1}, parts, 'UniformOutput', false), ''));
        end
    end

    xml = fileread(part);
    cells = regexp(xml, '<c\s([^>]*?)(?:/>|>(.*?)</c>)', 'tokens');
    R = zeros(numel(cells), 1); Cn = R; V = cell(numel(cells), 1);
    for q = 1:numel(cells)
        a = cells{q}{1}; body = '';
        if numel(cells{q}) > 1, body = cells{q}{2}; end
        ref = attr(['<c ' a], 'r');
        letters = ref(isletter(ref)); digits = ref(~isletter(ref));
        R(q) = str2double(digits);
        Cn(q) = sum((double(upper(letters)) - 64) .* 26 .^ (numel(letters) - 1:-1:0));
        typ = attr(['<c ' a], 't');
        v = regexp(body, '<v>(.*?)</v>', 'tokens', 'once');
        switch typ
            case 's'
                V{q} = sst{str2double(v{1}) + 1};
            case 'inlineStr'
                t = regexp(body, '<t(?:\s[^>]*)?>(.*?)</t>', 'tokens');
                V{q} = xml_text(strjoin(cellfun(@(c) c{1}, t, 'UniformOutput', false), ''));
            case {'str', 'e'}
                if isempty(v), V{q} = []; else, V{q} = xml_text(v{1}); end
            case 'b'
                V{q} = str2double(v{1});
            otherwise
                if isempty(v), V{q} = []; else, V{q} = str2double(v{1}); end
        end
        if ischar(V{q}) && isempty(V{q}), V{q} = []; end
    end
    has = ~cellfun(@isempty, V);
    Cc = cell(max([R(has); 0]), max([Cn(has); 0]));
    for q = find(has)'
        Cc{R(q), Cn(q)} = V{q};
    end
end

function v = attr(tag, name)
% value of the attribute name in an XML start tag ('' when absent)
    t = regexp(tag, ['\s' regexptranslate('escape', name) '="([^"]*)"'], 'tokens', 'once');
    if isempty(t), v = ''; else, v = t{1}; end
end

function s = xml_text(s)
% the five predefined entities and numeric character references
    [tok, pieces] = regexp(s, '&#(x?)([0-9a-fA-F]+);', 'tokens', 'split');
    if ~isempty(tok)
        out = pieces{1};
        for q = 1:numel(tok)
            if isempty(tok{q}{1}), code = str2double(tok{q}{2}); else, code = hex2dec(tok{q}{2}); end
            out = [out char(code) pieces{q + 1}]; %#ok<AGROW>
        end
        s = out;
    end
    s = strrep(strrep(strrep(strrep(strrep(s, '&lt;', '<'), '&gt;', '>'), '&quot;', '"'), '&apos;', ''''), '&amp;', '&');
end
