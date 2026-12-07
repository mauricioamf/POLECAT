function col = pvPhysCol(T, name, required)
% pvPhysCol  Column of a table by name (case-insensitive, byte-order mark ignored).
%
%   col = pvPhysCol(T, name)            error if missing
%   col = pvPhysCol(T, name, false)     [] if missing
    if nargin < 3, required = true; end
    names = strtrim(erase(T.Properties.VariableNames, char(65279)));
    i = find(strcmpi(names, name), 1);
    if isempty(i)
        if required, error('pvPhysCol: column %s not found.', name); end
        col = [];
        return
    end
    col = T{:, i};
end
