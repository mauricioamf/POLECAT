function c = pvText(col)
% pvText  Any table column as a column cell array of char ('' for missing).
    s = string(col);  s(ismissing(s)) = "";
    c = cellstr(s(:));
end
