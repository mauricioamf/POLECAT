function v = pvNum(col)
% pvNum  Any table column as a column of doubles (NaN for empty or text).
    if isnumeric(col), v = double(col(:)); else, v = str2double(string(col(:))); end
end
