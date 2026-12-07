function v = pvPhysValues(phys, ids, cols)
% pvPhysValues  Mean measured physiology over the samples ids.
%
%   v = pvPhysValues(phys, ids, cols)
%
% cols  struct: field = quantity, value = column name in the physiology file,
%       e.g. struct('glucose', 'qGlucose', 'ethanol', 'qEtOH')
% v     same fields, mean over the samples (missing values ignored); NaN if
%       the column is not in the file or has no value for these samples.
%       Values as in the file (no change of sign or units).

    dbid = strtrim(pvText(pvPhysCol(phys, 'DBID')));
    sel  = ismember(dbid, ids);
    f = fieldnames(cols);
    for k = 1:numel(f)
        col = pvPhysCol(phys, cols.(f{k}), false);
        if isempty(col), v.(f{k}) = NaN; continue; end
        val = pvNum(col);
        v.(f{k}) = mean(val(sel), 'omitnan');
        if ~any(sel), v.(f{k}) = NaN; end
    end
end
