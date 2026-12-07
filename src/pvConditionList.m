function [C, T] = pvConditionList(phys, massCols, rules, measCols)
% pvConditionList  Conditions of the physiology file and whether they can be
% simulated (Sim 7 PART 3; the same rules as Sim 6).
%
%   [C, T] = pvConditionList(phys, massCols, rules, measCols)
%
% One condition per condition_unique (samples = its DBIDs; replicates are
% averaged later). Skipped, with the reason:
%   condition_unique matching rules.skipPattern (not growth on glucose; the
%     physiology file has no carbon-source column)
%   nitrogen source (column rules.nitrogenCol) not matching rules.nitrogenPattern
%   chemostat without dilution rate, or whose limiting nutrient (column
%     rules.limitationCol) does not match rules.carbonLimPattern
%   growth mode neither batch nor chemostat (fed-batch included)
%   no proteomics sample (massCols = sample IDs of the mass file)
% A missing column or an empty entry does not skip a condition.
%
% measCols  struct of measured physiology columns (as cfg.pv_physCols),
%           averaged over the samples into C(i).meas (pvPhysValues)
% C         struct array: name, ids, mode, isChemo, D, nitrogen, limitation,
%           meas, reason ('' = simulated)
% T         table of all conditions

    dbid = strtrim(pvText(pvPhysCol(phys, 'DBID')));
    cond = strtrim(pvText(pvPhysCol(phys, 'condition_unique')));
    gmod = lower(strtrim(pvText(pvPhysCol(phys, 'growth_mode'))));
    Dr   = pvNum(pvPhysCol(phys, 'dilution_rate'));
    nitr = physText(phys, rules.nitrogenCol);
    limN = physText(phys, rules.limitationCol);

    names = unique(cond(~strcmp(cond, '')), 'stable');
    C = struct('name', names, 'ids', [], 'mode', '', 'isChemo', false, 'D', NaN, ...
               'nitrogen', '', 'limitation', '', 'meas', [], 'reason', '');
    for i = 1:numel(names)
        sel = strcmp(cond, names{i});
        C(i).ids        = dbid(sel);
        C(i).mode       = joinUnique(gmod(sel));
        C(i).D          = mean(Dr(sel), 'omitnan');
        C(i).nitrogen   = joinUnique(nitr(sel));
        C(i).limitation = joinUnique(limN(sel));
        C(i).meas       = pvPhysValues(phys, C(i).ids, measCols);
        C(i).isChemo    = contains(C(i).mode, 'chemo');
        isBatch = contains(C(i).mode, 'batch') && ~contains(C(i).mode, 'fed');
        r = '';
        if ~isempty(regexpi(names{i}, rules.skipPattern, 'once'))
            r = 'condition name matches the skip pattern';
        elseif ~isempty(C(i).nitrogen) && isempty(regexpi(C(i).nitrogen, rules.nitrogenPattern, 'once'))
            r = sprintf('nitrogen source %s', C(i).nitrogen);
        elseif C(i).isChemo && ~isfinite(C(i).D)
            r = 'chemostat without dilution rate';
        elseif C(i).isChemo && ~isempty(C(i).limitation) && ...
                isempty(regexpi(C(i).limitation, rules.carbonLimPattern, 'once'))
            r = sprintf('chemostat limited by %s', C(i).limitation);
        elseif ~C(i).isChemo && ~isBatch
            r = sprintf('growth mode %s', C(i).mode);
        elseif ~any(ismember(massCols, C(i).ids))
            r = 'no proteomics sample';
        end
        C(i).reason = r;
    end

    n = numel(C);
    f = fieldnames(measCols);
    T = table({C.name}', cellfun(@(c) strjoin(c(:)', ','), {C.ids}', 'UniformOutput', false), ...
        {C.mode}', [C.D]', {C.nitrogen}', {C.limitation}', cellfun(@isempty, {C.reason})', {C.reason}', ...
        'VariableNames', {'condition', 'samples', 'growthMode', 'D', 'nitrogen', 'limitation', 'kept', 'reason'});
    for k = 1:numel(f)
        v = nan(n, 1);
        for i = 1:n, v(i) = C(i).meas.(f{k}); end
        T.(measCols.(f{k})) = v;
    end
end

function c = physText(T, name)
% text column, or '' for every row if the column is missing
    col = pvPhysCol(T, name, false);
    if isempty(col), c = repmat({''}, height(T), 1); else, c = strtrim(pvText(col)); end
end

function s = joinUnique(c)
% distinct non-empty entries, joined with '+'
    c = unique(c(~strcmp(c, '')));
    s = strjoin(c(:)', '+');
end
