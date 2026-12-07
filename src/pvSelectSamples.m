function [ids, label, D] = pvSelectSamples(phys, spec, Dtarget)
% pvSelectSamples  Sample IDs (DBID) of a reference condition.
%
%   [ids, label, D] = pvSelectSamples(phys, spec, Dtarget)
%
% spec  a condition_unique name; a cell array of DBIDs; or 'auto' = chemostat
%       samples (glucose- or carbon-limited if limiting_nutrient says so) of the
%       condition whose mean dilution rate is closest to Dtarget
% label condition name(s) of the selected samples; D their mean dilution rate

    dbid = strtrim(pvText(pvPhysCol(phys, 'DBID')));
    cond = strtrim(pvText(pvPhysCol(phys, 'condition_unique')));
    mode = lower(strtrim(pvText(pvPhysCol(phys, 'growth_mode'))));
    Dr   = pvNum(pvPhysCol(phys, 'dilution_rate'));
    ids = {};  label = '';  D = NaN;
    if iscell(spec)
        ids = spec(:);
    elseif strcmpi(spec, 'auto')
        sel = contains(mode, 'chemo') & isfinite(Dr);
        lim = pvPhysCol(phys, 'limiting_nutrient', false);
        if ~isempty(lim)
            lim  = lower(pvText(lim));
            selC = sel & (contains(lim, 'glu') | contains(lim, 'carbon'));
            if any(selC), sel = selC; end                  % prefer glucose-limited chemostats
        end
        if ~any(sel), return; end
        cs = unique(cond(sel));
        Dm = cellfun(@(c) mean(Dr(sel & strcmp(cond, c))), cs);
        [~, b] = min(abs(Dm - Dtarget));
        ids = dbid(sel & strcmp(cond, cs{b}));
    else
        ids = dbid(strcmp(cond, spec));
        if isempty(ids)
            error('pvSelectSamples: condition ''%s'' not found. Available: %s', spec, ...
                strjoin(unique(cond(~strcmp(cond, '')))', ', '));
        end
    end
    [tf, loc] = ismember(ids, dbid);
    label = strjoin(unique(cond(loc(tf)))', '+');
    D = mean(Dr(loc(tf)), 'omitnan');
end
