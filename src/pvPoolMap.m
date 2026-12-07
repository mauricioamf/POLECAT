function PM = pvPoolMap(D, model, compMap)
% pvPoolMap  Data compartments -> model compartments -> compartment pools.
%
%   PM = pvPoolMap(D, model, compMap)
%
% D        pvLoadData output
% model    a compartment model (phiPools, ec.genes)
% compMap  {pattern, model compartment} rows: regular expressions, case-
%          insensitive, first match wins; no match = left out
%
% PM.pNames, PM.phi          pools and phi as written into S (model.phiPools.phi)
% PM.mapTbl                  data compartment, model compartment, pool
% PM.ratPool                 pool index of each ProMassRatio row (0 = left out)
% PM.genes, PM.genePools     model enzymes (ec.genes) and their pools from the
%                            annotation (empty = not annotated to a mapped pool)

    P = model.phiPools;
    PM.pNames = P.names(:);
    PM.phi    = cellfun(@(n) P.phi.(n), PM.pNames);
    nPool     = numel(PM.pNames);
    poolOfComp = @(c) find(cellfun(@(mem) any(strcmp(mem, c)), P.members), 1);

    comps = unique([D.ratComps; D.annotComp], 'stable');
    mc    = repmat({''}, numel(comps), 1);
    pool  = zeros(numel(comps), 1);
    for i = 1:numel(comps)
        for k = 1:size(compMap, 1)
            if ~isempty(regexpi(comps{i}, compMap{k, 1}, 'once')), mc{i} = compMap{k, 2}; break; end
        end
        if ~isempty(mc{i})
            p = poolOfComp(mc{i});
            if ~isempty(p), pool(i) = p; end
        end
    end
    pn = repmat({''}, numel(comps), 1);
    pn(pool > 0) = PM.pNames(pool(pool > 0));
    PM.mapTbl = table(comps, mc, pn, 'VariableNames', {'dataCompartment', 'modelCompartment', 'pool'});

    [~, k] = ismember(D.ratComps, comps);
    PM.ratPool = pool(k);

    PM.genes = unique(model.ec.genes(:));
    PM.genePools = cell(numel(PM.genes), 1);
    [tfA, locA] = ismember(D.annotGene, PM.genes);
    [~, kA] = ismember(D.annotComp, comps);
    for i = find(tfA(:))'
        p = pool(kA(i));
        if p > 0, PM.genePools{locA(i)} = unique([PM.genePools{locA(i)}, p]); end
    end
    PM.nPool = nPool;
end
