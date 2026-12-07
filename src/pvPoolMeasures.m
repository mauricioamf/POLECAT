function M = pvPoolMeasures(PM, D, mass, ratio)
% pvPoolMeasures  Measured values per compartment pool for one condition.
%
%   M = pvPoolMeasures(PM, D, mass, ratio)
%
% mass, ratio  pvSampleMeans output
% M.ratio      sum of ProMassRatio over the pool's data compartments
% M.mass       measured mass of the model's enzymes in the pool [mg gDW^-1]
%              (a gene annotated to several pools is split equally among them)
% M.unassigned measured mass of model enzymes not annotated to a mapped pool
% M.modelTotal measured mass of all model enzymes (M.mass summed + unassigned)
% M.allTotal   measured mass of all genes in the data

    n = PM.nPool;
    M.ratio = nan(n, 1);
    if any(isfinite(ratio))
        M.ratio = zeros(n, 1);
        for i = 1:numel(ratio)
            p = PM.ratPool(i);
            if p > 0 && isfinite(ratio(i)), M.ratio(p) = M.ratio(p) + ratio(i); end
        end
    end
    M.mass = zeros(n, 1);  M.unassigned = 0;  M.modelTotal = 0;
    [tfG, locG] = ismember(PM.genes, D.genes);
    for g = find(tfG(:))'
        mg = mass(locG(g));
        if ~(mg > 0), continue; end
        M.modelTotal = M.modelTotal + mg;
        pp = PM.genePools{g};
        if isempty(pp)
            M.unassigned = M.unassigned + mg;
        else
            M.mass(pp) = M.mass(pp) + mg / numel(pp);
        end
    end
    M.allTotal = sum(mass(mass > 0), 'omitnan');
    if ~any(isfinite(mass)), M.mass(:) = NaN; M.modelTotal = NaN; M.allTotal = NaN; end
end
