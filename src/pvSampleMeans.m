function [mass, ratio, nRep] = pvSampleMeans(D, ids)
% pvSampleMeans  Mean over replicate samples (missing values ignored).
%
%   [mass, ratio, nRep] = pvSampleMeans(D, ids)
%
% mass   per gene [mg gDW^-1] (NaN if no replicate has a value)
% ratio  per ratio compartment (as in the ProMassRatio file)
% nRep   number of mass replicates found among ids
    cM = ismember(D.massCols, ids);
    cR = ismember(D.ratCols, ids);
    nRep = nnz(cM);
    mass  = mean(D.mass(:, cM), 2, 'omitnan');
    ratio = mean(D.ratio(:, cR), 2, 'omitnan');
    if ~any(cM), mass(:) = NaN; end
    if ~any(cR), ratio(:) = NaN; end
end
