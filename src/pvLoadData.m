function D = pvLoadData(dataDir, files, massScale)
% pvLoadData  Load the compartment-resolved proteomics data (Sims 5-7).
%
%   D = pvLoadData(dataDir, files, massScale)
%
% files      struct with the file names: annotation, physiology, mass, compRatio
% massScale  factor from the file's mass units to mg gDW^-1 (1000 for g gDW^-1)
%
% D.genes, D.mass       gene x sample masses [mg gDW^-1] (NaN = not measured)
% D.massCols            sample IDs of the mass columns (P1, P2, ...)
% D.ratComps, D.ratio   compartment x sample ProMassRatio values (as in the file)
% D.ratCols             sample IDs of the ratio columns
% D.annotComp, D.annotGene  compartment-gene pairs of the annotation
% D.phys                physiology table (one row per sample)
% Comma- or tab-separated files (the delimiter is read from the header line).

    fD = @(k) fullfile(dataDir, files.(k));
    annot  = readDelimited(fD('annotation'));
    D.phys = readDelimited(fD('physiology'));
    massT  = readDelimited(fD('mass'));
    ratT   = readDelimited(fD('compRatio'));

    g    = strtrim(pvText(massT{:, 1}));
    cols = massT.Properties.VariableNames(2:end);
    M    = zeros(numel(g), numel(cols));
    for j = 1:numel(cols), M(:, j) = pvNum(massT{:, j + 1}); end
    [g, iu] = unique(g, 'stable');
    if numel(iu) < size(M, 1), warning('pvLoadData: duplicate genes in %s, first row kept.', files.mass); end
    D.genes    = g;
    D.mass     = M(iu, :) * massScale;
    D.massCols = cols(:)';

    D.ratComps = strtrim(pvText(ratT{:, 1}));
    D.ratCols  = ratT.Properties.VariableNames(2:end);
    D.ratio    = zeros(numel(D.ratComps), numel(D.ratCols));
    for j = 1:numel(D.ratCols), D.ratio(:, j) = pvNum(ratT{:, j + 1}); end

    D.annotComp = strtrim(pvText(annot{:, 1}));
    D.annotGene = strtrim(pvText(annot{:, 2}));
    fprintf('Proteomics data: %d genes x %d samples (masses), %d compartments (ratios), %d gene-compartment pairs\n', ...
        numel(D.genes), numel(D.massCols), numel(D.ratComps), numel(D.annotGene));
end

function T = readDelimited(f)
    if ~isfile(f), error('pvLoadData: %s not found (set cfg.pv_dataDir).', f); end
    fid = fopen(f, 'r');  first = fgetl(fid);  fclose(fid);
    if contains(first, sprintf('\t')), d = '\t'; else, d = ','; end
    o = detectImportOptions(f, 'FileType', 'text', 'Delimiter', d, 'VariableNamingRule', 'preserve');
    T = readtable(f, o);
end
