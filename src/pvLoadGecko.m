function m = pvLoadGecko(name, modelDir)
% pvLoadGecko  GECKO model <modelDir>/<name>.mat (as loadGecko in Sim 5).
%
%   m = pvLoadGecko(name)              modelDir = models/ (config)
%   m = pvLoadGecko(name, modelDir)
%
% Variable ecModel, or the only model struct in the file.
    if nargin < 2 || isempty(modelDir), repo = config(); modelDir = repo.models; end
    f = fullfile(modelDir, [name '.mat']);
    if ~isfile(f), error('pvLoadGecko: %s not found.', f); end
    S = load(f);
    if isfield(S, 'ecModel'), m = S.ecModel; return; end
    fn = fieldnames(S);
    isMod = cellfun(@(n) isstruct(S.(n)) && isfield(S.(n), 'rxns'), fn);
    if nnz(isMod) ~= 1, error('pvLoadGecko: %s: expected variable ecModel or exactly one model struct.', f); end
    m = S.(fn{isMod});
end
