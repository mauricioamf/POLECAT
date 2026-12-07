function phi = completePhiCoefficients(measured, poolNames, residualPool, strategy, opts)
% completePhiCoefficients  Full phi vector (one value per pool, sum = 1).
%
%   phi = completePhiCoefficients(measured, poolNames, residualPool, strategy, opts)
%
% measured      struct of measured phi (volume fractions), keyed by pool name
% poolNames     cell array, model.phiPools.names
% residualPool  pool that receives 1 - sum(all other phi), e.g. 'c'
% strategy      how pools without a measured value are handled:
%   'group'   none allowed: all unmeasured compartments must already be
%             merged into measured pools or the residual (Step 2 cfg.groups)
%   'base'    each unmeasured pool gets opts.baseValue
%   'sample'  the unmeasured pools and the residual split the remaining
%             budget 1 - sum(measured) by a Dirichlet draw with
%             concentrations opts.alpha.<pool> (default 1 = flat).
%             opts.seed (optional) seeds the draw; omit it in a sampling
%             loop and seed once outside.
%             NOTE: a flat prior gives the residual (cytosol) on average only
%             1/(k+1) of the remaining budget for k unmeasured pools. Set
%             opts.alpha.(residualPool) larger to keep most of it there.
% opts          struct with fields baseValue, alpha, seed (as needed)
%
% Measured values for pools that do not exist are ignored with a warning.

    if nargin < 5, opts = struct(); end
    poolNames = poolNames(:);

    if ~ismember(residualPool, poolNames)
        error('Residual pool "%s" is not a model pool.', residualPool);
    end

    mNames = fieldnames(measured);
    notPool = setdiff(mNames, poolNames);
    if ~isempty(notPool)
        warning('Measured phi for non-existent pool(s) ignored: %s.', strjoin(notPool', ', '));
    end
    mNames = setdiff(intersect(mNames, poolNames), {residualPool});

    phi = struct();
    for k = 1:numel(mNames)
        phi.(mNames{k}) = measured.(mNames{k});
    end
    budget = 1 - sum(cellfun(@(n) measured.(n), mNames));
    if budget <= 0
        error('Measured phi already sum to %.4f >= 1.', 1 - budget);
    end

    unmeasured = setdiff(poolNames, [mNames; {residualPool}]);

    switch lower(strategy)
        case 'group'
            if ~isempty(unmeasured)
                error(['Pool(s) %s have no measured phi. Merge them into a measured ' ...
                       'pool or the residual (cfg.groups), or use ''base''/''sample''.'], ...
                       strjoin(unmeasured', ', '));
            end
            phi.(residualPool) = budget;

        case 'base'
            if ~isfield(opts, 'baseValue') || ~(opts.baseValue > 0)
                error('Strategy ''base'' needs opts.baseValue > 0.');
            end
            for k = 1:numel(unmeasured)
                phi.(unmeasured{k}) = opts.baseValue;
            end
            phi.(residualPool) = budget - numel(unmeasured) * opts.baseValue;

        case 'sample'
            if isfield(opts, 'seed') && ~isempty(opts.seed), rng(opts.seed); end
            parts = [unmeasured; {residualPool}];
            a = ones(numel(parts), 1);
            if isfield(opts, 'alpha') && isstruct(opts.alpha)
                for k = 1:numel(parts)
                    if isfield(opts.alpha, parts{k}), a(k) = opts.alpha.(parts{k}); end
                end
            end
            if any(~(a > 0)), error('Dirichlet concentrations must be > 0.'); end
            g = zeros(numel(parts), 1);
            for k = 1:numel(parts)
                if a(k) == 1
                    g(k) = -log(rand);          % Gamma(1,1)
                else
                    g(k) = randg(a(k));         % Gamma(a,1)
                end
            end
            w = budget * g / sum(g);
            for k = 1:numel(parts)
                phi.(parts{k}) = w(k);
            end

        otherwise
            error('Unknown strategy "%s".', strategy);
    end

    if ~(phi.(residualPool) > 0)
        error('Residual pool "%s" would get phi = %.4g <= 0.', residualPool, phi.(residualPool));
    end
end
