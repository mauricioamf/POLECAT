function [D, muMax] = overflowOnset(model, refModel, opts)
% overflowOnset  Smallest growth rate with overflow metabolism (glucose chemostat).
%
%   [D, muMax] = overflowOnset(model, refModel, opts)
%
% Overflow at growth D: the minimal glucose uptake of model exceeds
% (1 + opts.onsetTol) times that of refModel (same network with unlimited
% protein, i.e. the fully respiratory minimum). Independent of which
% by-product carries the overflow. Found by bisection (opts.bisectIter steps)
% on [0, 0.999 mu_max]. D = NaN if the model is fully respiratory up to mu_max.
% Both models must already carry the medium (glucoseChemostatModel).

    muMax = maxGrowth(model, opts);
    lo = 0; hi = 0.999 * muMax;
    if muMax <= 0 || ~isOverflow(model, refModel, hi, opts), D = NaN; return; end
    if isOverflow(model, refModel, lo, opts), D = 0; return; end
    for it = 1:opts.bisectIter
        mid = (lo + hi) / 2;
        if isOverflow(model, refModel, mid, opts), hi = mid; else, lo = mid; end
    end
    D = hi;
end

function tf = isOverflow(model, refModel, D, opts)
    g  = minGlucoseUptake(model, D, opts);
    gr = minGlucoseUptake(refModel, D, opts);
    tf = g > gr * (1 + opts.onsetTol) + 1e-9;
end

function mu = maxGrowth(model, opts)
    m = model; m.c(:) = 0;
    m.c(strcmp(m.rxns, opts.rxnBiomass)) = 1;
    s = optimizeCbModel(m, 'max');
    if s.stat == 1, mu = s.f; else, mu = 0; end
end
