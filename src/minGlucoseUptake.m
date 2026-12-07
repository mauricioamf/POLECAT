function g = minGlucoseUptake(model, D, opts)
% minGlucoseUptake  Minimal glucose uptake [mmol gDW^-1 h^-1] at growth >= D.
%
%   g = minGlucoseUptake(model, D, opts)
%
% Inf if infeasible. The model must already carry the medium
% (glucoseChemostatModel).

    m = model;
    iBio = strcmp(m.rxns, opts.rxnBiomass);
    iGlc = find(strcmp(m.rxns, opts.rxnGlc), 1);
    m.lb(iBio) = D;
    m.c(:) = 0; m.c(iGlc) = 1;                     % max exchange = min uptake
    s = optimizeCbModel(m, 'max');
    if s.stat == 1, g = -s.x(iGlc); else, g = Inf; end
end
