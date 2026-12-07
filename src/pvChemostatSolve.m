function [x, m] = pvChemostatSolve(model, D, opts, withMedium)
% pvChemostatSolve  Glucose chemostat at growth D, Sim 1 protocol (Sims 5-7).
%
%   [x, m] = pvChemostatSolve(model, D, opts)
%   [x, m] = pvChemostatSolve(model, D, opts, false)   model already carries a medium
%
% growth >= D, minimal glucose uptake, uptake fixed to +-opts.uptakeTol,
% minimal E_tot (max prot_pool_exchange). With withMedium (default true) the
% glucose chemostat medium is set first (glucoseChemostatModel). Coupling
% constraints (model.C, d, dsense) are kept. x = [] if infeasible.

    if nargin < 4 || isempty(withMedium), withMedium = true; end
    m = model;
    if withMedium, m = glucoseChemostatModel(model, opts); end
    iBio  = strcmp(m.rxns, opts.rxnBiomass);
    iGlc  = find(strcmp(m.rxns, opts.rxnGlc), 1);
    iPool = strcmp(m.rxns, 'prot_pool_exchange');
    x = [];
    m.lb(iBio) = D;
    m.c(:) = 0;  m.c(iGlc) = 1;                      % max exchange = min uptake
    s1 = optimizeCbModel(m, 'max');
    if s1.stat ~= 1, return; end
    g = s1.x(iGlc);
    m.lb(iGlc) = g * (1 + opts.uptakeTol);
    m.ub(iGlc) = g * (1 - opts.uptakeTol);
    m.c(:) = 0;  m.c(iPool) = 1;                     % max exchange = min |E_tot|
    s2 = optimizeCbModel(m, 'max');
    if s2.stat == 1, x = s2.x; end
end
