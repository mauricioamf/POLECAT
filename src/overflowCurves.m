function [mu, Y] = overflowCurves(m, D, opts)
% overflowCurves  mu_max and the glucose chemostat read-outs at growth rates D
% (Sim 1 protocol, as chemostatSweep), for comparing a model with GECKO.
%
%   [mu, Y] = overflowCurves(m, D, opts)
%
% m     model with the medium (glucoseChemostatModel) and any pool bounds
% D     growth rates (row vector)
% mu    maximal growth rate (0 if infeasible)
% Y     3 x numel(D): glucose uptake, O2 uptake, ethanol secretion
%       [mmol gDW^-1 h^-1]; NaN where D > mu or an LP fails
%
% At each D: min glucose uptake with mu >= D; uptake fixed to
% +-opts.uptakeTol of that minimum; min |E_tot| (prot_pool_exchange).

    iBio  = strcmp(m.rxns, opts.rxnBiomass);
    iGlc  = find(strcmp(m.rxns, opts.rxnGlc), 1);
    iO2   = find(strcmp(m.rxns, opts.rxnO2), 1);
    iEt   = find(strcmp(m.rxns, opts.rxnEtOH), 1);
    iPool = strcmp(m.rxns, 'prot_pool_exchange');

    Y  = nan(3, numel(D));
    mm = m;  mm.c(:) = 0;  mm.c(iBio) = 1;
    s  = optimizeCbModel(mm, 'max');
    if s.stat == 1, mu = s.f; else, mu = 0; return; end

    for k = 1:numel(D)
        if D(k) > mu, continue; end
        m1 = m;  m1.lb(iBio) = D(k);
        m1.c(:) = 0;  m1.c(iGlc) = 1;                % max exchange = min uptake
        s1 = optimizeCbModel(m1, 'max');
        if s1.stat ~= 1, continue; end
        g = s1.x(iGlc);
        m1.lb(iGlc) = g * (1 + opts.uptakeTol);
        m1.ub(iGlc) = g * (1 - opts.uptakeTol);
        m1.c(:) = 0;  m1.c(iPool) = 1;               % max exchange = min |E_tot|
        s2 = optimizeCbModel(m1, 'max');
        if s2.stat ~= 1, continue; end
        Y(:, k) = [abs(s2.x(iGlc)); abs(s2.x(iO2)); s2.x(iEt)];
    end
end
