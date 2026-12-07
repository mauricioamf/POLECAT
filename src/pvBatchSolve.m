function [x, mu, m] = pvBatchSolve(model, glc, opts, minEtot, glcMode)
% pvBatchSolve  Batch simulation on glucose minimal medium (Sims 5-7).
%
%   [x, mu, m] = pvBatchSolve(model, glc, opts, minEtot, glcMode)
%
% Minimal medium (setGlucoseMinimalMedium), prot_pool_exchange
% lb = -opts.Ptot, maximal growth. glcMode:
%   'fixed'  glucose uptake fixed at glc                            [default]
%   'max'    glucose uptake <= glc (needed when bounds from measurements may
%            not allow the uptake glc)
% minEtot = true: then minimal E_tot (max prot_pool_exchange) at that growth
% (growth >= mu (1 - 1e-6)), so the enzyme usage is not an arbitrary vertex.
% Coupling constraints (model.C, d, dsense) are kept.
% x = [] and mu = 0 if infeasible; m = the model with the medium.

    if nargin < 5 || isempty(glcMode), glcMode = 'fixed'; end
    m = setGlucoseMinimalMedium(model, -glc);
    if strcmp(glcMode, 'max')
        m = changeRxnBounds(m, 'r_1714', 0, 'u');
    elseif ~strcmp(glcMode, 'fixed')
        error('pvBatchSolve: glcMode must be ''fixed'' or ''max''.');
    end
    m = changeRxnBounds(m, 'prot_pool_exchange', -opts.Ptot, 'l');
    iBio  = strcmp(m.rxns, opts.rxnBiomass);
    iPool = strcmp(m.rxns, 'prot_pool_exchange');
    m.c(:) = 0;  m.c(iBio) = 1;
    s = optimizeCbModel(m, 'max');
    x = [];  mu = 0;
    if s.stat ~= 1, return; end
    mu = s.f;  x = s.x;
    if minEtot
        m2 = m;
        m2.lb(iBio) = mu * (1 - 1e-6);
        m2.c(:) = 0;  m2.c(iPool) = 1;              % max exchange = min |E_tot|
        s2 = optimizeCbModel(m2, 'max');
        if s2.stat == 1, x = s2.x; end
    end
end

function model = setGlucoseMinimalMedium(model, glcBound)
% Minimal medium, glucose fixed at glcBound.
    exchangeIndex = find(contains(model.rxnNames, "exchange"));
    exchangeIDs = model.rxns(exchangeIndex);
    exchangeIDs(contains(exchangeIDs, 'prot_pool')) = [];

    M9_components = ["r_1654","r_1992","r_2005","r_2060", ...
                     "r_1861","r_1832","r_2100","r_4593", ...
                     "r_4595","r_4596","r_4597","r_2049", ...
                     "r_4594","r_4600","r_2020"];

    model = changeRxnBounds(model, exchangeIDs, 0, 'l');
    model = changeRxnBounds(model, M9_components, -1000, 'l');
    model = changeRxnBounds(model, 'r_1714', glcBound, 'b'); % D-glucose
end
