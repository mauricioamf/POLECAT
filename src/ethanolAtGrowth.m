function et = ethanolAtGrowth(m, D, opts)
% ethanolAtGrowth  Ethanol secretion at growth D in the Sim 1 protocol (as
% chemostatSweep): min glucose uptake, uptake fixed to +-opts.uptakeTol,
% min |E_tot| (prot_pool_exchange). NaN if infeasible.
%
%   et = ethanolAtGrowth(m, D, opts)
%
% The model must already carry the medium (glucoseChemostatModel).

    iBio  = strcmp(m.rxns, opts.rxnBiomass);
    iGlc  = find(strcmp(m.rxns, opts.rxnGlc), 1);
    iEt   = strcmp(m.rxns, opts.rxnEtOH);
    iPool = strcmp(m.rxns, 'prot_pool_exchange');
    et = NaN;
    m.lb(iBio) = D;
    m.c(:) = 0;  m.c(iGlc) = 1;                    % max exchange = min uptake
    s1 = optimizeCbModel(m, 'max');
    if s1.stat ~= 1, return; end
    g = s1.x(iGlc);
    m.lb(iGlc) = g * (1 + opts.uptakeTol);
    m.ub(iGlc) = g * (1 - opts.uptakeTol);
    m.c(:) = 0;  m.c(iPool) = 1;                   % max exchange = min |E_tot|
    s2 = optimizeCbModel(m, 'max');
    if s2.stat == 1, et = s2.x(iEt); end
end
