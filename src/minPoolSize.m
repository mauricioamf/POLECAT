function Bmin = minPoolSize(m, iSynth, wp, D, gRef, opts)
% minPoolSize  Smallest pool E_tot,p = phi_p E_p that still allows fully
% respiratory growth at D (build/step3_calibrate_pool_bounds.m, PART 2).
%
%   Bmin = minPoolSize(m, iSynth, wp, D, gRef, opts)
%
% m       compartment model with the glucose chemostat medium
%         (glucoseChemostatModel) and any other pool bounds already set
% iSynth  index of synth_comp_prot_pool_p in m.rxns
% wp      phi_p as written into S (normalized)
% D       growth rate (mu >= D)
% gRef    fully respiratory minimum glucose uptake at D (minGlucoseUptake of
%         the reference with unlimited protein); allowed with the same
%         tolerance as overflowOnset (opts.onsetTol)
%
% LP: min wp * v(synth_p)  s.t.  mu >= D, glucose uptake <= gRef (1 + onsetTol).
% Bmin = Inf if infeasible.

    iBio = strcmp(m.rxns, opts.rxnBiomass);
    iGlc = find(strcmp(m.rxns, opts.rxnGlc), 1);
    m.lb(iBio) = D;
    m.lb(iGlc) = -(gRef * (1 + opts.onsetTol) + 1e-9);
    m.c(:) = 0;  m.c(iSynth) = wp;
    s = optimizeCbModel(m, 'min');
    if s.stat == 1, Bmin = s.f; else, Bmin = Inf; end
end
