function opts = chemostatOptions(opts)
% chemostatOptions  Settings of the glucose chemostat used to set and check the
% pool bounds of the model versions (build/step3_calibrate_pool_bounds.m).
%
%   opts = chemostatOptions()        defaults
%   opts = chemostatOptions(opts)    missing or empty fields filled with defaults
%
%   Ptot        total enzyme pool [mg gDW^-1] (prot_pool_exchange lb = -Ptot)
%   rxnBiomass  biomass reaction
%   rxnGlc      glucose exchange (the only carbon source)
%   rxnEtOH     ethanol exchange
%   rxnO2       oxygen exchange
%   carbonRxns  carbon-source exchanges whose uptake is closed (as in Sim 1)
%   sideRxns    exchanges closed in both directions (acetate, ...; as in Sim 1)
%   onsetTol    relative excess of glucose uptake over the respiratory
%               minimum that counts as overflow
%   bisectIter  bisection steps for the overflow onset
%   refPtot     'unlimited' protein for the respiratory reference
%   nD          growth rates per chemostat sweep (0 ... 0.98 mu_max)
%   uptakeTol   Sim 1 protocol: uptake fixed to +-uptakeTol of its minimum

    if nargin < 1 || isempty(opts), opts = struct(); end
    d.Ptot       = 125;
    d.rxnBiomass = 'r_2111';
    d.rxnGlc     = 'r_1714';
    d.rxnEtOH    = 'r_1761';
    d.rxnO2      = 'r_1992';
    d.carbonRxns = {'r_1714','r_1710','r_1709','r_1718','r_1552','r_1687', ...
                    'r_1808','r_2056','r_1931','r_1715','r_1634','r_1761'};
    d.sideRxns   = {'r_1634','r_1631','r_2033'};
    d.onsetTol   = 1e-4;
    d.bisectIter = 40;
    d.refPtot    = 1e6;
    d.nD         = 30;
    d.uptakeTol  = 0.05;
    f = fieldnames(d);
    for k = 1:numel(f)
        if ~isfield(opts, f{k}) || isempty(opts.(f{k})), opts.(f{k}) = d.(f{k}); end
    end
end
