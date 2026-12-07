function model = glucoseChemostatModel(model, opts, Ptot)
% glucoseChemostatModel  Glucose-only medium of the Sim 1 chemostat, P_tot set.
%
%   model = glucoseChemostatModel(model, opts)          P_tot = opts.Ptot
%   model = glucoseChemostatModel(model, opts, Ptot)
%
% Uptake of every exchange in opts.carbonRxns is closed, glucose uptake is
% allowed up to 1000, opts.sideRxns are closed in both directions, and
% prot_pool_exchange lb = -Ptot. Works for ecYeastGEM, the compartment model
% and a conventional GEM (no prot_pool_exchange: P_tot is skipped).

    if nargin < 3 || isempty(Ptot), Ptot = opts.Ptot; end
    if any(strcmp(model.rxns, 'prot_pool_exchange'))
        model = changeRxnBounds(model, 'prot_pool_exchange', -Ptot, 'l');
    end
    for k = 1:numel(opts.carbonRxns)
        model = changeRxnBounds(model, opts.carbonRxns{k}, 0, 'l');
    end
    model = changeRxnBounds(model, opts.rxnGlc, -1000, 'l');
    for k = 1:numel(opts.sideRxns)
        if ~strcmp(opts.sideRxns{k}, opts.rxnGlc)
            model = changeRxnBounds(model, opts.sideRxns{k}, 0, 'b');
        end
    end
end
