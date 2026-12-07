function [C, found, baseIDs] = conventionalRxnRows(model, baseIDs)
% conventionalRxnRows  Net flux of conventional reactions in an ecModel.
%
%   baseIDs = conventionalRxnRows(model)                list of conventional IDs
%   [C, found] = conventionalRxnRows(model, baseIDs)    rows C (C*v = net flux)
%
% GECKO splits a conventional reaction r into isozyme variants r_EXP_<n>,
% reverse variants r_REV and r_REV_EXP_<n>; the net flux of r is the sum of
% its forward variants minus the sum of its reverse variants (as in GECKO's
% mapRxnsToConv). For a conventional GEM, C picks the reaction itself.
%
% Left out: enzyme pseudo-reactions (usage_prot_*, prot_pool_exchange,
% synth_comp_prot_pool_*, any other prot_*/draw_prot_*) and isozyme arm
% reactions (arm_*), whose flux is already the net flux of their reaction.
%
% C     numel(baseIDs) x numel(model.rxns), sparse, entries +1 / -1
% found true where the model has at least one variant of baseIDs{i}

    rx = model.rxns(:);
    skip = startsWith(rx, {'usage_prot_', 'prot_', 'draw_prot_', 'synth_comp_prot_pool_', 'arm_'});
    isRev = endsWith(rx, '_REV') | contains(rx, '_REV_EXP_');
    base = regexprep(rx, '(_REV)?(_EXP_\d+)?$', '');
    base(skip) = {''};

    if nargin < 2
        C = unique(base(~skip), 'stable');          % first output = list of IDs
        return
    end

    baseIDs = baseIDs(:);
    [tf, row] = ismember(base, baseIDs);
    tf = tf & ~skip;
    cols = find(tf);
    sgn  = ones(numel(cols), 1);
    sgn(isRev(cols)) = -1;
    C = sparse(row(cols), cols, sgn, numel(baseIDs), numel(rx));
    found = full(any(C, 2));
end
