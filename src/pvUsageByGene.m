function [G, U, poolIdx] = pvUsageByGene(model, x, exclude)
% pvUsageByGene  Predicted enzyme mass per gene (as Sim 5).
%
%   [G, U, poolIdx] = pvUsageByGene(model, x, exclude)
%
% U        |v(usage_prot_*)| summed over the compartment copies of the gene
%          [mg gDW^-1]; UniProt -> gene from model.ec.enzymes / model.ec.genes
% exclude  UniProt-style IDs left out (e.g. {'standard'} for prot_standard)
% poolIdx  pool with the largest share of the gene's usage (0 = none, or a
%          GECKO model without phiPools)

    iu  = find(startsWith(model.rxns, 'usage_prot_'));
    tok = regexp(model.rxns(iu), '^usage_prot_([A-Za-z0-9]+)', 'tokens', 'once');
    has = ~cellfun(@isempty, tok);
    iu  = iu(has);
    acc = cellfun(@(t) t{1}, tok(has), 'UniformOutput', false);
    keep = ~ismember(acc, exclude);
    iu = iu(keep);  acc = acc(keep);
    [tf, e] = ismember(acc, model.ec.enzymes(:));
    genes = model.ec.genes(:);
    gene  = repmat({''}, numel(acc), 1);
    gene(tf) = genes(e(tf));
    ok = tf & ~cellfun(@isempty, gene);
    iu = iu(ok);  gene = gene(ok);
    use = abs(x(iu));
    [G, ~, j] = unique(gene);
    U = accumarray(j, use, [numel(G) 1]);
    poolIdx = zeros(numel(G), 1);
    if isfield(model, 'phiPools')
        P = model.phiPools;
        [tfu, loc] = ismember(model.rxns(iu), P.usageRxns);
        if any(tfu)
            W = accumarray([j(tfu), P.usagePool(loc(tfu))], use(tfu), [numel(G) numel(P.names)]);
            [mx, poolIdx] = max(W, [], 2);
            poolIdx(~(mx > 0)) = 0;
        end
    end
end
