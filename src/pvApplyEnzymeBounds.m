function [model, info] = pvApplyEnzymeBounds(model, genes, mass, exclude)
% pvApplyEnzymeBounds  Measured enzyme masses as upper bounds on enzyme usage (Sim 7).
%
%   [model, info] = pvApplyEnzymeBounds(model, genes, mass, exclude)
%
% genes, mass  measured mass per gene [mg gDW^-1] (pvSampleMeans)
% exclude      UniProt-style IDs left out (e.g. {'standard'})
%
% For each model enzyme (model.ec.genes) with a measured mass M > 0, its usage
% u (u = -v for a usage reaction with ub <= 0, u = v otherwise) is bounded:
%   one usage reaction (GECKO)      u <= M as a reaction bound (the tighter
%                                   of M and the existing bound is kept)
%   several (compartment copies)    sum of u over the copies <= M, one linear
%                                   coupling constraint per gene (model.C, d,
%                                   dsense 'L', ctrs, ctrNames; COBRA)
% Enzymes with a missing or zero measurement keep their bounds. Call after
% setPhiCoefficients (it resets the usage bounds to the GECKO values).
%
% info  table: gene, measured, nCopies, how ('bound' | 'coupling'), rxns
%       (twoWay = a usage reaction allowing both signs; treated as u = v)

    nR  = numel(model.rxns);
    iu  = find(startsWith(model.rxns, 'usage_prot_'));
    tok = regexp(model.rxns(iu), '^usage_prot_([A-Za-z0-9]+)', 'tokens', 'once');
    has = ~cellfun(@isempty, tok);
    iu  = iu(has);
    acc = cellfun(@(t) t{1}, tok(has), 'UniformOutput', false);
    keep = ~ismember(acc, exclude);
    iu = iu(keep);  acc = acc(keep);
    [tf, e] = ismember(acc, model.ec.enzymes(:));
    gene = repmat({''}, numel(acc), 1);
    gene(tf) = model.ec.genes(e(tf));
    [tfM, locM] = ismember(gene, genes);
    M = nan(numel(acc), 1);  M(tfM) = mass(locM(tfM));
    ok = tf & tfM & isfinite(M) & M > 0;
    iu = iu(ok);  gene = gene(ok);  M = M(ok);
    [G, iFirst, j] = unique(gene);
    nG = numel(G);

    how = cell(nG, 1);  nCop = zeros(nG, 1);  rx = cell(nG, 1);  twoWay = false(nG, 1);
    Ci = [];  Cj = [];  Cv = [];  dNew = [];  idNew = {};
    for g = 1:nG
        r  = iu(j == g);
        Mg = M(iFirst(g));
        s  = ones(numel(r), 1);
        s(model.ub(r) <= 0) = -1;                    % usage flux <= 0: u = -v
        twoWay(g) = any(model.lb(r) < 0 & model.ub(r) > 0);
        nCop(g) = numel(r);
        rx{g}   = strjoin(model.rxns(r)', ',');
        if numel(r) == 1
            how{g} = 'bound';
            if s == -1, model.lb(r) = max(model.lb(r), -Mg);
            else,       model.ub(r) = min(model.ub(r),  Mg); end
        else
            how{g} = 'coupling';
            k = numel(dNew) + 1;
            Ci = [Ci; repmat(k, numel(r), 1)];       %#ok<AGROW>
            Cj = [Cj; r(:)];                         %#ok<AGROW>
            Cv = [Cv; s];                            %#ok<AGROW>
            dNew(k, 1)  = Mg;                        %#ok<AGROW>
            idNew{k, 1} = ['meas_usage_' G{g}];      %#ok<AGROW>
        end
    end

    if ~isempty(dNew)
        Cnew = sparse(Ci, Cj, Cv, numel(dNew), nR);
        if isfield(model, 'C') && ~isempty(model.C)
            model.C      = [model.C; Cnew];
            model.d      = [model.d(:); dNew];
            model.dsense = [model.dsense(:); repmat('L', numel(dNew), 1)];
            if isfield(model, 'ctrs'), model.ctrs = [model.ctrs(:); idNew];
            else, model.ctrs = [arrayfun(@(i) sprintf('ctr_%d', i), (1:size(model.C, 1) - numel(dNew))', ...
                                         'UniformOutput', false); idNew]; end
            if isfield(model, 'ctrNames'), model.ctrNames = [model.ctrNames(:); idNew];
            else, model.ctrNames = model.ctrs; end
        else
            model.C        = Cnew;
            model.d        = dNew;
            model.dsense   = repmat('L', numel(dNew), 1);
            model.ctrs     = idNew;
            model.ctrNames = idNew;
        end
    end

    measured = M(iFirst);
    info = table(G, measured, nCop, how, twoWay, rx, ...
        'VariableNames', {'gene', 'measured', 'nCopies', 'how', 'twoWay', 'rxns'});
    if any(twoWay)
        warning('pvApplyEnzymeBounds: %d enzyme(s) with a usage reaction allowing both signs (treated as u = v).', nnz(twoWay));
    end
end
