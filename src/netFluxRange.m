function [vMin, vMax, info] = netFluxRange(model, C, opts)
% netFluxRange  Exact min and max of each row of C*v over the feasible set.
%
%   [vMin, vMax, info] = netFluxRange(model, C, opts)
%
% model  COBRA/RAVEN model with all constraints already set (bounds, pinned
%        growth, medium). S v = b with csense (default 'E'), lb <= v <= ub.
% C      nT x nRxn (e.g. conventionalRxnRows): 2 LPs per row.
% opts   .parallel  true = parfor (each worker must have the COBRA solver set;
%                   see Sim 2), default false
%        .logFile   passed to solveCobraLP as 'logFile' (a valid file name
%                   avoids the Gurobi "params.logFile must be a string" error)
%        .heartbeat print progress every this many rows (serial only), default 500
%
% Every LP is warm-started from the basis of a feasibility solve of the same
% problem (solveCobraLP LPproblem.basis), so only the objective changes.
% vMin/vMax are NaN where an LP did not solve to optimality; info.stat holds
% the solver status of both LPs per row and info.feasible the base solve.

    if nargin < 3, opts = struct(); end
    if ~isfield(opts, 'parallel'),  opts.parallel  = false; end
    if ~isfield(opts, 'logFile') || isempty(opts.logFile)
        opts.logFile = fullfile(tempdir, 'cobra_netFluxRange.log');
    end
    if ~isfield(opts, 'heartbeat'), opts.heartbeat = 500; end

    [nM, nR] = size(model.S);
    if isfield(model, 'b') && ~isempty(model.b), b = model.b; else, b = zeros(nM, 1); end
    if size(b, 2) > 1
        if any(b(:,1) ~= b(:,2)), error('netFluxRange: model.b has ranges; not supported.'); end
        b = b(:, 1);
    end
    if isfield(model, 'csense') && ~isempty(model.csense), cs = model.csense(:); else, cs = repmat('E', nM, 1); end

    LP = struct('A', model.S, 'b', b(:), 'csense', cs, 'lb', model.lb(:), 'ub', model.ub(:), ...
                'c', zeros(nR, 1), 'osense', 1);
    base = solveCobraLP(LP, 'logFile', opts.logFile);
    info = struct('feasible', base.stat == 1, 'stat', nan(size(C, 1), 2));
    nT = size(C, 1);
    vMin = nan(nT, 1);  vMax = nan(nT, 1);
    if base.stat ~= 1
        warning('netFluxRange: the problem is infeasible (stat %d); no ranges.', base.stat);
        return
    end
    if isfield(base, 'basis') && ~isempty(base.basis), LP.basis = base.basis; end

    statMin = nan(nT, 1);  statMax = nan(nT, 1);
    logF = opts.logFile;
    if opts.parallel
        parfor i = 1:nT
            [vMin(i), vMax(i), statMin(i), statMax(i)] = rowRange(LP, C(i, :), logF);
        end
    else
        t0 = tic;
        for i = 1:nT
            [vMin(i), vMax(i), statMin(i), statMax(i)] = rowRange(LP, C(i, :), logF);
            if mod(i, opts.heartbeat) == 0
                fprintf('      %d / %d rows (%.0f s)\n', i, nT, toc(t0));
            end
        end
    end
    info.stat = [statMin, statMax];
end

function [lo, hi, sLo, sHi] = rowRange(LP, cRow, logF)
    LP.c = full(cRow(:));
    LP.osense = 1;   sMin = solveCobraLP(LP, 'logFile', logF);
    LP.osense = -1;  sMax = solveCobraLP(LP, 'logFile', logF);
    sLo = sMin.stat;  sHi = sMax.stat;
    lo = NaN; hi = NaN;
    if sMin.stat == 1, lo = sMin.obj; elseif sMin.stat == 2, lo = -Inf; end
    if sMax.stat == 1, hi = sMax.obj; elseif sMax.stat == 2, hi = Inf; end
end
