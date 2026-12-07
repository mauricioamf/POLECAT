function c = pvCorrelation(a, b)
% pvCorrelation  Correlations of two vectors over the finite pairs.
%
%   c = pvCorrelation(a, b)
%
% c.n           number of finite pairs
% c.pearson     Pearson r of the values
% c.pearsonLog  Pearson r of log10 values (pairs with both > 0)
% c.spearman    Spearman rho (average ranks for ties)
% NaN for fewer than 3 pairs (or for a constant vector). No Statistics Toolbox.

    a = a(:);  b = b(:);
    ok = isfinite(a) & isfinite(b);
    c.n = nnz(ok);
    c.pearson = NaN;  c.pearsonLog = NaN;  c.spearman = NaN;
    if c.n >= 3
        c.pearson  = r12(a(ok), b(ok));
        c.spearman = r12(tiedRank(a(ok)), tiedRank(b(ok)));
    end
    okL = ok & a > 0 & b > 0;
    if nnz(okL) >= 3, c.pearsonLog = r12(log10(a(okL)), log10(b(okL))); end
end

function r = r12(a, b)
    if std(a) == 0 || std(b) == 0, r = NaN; return; end
    cc = corrcoef(a, b);  r = cc(1, 2);
end

function r = tiedRank(v)
    [s, i] = sort(v(:));
    n = numel(s);  r = zeros(n, 1);  k = 1;
    while k <= n
        j = k;
        while j < n && s(j + 1) == s(k), j = j + 1; end
        r(i(k:j)) = (k + j) / 2;
        k = j + 1;
    end
end
