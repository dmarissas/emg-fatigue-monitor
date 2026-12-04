function rho = spearman_rank(x, y)
%SPEARMAN_RANK  Spearman rank correlation, written by hand (no toolbox).
%   rho = spearman_rank(x, y) ranks both vectors (ties get the average
%   rank) and returns the Pearson correlation of the ranks. Returns NaN if
%   either vector is constant.

    rx = rank_avg(x); ry = rank_avg(y);
    if numel(rx) < 2 || all(rx == rx(1)) || all(ry == ry(1)), rho = NaN; return; end
    c = corrcoef(rx, ry);
    rho = c(1, 2);
end

function r = rank_avg(x)
    x = x(:); [xs, o] = sort(x); n = numel(x); r = zeros(n, 1); k = 1;
    while k <= n
        j = k;
        while j < n && xs(j+1) == xs(k), j = j + 1; end
        r(o(k:j)) = (k + j)/2;
        k = j + 1;
    end
end
