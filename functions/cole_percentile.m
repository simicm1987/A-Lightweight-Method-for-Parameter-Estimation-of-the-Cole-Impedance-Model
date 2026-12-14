function p = cole_percentile(A, q)
% ============================================================
% COLE_PERCENTILE  Percentile along columns (linear interpolation
%                  between order statistics); no toolbox needed.
%
%   p = cole_percentile(A, q),  q in [0, 100]
% ============================================================

if isvector(A), A = A(:); end
A = sort(A, 1);
n = size(A, 1);
pos = 1 + (n - 1) * q / 100;
lo = floor(pos);
hi = ceil(pos);
p = A(lo, :) + (pos - lo) * (A(hi, :) - A(lo, :));

end
