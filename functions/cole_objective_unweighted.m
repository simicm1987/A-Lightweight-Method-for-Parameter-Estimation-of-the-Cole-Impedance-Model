function J = cole_objective_unweighted(ff, RR, XX, p)
% COLE_OBJECTIVE_UNWEIGHTED  Objective of the reference CNLS (Freeborn 2019):
%   J = sum of (R - Rhat)^2 + (X - Xhat)^2,  p = [Rinf, R1, C, alpha]
[Rh, Xh] = cole_impedance(ff, p(1), p(2), p(3), p(4));
J = sum((RR(:) - Rh(:)).^2) + sum((XX(:) - Xh(:)).^2);
end
