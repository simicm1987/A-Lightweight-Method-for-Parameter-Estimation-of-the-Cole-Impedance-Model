function [R, X, Z] = cole_impedance(ff, Rinf, R1, C, alpha)
% ============================================================
% COLE_IMPEDANCE  Cole-model impedance, Eq. (1).
%
%   [R, X, Z] = cole_impedance(ff, Rinf, R1, C, alpha)
%
%   Z = Rinf + R1 ./ (1 + R1*C*(j*2*pi*f).^alpha)
%   R = Re{Z},  X = -Im{Z} > 0  (manuscript convention Z = R - jX)
% ============================================================

ww = 2*pi*ff;

Z = Rinf + R1 ./ (1 + R1*C*(1i*ww).^alpha);

R = real(Z);
X = -imag(Z);

end
