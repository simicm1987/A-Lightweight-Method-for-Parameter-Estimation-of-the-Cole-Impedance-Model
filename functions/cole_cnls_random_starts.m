function P0 = cole_cnls_random_starts(n_starts, seed)
% ============================================================
% COLE_CNLS_RANDOM_STARTS  Random initial values of the reference CNLS.
%
%   P0 = cole_cnls_random_starts(n_starts, seed)
%
%   P0 : n_starts x 4 matrix, rows [Rinf0, R10, C0, alpha0]
%
%   Fixed ranges, independent of the data (ranges of T. J. Freeborn,
%   Pers. Ubiquit. Comput. 23 (2019) 279-285, with the upper bound of
%   Rinf0, R10 and both bounds of C0 widened by one decade so that all
%   datasets of the study are covered):
%     Rinf0, R10 ~ log-uniform in (1 Ohm, 10 kOhm)
%     C0         ~ log-uniform in (0.01 nF, 1 mF)
%     alpha0     ~ uniform in (0, 1)
%
%   Draws are made row by row with rng(seed, 'twister'); the global
%   random number generator state is saved and restored. The same
%   values are used by the CNLS in GNU Octave
%   (cole_fit_cnls_multistart.m), on the microcontroller
%   (export_mcu_headers.m) and in DearEIS/pyimpspec.
% ============================================================

rng_state = rng();
rng(seed, 'twister');
U = zeros(n_starts, 4);
for j = 1:n_starts
    U(j, :) = rand(1, 4);
end
rng(rng_state);

Rinf0  = 10.^(0 + 4*U(:, 1));      % 1 Ohm ... 10 kOhm
R10    = 10.^(0 + 4*U(:, 2));      % 1 Ohm ... 10 kOhm
C0     = 10.^(-11 + 8*U(:, 3));    % 1e-11 F ... 1e-3 F
alpha0 = U(:, 4);                  % 0 ... 1

P0 = [Rinf0, R10, C0, alpha0];

end
