function P = cole_settings()
% ============================================================
% COLE_SETTINGS  Settings shared by all scripts.
%
%   Synthetic data (Table I): truncated Gaussian relative noise,
%   sigma = 0.5 %, truncation at 2 %, rng(0, 'twister').
%
%   Reference CNLS, protocol of T. J. Freeborn, Pers. Ubiquit. Comput.
%   23 (2019) 279-285:
%   - 100 random initial values, the converged fit with the lowest
%     objective is retained (cole_fit_cnls_multistart.m)
%   - objective without weighting: sum of (R - Rhat)^2 + (X - Xhat)^2
%   - stopping: at most 3000 model evaluations, relative parameter
%     step < 1e-10, relative change of the objective < 1e-6
%   - constraints: parameters > 0, alpha <= 1
%     (numerically Rinf >= 0, R1 > 1e-12, 1e-3 <= alpha <= 1)
%   - initial values (cole_cnls_random_starts.m, seed 1): Freeborn's
%     ranges, with the upper bound of Rinf0, R10 and both bounds of C0
%     widened by one decade; Rinf0, R10 log-uniform in
%     (1 Ohm, 10 kOhm), C0 log-uniform in (0.01 nF, 1 mF), alpha0
%     uniform in (0, 1); the same values are used in GNU Octave, on
%     the microcontroller and in DearEIS/pyimpspec
%   Solver: Levenberg-Marquardt (cole_fit_cnls.m; same algorithm on
%   the microcontroller, cole_cnls.h).
% ============================================================

P.sigma_noise = 0.005;
P.noise_limit = 0.02;
P.rng_seed    = 0;

P.cnls.weighting = 'unit';
P.cnls.max_evals = 3000;
P.cnls.tol_step  = 1e-10;
P.cnls.tol_cost  = 1e-6;
P.cnls.n_starts  = 100;
P.cnls.seed      = 1;

end
