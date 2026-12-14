function [D, RR, XX, noise_R, noise_X] = cole_synthetic(dataset_id, N_override)
% ============================================================
% COLE_SYNTHETIC  Perturbed synthetic dataset Z1, Z2 or Z3 exactly as
%                used for Table I (rng(0), sigma = 0.5 %, limit 2 %).
%
%   [D, RR, XX] = cole_synthetic(dataset_id)
%   [D, RR, XX] = cole_synthetic(dataset_id, N_override)
% ============================================================

if nargin < 2, N_override = []; end
P = cole_settings();
D = cole_dataset(dataset_id, N_override);
rng(P.rng_seed, 'twister');
[R_ref, X_ref] = cole_impedance(D.ff, D.Rinf, D.R1, D.C, D.alpha);
[RR, XX, noise_R, noise_X] = cole_add_noise(R_ref, X_ref, P.sigma_noise, P.noise_limit);

end
