function [RR, XX, noise_R, noise_X] = cole_add_noise(R_ref, X_ref, sigma, limit, model)
% ============================================================
% COLE_ADD_NOISE  Truncated zero-mean Gaussian perturbations.
%
%   [RR, XX] = cole_add_noise(R_ref, X_ref, sigma, limit)
%   [RR, XX] = cole_add_noise(R_ref, X_ref, sigma, limit, model)
%
%   model = 'relative' (default, as in the manuscript):
%       RR = R_ref .* (1 + nR),  XX = X_ref .* (1 + nX)
%       nR, nX ~ N(0, sigma^2), samples with |n| > limit redrawn.
%
%   model = 'additive' (used only in the objective-function study):
%       RR = R_ref + nR*Zmax,  XX = X_ref + nX*Zmax,
%       Zmax = max(|Z_ref|), same truncated Gaussian nR, nX.
%
%   The order of random draws is identical to the original implementation,
%   so rng(0,'twister') + sigma = 0.005 + limit = 0.02 reproduces
%   the perturbed datasets of Table I exactly.
% ============================================================

if nargin < 5 || isempty(model)
    model = 'relative';
end

N = numel(R_ref);

noise_R = sigma * randn(1, N);
noise_X = sigma * randn(1, N);

while any(abs(noise_R) > limit)
    idx_noise = find(abs(noise_R) > limit);
    noise_R(idx_noise) = sigma * randn(1, length(idx_noise));
end

while any(abs(noise_X) > limit)
    idx_noise = find(abs(noise_X) > limit);
    noise_X(idx_noise) = sigma * randn(1, length(idx_noise));
end

R_ref = R_ref(:).';
X_ref = X_ref(:).';

switch model
    case 'relative'
        RR = R_ref .* (1 + noise_R);
        XX = X_ref .* (1 + noise_X);
    case 'additive'
        Zmax = max(sqrt(R_ref.^2 + X_ref.^2));
        RR = R_ref + noise_R * Zmax;
        XX = X_ref + noise_X * Zmax;
    otherwise
        error('Unknown noise model (use ''relative'' or ''additive'').');
end

end
