% ============================================================
% noise_robustness.m
%
% Robustness of the proposed estimator (Delta alpha = 0.01 and 0.001)
% for noise levels from 0.1 % to 2 %: n_sim independent realizations
% of truncated Gaussian relative noise (truncation at 4 sigma) per
% dataset, Delta alpha and noise level. Reported per parameter: mean
% and standard deviation of the signed relative deviation (RD) from
% the true value. For sigma = 0.5 % the first realization is the
% Table I dataset.
%
% Manuscript: Section III-A (robustness to noise)
% ============================================================

clear all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

alpha_steps  = [0.01 0.001];
sigma_levels = [0.001 0.0025 0.005 0.01 0.02];
n_sim        = 100;

results_dir = fullfile(here, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end
opts.implementation = 'vectorized'; opts.compute_fit = false; opts.store_curve = false;

fid = fopen(fullfile(results_dir, 'noise_robustness.csv'), 'w');
fprintf(fid, 'dataset,alpha_step,sigma_pct,n_sim,mean_RD_Rinf_pct,sd_RD_Rinf_pct,mean_RD_R1_pct,sd_RD_R1_pct,mean_RD_C_pct,sd_RD_C_pct,mean_RD_alpha_pct,sd_RD_alpha_pct\n');

fprintf('RD from the true parameters, mean +/- standard deviation over %d realizations\n', n_sim);
fprintf('Dataset  dalpha  sigma     Rinf               R1                 C                  alpha\n');

for dataset_id = 1:3
    D = cole_dataset(dataset_id);
    [R_ref, X_ref] = cole_impedance(D.ff, D.Rinf, D.R1, D.C, D.alpha);
    truth = [D.Rinf, D.R1, D.C, D.alpha];
    for a = alpha_steps
        for sigma = sigma_levels
            rng(0, 'twister');
            RD = zeros(n_sim, 4);
            for r = 1:n_sim
                [RR, XX] = cole_add_noise(R_ref, X_ref, sigma, 4*sigma);
                e = cole_estimate_lightweight(D.ff, RR, XX, a, opts);
                RD(r, :) = 100 * ([e.Rinf, e.R1, e.C, e.alpha] - truth) ./ truth;
            end
            m = mean(RD, 1); s = std(RD, 0, 1);
            fprintf('%-6s  %6.3f  %5.2f%%  ', D.name, a, 100*sigma);
            fprintf(' %+7.2f +/- %5.2f%%', [m; s]);
            fprintf('\n');
            fprintf(fid, '%s,%g,%g,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n', D.name, a, 100*sigma, n_sim, [m; s]);
        end
    end
end
fclose(fid);
