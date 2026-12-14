% ============================================================
% criterion_comparison.m
%
% Selection criterion of the alpha sweep, Eq. (8): MARD_R + MARD_X
% (proposed) compared with
%   'unweighted'       - mean(|Z - Zhat|^2), the objective of the
%                        reference CNLS (Freeborn 2019)
%   'modulus_weighted' - mean(|Z - Zhat|^2 / |Z|^2), the common EIS
%                        weighting
% Neither alternative divides by X. Only the criterion changes;
% Eqs. (6), (7) and (9) and Delta alpha = 0.01 are the same.
%
% Data: Z2 parameters, 10 Hz - 100 MHz (256 log points), where X
% approaches zero at both ends of the range; relative noise 0.5 % and
% additive noise 0.1 % of max|Z|.
% Reported: mean |RD| from the true parameters over n_sim noise
% realizations (same realizations for all criteria) and the smallest
% X/|Z| of the grid.
%
% Manuscript: Section III-A (choice of the criterion)
% ============================================================

clear all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

alpha_step = 0.01;
n_sim      = 200;
criteria   = {'MARD', 'unweighted', 'modulus_weighted'};

results_dir = fullfile(here, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end

ffx = logspace(log10(10), log10(100e6), 256);
cases = {'extended', 2, ffx, 'relative', 0.005; ...
         'extended', 2, ffx, 'additive', 0.001};

fid = fopen(fullfile(results_dir, 'criterion_comparison.csv'), 'w');
fprintf(fid, 'case,dataset,noise_model,sigma_pct,min_X_over_absZ,criterion,mean_absRD_Rinf_pct,mean_absRD_R1_pct,mean_absRD_C_pct,mean_absRD_alpha_pct\n');

fprintf('Mean |RD| from the true parameters over %d realizations\n', n_sim);
fprintf('Case      Data  Noise           min X/|Z|  Criterion          Rinf      R1        C         alpha\n');

for c = 1:size(cases, 1)
    [cname, d, ff, model, sigma] = cases{c, :};
    D = cole_dataset(d);
    if isempty(ff), ff = D.ff; end
    truth = [D.Rinf, D.R1, D.C, D.alpha];
    [R_ref, X_ref] = cole_impedance(ff, D.Rinf, D.R1, D.C, D.alpha);
    minXZ = min(X_ref ./ hypot(R_ref, X_ref));

    A = zeros(n_sim, 4, numel(criteria));
    rng(0, 'twister');
    for r = 1:n_sim
        [RR, XX] = cole_add_noise(R_ref, X_ref, sigma, 4*sigma, model);
        for k = 1:numel(criteria)
            o = struct('implementation', 'vectorized', 'compute_fit', false, 'store_curve', false, 'criterion', criteria{k});
            e = cole_estimate_lightweight(ff, RR, XX, alpha_step, o);
            A(r, :, k) = abs(100 * ([e.Rinf, e.R1, e.C, e.alpha] - truth) ./ truth);
        end
    end
    for k = 1:numel(criteria)
        m = mean(A(:, :, k), 1);
        fprintf('%-9s %-4s  %-8s %4.1f%%  %9.1e  %-17s %7.2f%%  %7.2f%%  %7.2f%%  %7.2f%%\n', ...
                cname, D.name, model, 100*sigma, minXZ, criteria{k}, m);
        fprintf(fid, '%s,%s,%s,%g,%.4e,%s,%.4f,%.4f,%.4f,%.4f\n', cname, D.name, model, 100*sigma, minXZ, criteria{k}, m);
    end
end
fclose(fid);
