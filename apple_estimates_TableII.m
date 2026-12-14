% ============================================================
% apple_estimates_TableII.m
%
% Edible and rotten apple regions (AD5933, 96 points, 5-100 kHz):
% Cole parameters and fitting errors of the proposed method
% (Delta alpha = 0.001) and of the reference CNLS (settings in
% functions/cole_settings.m). Table II and data for Fig. 3
% (results/apple_<region>.mat, used by apple_nyquist_Fig3.m).
%
% Input: data/healthy_apple_AD5933.txt, data/unhealthy_apple_AD5933.txt
%        columns: frequency (kHz), R (Ohm), X = -Im{Z} > 0 (Ohm)
%
% Manuscript: Section III-B, Table II, Fig. 3
% ============================================================

clear all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

alpha_step = 0.001;
regions = {'edible', 'healthy_apple_AD5933.txt'; ...
           'rotten', 'unhealthy_apple_AD5933.txt'};

P = cole_settings();
results_dir = fullfile(here, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end

fid = fopen(fullfile(results_dir, 'apple_estimates_TableII.csv'), 'w');
fprintf(fid, 'region,method,Rinf_Ohm,R0_Ohm,C_uF,alpha,MARD_R_pct,MARD_X_pct\n');

fprintf('TABLE II\n');
fprintf('Region  Method     Rinf [Ohm]  R0 [Ohm]  C [uF]   alpha   MARD_R  MARD_X\n');
for g = 1:size(regions, 1)
    data = dlmread(fullfile(here, 'data', regions{g, 2}), '\t');
    ff = 1e3 * data(:, 1).';
    RR = data(:, 2).';
    XX = data(:, 3).';

    e = cole_estimate_lightweight(ff, RR, XX, alpha_step);
    R_est = e.R_fit; X_est = e.X_fit;

    c = cole_fit_cnls_multistart(ff, RR, XX, P.cnls.n_starts, P.cnls.seed, P.cnls);
    [R_cnls, X_cnls] = cole_impedance(ff, c.Rinf, c.R1, c.C, c.alpha);

    rows = {'proposed', e.Rinf, e.R0, e.C, e.alpha, e.MARD_R, e.MARD_X; ...
            'CNLS', c.Rinf, c.Rinf + c.R1, c.C, c.alpha, ...
            100*mean(abs((RR - R_cnls)./RR)), 100*mean(abs((XX - X_cnls)./XX))};
    for k = 1:2
        v = rows(k, :);
        fprintf('%-7s %-9s  %9.2f  %9.2f  %6.3f  %6.3f  %5.2f%%  %5.2f%%\n', ...
                regions{g, 1}, v{1}, v{2}, v{3}, 1e6*v{4}, v{5}, v{6}, v{7});
        fprintf(fid, '%s,%s,%.4f,%.4f,%.6f,%.5f,%.4f,%.4f\n', regions{g, 1}, v{1}, v{2}, v{3}, 1e6*v{4}, v{5}, v{6}, v{7});
    end

    save(fullfile(results_dir, sprintf('apple_%s.mat', regions{g, 1})), ...
         'ff', 'RR', 'XX', 'R_est', 'X_est', 'R_cnls', 'X_cnls');
end
fclose(fid);
