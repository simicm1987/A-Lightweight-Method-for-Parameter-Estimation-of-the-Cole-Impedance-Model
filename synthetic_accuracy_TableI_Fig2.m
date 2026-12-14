% ============================================================
% synthetic_accuracy_TableI_Fig2.m
%
% Synthetic datasets Z1-Z3 with known parameters (Table I data):
% absolute relative deviations from the true parameters for the
% proposed method (Delta alpha = 0.01 and 0.001) and for the reference
% CNLS, together with the fitting errors MARD_R and MARD_X.
% Also produces Fig. 2(a)-(d) (proposed method, Delta alpha = 0.01).
%
% Manuscript: Section III-A, Table I, Fig. 2
% ============================================================

clear all; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

alpha_steps  = [0.01 0.001];
fig_alpha_step = 0.01;
make_figures = true;

P = cole_settings();
results_dir = fullfile(here, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end

fid = fopen(fullfile(results_dir, 'synthetic_accuracy_TableI.csv'), 'w');
fprintf(fid, 'dataset,N,method,absRD_Rinf_pct,absRD_R0minusRinf_pct,absRD_C_pct,absRD_alpha_pct,MARD_R_pct,MARD_X_pct\n');

fprintf('TABLE I: |RD| from the true parameters and fitting error (MARD)\n');
fprintf('Dataset   N   Method              |RD| Rinf  |RD| R0-Rinf  |RD| C   |RD| alpha   MARD_R   MARD_X\n');

for dataset_id = 1:3

    [D, RR, XX, noise_R, noise_X] = cole_synthetic(dataset_id);
    truth = [D.Rinf, D.R1, D.C, D.alpha];

    rows = {};
    for s = alpha_steps
        e = cole_estimate_lightweight(D.ff, RR, XX, s);
        rows(end+1, :) = {sprintf('proposed, %g', s), [e.Rinf, e.R1, e.C, e.alpha], e.MARD_R, e.MARD_X}; %#ok<SAGROW>
        if s == fig_alpha_step, e_fig = e; end
    end
    c = cole_fit_cnls_multistart(D.ff, RR, XX, P.cnls.n_starts, P.cnls.seed, P.cnls);
    [Rc, Xc] = cole_impedance(D.ff, c.Rinf, c.R1, c.C, c.alpha);
    rows(end+1, :) = {'CNLS', [c.Rinf, c.R1, c.C, c.alpha], 100*mean(abs((RR - Rc)./RR)), 100*mean(abs((XX - Xc)./XX))};

    for k = 1:size(rows, 1)
        ard = abs(100 * (rows{k, 2} - truth) ./ truth);
        fprintf('%-6s %4d   %-17s  %8.2f%%   %9.2f%%  %8.2f%%  %8.2f%%   %6.2f%%  %6.2f%%\n', ...
                D.name, D.N, rows{k, 1}, ard, rows{k, 3}, rows{k, 4});
        fprintf(fid, '%s,%d,"%s",%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n', D.name, D.N, rows{k, 1}, ard, rows{k, 3}, rows{k, 4});
    end

    if make_figures
        cole_plot_fig2(results_dir, dataset_id, RR, XX, e_fig.R_fit, e_fig.X_fit, noise_R, noise_X);
    end
end
fclose(fid);
