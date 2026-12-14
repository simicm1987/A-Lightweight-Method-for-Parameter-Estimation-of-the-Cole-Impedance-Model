% ============================================================
% alpha_step_tradeoff.m
%
% Accuracy of the proposed method versus the alpha step Delta alpha
% (Table I datasets). The corresponding execution times on the
% microcontroller are reported by mcu_time_memory_TableIII.m
% (t = N * M * t_NM, M = 1/Delta alpha).
%
% The relative error of C is split into the contributions of the
% estimated alpha, fc and R1 (exact for the log-ratio):
%   ln(Chat/C) = -(alphahat - alpha) ln(2 pi fc)
%                - alphahat ln(fchat/fc) - ln(R1hat/R1)
% reported as 100 x each term.
%
% Manuscript: Section III-A (error of C) and Section III-C
% (trade-off between accuracy and execution time)
% ============================================================

clear all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

alpha_steps = [0.01 0.001 0.0001];

results_dir = fullfile(here, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end
opts.implementation = 'vectorized'; opts.compute_fit = false; opts.store_curve = false;

fid = fopen(fullfile(results_dir, 'alpha_step_tradeoff.csv'), 'w');
fprintf(fid, 'dataset,N,alpha_step,M,RD_Rinf_pct,RD_R1_pct,RD_C_pct,RD_alpha_pct,MARD_R_pct,MARD_X_pct,C_term_alpha_pct,C_term_fc_pct,C_term_R1_pct\n');

fprintf('Dataset  dalpha      M     RD Rinf   RD R1     RD C      RD alpha  MARD_R  MARD_X | C error: alpha-term  fc-term  R1-term\n');
for dataset_id = 1:3
    [D, RR, XX] = cole_synthetic(dataset_id);
    truth = [D.Rinf, D.R1, D.C, D.alpha];
    for s = alpha_steps
        e = cole_estimate_lightweight(D.ff, RR, XX, s, opts);
        r = 100 * ([e.Rinf, e.R1, e.C, e.alpha] - truth) ./ truth;
        t = 100 * [-(e.alpha - D.alpha) * log(2*pi*D.fc), -e.alpha * log(e.fc / D.fc), -log(e.R1 / D.R1)];
        fprintf('%-6s  %7.4f  %6d  %+7.2f%%  %+7.2f%%  %+7.2f%%  %+7.2f%%  %5.2f%%  %5.2f%% |        %+7.2f%%  %+7.2f%%  %+7.2f%%\n', ...
                D.name, s, e.M_alpha, r, e.MARD_R, e.MARD_X, t);
        fprintf(fid, '%s,%d,%g,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n', D.name, D.N, s, e.M_alpha, r, e.MARD_R, e.MARD_X, t);
    end
end
fclose(fid);
