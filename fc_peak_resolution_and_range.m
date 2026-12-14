% ============================================================
% fc_peak_resolution_and_range.m
%
% Accuracy of the fc estimate (reactance maximum refined by the
% least-squares parabola, fc_window_dec = 0.3) and of the
% resulting Cole parameters (proposed method, Delta alpha = 0.01),
% model parameters of Z2.
%
%   Part A: number of points N, perturbed data of the manuscript
%           (rng(0) for each N), 3 kHz - 1 MHz, log spacing
%   Part B: insufficient resolution of the peak, noiseless data,
%           3 kHz - 1 MHz, log spacing, N varied; with the largest grid error of the discrete reactance maximum
% (before the parabolic refinement), 10^(0.5 log10(fmax/fmin)/(N-1)) - 1, 10^(0.5 log10(fmax/fmin)/(N-1)) - 1
%   Part C: peak near the edge of or outside the measured range,
%           noiseless data, the measurement window of Z2 (3 kHz - 1 MHz,
%           N = 256, log spacing) shifted by 'shift' decades; "edge"
%           = fc selected at the first or last frequency point
%
% Manuscript: Section III-A (influence of N, resolution and
% position of the reactance peak)
% ============================================================

clear all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

alpha_step = 0.01;
N_A     = [16 32 64 128 256];
N_B     = [8 12 16 24 32 48 64 96 128 256];
N_C     = 256;
shift_C = -2:0.25:2;

results_dir = fullfile(here, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end
opts.compute_fit = false; opts.store_curve = false;
yn = {'no', 'yes'};

D0 = cole_dataset(2);
truth = [D0.Rinf, D0.R1, D0.C, D0.alpha, D0.fc];
rd = @(e) 100 * ([e.Rinf, e.R1, e.C, e.alpha, e.fc] - truth) ./ truth;

fid = fopen(fullfile(results_dir, 'fc_peak_resolution_and_range.csv'), 'w');
fprintf(fid, 'part,N,fmin_Hz,fmax_Hz,shift_dec,max_grid_error_fc_pct,edge,RD_Rinf_pct,RD_R1_pct,RD_C_pct,RD_alpha_pct,RD_fc_pct\n');

% ---------------- Part A ----------------
fprintf('Part A: number of points, perturbed data (Z2, 3 kHz - 1 MHz)\n');
fprintf('   N    RD fc     RD Rinf    RD R1      RD C     RD alpha\n');
for N = N_A
    [D, RR, XX] = cole_synthetic(2, N);
    r = rd(cole_estimate_lightweight(D.ff, RR, XX, alpha_step, opts));
    fprintf('%4d  %+7.2f%%  %+7.2f%%  %+7.2f%%  %+7.2f%%  %+7.2f%%\n', N, r(5), r(1:4));
    fprintf(fid, 'A,%d,%g,%g,,,,%.4f,%.4f,%.4f,%.4f,%.4f\n', N, D.ff(1), D.ff(end), r);
end

% ---------------- Part B ----------------
fprintf('\nPart B: resolution of the reactance peak, noiseless data (3 kHz - 1 MHz)\n');
fprintf('   N   max grid error (discrete)   RD fc     RD Rinf    RD R1      RD C     RD alpha\n');
for N = N_B
    ff = logspace(log10(D0.fmin), log10(D0.fmax), N);
    [R, X] = cole_impedance(ff, D0.Rinf, D0.R1, D0.C, D0.alpha);
    r = rd(cole_estimate_lightweight(ff, R, X, alpha_step, opts));
    ge = 100 * (10^(0.5*log10(D0.fmax/D0.fmin)/(N-1)) - 1);
    fprintf('%4d        %6.2f%%          %+7.2f%%  %+7.2f%%  %+7.2f%%  %+7.2f%%  %+7.2f%%\n', N, ge, r(5), r(1:4));
    fprintf(fid, 'B,%d,%g,%g,,%.4f,,%.4f,%.4f,%.4f,%.4f,%.4f\n', N, ff(1), ff(end), ge, r);
end

% ---------------- Part C ----------------
fprintf('\nPart C: position of the reactance peak, noiseless data (window 3 kHz - 1 MHz shifted, N = %d), true fc = %.0f Hz\n', N_C, D0.fc);
fprintf(' shift   fmin [Hz]   fmax [Hz]  edge   RD fc      RD Rinf    RD R1      RD C       RD alpha\n');
for s = shift_C
    ff = logspace(log10(D0.fmin) + s, log10(D0.fmax) + s, N_C);
    [R, X] = cole_impedance(ff, D0.Rinf, D0.R1, D0.C, D0.alpha);
    e = cole_estimate_lightweight(ff, R, X, alpha_step, opts);
    r = rd(e);
    fprintf('%+5.2f  %10.1f  %10.1f   %-4s %+8.2f%%  %+8.2f%%  %+8.2f%%  %+9.2f%%  %+8.2f%%\n', ...
            s, ff(1), ff(end), yn{e.fc_at_edge + 1}, r(5), r(1:4));
    fprintf(fid, 'C,%d,%g,%g,%g,,%d,%.4f,%.4f,%.4f,%.4f,%.4f\n', N_C, ff(1), ff(end), s, e.fc_at_edge, r);
end
fclose(fid);
