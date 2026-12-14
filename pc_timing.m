% ============================================================
% pc_timing.m
%
% Repeated timing of the proposed estimator in GNU Octave.
%   Part A: datasets Z1-Z3, Delta alpha = 0.01 and 0.001
%   Part B: dataset Z2, N = 16 ... 256, Delta alpha = 0.01
%           (influence of N)
% Every configuration: 1 warm-up run (discarded) + n_repeat timed
% runs of one complete estimator call (fc search with parabolic refinement, alpha sweep, C).
% Reported: median, interquartile range, minimum and maximum time,
% median time per N*M, and linear fits of the median time versus
% N*M (all configurations) and versus N (Part B).
% Benchmark conditions are written to results/pc_environment.txt;
% all individual times to results/pc_timing_raw.csv.
%
% Implementation: 'loop' (same structure as the manuscript code and
% the embedded C code). Close other applications while it runs.
%
% Manuscript: Section III-A (execution time in GNU Octave)
% ============================================================

clear all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

alpha_steps_A = [0.01 0.001];
N_values_B    = [16 32 64 128 256];
n_repeat      = 20;
n_warmup      = 1;

results_dir = fullfile(here, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end
opts.implementation = 'loop'; opts.compute_fit = false; opts.store_curve = false;

cfg = {};
for d = 1:3, for s = alpha_steps_A, cfg(end+1, :) = {'A', d, [], s}; end, end
for N = N_values_B, cfg(end+1, :) = {'B', 2, N, 0.01}; end

% ---------------- benchmark conditions ----------------
cpu = 'unknown';
try
    tok = regexp(fileread('/proc/cpuinfo'), 'model name\s*:\s*([^\n]*)', 'tokens', 'once');
    if ~isempty(tok), cpu = strtrim(tok{1}); end
catch
end
fe = fopen(fullfile(results_dir, 'pc_environment.txt'), 'w');
fprintf(fe, 'Date: %s\nGNU Octave: %s\nPlatform: %s\nCPU: %s\n', datestr(now), version(), computer(), cpu);
try, fprintf(fe, 'Logical cores: %d\n', nproc()); catch, end
fprintf(fe, 'Implementation: %s\nWarm-up runs: %d\nTimed runs per configuration: %d\nTimer: tic/toc\n', opts.implementation, n_warmup, n_repeat);
sh = @(cmd) strtrim(nthargout(2, @system, cmd));
fprintf(fe, 'OS: %s\n', sh('. /etc/os-release && echo "$PRETTY_NAME"'));
fprintf(fe, 'Kernel: %s\n', sh('uname -r'));
fprintf(fe, 'CPU affinity: %s\n', sh(sprintf('taskset -pc %d | sed "s/.*: //"', getpid())));
fprintf(fe, 'P-cores / E-cores: %s / %s\n', sh('cat /sys/devices/cpu_core/cpus 2>/dev/null || echo n/a'), ...
                                            sh('cat /sys/devices/cpu_atom/cpus 2>/dev/null || echo n/a'));
fprintf(fe, 'Scaling governor: %s\n', sh('cat /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor | sort | uniq -c | tr -s " " | tr "\n" ";"'));
fprintf(fe, 'Power profile: %s\n', sh('powerprofilesctl get 2>/dev/null || echo n/a'));
fprintf(fe, 'Turbo disabled (no_turbo): %s\n', sh('cat /sys/devices/system/cpu/intel_pstate/no_turbo 2>/dev/null || echo n/a'));
fprintf(fe, 'AC power online: %s\n', sh('cat /sys/class/power_supply/A*/online 2>/dev/null || echo n/a'));
fprintf(fe, 'Load average before timing: %s\n', sh('cut -d" " -f1-3 /proc/loadavg'));
fprintf(fe, 'OMP/OpenBLAS threads: %s / %s\n', getenv('OMP_NUM_THREADS'), getenv('OPENBLAS_NUM_THREADS'));
fclose(fe);

% ---------------- timing ----------------
fr = fopen(fullfile(results_dir, 'pc_timing_raw.csv'), 'w');
fprintf(fr, 'part,dataset,N,alpha_step,M,run,time_s\n');
fs = fopen(fullfile(results_dir, 'pc_timing.csv'), 'w');
fprintf(fs, 'part,dataset,N,alpha_step,M,n_repeat,median_s,p25_s,p75_s,min_s,max_s,median_per_NM_ms\n');

fprintf('CPU: %s, GNU Octave %s, %d timed runs per configuration\n', cpu, version(), n_repeat);
fprintf('Part  Data    N   dalpha      M    median [s]   IQR [s]               min [s]    max [s]    t/(N*M) [ms]\n');
S = zeros(size(cfg, 1), 4);   % N, NM, median, part B flag
for c = 1:size(cfg, 1)
    [part, d, Nov, s] = cfg{c, :};
    [D, RR, XX] = cole_synthetic(d, Nov);
    for w = 1:n_warmup, cole_estimate_lightweight(D.ff, RR, XX, s, opts); end
    t = zeros(n_repeat, 1);
    for r = 1:n_repeat
        t0 = tic; e = cole_estimate_lightweight(D.ff, RR, XX, s, opts); t(r) = toc(t0);
        fprintf(fr, '%s,%s,%d,%g,%d,%d,%.6f\n', part, D.name, D.N, s, e.M_alpha, r, t(r));
    end
    NM = D.N * e.M_alpha;
    q = [median(t), cole_percentile(t, 25), cole_percentile(t, 75), min(t), max(t)];
    fprintf('  %s   %-4s %4d  %7.4f  %6d   %9.4f   [%9.4f %9.4f]  %9.4f  %9.4f   %9.5f\n', part, D.name, D.N, s, e.M_alpha, q, 1e3*q(1)/NM);
    fprintf(fs, '%s,%s,%d,%g,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n', part, D.name, D.N, s, e.M_alpha, n_repeat, q, 1e3*q(1)/NM);
    S(c, :) = [D.N, NM, q(1), strcmp(part, 'B')];
end
fclose(fr); fclose(fs);

% ---------------- linear fits ----------------
p = polyfit(S(:, 2), S(:, 3), 1);
R2 = 1 - sum((S(:, 3) - polyval(p, S(:, 2))).^2) / sum((S(:, 3) - mean(S(:, 3))).^2);
fprintf('Median time vs N*M (all configurations): t = %.4e * N*M + %.4e s, R^2 = %.4f\n', p, R2);
iB = S(:, 4) == 1;
pB = polyfit(S(iB, 1), S(iB, 3), 1);
R2B = 1 - sum((S(iB, 3) - polyval(pB, S(iB, 1))).^2) / sum((S(iB, 3) - mean(S(iB, 3))).^2);
fprintf('Median time vs N (Part B):               t = %.4e * N + %.4e s, R^2 = %.4f\n', pB, R2B);
