% ============================================================
% mcu_time_memory_TableIII.m
%
% Microcontroller results (arduino/Cole_estimator, nRF52840):
%   1) execution time of the proposed method for every dataset and
%      Delta alpha, time per N*M, and a linear fit t = k*N*M
%   2) reference CNLS on the same data: time of the 100 random starts,
%      fraction p of starts that reach the best cost (relative
%      tolerance 1e-4, single precision), number of starts needed for
%      a 99 % probability of reaching it, k99 = ceil(log(0.01)/log(1-p)),
%      longest single start, and the worst-case time k99 x longest
%      start, compared with the (deterministic) time of the proposed
%      method for Delta alpha = 0.01 and 0.001
%   3) program memory and static RAM of build A (proposed method)
%      and build B (CNLS), from the Arduino IDE
%
% Input: data/MCU_log.txt     (Serial Monitor output, see the sketch)
%        data/MCU_memory.txt  (line "A" or "B" followed by the two
%                              memory lines printed by the Arduino IDE)
%
% Manuscript: Section III-C, Table III, Fig. 4
% ============================================================

clear all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

log_file    = fullfile(here, 'data', 'MCU_log.txt');
memory_file = fullfile(here, 'data', 'MCU_memory.txt');
target      = 0.99;
tol_best    = 1e-4;

results_dir = fullfile(here, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end

PROP = read_log_lines(log_file, 'PROP,');   % dataset,N,alpha_step,M,time_s,Rinf,R0,C_nF,alpha,fc
CN   = read_log_lines(log_file, 'CNLS,');   % dataset,start,converged,iterations,evals,cost,time_s
num  = @(C) cellfun(@str2double, C);

% ---------------- 1) proposed method ----------------
N  = num(PROP(:, 2)); st = num(PROP(:, 3)); M = num(PROP(:, 4)); t = num(PROP(:, 5));
NM = N .* M;
fid = fopen(fullfile(results_dir, 'mcu_proposed_time.csv'), 'w');
fprintf(fid, 'dataset,N,alpha_step,M,time_s,time_per_NM_ms\n');
fprintf('Proposed method on the MCU\n');
fprintf('Dataset    N   dalpha      M     time [s]   t/(N*M) [ms]\n');
for k = 1:numel(t)
    fprintf('%-6s  %4d  %7.4f  %6d  %10.4f   %8.4f\n', PROP{k, 1}, N(k), st(k), M(k), t(k), 1e3*t(k)/NM(k));
    fprintf(fid, '%s,%d,%g,%d,%.6f,%.6f\n', PROP{k, 1}, N(k), st(k), M(k), t(k), 1e3*t(k)/NM(k));
end
fclose(fid);
kfit = (NM' * t) / (NM' * NM);
R2 = 1 - sum((t - kfit*NM).^2) / sum((t - mean(t)).^2);
fprintf('t = k*N*M: k = %.4f ms, R^2 = %.6f; t/(N*M) = %.4f - %.4f ms\n', 1e3*kfit, R2, 1e3*min(t./NM), 1e3*max(t./NM));

% ---------------- 2) CNLS: worst-case time ----------------
fid = fopen(fullfile(results_dir, 'mcu_cnls_time.csv'), 'w');
fprintf(fid, 'dataset,n_starts,time_all_starts_s,p_best,k99,median_start_s,longest_start_s,worst_case_time_s,proposed_time_dalpha_0p01_s,proposed_time_dalpha_0p001_s\n');
fprintf('\nReference CNLS on the MCU (100 random starts) and worst-case time for %g %% success\n', 100*target);
fprintf('Dataset  starts  all starts [s]  p(best)  k99  median start [s]  longest start [s]  worst-case [s] | proposed [s]: dalpha = 0.01   0.001\n');
ds = unique(CN(:, 1), 'stable');
for d = 1:numel(ds)
    R = CN(strcmp(CN(:, 1), ds{d}), :);
    conv = num(R(:, 3)); J = num(R(:, 6)); ts = num(R(:, 7));
    Jbest = min(J(conv == 1));
    p = mean(conv == 1 & J <= Jbest * (1 + tol_best));
    if p >= 1, k99 = 1; else, k99 = ceil(log(1 - target) / log(1 - p)); end
    tg = k99 * max(ts);
    tp = [NaN NaN];
    for q = 1:2
        ip = find(strcmp(PROP(:, 1), ds{d}) & abs(st - [0.01 0.001](q)) < 1e-9, 1);
        if ~isempty(ip), tp(q) = t(ip); end
    end
    fprintf('%-6s   %4d     %9.4f      %5.2f  %3d       %8.4f          %8.4f          %8.4f   |               %8.4f  %8.4f\n', ...
            ds{d}, numel(ts), sum(ts), p, k99, median(ts), max(ts), tg, tp);
    fprintf(fid, '%s,%d,%.6f,%.4f,%d,%.6f,%.6f,%.6f,%.6f,%.6f\n', ds{d}, numel(ts), sum(ts), p, k99, median(ts), max(ts), tg, tp);
end
fclose(fid);

% ---------------- 3) memory ----------------
txt = strsplit(fileread(memory_file), {"\r\n", "\n", "\r"});
lab = {}; prog = []; progmax = []; ram = []; rammax = []; cur = '';
for k = 1:numel(txt)
    L = strtrim(txt{k});
    if any(strcmp(L, {'A', 'B'})), cur = L; end
    tf = regexp(L, 'Sketch uses\s+(\d+)\s+bytes.*?Maximum is\s+(\d+)', 'tokens', 'once');
    if ~isempty(tf), lab{end+1} = cur; prog(end+1) = str2double(tf{1}); progmax(end+1) = str2double(tf{2}); end %#ok<AGROW>
    tr = regexp(L, 'Global variables use\s+(\d+)\s+bytes.*?Maximum is\s+(\d+)', 'tokens', 'once');
    if ~isempty(tr), ram(end+1) = str2double(tr{1}); rammax(end+1) = str2double(tr{2}); end %#ok<AGROW>
end
desc = struct('A', 'proposed method', 'B', 'CNLS');
fid = fopen(fullfile(results_dir, 'mcu_memory.csv'), 'w');
fprintf(fid, 'build,description,program_bytes,program_pct,static_RAM_bytes,RAM_pct\n');
fprintf('\nMemory (Arduino IDE)\n');
fprintf('Build  Firmware          program [B]  (%%)      static RAM [B]  (%%)\n');
for k = 1:numel(lab)
    fprintf('%-5s  %-16s  %10d  (%5.2f)  %12d    (%5.2f)\n', lab{k}, desc.(lab{k}), prog(k), 100*prog(k)/progmax(k), ram(k), 100*ram(k)/rammax(k));
    fprintf(fid, '%s,%s,%d,%.3f,%d,%.3f\n', lab{k}, desc.(lab{k}), prog(k), 100*prog(k)/progmax(k), ram(k), 100*ram(k)/rammax(k));
end
fclose(fid);
iA = find(strcmp(lab, 'A')); iB = find(strcmp(lab, 'B'));
if ~isempty(iA) && ~isempty(iB)
    fprintf('B - A: program %+d B, static RAM %+d B (build B includes the 100 x 4 initial values, 1600 B)\n', prog(iB) - prog(iA), ram(iB) - ram(iA));
end
