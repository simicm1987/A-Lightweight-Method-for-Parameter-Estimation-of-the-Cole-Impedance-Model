% ============================================================
% cnls_verification_DearEIS.m
%
% Independent verification of the reference CNLS with
% DearEIS/pyimpspec. For Z1-Z3 (Table I data) and the two
% apple regions, pyimpspec fits the Cole model from the same 100 random
% initial values as our CNLS (methods 'leastsq' and 'least_squares',
% no weighting, max 3000 evaluations; python/dearEIS_fit.py). As for
% our CNLS, the converged fit with the lowest objective is retained.
%
% Both solutions are evaluated with the same objective in GNU Octave,
% J = sum of (R - Rhat)^2 + (X - Xhat)^2. Reported: J_DearEIS / J_CNLS
% and the largest relative difference of Rinf, R1, C and alpha.
% All individual fits: results/cnls_verification_DearEIS_all_starts.csv;
% software versions: results/cnls_verification_DearEIS_versions.txt.
%
% Requires Python 3 with pyimpspec (pip install pyimpspec); skipped
% otherwise.
%
% Manuscript: Section III-A (reference CNLS)
% ============================================================

clear all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

python_cmd = '~/venv-eis/bin/python';

P = cole_settings();
results_dir = fullfile(here, 'results');
work_dir = fullfile(results_dir, 'DearEIS_input');
if ~exist(work_dir, 'dir'), mkdir(work_dir); end

py = strrep(python_cmd, '~', getenv('HOME'));
[st, ~] = system(sprintf('"%s" -c "import pyimpspec"', py));
if st ~= 0
    setenv('COLE_STEP_SKIPPED', 'Python/pyimpspec not available');
    return;
end

% ---------------- data ----------------
names = {'Z1', 'Z2', 'Z3', 'apple_edible', 'apple_rotten'};
files = {'', '', '', 'healthy_apple_AD5933.txt', 'unhealthy_apple_AD5933.txt'};
DS = struct('name', {}, 'ff', {}, 'RR', {}, 'XX', {});
for k = 1:numel(names)
    if k <= 3
        [D, RR, XX] = cole_synthetic(k);
        ff = D.ff;
    else
        data = dlmread(fullfile(here, 'data', files{k}), '\t');
        ff = 1e3 * data(:, 1).'; RR = data(:, 2).'; XX = data(:, 3).';
    end
    DS(k) = struct('name', names{k}, 'ff', ff, 'RR', RR, 'XX', XX);
end

fd = fopen(fullfile(work_dir, 'datasets.csv'), 'w');
fprintf(fd, 'name,file\n');
for k = 1:numel(DS)
    f = fullfile(work_dir, [DS(k).name '.csv']);
    dlmwrite(f, [DS(k).ff(:), DS(k).RR(:), -DS(k).XX(:)], 'delimiter', ',', 'precision', '%.12g');
    fprintf(fd, '%s,%s\n', DS(k).name, f);
end
fclose(fd);
dlmwrite(fullfile(work_dir, 'starts.csv'), cole_cnls_random_starts(P.cnls.n_starts, P.cnls.seed), ...
         'delimiter', ',', 'precision', '%.12g');

% ---------------- pyimpspec ----------------
out_csv = fullfile(results_dir, 'cnls_verification_DearEIS_all_starts.csv');
cmd = sprintf('"%s" "%s" "%s" "%s" "%s" "%s"', py, fullfile(here, 'python', 'dearEIS_fit.py'), ...
              fullfile(work_dir, 'datasets.csv'), fullfile(work_dir, 'starts.csv'), out_csv, ...
              fullfile(results_dir, 'cnls_verification_DearEIS_versions.txt'));
[st, msg] = system(cmd);
if st ~= 0
    error('dearEIS_fit.py failed: %s', msg);
end
F = read_log_lines(out_csv, 'FIT,');   % dataset,method,start,success,nfev,Rinf,R1,C,alpha

% ---------------- comparison ----------------
Jfun = @(d, p) cole_objective_unweighted(d.ff, d.RR, d.XX, p);

fid = fopen(fullfile(results_dir, 'cnls_verification_DearEIS.csv'), 'w');
fprintf(fid, 'dataset,method,J_DearEIS_over_J_CNLS,max_rel_param_diff,Rinf_DearEIS,R1_DearEIS,C_DearEIS,alpha_DearEIS,Rinf_CNLS,R1_CNLS,C_CNLS,alpha_CNLS\n');
fprintf('Reference CNLS verified with DearEIS/pyimpspec (same 100 initial values, same objective)\n');
fprintf('Dataset        Method          J_DearEIS/J_CNLS   max. rel. parameter difference\n');
for k = 1:numel(DS)
    d = DS(k);
    c = cole_fit_cnls_multistart(d.ff, d.RR, d.XX, P.cnls.n_starts, P.cnls.seed, P.cnls);
    pc = [c.Rinf, c.R1, c.C, c.alpha];
    Jc = Jfun(d, pc);
    for method = {'leastsq', 'least_squares'}
        sel = strcmp(F(:, 1), d.name) & strcmp(F(:, 2), method{1});
        G = F(sel, :);
        ok  = cellfun(@str2double, G(:, 4)) == 1;
        Pm  = cellfun(@str2double, G(:, 6:9));
        J = inf(size(Pm, 1), 1);
        for j = 1:size(Pm, 1)
            if all(isfinite(Pm(j, :))), J(j) = Jfun(d, Pm(j, :)); end
        end
        if any(ok), J(~ok) = inf; end
        [Jd, jb] = min(J);
        pd = Pm(jb, :);
        dmax = max(abs(pd - pc) ./ abs(pc));
        fprintf('%-13s  %-14s  %14.6f      %10.2e\n', d.name, method{1}, Jd / Jc, dmax);
        fprintf(fid, '%s,%s,%.8f,%.4e,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n', d.name, method{1}, Jd / Jc, dmax, pd, pc);
    end
end
fclose(fid);
