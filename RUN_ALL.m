% ============================================================
% RUN_ALL.m
%
% Runs all scripts of the package. Results: results/ (a previous
% results/ folder is moved to results_archive/). Console output:
% results/RUN_ALL_log.txt.
%
%   export_mcu_headers               data and CNLS initial values for the microcontroller
%   synthetic_accuracy_TableI_Fig2   Table I and Fig. 2: proposed method vs CNLS, synthetic data
%   cnls_verification_DearEIS        reference CNLS verified with DearEIS
%                                    [skipped without Python/pyimpspec]
%   apple_estimates_TableII          Table II: apple regions, proposed method vs CNLS
%   apple_nyquist_Fig3               Fig. 3 [needs data/edible_apple.png, data/rotten_apple.png]
%   mcu_time_memory_TableIII         Table III: microcontroller time and memory
%                                    [needs data/MCU_log.txt, data/MCU_memory.txt]
%   pc_timing                        execution time in GNU Octave
%   fc_peak_resolution_and_range     resolution and position of the reactance peak
%   noise_robustness                 repeated simulations at five noise levels
%   criterion_comparison             MARD versus unweighted and modulus-weighted criteria
%   alpha_step_tradeoff              accuracy versus Delta alpha, error terms of C
% ============================================================

clear all; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));

steps = { ...
 'export_mcu_headers.m',                {}; ...
 'synthetic_accuracy_TableI_Fig2.m',    {}; ...
 'cnls_verification_DearEIS.m',         {}; ...
 'apple_estimates_TableII.m',           {}; ...
 'apple_nyquist_Fig3.m',                {'data/edible_apple.png', 'data/rotten_apple.png'}; ...
 'mcu_time_memory_TableIII.m',          {'data/MCU_log.txt', 'data/MCU_memory.txt'}; ...
 'pc_timing.m',                         {}; ...
 'fc_peak_resolution_and_range.m',      {}; ...
 'noise_robustness.m',                  {}; ...
 'criterion_comparison.m',              {}; ...
 'alpha_step_tradeoff.m',               {}};

results_dir = fullfile(here, 'results');
if exist(results_dir, 'dir')
    arch = fullfile(here, 'results_archive');
    if ~exist(arch, 'dir'), mkdir(arch); end
    movefile(results_dir, fullfile(arch, ['results_' datestr(now, 'yyyymmdd_HHMMSS')]));
end
mkdir(results_dir);

log_file = fullfile(results_dir, 'RUN_ALL_log.txt');
diary(log_file); diary on;
fprintf('RUN_ALL  %s  GNU Octave %s\n', datestr(now), version());

status = cell(size(steps, 1), 1);
for k = 1:size(steps, 1)
    need = steps{k, 2};
    missing = need(~cellfun(@(f) exist(fullfile(here, f), 'file') > 0, need));
    fprintf('\n#### %s\n', steps{k, 1});
    if ~isempty(missing)
        status{k} = ['SKIPPED (missing ' strjoin(missing, ', ') ')'];
        fprintf('%s\n', status{k});
        continue;
    end
    t0 = tic;
    setenv('COLE_STEP_SKIPPED', '');
    try
        cole_run_isolated(fullfile(here, steps{k, 1}));
        if isempty(getenv('COLE_STEP_SKIPPED'))
            status{k} = sprintf('OK (%.1f s)', toc(t0));
        else
            status{k} = ['SKIPPED (' getenv('COLE_STEP_SKIPPED') ')'];
            fprintf('%s\n', status{k});
        end
    catch err
        status{k} = ['FAILED: ' err.message];
        fprintf('%s\n', status{k});
    end
    close all;
end

fprintf('\n#### SUMMARY\n');
for k = 1:size(steps, 1)
    fprintf('%-44s %s\n', steps{k, 1}, status{k});
end
diary off;
