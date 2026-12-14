function cole_run_isolated(script_path)
% ============================================================
% COLE_RUN_ISOLATED  Runs an analysis script in its own function
%                    workspace, so that "clear all" inside the script
%                    does not clear the variables of the caller
%                    (RUN_ALL.m).
% ============================================================
run(script_path);
end
