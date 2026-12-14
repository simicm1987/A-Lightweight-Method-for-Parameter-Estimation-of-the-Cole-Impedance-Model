function out = cole_fit_cnls_multistart(ff, RR, XX, n_starts, seed, opts)
% ============================================================
% COLE_FIT_CNLS_MULTISTART  Reference CNLS: fits from n_starts random
%                           initial values (cole_cnls_random_starts.m)
%                           and keeps the converged fit with the lowest
%                           objective, as in T. J. Freeborn,
%                           Pers. Ubiquit. Comput. 23 (2019) 279-285.
%
%   out = cole_fit_cnls_multistart(ff, RR, XX, n_starts, seed)
%   out = cole_fit_cnls_multistart(ff, RR, XX, n_starts, seed, opts)
%
%   opts: options of cole_fit_cnls (defaults: objective and stopping
%         criteria of Freeborn 2019)
%
%   out: fields of the best cole_fit_cnls result, plus
%     .n_starts, .n_converged, .best_start,
%     .n_reached_best   - converged starts whose objective is at most
%                         1e-4 (relative) above the best objective
%     .total_iterations, .total_model_evals
%     .any_converged    - false if no start converged (best cost kept)
% ============================================================

if nargin < 6, opts = struct(); end

ff = ff(:).';
RR = RR(:).';
XX = XX(:).';

% ---- random initial values ----
P0 = cole_cnls_random_starts(n_starts, seed);
Rinf0  = P0(:, 1);
R10    = P0(:, 2);
C0     = P0(:, 3);
alpha0 = P0(:, 4);


% ---- fit from every initial value ---------------------------
fits = cell(1, n_starts);
costs = inf(1, n_starts);
conv  = false(1, n_starts);
tot_it = 0;
tot_ev = 0;

for j = 1:n_starts
    c = cole_fit_cnls(ff, RR, XX, [Rinf0(j), R10(j), C0(j), alpha0(j)], opts);
    fits{j} = c;
    if isfinite(c.cost), costs(j) = c.cost; end
    conv(j) = c.converged;
    tot_it = tot_it + c.iterations;
    tot_ev = tot_ev + c.n_model_evals;
end


% ---- select the best fit -------------------------------------
if any(conv)
    cand = find(conv);
    [~, k] = min(costs(cand));
    best = cand(k);
else
    [~, best] = min(costs);
end

out = fits{best};
out.n_starts          = n_starts;
out.n_converged       = nnz(conv);
out.best_start        = best;
out.any_converged     = any(conv);
out.n_reached_best    = nnz(conv & costs <= costs(best) * (1 + 1e-4));
out.total_iterations  = tot_it;
out.total_model_evals = tot_ev;

end
