function out = cole_fit_cnls(ff, RR, XX, p0, opts)
% ============================================================
% COLE_FIT_CNLS  Reference complex nonlinear least-squares (CNLS)
%                fit of the Cole model (Levenberg-Marquardt).
%
%   out = cole_fit_cnls(ff, RR, XX, p0)
%   out = cole_fit_cnls(ff, RR, XX, p0, opts)
%
%   p0 = [Rinf0, R10, C0, alpha0]  initial values (user-provided)
%
%   opts (all optional; defaults = stopping criteria and objective of
%   T. J. Freeborn, Pers. Ubiquit. Comput. 23 (2019) 279-285):
%     .weighting   'unit' (default)    - sum of (R - Rhat)^2 + (X - Xhat)^2
%                  'modulus'           - residual (Z - Zhat)/|Z|
%                  'proportional'      - (R - Rhat)/R, (X - Xhat)/X
%     .alpha_max   upper bound for alpha (default 1)
%     .Rinf_min    lower bound for Rinf  (default 0)
%     .max_evals   maximum number of model evaluations (default 3000)
%     .tol_step    relative parameter-step tolerance (default 1e-10)
%     .tol_cost    relative cost-change tolerance    (default 1e-6)
%
%   Bounds: Rinf >= Rinf_min, R1 > 0, alpha_min <= alpha <= alpha_max
%   (alpha_min = 1e-3), handled with an active-set strategy.
%
%   Internally the parameters [Rinf, R1, ln C, alpha] are fitted,
%   with an analytic Jacobian. This is a generic textbook CNLS
%   implementation used as the reference method.
%
%   out fields: Rinf, R0, R1, C, alpha, cost, iterations,
%               n_model_evals, converged, exitflag
% ============================================================

if nargin < 5, opts = struct(); end
if ~isfield(opts, 'weighting'), opts.weighting = 'unit';    end
if ~isfield(opts, 'alpha_max'), opts.alpha_max = 1;         end
if ~isfield(opts, 'Rinf_min'),  opts.Rinf_min  = 0;         end
if ~isfield(opts, 'max_evals'), opts.max_evals = 3000;      end
if ~isfield(opts, 'tol_step'),  opts.tol_step  = 1e-10;     end
if ~isfield(opts, 'tol_cost'),  opts.tol_cost  = 1e-6;      end

ff = ff(:);
RR = RR(:);
XX = XX(:);
N  = numel(ff);
w  = 2*pi*ff;
Zm = RR - 1i*XX;

switch opts.weighting
    case 'modulus'
        wr = 1 ./ abs(Zm);
        wi = wr;
    case 'proportional'
        wr = 1 ./ abs(RR);
        wi = 1 ./ abs(XX);
    case 'unit'
        wr = ones(N, 1);
        wi = ones(N, 1);
    otherwise
        error('Unknown weighting.');
end

alpha_min = 1e-3;

% bounds for theta = [Rinf, R1, lnC, alpha]
lb = [opts.Rinf_min; 0;   -Inf; alpha_min];
ub = [Inf;           Inf;  Inf; opts.alpha_max];

% Singular normal equations are expected for poor initial values;
% the step is then rejected by the LM logic. Suppress the warnings.
warn_state = warning();
warning('off', 'Octave:singular-matrix');
warning('off', 'Octave:nearly-singular-matrix');
warning('off', 'MATLAB:singularMatrix');
warning('off', 'MATLAB:nearlySingularMatrix');

% theta = [Rinf, R1, lnC, alpha]
theta = [p0(1); p0(2); log(p0(3)); p0(4)];
theta = min(max(theta, lb), ub);
if theta(2) <= 0
    theta(2) = eps;
end

n_eval = 0;
[r, J] = residual_jacobian(theta);
n_eval = n_eval + 1;
cost = r.'*r;

lambda    = 1e-3;
converged = false;
exitflag  = 'max_evals';
it = 0;

while n_eval < opts.max_evals

    it = it + 1;

    A = J.'*J;
    g = J.'*r;

    accepted = false;

    while ~accepted

        H = A + lambda*diag(max(diag(A), 1e-30));
        delta = -H \ g;

        % active-set handling of the bounds: parameters that are at a
        % bound and whose step points outward are kept fixed, and the
        % reduced system is solved for the remaining parameters
        active = (theta <= lb + 1e-12 & delta < 0) | (theta >= ub - 1e-12 & delta > 0);
        if any(active)
            free = ~active;
            delta = zeros(4, 1);
            delta(free) = -H(free, free) \ g(free);
        end

        theta_new = min(max(theta + delta, lb), ub);

        if theta_new(2) <= 0 || ~all(isfinite(theta_new))
            lambda = lambda * 10;
        else
            [r_new, J_new] = residual_jacobian(theta_new);
            n_eval = n_eval + 1;
            cost_new = r_new.'*r_new;

            if isfinite(cost_new) && cost_new < cost
                accepted = true;
            else
                lambda = lambda * 10;
            end
        end

        if lambda > 1e16 || n_eval >= opts.max_evals
            break;
        end
    end

    if ~accepted
        if n_eval < opts.max_evals
            converged = true;      % no further decrease possible
            exitflag  = 'no_decrease';
        end
        break;
    end

    step_rel = norm((theta_new - theta) ./ max(abs(theta), 1e-12));
    cost_rel = (cost - cost_new) / max(cost, 1e-300);

    theta = theta_new;
    r = r_new;
    J = J_new;
    cost = cost_new;
    lambda = max(lambda / 10, 1e-12);

    if step_rel < opts.tol_step
        converged = true;
        exitflag  = 'step_tol';
        break;
    end

    if cost_rel < opts.tol_cost
        converged = true;
        exitflag  = 'cost_tol';
        break;
    end
end

warning(warn_state);

out.Rinf  = theta(1);
out.R1    = theta(2);
out.R0    = theta(1) + theta(2);
out.C     = exp(theta(3));
out.alpha = theta(4);
out.cost  = cost;
out.iterations    = it;
out.n_model_evals = n_eval;
out.converged     = converged;
out.exitflag      = exitflag;


% ------------------------------------------------------------
    function [r, J] = residual_jacobian(th)
        Rinf = th(1);
        R1   = th(2);
        C    = exp(th(3));
        a    = th(4);

        s  = (1i*w).^a;
        D  = 1 + R1*C*s;
        Zh = Rinf + R1 ./ D;

        e  = Zm - Zh;
        r  = [wr .* real(e); wi .* imag(e)];

        dZ_dRinf = ones(N, 1);
        dZ_dR1   = 1 ./ D.^2;
        dZ_dlnC  = -(R1^2 * C) * s ./ D.^2;
        dZ_da    = -(R1^2 * C) * s .* (log(w) + 1i*pi/2) ./ D.^2;

        dZ = [dZ_dRinf, dZ_dR1, dZ_dlnC, dZ_da];

        % residual = Zm - Zh  ->  d residual = -dZ
        J = -[wr .* real(dZ); wi .* imag(dZ)];
    end

end
