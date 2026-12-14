function est = cole_estimate_lightweight(ff, RR, XX, alpha_step, opts)
% ============================================================
% COLE_ESTIMATE_LIGHTWEIGHT  Proposed Cole-parameter estimator.
%
%   est = cole_estimate_lightweight(ff, RR, XX, alpha_step)
%   est = cole_estimate_lightweight(ff, RR, XX, alpha_step, opts)
%
%   ff, RR, XX : frequency (Hz), resistance (Ohm) and positive
%                reactance X = -Im{Z} (Ohm)
%   alpha_step : Delta alpha (1/alpha_step must be an integer)
%
%   opts (all optional):
%     .implementation  'loop' (default)  - same structure as the
%                                          original Octave and MCU code
%                      'vectorized'      - identical arithmetic, faster;
%                                          for Monte Carlo studies
%     .criterion       'MARD' (default)  - MARD_R + MARD_X, Eq. (8)
%                      'modulus_weighted'- mean(|Z - Zhat|^2 / |Z|^2)
%                      'unweighted'      - mean(|Z - Zhat|^2)
%     .compute_fit     true (default)    - also return fitted R, X
%     .store_curve     true (default)    - store criterion vs alpha
%     .fc_window_dec   0.3 (default)     - half-width (decades) of the
%                                          window for the fc refinement
%
%   The algorithm (fc from the reactance maximum, refined by a
%   least-squares parabola |X| = a + b*u + c*u^2, u = ln(f/f_idx),
%   alpha sweep alpha_k = k*Delta_alpha, k = 1..M, Eqs. (6)-(8),
%   C from Eq. (9)) is identical to the MCU implementation.
% ============================================================

if nargin < 5, opts = struct(); end
if ~isfield(opts, 'implementation'), opts.implementation = 'loop'; end
if ~isfield(opts, 'criterion'),      opts.criterion = 'MARD';       end
if ~isfield(opts, 'compute_fit'),    opts.compute_fit = true;       end
if ~isfield(opts, 'store_curve'),    opts.store_curve = true;       end
if ~isfield(opts, 'fc_window_dec'), opts.fc_window_dec = 0.3;       end

ff = ff(:).';
RR = RR(:).';
XX = XX(:).';
N  = length(ff);

M_alpha = round(1 / alpha_step);
if abs(M_alpha*alpha_step - 1.0) > 1e-12
    error('alpha_step must be selected so that 1/alpha_step is an integer.');
end

use_loop = strcmp(opts.implementation, 'loop');
crit_id  = find(strcmp(opts.criterion, {'MARD', 'modulus_weighted', 'unweighted'}));
if isempty(crit_id)
    error('Unknown criterion.');
end


% ------------------------------------------------------------
% STEP 1: characteristic frequency from the reactance maximum,
%         refined by a least-squares parabola in ln f through all
%         points within +-fc_window_dec decades (at least idx-1..idx+1).
%         The discrete value is kept if the maximum is at an edge,
%         the parabola is not concave, or the vertex lies outside
%         the fitted points.
% ------------------------------------------------------------

[~, idx] = max(abs(XX));
fc = ff(idx);

if idx > 1 && idx < N
    u   = log(ff / ff(idx));
    sel = (abs(u) <= opts.fc_window_dec*log(10)) | (abs((1:N) - idx) <= 1);
    us  = u(sel);
    ys  = abs(XX(sel));
    S0 = numel(us);  S1 = sum(us);  S2 = sum(us.^2);  S3 = sum(us.^3);  S4 = sum(us.^4);
    T0 = sum(ys);    T1 = sum(ys.*us);  T2 = sum(ys.*us.^2);
    % Cramer's rule; the common determinant cancels in -b/(2c)
    Db = S0*(T1*S4 - S3*T2) - T0*(S1*S4 - S2*S3) + S2*(S1*T2 - T1*S2);
    Dc = S0*(S2*T2 - T1*S3) - S1*(S1*T2 - T1*S2) + T0*(S1*S3 - S2^2);
    if Dc < 0
        u_star = -Db / (2*Dc);
        if u_star >= min(us) && u_star <= max(us)
            fc = ff(idx) * exp(u_star);
        end
    end
end


% ------------------------------------------------------------
% Initialisation
% ------------------------------------------------------------

minError   = inf;
Rinf_est   = 0;
R0_est     = 0;
alpha_est  = 0;
MARD_R_est = 0;
MARD_X_est = 0;

if opts.store_curve
    alpha_values   = zeros(1, M_alpha);
    criterion_all  = zeros(1, M_alpha);
end

if use_loop
    Rinf_e_array = zeros(1, N);
    R0_e_array   = zeros(1, N);
    R_e = zeros(1, N);
    X_e = zeros(1, N);
end


% ------------------------------------------------------------
% STEP 2: alpha sweep, 0 < alpha <= 1
% ------------------------------------------------------------

for m = 1:M_alpha

    alpha = m * alpha_step;
    if m == M_alpha
        alpha = 1.0;
    end

    theta   = pi * alpha / 2;
    cos_val = cos(theta);
    sin_val = sin(theta);

    if use_loop

        for k = 1:N
            Ri = RR(k);
            Xi = XX(k);
            fi = ff(k);
            q  = (fi/fc)^alpha;
            Rinf_e_array(k) = Ri - (Xi*cos_val + Xi/q) / sin_val;
            R0_e_array(k)   = Ri + (Xi*q + Xi*cos_val) / sin_val;
        end

        Rinf_e = mean(Rinf_e_array);
        R0_e   = mean(R0_e_array);

        for k = 1:N
            q = (ff(k)/fc)^alpha;
            denom  = 1 + 2*q*cos_val + q^2;
            R_e(k) = Rinf_e + (R0_e - Rinf_e) * (1 + q*cos_val) / denom;
            X_e(k) = (R0_e - Rinf_e) * q*sin_val / denom;
        end

    else

        q = (ff/fc).^alpha;
        Rinf_e = mean(RR - (XX*cos_val + XX./q) / sin_val);
        R0_e   = mean(RR + (XX.*q + XX*cos_val) / sin_val);
        denom  = 1 + 2*q*cos_val + q.^2;
        R_e = Rinf_e + (R0_e - Rinf_e) * (1 + q*cos_val) ./ denom;
        X_e = (R0_e - Rinf_e) * q*sin_val ./ denom;

    end

    MARD_R = 100 * mean(abs((RR - R_e) ./ RR));
    MARD_X = 100 * mean(abs((XX - X_e) ./ XX));

    switch crit_id
        case 1
            totalError = MARD_R + MARD_X;
        case 2
            totalError = mean(((RR - R_e).^2 + (XX - X_e).^2) ./ (RR.^2 + XX.^2));
        case 3
            totalError = mean((RR - R_e).^2 + (XX - X_e).^2);
    end

    if opts.store_curve
        alpha_values(m)  = alpha;
        criterion_all(m) = totalError;
    end

    if totalError < minError
        minError   = totalError;
        Rinf_est   = Rinf_e;
        R0_est     = R0_e;
        alpha_est  = alpha;
        MARD_R_est = MARD_R;
        MARD_X_est = MARD_X;
    end
end


% ------------------------------------------------------------
% STEP 3: C from Eq. (9), after the optimal alpha is found
% ------------------------------------------------------------

if (R0_est > Rinf_est) && (alpha_est > 0)
    C_est = 1 / ((R0_est - Rinf_est) * (2*pi*fc)^alpha_est);
else
    C_est = NaN;   % same as on the MCU (Cole_estimator.ino, STEP 3)
end

% ------------------------------------------------------------
% Output
% ------------------------------------------------------------

est.Rinf      = Rinf_est;
est.R0        = R0_est;
est.R1        = R0_est - Rinf_est;
est.C         = C_est;
est.alpha     = alpha_est;
est.fc        = fc;
est.idx_fc    = idx;
est.fc_at_edge = (idx == 1) || (idx == N);
est.MARD_R    = MARD_R_est;
est.MARD_X    = MARD_X_est;
est.criterion = opts.criterion;
est.minError  = minError;
est.M_alpha   = M_alpha;
est.N         = N;

if opts.compute_fit
    Zest = Rinf_est + (R0_est - Rinf_est) ./ (1 + (1i*ff/fc).^alpha_est);
    est.R_fit = real(Zest);
    est.X_fit = -imag(Zest);
end

if opts.store_curve
    est.alpha_values  = alpha_values;
    est.criterion_all = criterion_all;
end

end
