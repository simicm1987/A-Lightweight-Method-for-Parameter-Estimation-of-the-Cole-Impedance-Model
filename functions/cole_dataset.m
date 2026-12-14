function D = cole_dataset(dataset_id, N_override)
% ============================================================
% COLE_DATASET  Reference Cole parameters and frequency grid
%               of the synthetic datasets Z1, Z2 and Z3.
%
%   D = cole_dataset(dataset_id)
%   D = cole_dataset(dataset_id, N_override)
%
%   dataset_id : 1 -> Z1, 2 -> Z2, 3 -> Z3
%   N_override : optional number of frequency points (same range
%                and spacing type); [] keeps the default N.
%
%   Z1 uses N = 96 (5, 6, ..., 100 kHz, frequency step 1 kHz).
%
%   Z3: Rinf, R0 and alpha are the average values for 9 females
%   reported by Anusha et al. (I2MTC 2017); C = 9.737 nF is chosen so
%   that fc = 460.8 kHz (tau = 2.17 us reported there would give fc = 73.3 kHz).
% ============================================================

switch dataset_id

    case 1
        D.name  = 'Z1';
        D.Rinf  = 470;
        D.R1    = 1000;
        D.R0    = D.Rinf + D.R1;
        D.C     = 4.7e-9;
        D.alpha = 1.0;
        D.fmin  = 5e3;
        D.fmax  = 100e3;
        D.N     = 96;          % 5, 6, ..., 100 kHz (step 1 kHz)
        D.grid  = 'lin';

    case 2
        D.name  = 'Z2';
        D.Rinf  = 84.4;
        D.R1    = 39.2;
        D.R0    = D.Rinf + D.R1;
        D.C     = 2.31e-6;
        D.alpha = 0.747;
        D.fmin  = 3e3;
        D.fmax  = 1e6;
        D.N     = 256;
        D.grid  = 'log';

    case 3
        D.name  = 'Z3';
        D.Rinf  = 3235.10;
        D.R0    = 5205.33;
        D.R1    = D.R0 - D.Rinf;
        D.alpha = 0.73;
        D.fmin  = 3e3;
        D.fmax  = 1e6;
        D.N     = 17;
        D.grid  = 'log';
        TTau    = 2.17e-6;
        D.fc    = 1 / TTau;
        D.C     = 1 / (D.R1 * (2*pi*D.fc)^D.alpha);

    otherwise
        error('Unknown dataset_id (use 1, 2 or 3).');
end

if nargin > 1 && ~isempty(N_override)
    D.N = N_override;
end

if strcmp(D.grid, 'lin')
    D.ff = linspace(D.fmin, D.fmax, D.N);
else
    D.ff = logspace(log10(D.fmin), log10(D.fmax), D.N);
end

% Reference characteristic frequency (Eq. 2)
if dataset_id ~= 3
    D.fc = 1 / (2*pi*((D.R0 - D.Rinf)*D.C)^(1/D.alpha));
end

end
