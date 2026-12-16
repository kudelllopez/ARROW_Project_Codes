function res = run_stress_gridsearch(eps_obs, z_inv, dt_sec, E, nu, A, n, C2_grid, C3_grid, omega_grid)
% RUN_STRESS_GRIDSEARCH Viscoelastic stress inversion via 2D/3D RMS grid search.
%
% Models intact ice-shelf rift-normal strain as the sum of elastic (Hookean)
% and viscous (Glen's flow law) deformation driven by constant glacial stress
% zeta_0 (C2) and tidal vertical-rate stress zeta_t' * dz/dt (C3 * dzdt):
%   sigma(t)   = C2 + C3 * dz/dt(t - omega*dt)
%   eps_el(t)  = (1/(2*mu) + 1/(3*lambda + 2*mu)) * sigma(t)
%   eps_vis(t) = A * int_0^t |sigma|^n * sign(sigma) dt'
%
% Inputs:
%   eps_obs    - [N x 1] observed Savitzky-Golay smoothed intact-ice strain
%                (zeroed at t = 0)
%   z_inv      - [N x 1] smoothed inverted tidal elevation (-mean_height, m)
%   dt_sec     - sampling period (s)
%   E, nu      - Young's modulus (Pa) and Poisson's ratio of solid glacial ice
%   A, n       - Glen's flow law prefactor (Pa^-n s^-1) and stress exponent
%   C2_grid    - vector of candidate background glacial stresses zeta_0 (Pa)
%   C3_grid    - vector of candidate tidal stress weights zeta_t' (Pa s m^-1)
%   omega_grid - vector of integer sample phase lags (default: 0)
%
% Output struct 'res':
%   .rms_error         - [nC2 x nC3 x nOmega] combined (full + detrended) RMS
%   .rms_min           - minimum combined RMS error
%   .rms_full_best     - full-record RMS error at optimum
%   .rms_detrend_best  - detrended RMS error at optimum
%   .C2_best, .C3_best - optimal zeta_0 (Pa) and zeta_t' (Pa s m^-1)
%   .omega_best        - optimal sample lag
%   .best_idx          - [i_C2, i_C3, i_omega] indices into search grids
%   .hit_C2_boundary   - true if C2_best lands on first or last grid point
%   .hit_C3_boundary   - true if C3_best lands on first or last grid point
%   .valid_idx         - indices into input arrays used for cropped fit
%   .eps_obs_crop      - [M x 1] cropped observed strain
%   .eps_obs_detr      - [M x 1] detrended cropped observed strain
%   .eps_mod           - [M x 1] best-fit modeled strain
%   .eps_mod_detr      - [M x 1] detrended best-fit modeled strain
%   .sigma_total       - [M x 1] best-fit total rift-normal stress (Pa)
%   .sigma_tidal       - [M x 1] best-fit tidal stress component (Pa)
%   .sigma_glacial     - scalar best-fit background glacial stress (Pa)
%   .dzdt_crop         - [M x 1] time-shifted dz/dt at optimum (m s^-1)

    if nargin < 10 || isempty(omega_grid)
        omega_grid = 0;
    end

    % Enforce column vectors to prevent accidental implicit broadcasting
    eps_obs = eps_obs(:) - eps_obs(1);
    z_inv   = z_inv(:);
    assert(numel(eps_obs) == numel(z_inv), ...
        'eps_obs (%d) and z_inv (%d) must have identical lengths.', ...
        numel(eps_obs), numel(z_inv));

    %% 1. Elastic Compliance (1 / E_prime)
    lambda     = (E * nu) / ((1 + nu) * (1 - 2 * nu));
    mu         = E / (2 * (1 + nu));
    one_eprime = (1 / (2 * mu)) + (1 / (3 * lambda + 2 * mu));

    %% 2. Tidal Rate of Change and Safe Shift Cropping
    dzdt = gradient(z_inv, dt_sec);

    n_pts     = numel(eps_obs);
    max_shift = max(abs(omega_grid));
    valid_idx = (1 + max_shift):(n_pts - max_shift);

    eps_crop      = eps_obs(valid_idx);
    eps_detr_crop = detrend(eps_crop);
    mean_eps_crop = mean(eps_crop);
    t_crop        = ((0:(numel(valid_idx) - 1))' * dt_sec);

    %% 3. Grid Search over (C2, C3, omega)
    n_C2    = numel(C2_grid);
    n_C3    = numel(C3_grid);
    n_omega = numel(omega_grid);

    rms_error = zeros(n_C2, n_C3, n_omega);

    for k = 1:n_omega
        dzdt_crop = dzdt(valid_idx - omega_grid(k));

        for i = 1:n_C2
            c2 = C2_grid(i);
            for j = 1:n_C3
                sigma = c2 + C3_grid(j) * dzdt_crop;

                viscous  = A * cumtrapz(t_crop, (abs(sigma).^n) .* sign(sigma));
                elastic  = one_eprime * sigma;
                combined = elastic + viscous;
                mod_eps  = combined - mean(combined) + mean_eps_crop;

                mod_detr = detrend(mod_eps);

                rms_full = sqrt(mean((eps_crop - mod_eps).^2));
                rms_detr = sqrt(mean((eps_detr_crop - mod_detr).^2));

                rms_error(i, j, k) = rms_full + rms_detr;
            end
        end
    end

    %% 4. Extract Optimum & Recompute Best-Fit Time Series
    [rms_min, lin_idx] = min(rms_error(:));
    [best_i, best_j, best_k] = ind2sub(size(rms_error), lin_idx);

    C2_best    = C2_grid(best_i);
    C3_best    = C3_grid(best_j);
    omega_best = omega_grid(best_k);

    dzdt_best   = dzdt(valid_idx - omega_best);
    sigma_tidal = C3_best * dzdt_best;
    sigma_total = C2_best + sigma_tidal;

    viscous_best  = A * cumtrapz(t_crop, (abs(sigma_total).^n) .* sign(sigma_total));
    elastic_best  = one_eprime * sigma_total;
    combined_best = elastic_best + viscous_best;
    eps_mod       = combined_best - mean(combined_best) + mean_eps_crop;
    eps_mod_detr  = detrend(eps_mod);

    %% 5. Assemble Output Struct
    res.n                = n;
    res.A                = A;
    res.E                = E;
    res.nu               = nu;
    res.one_eprime       = one_eprime;
    res.C2_grid          = C2_grid(:);
    res.C3_grid          = C3_grid(:);
    res.omega_grid       = omega_grid(:);
    res.rms_error        = rms_error;
    res.rms_min          = rms_min;
    res.rms_full_best    = sqrt(mean((eps_crop - eps_mod).^2));
    res.rms_detrend_best = sqrt(mean((eps_detr_crop - eps_mod_detr).^2));
    res.C2_best          = C2_best;
    res.C3_best          = C3_best;
    res.omega_best       = omega_best;
    res.best_idx         = [best_i, best_j, best_k];
    res.hit_C2_boundary  = (best_i == 1) || (best_i == n_C2);
    res.hit_C3_boundary  = (best_j == 1) || (best_j == n_C3);
    res.valid_idx        = valid_idx(:);
    res.eps_obs_crop     = eps_crop;
    res.eps_obs_detr     = eps_detr_crop;
    res.eps_mod          = eps_mod;
    res.eps_mod_detr     = eps_mod_detr;
    res.sigma_total      = sigma_total;
    res.sigma_tidal      = sigma_tidal;
    res.sigma_glacial    = C2_best;
    res.dzdt_crop        = dzdt_best;
end