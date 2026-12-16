%% 04_invert_viscoelastic_stress.m
% Invert intact north-ice rift-normal strain for background glacial stress
% (zeta_0) and tidal stress (zeta_t' * dz/dt) under Glen's flow law with
% n = 4 (Main Text) and n = 3 (Supplement sensitivity test).
%
% Requires:
%   - results/derived/gps_strain_timeseries.mat (from 01_compute_gps_strain.m)
%

clear; %close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'utils'));

cfg = config();

%% 1. Load Canonical Intact-Ice Strain & Array-Mean Vertical Tidal Height
in_file = fullfile(cfg.paths.derived, 'gps_strain_timeseries.mat');
assert(exist(in_file, 'file') == 2, ...
    'Run 01_compute_gps_strain.m first to generate %s.', in_file);
G = load(in_file);

strain_time = G.strain_time(:);
dt_sec      = G.dt_sec;

% Load reproducible array-mean vertical tidal height aligned with strain_time
if isfield(G, 'mean_height') && numel(G.mean_height) == numel(strain_time)
    mean_height = G.mean_height(:);
else
    gps = load_gps_array(cfg, 'dt', dt_sec);
    mean_height = interp1(gps.time, gps.mean_height, strain_time, 'linear');
end

% Smooth inverted tidal height with the exact same 4-hr, 2nd-degree SG filter
% applied to ice_normal_sg in 01_compute_gps_strain.m
sg_win = round((cfg.gps.sgolay_hours * 3600) / dt_sec);
sg_win = 2 * floor(sg_win / 2) + 1;

eps_obs = G.ice_normal_sg(:) - G.ice_normal_sg(1);
z_inv   = smoothdata(-mean_height, 'sgolay', sg_win, 'Degree', cfg.gps.sgolay_degree);

%% 2. Configure n = 4 (Main Text) and n = 3 (Supplement) Models
% Each model runs a high-resolution zoomed search for exact parameters AND
% a wide-domain search strictly for the Supplement log-RMS landscape figure.
models = { ...
    struct('tag', 'n4', 'cfg', cfg.stress.n4, ...
           'C2_wide', linspace(0, 3.0e5, 100), 'C3_wide', linspace(0, 1.0e9, 90)), ...
    struct('tag', 'n3', 'cfg', cfg.stress.n3, ...
           'C2_wide', linspace(0, 5.0e4, 100), 'C3_wide', linspace(0, 8.0e8, 90))};

has_crameri = (exist('crameri', 'file') == 2);

%% 3. Run Inversions, Save Canonical Results, and Export Supplement Figures
for m = 1:numel(models)
    tag = models{m}.tag;
    mc  = models{m}.cfg;

    % Refined (zoomed) inversion for exact manuscript stress parameters
    res = run_stress_gridsearch(eps_obs, z_inv, dt_sec, ...
        cfg.stress.E, cfg.stress.nu, mc.A, mc.n, ...
        mc.C2_grid, mc.C3_grid, mc.omega);

    % Wide-domain grid strictly for Supplement log-RMS landscape visualization
    res_wide = run_stress_gridsearch(eps_obs, z_inv, dt_sec, ...
        cfg.stress.E, cfg.stress.nu, mc.A, mc.n, ...
        models{m}.C2_wide, models{m}.C3_wide, mc.omega);

    t_valid = strain_time(res.valid_idx);

    % Summary diagnostics
    tidal_p2p_kpa = (max(res.sigma_tidal) - min(res.sigma_tidal)) / 1e3;
    fprintf('\n=== Viscoelastic Stress Inversion (%s, n = %d, A = %.2e) ===\n', ...
        upper(tag), mc.n, mc.A);
    fprintf('Best tau_g (C2) : %.2f kPa (%.4e Pa)\n', res.C2_best / 1e3, res.C2_best);
    fprintf('Best tau_t (C3) : %.2f MPa s m^-1 (%.4e Pa s m^-1)\n', res.C3_best / 1e6, res.C3_best);
    fprintf('Tidal stress     : [%.2f, %.2f] kPa (max peak-to-peak = %.2f kPa)\n', ...
        min(res.sigma_tidal) / 1e3, max(res.sigma_tidal) / 1e3, tidal_p2p_kpa);
    fprintf('Combined RMS     : %.3e (full = %.3e | detrended = %.3e)\n', ...
        res.rms_min, res.rms_full_best, res.rms_detrend_best);

    if res.hit_C2_boundary
        warning('invert_viscoelastic_stress:C2Boundary', ...
            '[%s] Best C2 (%.4e Pa) hit a search-grid boundary! Widen cfg.stress.%s.C2_grid in config.m.', ...
            tag, res.C2_best, tag);
    end
    if res.hit_C3_boundary
        warning('invert_viscoelastic_stress:C3Boundary', ...
            '[%s] Best C3 (%.4e Pa s m^-1) hit a search-grid boundary! Widen cfg.stress.%s.C3_grid in config.m.', ...
            tag, res.C3_best, tag);
    end

    % Save canonical stress dataset (cleanly separated by n — fixes n3/n4 overwrite bug)
    out_file = fullfile(cfg.paths.derived, sprintf('stress_inversion_%s.mat', tag));
    stress_time   = t_valid;
    sigma_total   = res.sigma_total;
    sigma_tidal   = res.sigma_tidal;
    sigma_glacial = res.sigma_glacial;
    C2_best       = res.C2_best;
    C3_best       = res.C3_best;
    save(out_file, ...
        'stress_time', 'dt_sec', 'sigma_total', 'sigma_tidal', 'sigma_glacial', ...
        'C2_best', 'C3_best', 'res', 'res_wide');
    fprintf('Saved stress inversion (%s) -> %s\n', tag, out_file);

    %% Supplement Figures (Section 5: Grid Search, Stress, Full Fit, Detrended Fit)
    % 3A. Wide-Domain Log-RMS Grid Search (with exact refined optimum marked)
    f_grid = figure('Color', 'w', 'Name', sprintf('Supplement - Grid Search (%s)', tag));
    imagesc(res_wide.C3_grid, res_wide.C2_grid, res_wide.rms_error(:, :, res_wide.best_idx(3)));
    set(gca, 'YDir', 'normal', 'ColorScale', 'log', 'FontSize', 16);
    hold on;
    plot(res.C3_best, res.C2_best, 'w.', 'MarkerSize', 22);
    plot(res.C3_best, res.C2_best, 'ko', 'MarkerSize', 8, 'LineWidth', 1.2);
    if has_crameri
        colormap(crameri('davos'));
    else
        colormap(parula);
    end
    cb = colorbar;
    cb.Label.String = 'Combined RMS Error';
    xlabel('\tau_{t}'' (Pa s m^{-1})');
    ylabel('\tau_{g} (Pa)');
    title(sprintf('Grid Search (n = %d): \\tau_g = %.2f kPa, \\tau_t'' = %.2f MPa s m^{-1}', ...
        mc.n, res.C2_best / 1e3, res.C3_best / 1e6));
    exportgraphics(f_grid, fullfile(cfg.paths.figures, ...
        sprintf('FigS_stress_gridsearch_%s.png', tag)), 'Resolution', 300);

    % 3B. Derived Tidal & Background Stress Record
    f_stress = figure('Color', 'w', 'Name', sprintf('Supplement - Stress Record (%s)', tag));
    plot(t_valid, res.sigma_tidal / 1e3, 'LineWidth', 1.5, 'Color', [0.0000, 0.4470, 0.7410]);
    hold on;
    yline(res.C2_best / 1e3, '--k', sprintf('%.2f kPa', res.C2_best / 1e3), ...
        'LineWidth', 2, 'FontSize', 13, 'LabelHorizontalAlignment', 'left');
    box on; grid on;
    xlim([t_valid(1), t_valid(end)]);
    xlabel('Date');
    ylabel('Stress (kPa)');
    title(sprintf('Derived Stress Record (n = %d)', mc.n));
    set(gca, 'FontSize', 16);
    exportgraphics(f_stress, fullfile(cfg.paths.figures, ...
        sprintf('FigS_stress_record_%s.png', tag)), 'Resolution', 300);

    % 3C. Full Cumulative Strain Fit
    f_fit = figure('Color', 'w', 'Name', sprintf('Supplement - Full Strain Fit (%s)', tag));
    plot(t_valid, res.eps_obs_crop, 'LineWidth', 2);
    hold on;
    plot(t_valid, res.eps_mod, 'LineWidth', 2);
    box on; grid on;
    xlim([t_valid(1), t_valid(end)]);
    xlabel('Date');
    ylabel('Strain');
    legend('Measured Strain', 'Modeled Strain', 'Location', 'northwest');
    title(sprintf('Cumulative Strain Fit (n = %d, Combined RMS = %.2e)', mc.n, res.rms_min));
    set(gca, 'FontSize', 16);
    exportgraphics(f_fit, fullfile(cfg.paths.figures, ...
        sprintf('FigS_stress_fit_%s.png', tag)), 'Resolution', 300);

    % 3D. Detrended Tidal Strain Fit (fixed: uses t_valid instead of uncropped time)
    f_detr = figure('Color', 'w', 'Name', sprintf('Supplement - Detrended Strain Fit (%s)', tag));
    plot(t_valid, res.eps_obs_detr, 'LineWidth', 2);
    hold on;
    plot(t_valid, res.eps_mod_detr, 'LineWidth', 2);
    box on; grid on;
    xlim([t_valid(1), t_valid(end)]);
    ylim([-1.5e-6, 1.5e-6]);
    xlabel('Date');
    ylabel('Detrended Strain');
    legend('Measured', 'Modeled', 'Location', 'best');
    title(sprintf('Detrended Tidal Strain Fit (n = %d)', mc.n));
    set(gca, 'FontSize', 16);
    exportgraphics(f_detr, fullfile(cfg.paths.figures, ...
        sprintf('FigS_stress_detrended_fit_%s.png', tag)), 'Resolution', 300);
end