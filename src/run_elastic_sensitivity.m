%% run_stress_sensitivity.m
% Comprehensive sensitivity analysis of the viscoelastic stress inversion
% (run_stress_gridsearch.m) and downstream melange stress-strain-seismicity
% metrics across:
%   1. Elastic constants: E in [1.0e9, 1.0e10] Pa (log-spaced) and
%                         nu in [0.10, 0.48] (linearly spaced)
%   2. Viscous rate factor: A in [0.1x, 10x] baseline (log-spaced)
%   3. Flow-law stress exponent: n = 4 (Main Text) and n = 3 (Supplement)
%
% Outputs:
%   - results/derived/sensitivity_key_bounds.csv
%   - results/derived/sensitivity_rate_factor_A.csv
%   - results/derived/sensitivity_2d_elastic_n4.csv
%   - results/derived/stress_sensitivity_results.mat
%   - results/figures/FigS_sensitivity_extreme_hysteresis_n4.{png,svg}
%   - results/figures/FigS_sensitivity_extreme_envelope_n4.{png,svg}
%   - results/figures/FigS_sensitivity_2d_surfaces_n4.{png,svg}
%   - results/figures/FigS_sensitivity_1d_E_nu_A.{png,svg}
%
% Requires prior runs of:
%   - src/compute_gps_strain.m
%   - src/compute_melange_strain.m
%   - src/invert_viscoelastic_stress.m
%   - src/plot_tidal_phase_and_hysteresis.m

clear; close all; clc;

script_dir = fileparts(mfilename('fullpath'));
if exist(fullfile(script_dir, 'utils'), 'dir')
    addpath(fullfile(script_dir, 'utils'));
elseif exist(fullfile(script_dir, 'src', 'utils'), 'dir')
    addpath(fullfile(script_dir, 'src', 'utils'));
else
    addpath('src/utils');
end

cfg = config();

%% 1. USER CONFIGURATION
% Reference elastic parameter ranges
E_min_Pa = 4.0e9;    E_max_Pa = 5.0e9;   nE  = 9;   % log-spaced (0.1 to 10 GPa)
nu_min   = 0.30;   nu_max   = 0.3;     nNu = 1;   % linear (0.10 to 0.48)

E_grid  = logspace(log10(E_min_Pa), log10(E_max_Pa), nE);
nu_grid = linspace(nu_min, nu_max, nNu);

% Glen's flow-law rate-factor multipliers (covers ~1-2 decades of ice temperature/damage)
A_mult_grid = logspace(-1, 1, 7);   % 0.1x to 10x baseline A

% Models to evaluate
n_list_bounds = [4, 3];   % Key-bounds & A-sweep run for both n = 4 and n = 3
run_2D_for_n3 = false;    % Set true to also run the 63-point 2D (E, nu) sweep for n = 3
export_n3_ext = false;    % Set true to also export extreme hysteresis figures for n = 3

% Phase lag grid (0 matches canonical config.m)
omega_grid = 0;

% Two-stage coarse-to-fine grid-search resolution (~0.15% precision)
nC2_coarse = 40;   nC3_coarse = 40;
nC2_fine   = 50;   nC3_fine   = 50;

% Melange elastic regression window (matches plot_tidal_phase_and_hysteresis.m)
melange_fit_deg = [0, 50];

%% 2. Load Canonical Intact-Ice Strain & Smoothed Tidal Height (Exact Match to invert_viscoelastic_stress.m)
gps_file = fullfile(cfg.paths.derived, 'gps_strain_timeseries.mat');
assert(exist(gps_file, 'file') == 2, ...
    'Missing %s. Run src/compute_gps_strain.m first.', gps_file);
G = load(gps_file);

strain_time = G.strain_time(:);
dt_sec      = G.dt_sec;

if isfield(G, 'mean_height') && numel(G.mean_height) == numel(strain_time)
    mean_height = G.mean_height(:);
else
    gps = load_gps_array(cfg, 'dt', dt_sec);
    mean_height = interp1(gps.time, gps.mean_height, strain_time, 'linear');
end

sg_win = round((cfg.gps.sgolay_hours * 3600) / dt_sec);
sg_win = 2 * floor(sg_win / 2) + 1;

eps_obs = G.ice_normal_sg(:) - G.ice_normal_sg(1);
z_inv   = smoothdata(-mean_height, 'sgolay', sg_win, 'Degree', cfg.gps.sgolay_degree);

%% 3. Load Saved Canonical Inversions & Phase-Binned Datasets (n = 4 and n = 3)
base_inv = struct();
bin_data = struct();

for n_val = [4, 3]
    tag      = sprintf('n%d', n_val);
    inv_file = fullfile(cfg.paths.derived, sprintf('stress_inversion_%s.mat', tag));
    bin_file = fullfile(cfg.paths.derived, sprintf('tidal_phase_binned_%s.mat', tag));

    assert(exist(inv_file, 'file') == 2, ...
        'Missing %s. Run src/invert_viscoelastic_stress.m first.', inv_file);
    assert(exist(bin_file, 'file') == 2, ...
        'Missing %s. Run src/plot_tidal_phase_and_hysteresis.m first.', bin_file);

    base_inv.(tag) = load(inv_file);
    bin_data.(tag) = load(bin_file);
end

%% 4. Key-Bounds Elastic Sensitivity Table (n = 4 and n = 3)
bounds_tables = cell(numel(n_list_bounds), 1);
key_cases     = struct();

for in = 1:numel(n_list_bounds)
    n_val  = n_list_bounds(in);
    tag    = sprintf('n%d', n_val);
    r_base = base_inv.(tag).res;
    B      = bin_data.(tag);

    A0  = r_base.A;
    E0  = r_base.E;
    nu0 = r_base.nu;

    key_spec = { ...
        sprintf('Baseline (E=%.1f GPa, nu=%.2f)', E0/1e9, nu0),  E0,       nu0; ...
        sprintf('Min E (E=0.1 GPa, nu=%.2f)', nu0),              E_min_Pa, nu0; ...
        sprintf('Max E (E=10 GPa, nu=%.2f)', nu0),               E_max_Pa, nu0; ...
        sprintf('Min nu (E=%.1f GPa, nu=0.10)', E0/1e9),         E0,       nu_min; ...
        sprintf('Max nu (E=%.1f GPa, nu=0.48)', E0/1e9),         E0,       nu_max; ...
        'Smallest E_mel (E=0.1 GPa, nu=0.10)',                   E_min_Pa, nu_min; ...
        'Largest E_mel (E=10 GPa, nu=0.48)',                     E_max_Pa, nu_max; ...
    };

    nK   = size(key_spec, 1);
    rows = cell(nK, 1);

    fprintf('\n=== Elastic Key-Bounds Sensitivity (%s: E0=%.1f GPa, nu0=%.2f, A0=%.2e) ===\n', ...
        upper(tag), E0/1e9, nu0, A0);

    for k = 1:nK
        lbl    = key_spec{k, 1};
        E_val  = key_spec{k, 2};
        nu_val = key_spec{k, 3};

        m = solve_sensitivity_case(eps_obs, z_inv, dt_sec, E_val, nu_val, ...
                A0, n_val, r_base, omega_grid, ...
                nC2_coarse, nC3_coarse, nC2_fine, nC3_fine, ...
                B, melange_fit_deg);
        m.Label = string(lbl);
        rows{k} = m;

        fprintf('  %-36s | E''=%5.3f GPa | tau_g=%6.2f kPa | tau_t''=%6.2f MPa s/m | E_mel=%6.2f MPa | Yield=%5.3f kPa | RMS=%.3e\n', ...
            lbl, m.E_prime_GPa, m.TauG_kPa, m.TauT_weight_MPa, ...
            m.E_melange_MPa, m.SigT_peak_kPa, m.RMS_comb);
    end

    key_cases.(tag)   = rows;
    bounds_tables{in} = metrics_to_table(rows, n_val);
end

T_bounds = vertcat(bounds_tables{:});
disp(T_bounds(:, {'Label','FlowLaw_n','E_GPa','Nu','A_prefactor','TauG_kPa', ...
    'TauT_weight_MPa','E_melange_MPa','SigT_peak_kPa','RMS_comb','Hit_Boundary'}));

csv_bounds = fullfile(cfg.paths.derived, 'sensitivity_key_bounds.csv');
writetable(T_bounds, csv_bounds);
fprintf('Saved key-bounds table -> %s\n', csv_bounds);

%% 5. Glen's Rate-Factor (A) Sensitivity Sweep (n = 4 and n = 3)
A_tables = cell(numel(n_list_bounds), 1);
A_sweeps = struct();

for in = 1:numel(n_list_bounds)
    n_val  = n_list_bounds(in);
    tag    = sprintf('n%d', n_val);
    r_base = base_inv.(tag).res;
    B      = bin_data.(tag);

    A0  = r_base.A;
    E0  = r_base.E;
    nu0 = r_base.nu;

    nA   = numel(A_mult_grid);
    rows = cell(nA, 1);

    fprintf('\n=== Glen Rate-Factor A Sensitivity (%s, E=%.1f GPa, nu=%.2f) ===\n', ...
        upper(tag), E0/1e9, nu0);

    for k = 1:nA
        mult  = A_mult_grid(k);
        A_val = A0 * mult;

        m = solve_sensitivity_case(eps_obs, z_inv, dt_sec, E0, nu0, ...
                A_val, n_val, r_base, omega_grid, ...
                nC2_coarse, nC3_coarse, nC2_fine, nC3_fine, ...
                B, melange_fit_deg);
        m.Label = sprintf('A = %.2fx A0 (%.2e)', mult, A_val);
        rows{k} = m;

        fprintf('  %-28s | tau_g=%6.2f kPa | tau_t''=%6.2f MPa s/m | E_mel=%6.2f MPa | RMS=%.3e\n', ...
            m.Label, m.TauG_kPa, m.TauT_weight_MPa, m.E_melange_MPa, m.RMS_comb);
    end

    T_A = metrics_to_table(rows, n_val);
    A_tables{in}   = T_A;
    A_sweeps.(tag) = struct('A_mult', A_mult_grid, 'A0', A0, 'table', T_A, 'rows', {rows});
end

T_A_all = vertcat(A_tables{:});
csv_A   = fullfile(cfg.paths.derived, 'sensitivity_rate_factor_A.csv');
writetable(T_A_all, csv_A);
fprintf('Saved rate-factor A table -> %s\n', csv_A);

%% 6. Full 2D Elastic Sweep over E_grid x nu_grid
n_list_2d = 4;
if run_2D_for_n3
    n_list_2d = [4, 3];
end

sweep_2d = struct();

for in = 1:numel(n_list_2d)
    n_val  = n_list_2d(in);
    tag    = sprintf('n%d', n_val);
    r_base = base_inv.(tag).res;
    B      = bin_data.(tag);

    % Indexed as (i_nu, i_E) to match contourf(E_grid, nu_grid, Z)
    Z_Eprime   = zeros(nNu, nE);
    Z_TauG_kPa = zeros(nNu, nE);
    Z_TauTw    = zeros(nNu, nE);
    Z_P2P_kPa  = zeros(nNu, nE);
    Z_Emel_MPa = zeros(nNu, nE);
    Z_Yield    = zeros(nNu, nE);
    Z_Hyst_Pa  = zeros(nNu, nE);
    Z_RMS_comb = zeros(nNu, nE);
    Z_HitBnd   = false(nNu, nE);

    flat_rows = cell(nNu * nE, 1);
    idx_flat  = 0;

    fprintf('\n=== 2D Elastic Sweep (%s): %d E x %d nu = %d runs ===\n', ...
        upper(tag), nE, nNu, nE * nNu);

    for i_E = 1:nE
        E_val = E_grid(i_E);
        for i_nu = 1:nNu
            nu_val = nu_grid(i_nu);

            m = solve_sensitivity_case(eps_obs, z_inv, dt_sec, E_val, nu_val, ...
                    r_base.A, n_val, r_base, omega_grid, ...
                    nC2_coarse, nC3_coarse, nC2_fine, nC3_fine, ...
                    B, melange_fit_deg);

            Z_Eprime(i_nu, i_E)   = m.E_prime_GPa;
            Z_TauG_kPa(i_nu, i_E) = m.TauG_kPa;
            Z_TauTw(i_nu, i_E)    = m.TauT_weight_MPa;
            Z_P2P_kPa(i_nu, i_E)  = m.Tidal_P2P_kPa;
            Z_Emel_MPa(i_nu, i_E) = m.E_melange_MPa;
            Z_Yield(i_nu, i_E)    = m.SigT_peak_kPa;
            Z_Hyst_Pa(i_nu, i_E)  = m.Hyst_Area_Pa;
            Z_RMS_comb(i_nu, i_E) = m.RMS_comb;
            Z_HitBnd(i_nu, i_E)   = m.Hit_Boundary;

            idx_flat = idx_flat + 1;
            m.Label  = sprintf('E=%.2e, nu=%.2f', E_val, nu_val);
            flat_rows{idx_flat} = m;
        end
        fprintf('  Completed E = %.2e Pa (%d/%d)\n', E_val, i_E, nE);
    end

    T_2d = metrics_to_table(flat_rows, n_val);
    sweep_2d.(tag) = struct( ...
        'E_grid', E_grid, 'nu_grid', nu_grid, ...
        'E0', r_base.E, 'nu0', r_base.nu, 'A0', r_base.A, ...
        'Eprime_GPa', Z_Eprime, 'TauG_kPa', Z_TauG_kPa, 'TauTw_MPa', Z_TauTw, ...
        'P2P_kPa', Z_P2P_kPa, 'Emel_MPa', Z_Emel_MPa, 'Yield_kPa', Z_Yield, ...
        'Hyst_Pa', Z_Hyst_Pa, 'RMS_comb', Z_RMS_comb, 'HitBnd', Z_HitBnd, ...
        'table', T_2d);
end

csv_2d = fullfile(cfg.paths.derived, 'sensitivity_2d_elastic_n4.csv');
writetable(sweep_2d.n4.table, csv_2d);

%% 7. Identify Extreme Variations (Smallest vs. Baseline vs. Largest E_melange) & Plot
n_list_ext = 4;
if export_n3_ext
    n_list_ext = [4, 3];
end

extremes = struct();

for n_val = n_list_ext
    tag    = sprintf('n%d', n_val);
    B      = bin_data.(tag);
    r_base = base_inv.(tag).res;

    % Search across ALL elastic key cases + A-sweep cases to guarantee true global min/max E_mel
    all_cases = [key_cases.(tag); A_sweeps.(tag).rows];
    all_Emel  = cellfun(@(c) c.E_melange_MPa, all_cases);

    [~, i_min] = min(all_Emel);
    [~, i_max] = max(all_Emel);

    c_min  = all_cases{i_min};
    c_base = key_cases.(tag){1};
    c_max  = all_cases{i_max};

    extremes.(tag) = struct('smallest_Emel', c_min, 'baseline', c_base, 'largest_Emel', c_max);

    fprintf('\n=== Extreme E_melange Comparison (%s) ===\n', upper(tag));
    fprintf('  Smallest E_mel : %.2f MPa | E=%.2f GPa, nu=%.2f, A=%.2e | Yield=%.3f kPa | Hyst=%.3e Pa\n', ...
        c_min.E_melange_MPa, c_min.E_GPa, c_min.Nu, c_min.A_prefactor, c_min.SigT_peak_kPa, c_min.Hyst_Area_Pa);
    fprintf('  Baseline E_mel : %.2f MPa | E=%.2f GPa, nu=%.2f, A=%.2e | Yield=%.3f kPa | Hyst=%.3e Pa\n', ...
        c_base.E_melange_MPa, c_base.E_GPa, c_base.Nu, c_base.A_prefactor, c_base.SigT_peak_kPa, c_base.Hyst_Area_Pa);
    fprintf('  Largest  E_mel : %.2f MPa | E=%.2f GPa, nu=%.2f, A=%.2e | Yield=%.3f kPa | Hyst=%.3e Pa\n', ...
        c_max.E_melange_MPa, c_max.E_GPa, c_max.Nu, c_max.A_prefactor, c_max.SigT_peak_kPa, c_max.Hyst_Area_Pa);
    fprintf('  Total span     : %.1fx (%.2f MPa to %.2f MPa)\n', ...
        c_max.E_melange_MPa / c_min.E_melange_MPa, c_min.E_melange_MPa, c_max.E_melange_MPa);

    % ---- Figure 1: 3-Panel Extreme Stress-Strain-Seismicity Tubes (Fig. 4B Style) ----
    fig_ext = plot_extreme_hysteresis_tubes(B, r_base, {c_min, c_base, c_max}, ...
        {'A. Smallest E_{mel}', 'B. Baseline', 'C. Largest E_{mel}'}, ...
        melange_fit_deg, n_val);
    save_figure(fig_ext, cfg.paths.figures, sprintf('FigS_sensitivity_extreme_hysteresis_%s', tag));

    % ---- Figure 2: Direct Stress-Strain-Seismicity Overlay (Absolute vs. Normalized) ----
    fig_env = plot_extreme_overlay(B, r_base, c_min, c_base, c_max, melange_fit_deg, n_val);
    save_figure(fig_env, cfg.paths.figures, sprintf('FigS_sensitivity_extreme_envelope_%s', tag));
end

%% 8. Figure 3: 2D Elastic Parameter-Space Surfaces (n = 4)
D4 = sweep_2d.n4;
fig_2d = figure('Color', 'w', 'Position', [80, 80, 1280, 840], ...
    'Name', 'Sensitivity - 2D Elastic Parameter Surfaces (n = 4)');
tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

% Panel A: Effective Melange Modulus (log10 color scale + auto-bracketed contours)
ax1 = nexttile;
contourf(ax1, D4.E_grid, D4.nu_grid, log10(D4.Emel_MPa), 20, 'LineColor', 'none'); hold(ax1, 'on');
c_levels = [2 5 10 25 50 100 150 200 250];
c_levels = c_levels(c_levels > min(D4.Emel_MPa(:)) & c_levels < max(D4.Emel_MPa(:)));
if ~isempty(c_levels)
    [C_a, h_a] = contour(ax1, D4.E_grid, D4.nu_grid, D4.Emel_MPa, c_levels, 'k-', 'LineWidth', 0.9);
    clabel(C_a, h_a, 'FontSize', 9, 'Color', 'k');
end
plot(ax1, D4.E0, D4.nu0, 'p', 'MarkerSize', 14, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.3);
set(ax1, 'XScale', 'log', 'FontSize', 12, 'FontName', 'Helvetica');
cb1 = colorbar(ax1); cb1.Label.String = 'log_{10}(E_{mel} [MPa])';
xlabel(ax1, 'Solid-Ice Young''s Modulus E (Pa)'); ylabel(ax1, 'Poisson''s Ratio \nu');
title(ax1, 'A. Effective Melange Modulus E_{mel} (0-50^\circ, MPa)');

% Panel B: Tidal Stress at Peak Seismicity
ax2 = nexttile;
contourf(ax2, D4.E_grid, D4.nu_grid, D4.Yield_kPa, 20, 'LineColor', 'none'); hold(ax2, 'on');
plot(ax2, D4.E0, D4.nu0, 'p', 'MarkerSize', 14, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.3);
set(ax2, 'XScale', 'log', 'FontSize', 12, 'FontName', 'Helvetica');
cb2 = colorbar(ax2); cb2.Label.String = sprintf('Tidal Stress at %.0f^\\circ (kPa)', bin_data.n4.peak_phase_deg);
xlabel(ax2, 'Solid-Ice Young''s Modulus E (Pa)'); ylabel(ax2, 'Poisson''s Ratio \nu');
title(ax2, sprintf('B. Tidal Stress at Peak Seismicity (%.0f^\\circ, kPa)', bin_data.n4.peak_phase_deg));

% Panel C: Background Glacial Stress tau_g
ax3 = nexttile;
contourf(ax3, D4.E_grid, D4.nu_grid, D4.TauG_kPa, 16, 'LineColor', 'none'); hold(ax3, 'on');
plot(ax3, D4.E0, D4.nu0, 'p', 'MarkerSize', 14, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.3);
set(ax3, 'XScale', 'log', 'FontSize', 12, 'FontName', 'Helvetica');
cb3 = colorbar(ax3); cb3.Label.String = '\tau_g (kPa)';
xlabel(ax3, 'Solid-Ice Young''s Modulus E (Pa)'); ylabel(ax3, 'Poisson''s Ratio \nu');
title(ax3, 'C. Background Glacial Stress \tau_g (kPa)');

% Panel D: Combined Strain RMS Misfit (Non-Uniqueness Check)
ax4 = nexttile;
contourf(ax4, D4.E_grid, D4.nu_grid, D4.RMS_comb * 1e6, 16, 'LineColor', 'none'); hold(ax4, 'on');
plot(ax4, D4.E0, D4.nu0, 'p', 'MarkerSize', 14, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.3);
set(ax4, 'XScale', 'log', 'FontSize', 12, 'FontName', 'Helvetica');
cb4 = colorbar(ax4); cb4.Label.String = 'Combined RMS (\times 10^{-6})';
xlabel(ax4, 'Solid-Ice Young''s Modulus E (Pa)'); ylabel(ax4, 'Poisson''s Ratio \nu');
title(ax4, 'D. Strain Fit RMS Misfit (Elastic Non-Uniqueness Check)');

save_figure(fig_2d, cfg.paths.figures, 'FigS_sensitivity_2d_surfaces_n4');

%% 9. Figure 4: 1D Sensitivity Comparison Across E, nu, and Glen's A (n = 4 vs. n = 3)
fig_1d = figure('Color', 'w', 'Position', [100, 120, 1380, 440], ...
    'Name', 'Sensitivity - 1D Elastic vs. Viscous Slices');
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

[~, i_nu0] = min(abs(D4.nu_grid - D4.nu0));
[~, i_E0]  = min(abs(D4.E_grid  - D4.E0));
base_Em4   = key_cases.n4{1}.E_melange_MPa;
base_Tg4   = key_cases.n4{1}.TauG_kPa;
base_Em3   = key_cases.n3{1}.E_melange_MPa;
base_Tg3   = key_cases.n3{1}.TauG_kPa;

col_blue = [0.00, 0.45, 0.74];
col_org  = [0.85, 0.33, 0.10];

% Panel A: E sweep (at nu ~ nu0)
ax_a = nexttile;
semilogx(ax_a, D4.E_grid, D4.Emel_MPa(i_nu0, :) / base_Em4, 'o-', ...
    'Color', col_blue, 'LineWidth', 2.0, 'MarkerFaceColor', col_blue); hold(ax_a, 'on');
semilogx(ax_a, D4.E_grid, D4.TauG_kPa(i_nu0, :) / base_Tg4, 's--', ...
    'Color', col_org, 'LineWidth', 1.8, 'MarkerFaceColor', col_org);
xline(ax_a, D4.E0, ':k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlabel(ax_a, 'Solid-Ice Young''s Modulus E (Pa)');
ylabel(ax_a, 'Normalized Value (Relative to Baseline)');
title(ax_a, 'A. Sensitivity to E (n = 4, \nu \approx 0.30)');
legend(ax_a, 'E_{mel} / E_{mel,0}', '\tau_g / \tau_{g,0}', 'Location', 'northwest');
grid(ax_a, 'on'); set(ax_a, 'FontSize', 12, 'FontName', 'Helvetica');

% Panel B: nu sweep (at E ~ E0)
ax_b = nexttile;
plot(ax_b, D4.nu_grid, D4.Emel_MPa(:, i_E0) / base_Em4, 'o-', ...
    'Color', col_blue, 'LineWidth', 2.0, 'MarkerFaceColor', col_blue); hold(ax_b, 'on');
plot(ax_b, D4.nu_grid, D4.TauG_kPa(:, i_E0) / base_Tg4, 's--', ...
    'Color', col_org, 'LineWidth', 1.8, 'MarkerFaceColor', col_org);
xline(ax_b, D4.nu0, ':k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlabel(ax_b, 'Solid-Ice Poisson''s Ratio \nu');
ylabel(ax_b, 'Normalized Value (Relative to Baseline)');
title(ax_b, 'B. Sensitivity to \nu (n = 4, E \approx 9 GPa)');
legend(ax_b, 'E_{mel} / E_{mel,0}', '\tau_g / \tau_{g,0}', 'Location', 'northwest');
grid(ax_b, 'on'); set(ax_b, 'FontSize', 12, 'FontName', 'Helvetica');

% Panel C: Glen's A sweep (n = 4 and n = 3)
ax_c = nexttile;
semilogx(ax_c, A_sweeps.n4.A_mult, A_sweeps.n4.table.E_melange_MPa / base_Em4, 'o-', ...
    'Color', col_blue, 'LineWidth', 2.0, 'MarkerFaceColor', col_blue); hold(ax_c, 'on');
semilogx(ax_c, A_sweeps.n4.A_mult, A_sweeps.n4.table.TauG_kPa / base_Tg4, 's-', ...
    'Color', col_org, 'LineWidth', 2.0, 'MarkerFaceColor', col_org);
semilogx(ax_c, A_sweeps.n3.A_mult, A_sweeps.n3.table.TauG_kPa / base_Tg3, '^--', ...
    'Color', [0.47, 0.67, 0.19], 'LineWidth', 1.8, 'MarkerFaceColor', [0.47, 0.67, 0.19]);
xline(ax_c, 1.0, ':k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlabel(ax_c, 'Glen Rate-Factor Multiplier (A / A_0)');
ylabel(ax_c, 'Normalized Value (Relative to Baseline)');
title(ax_c, 'C. Sensitivity to Rate Factor A (E = 9 GPa)');
legend(ax_c, 'E_{mel} / E_{mel,0} (n=4)', '\tau_g / \tau_{g,0} (n=4)', '\tau_g / \tau_{g,0} (n=3)', ...
    'Location', 'northeast');
grid(ax_c, 'on'); set(ax_c, 'FontSize', 12, 'FontName', 'Helvetica');

save_figure(fig_1d, cfg.paths.figures, 'FigS_sensitivity_1d_E_nu_A');

%% 10. Save Complete Sensitivity Archive
mat_out = fullfile(cfg.paths.derived, 'stress_sensitivity_results.mat');
save(mat_out, 'T_bounds', 'T_A_all', 'sweep_2d', 'A_sweeps', 'extremes', ...
    'E_grid', 'nu_grid', 'A_mult_grid');
fprintf('\nSaved full archive -> %s\n', mat_out);
fprintf('Saved all figures  -> %s\n', cfg.paths.figures);

%% ======================== HELPER FUNCTIONS ========================

function m = solve_sensitivity_case(eps_obs, z_inv, dt_sec, E_val, nu_val, ...
    A_val, n_val, r_base, omega_grid, nC2_c, nC3_c, nC2_f, nC3_f, ...
    B, melange_fit_deg)

    Ep_base  = r_base.E / (2 - r_base.nu);
    Ep_val   = E_val    / (2 - nu_val);
    scale_Ep = Ep_val / Ep_base;
    scale_A  = (r_base.A / A_val)^(1 / n_val);

    % Scale search ceilings physically with E' (for C3) and A^(-1/n) (for C2)
    C2_max = max(2.5 * r_base.C2_best, max(r_base.C2_grid) * 1.5) * scale_A;
    C3_max = max(120e6, 2.5 * r_base.C3_best) * scale_Ep;

    for attempt = 1:5
        C2_coarse = linspace(0, C2_max, nC2_c);
        C3_coarse = linspace(0, C3_max, nC3_c);

        res_c = run_stress_gridsearch(eps_obs, z_inv, dt_sec, ...
            E_val, nu_val, A_val, n_val, C2_coarse, C3_coarse, omega_grid);

        hit_hi_C2 = (res_c.best_idx(1) == nC2_c);
        hit_hi_C3 = (res_c.best_idx(2) == nC3_c);
        if ~hit_hi_C2 && ~hit_hi_C3
            break;
        end
        if hit_hi_C2, C2_max = C2_max * 2.0; end
        if hit_hi_C3, C3_max = C3_max * 2.0; end
    end

    % Local high-resolution refinement around coarse optimum
    dC2 = (C2_coarse(2) - C2_coarse(1)) * 2.5;
    dC3 = (C3_coarse(2) - C3_coarse(1)) * 2.5;

    C2_fine = linspace(max(0, res_c.C2_best - dC2), res_c.C2_best + dC2, nC2_f);
    C3_fine = linspace(max(0, res_c.C3_best - dC3), res_c.C3_best + dC3, nC3_f);

    res = run_stress_gridsearch(eps_obs, z_inv, dt_sec, ...
        E_val, nu_val, A_val, n_val, C2_fine, C3_fine, omega_grid);

    % Exact phase-binned tidal stress scaling (valid when omega_best == r_base.omega_best)
    if res.omega_best ~= r_base.omega_best
        warning('run_stress_sensitivity:LagShift', ...
            'Optimal lag shifted (%d -> %d); phase-binned stress scaling assumes fixed lag.', ...
            r_base.omega_best, res.omega_best);
    end
    scale_c3 = res.C3_best / r_base.C3_best;

    sig_avg = B.averagestress(:) * scale_c3;
    str_avg = B.averagestrain_m(:);
    ph_deg  = B.phasetime(:);

    % 0-50 deg effective melange Young's modulus (identical to plot_tidal_phase_and_hysteresis.m)
    in_win = (ph_deg >= melange_fit_deg(1)) & (ph_deg <= melange_fit_deg(2));
    p_el   = polyfit(str_avg(in_win), sig_avg(in_win), 1);
    y_hat  = polyval(p_el, str_avg(in_win));
    ss_res = sum((sig_avg(in_win) - y_hat).^2);
    ss_tot = sum((sig_avg(in_win) - mean(sig_avg(in_win))).^2);

    [~, i_pk] = min(abs(ph_deg - B.peak_phase_deg));
    x_loop    = [str_avg; str_avg(1)];
    y_loop    = [sig_avg; sig_avg(1)];

    m.E_GPa           = E_val / 1e9;
    m.Nu              = nu_val;
    m.A_prefactor     = A_val;
    m.E_prime_GPa     = Ep_val / 1e9;
    m.TauG_kPa        = res.C2_best / 1e3;
    m.TauT_weight_MPa = res.C3_best / 1e6;
    m.Scale_C3        = scale_c3;
    m.Omega_best      = res.omega_best;
    m.Tidal_P2P_kPa   = (max(res.sigma_tidal) - min(res.sigma_tidal)) / 1e3;
    m.E_melange_MPa   = p_el(1) / 1e6;
    m.Melange_R2      = 1 - ss_res / ss_tot;
    m.Melange_Poly    = p_el;
    m.SigT_peak_kPa   = sig_avg(i_pk) / 1e3;
    m.SigTot_pk_kPa   = (res.C2_best + sig_avg(i_pk)) / 1e3;
    m.Hyst_Area_Pa    = abs(trapz(x_loop, y_loop));
    m.RMS_comb        = res.rms_min;
    m.RMS_full        = res.rms_full_best;
    m.RMS_detr        = res.rms_detrend_best;
    m.Hit_Boundary    = res.hit_C2_boundary || res.hit_C3_boundary;
end

function fig_h = plot_extreme_hysteresis_tubes(B, r_base, cases_cell, panel_titles, melange_fit_deg, model_n)
% Plot 3-panel stress-strain-seismicity hysteresis clouds (Fig. 4B tube style)
% for Smallest E_mel, Baseline, and Largest E_mel, each scaled cleanly to its
% own tidal stress axis so loop geometry and seismicity phasing remain visible.

    fig_h = figure('Color', 'w', 'Position', [60, 120, 1500, 520], ...
        'Name', sprintf('Extreme Stress-Strain-Seismicity Variations (n = %d)', model_n));
    tl = tiledlayout(fig_h, 1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, sprintf('Stress-Strain-Seismicity Sensitivity: Extreme E_{mel} Variations (n = %d)', model_n), ...
        'FontSize', 15, 'FontWeight', 'bold', 'FontName', 'Helvetica');

    in_win = (B.phasetime >= melange_fit_deg(1)) & (B.phasetime <= melange_fit_deg(2));
    [~, i_pk] = min(abs(B.phasetime - B.peak_phase_deg));

    % Shared seismicity color range across all 3 panels
    z_clim = [0, max(B.pc_griddy(:), [], 'omitnan')];
    ax_handles = gobjects(1, 3);

    for p = 1:3
        c = cases_cell{p};
        scale_c3 = c.Scale_C3;

        X = B.pb_griddy_m;
        Y = B.pd_griddy * scale_c3;
        Z = B.pc_griddy;

        [TX, TY, TZ] = build_hysteresis_tube(X, Y, Z);

        mean_strain_closed = [B.averagestrain_m, B.averagestrain_m(1)];
        mean_stress_closed = ([B.averagestress,  B.averagestress(1)] * scale_c3) / 1e3; % kPa
        mean_events_closed = [B.averageevents,   B.averageevents(1)];

        % 0-50 deg linear elastic fit segment
        x_fit = B.averagestrain_m(in_win);
        y_fit = polyval(c.Melange_Poly, x_fit) / 1e3;
        z_top = max(TZ(:)) + 4;

        ax = nexttile(tl);
        ax_handles(p) = ax;

        surf(ax, TX, TY / 1e3, TZ, 'FaceAlpha', 1.0, 'EdgeColor', 'none');
        hold(ax, 'on');
        plot3(ax, mean_strain_closed, mean_stress_closed, mean_events_closed + 3, ...
            'LineWidth', 2.4, 'Color', 'k');
        plot3(ax, x_fit, y_fit, repmat(z_top, size(x_fit)), ...
            '--', 'Color', [0.85, 0.15, 0.10], 'LineWidth', 2.2);
        plot3(ax, B.averagestrain_m(i_pk), (B.averagestress(i_pk) * scale_c3) / 1e3, z_top + 1, ...
            'p', 'MarkerSize', 12, 'MarkerFaceColor', [0.95, 0.78, 0.10], ...
            'MarkerEdgeColor', 'k', 'LineWidth', 1.1);

        xlim(ax, [-1.5e-5, 1.5e-5]);
        y_lim_mag = max(abs(TY(:) / 1e3)) * 1.15;
        ylim(ax, [-y_lim_mag, y_lim_mag]);

        xlabel(ax, 'Mean Detrended Melange Strain');
        if p == 1
            ylabel(ax, 'Tidal Stress (kPa)');
        else
            ylabel(ax, 'Tidal Stress (kPa, rescaled)');
        end

        title(ax, sprintf('%s\nE = %.2g GPa, \\nu = %.2f', panel_titles{p}, c.E_GPa, c.Nu), ...
            'FontSize', 13);

        % Corner annotation box with derived melange properties
        ann_str = sprintf('E_{mel} = %.2f MPa (R^2=%.3f)\n\\tau_t(%.0f^\\circ) = %.3f kPa\n\\tau_g = %.1f kPa', ...
            c.E_melange_MPa, c.Melange_R2, B.peak_phase_deg, c.SigT_peak_kPa, c.TauG_kPa);
        text(ax, 0.04, 0.96, ann_str, 'Units', 'normalized', ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
            'FontSize', 10, 'FontName', 'Helvetica', ...
            'BackgroundColor', [1 1 1 0.85], 'EdgeColor', [0.6 0.6 0.6], 'Margin', 4);

        shading(ax, 'interp');
        if exist('crameri', 'file') == 2
            colormap(ax, crameri('-Devon'));
        else
            colormap(ax, parula);
        end
        set(ax, 'CLim', z_clim, 'FontName', 'Helvetica', 'FontSize', 12, 'LineWidth', 1.2);
        box(ax, 'on');
        grid(ax, 'off');
        view(ax, 2);
    end

    cb = colorbar(ax_handles(3));
    cb.Layout.Tile  = 'east';
    cb.Label.String = sprintf('Events per %d^{\\circ} Tidal Phase', B.binwidth);
    cb.FontSize     = 12;
end

function fig_h = plot_extreme_overlay(B, r_base, c_min, c_base, c_max, melange_fit_deg, model_n)
% Direct overlay of Smallest E_mel, Baseline, and Largest E_mel mean hysteresis loops:
%   Panel A: Shared physical tidal stress axis (shows full ~125x stress amplitude spread)
%   Panel B: Peak-normalized stress vs. strain colored by seismicity (shows shape invariance)

    fig_h = figure('Color', 'w', 'Position', [100, 120, 1240, 520], ...
        'Name', sprintf('Extreme Hysteresis Envelope Overlay (n = %d)', model_n));
    tiledlayout(fig_h, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

    x_closed = [B.averagestrain_m, B.averagestrain_m(1)] * 1e6; % microstrain
    s_base   = [B.averagestress,   B.averagestress(1)] / 1e3;   % kPa
    ev_closed = [B.averageevents,  B.averageevents(1)];
    [~, i_pk] = min(abs(B.phasetime - B.peak_phase_deg));

    % Panel A: Shared physical y-axis
    ax1 = nexttile;
    hold(ax1, 'on');
    h_max  = plot(ax1, x_closed, s_base * c_max.Scale_C3,  '-',  'Color', [0.80, 0.15, 0.15], 'LineWidth', 2.4);
    h_base = plot(ax1, x_closed, s_base * c_base.Scale_C3, '-',  'Color', [0.00, 0.00, 0.00], 'LineWidth', 2.4);
    h_min  = plot(ax1, x_closed, s_base * c_min.Scale_C3,  '-',  'Color', [0.10, 0.45, 0.78], 'LineWidth', 2.4);

    % Mark peak icequake phase (52 deg) on each loop
    plot(ax1, x_closed(i_pk), s_base(i_pk) * c_max.Scale_C3,  'p', 'MarkerSize', 11, ...
        'MarkerFaceColor', [0.80, 0.15, 0.15], 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
    plot(ax1, x_closed(i_pk), s_base(i_pk) * c_base.Scale_C3, 'p', 'MarkerSize', 11, ...
        'MarkerFaceColor', [0.95, 0.78, 0.10], 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
    plot(ax1, x_closed(i_pk), s_base(i_pk) * c_min.Scale_C3,  'p', 'MarkerSize', 11, ...
        'MarkerFaceColor', [0.10, 0.45, 0.78], 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');

    xlabel(ax1, 'Mean Detrended Melange Strain (\mu\epsilon)');
    ylabel(ax1, 'Tidal Stress (kPa)');
    title(ax1, sprintf('A. Physical Tidal Stress Envelope (n = %d)', model_n));
    legend(ax1, [h_max, h_base, h_min], { ...
        sprintf('Largest E_{mel} = %.1f MPa (E=10 GPa, \\nu=0.48)', c_max.E_melange_MPa), ...
        sprintf('Baseline E_{mel} = %.1f MPa (E=9 GPa, \\nu=0.30)', c_base.E_melange_MPa), ...
        sprintf('Smallest E_{mel} = %.2f MPa (E=0.1 GPa, \\nu=0.10)', c_min.E_melange_MPa)}, ...
        'Location', 'northwest', 'FontSize', 10);
    grid(ax1, 'on'); box(ax1, 'on');
    set(ax1, 'FontName', 'Helvetica', 'FontSize', 12);

    % Panel B: Normalized stress vs. strain colored by icequake rate
    ax2 = nexttile;
    s_norm = s_base / max(abs(s_base));
    hold(ax2, 'on');
    % Color-coded trajectory via degenerate surface
    surface(ax2, [x_closed; x_closed], [s_norm; s_norm], zeros(2, numel(x_closed)), ...
        [ev_closed; ev_closed], 'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 3.5);

    in_win = (B.phasetime >= melange_fit_deg(1)) & (B.phasetime <= melange_fit_deg(2));
    plot(ax2, B.averagestrain_m(in_win) * 1e6, (B.averagestress(in_win) / max(abs(B.averagestress))), ...
        'k--', 'LineWidth', 1.8);
    plot(ax2, x_closed(i_pk), s_norm(i_pk), 'p', 'MarkerSize', 13, ...
        'MarkerFaceColor', [0.95, 0.78, 0.10], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2);

    if exist('crameri', 'file') == 2
        colormap(ax2, crameri('-Devon'));
    else
        colormap(ax2, parula);
    end
    cb = colorbar(ax2);
    cb.Label.String = sprintf('Mean Events per %d^{\\circ} Bin', B.binwidth);
    xlabel(ax2, 'Mean Detrended Melange Strain (\mu\epsilon)');
    ylabel(ax2, 'Normalized Tidal Stress (\tau_t / max|\tau_t|)');
    title(ax2, 'B. Normalized Hysteresis (Invariant Across All E, \nu)');
    legend(ax2, 'All (E, \nu) loops (identical shape)', '0-50^\circ elastic fit window', ...
        sprintf('Peak seismicity (%.0f^\\circ)', B.peak_phase_deg), 'Location', 'northwest', 'FontSize', 10);
    grid(ax2, 'on'); box(ax2, 'on');
    set(ax2, 'FontName', 'Helvetica', 'FontSize', 12);
end

function [TX, TY, TZ] = build_hysteresis_tube(X, Y, Z)
% Exact scale-corrected 3D hysteresis tube construction from plot_tidal_phase_and_hysteresis.m
    mx = mean(X, 1, 'omitnan');
    my = mean(Y, 1, 'omitnan');
    mz = mean(Z, 1, 'omitnan');
    sx = std(X, 0, 1, 'omitnan');
    sy = std(Y, 0, 1, 'omitnan');
    sz = std(Z, 0, 1, 'omitnan');

    minVal   = [min(X(:), [], 'omitnan'), min(Y(:), [], 'omitnan'), min(Z(:), [], 'omitnan')];
    maxVal   = [max(X(:), [], 'omitnan'), max(Y(:), [], 'omitnan'), max(Z(:), [], 'omitnan')];
    rangeVal = max(maxVal - minVal, eps);

    mx_n    = (mx - minVal(1)) / rangeVal(1);
    my_n    = (my - minVal(2)) / rangeVal(2);
    mz_n    = (mz - minVal(3)) / rangeVal(3);
    rel_rad = sqrt((sx / rangeVal(1)).^2 + (sy / rangeVal(2)).^2 + (sz / rangeVal(3)).^2) / 3;

    n_pts    = numel(mx_n);
    mx_loop  = [mx_n,    mx_n(1)];
    my_loop  = [my_n,    my_n(1)];
    mz_loop  = [mz_n,    mz_n(1)];
    rad_loop = [rel_rad, rel_rad(1)];

    t_loop = 1:(n_pts + 1);
    resamp = 300;
    t_f    = linspace(1, n_pts + 1, resamp);

    mx_f  = periodic_gaussian(interp1(t_loop, mx_loop,  t_f, 'spline'), 30);
    my_f  = periodic_gaussian(interp1(t_loop, my_loop,  t_f, 'spline'), 30);
    mz_f  = periodic_gaussian(interp1(t_loop, mz_loop,  t_f, 'spline'), 30);
    rad_f = periodic_gaussian(interp1(t_loop, rad_loop, t_f, 'spline'), 30);

    n_c   = 40;
    theta = linspace(0, 2 * pi, n_c);
    TX    = zeros(n_c, resamp);
    TY    = zeros(n_c, resamp);
    TZ    = zeros(n_c, resamp);

    rad_scale = 0.5;
    for i = 1:resamp
        i_prev = i - 1; if i_prev < 1,      i_prev = resamp; end
        i_next = i + 1; if i_next > resamp, i_next = 1;      end

        T_vec = [mx_f(i_next) - mx_f(i_prev), ...
                 my_f(i_next) - my_f(i_prev), ...
                 mz_f(i_next) - mz_f(i_prev)];
        if norm(T_vec) == 0
            T_vec = [0, 0, 1];
        else
            T_vec = T_vec / norm(T_vec);
        end

        [~, mIdx] = min(abs(T_vec));
        ref_axis  = [0, 0, 0];
        ref_axis(mIdx) = 1;
        N_vec = cross(T_vec, ref_axis);
        N_vec = N_vec / norm(N_vec);
        B_vec = cross(T_vec, N_vec);

        for j = 1:n_c
            offset   = (cos(theta(j)) * N_vec + sin(theta(j)) * B_vec) * rad_f(i) * rad_scale;
            TX(j, i) = (mx_f(i) + offset(1)) * rangeVal(1) + minVal(1);
            TY(j, i) = (my_f(i) + offset(2)) * rangeVal(2) + minVal(2);
            TZ(j, i) = (mz_f(i) + offset(3)) * rangeVal(3) + minVal(3);
        end
    end

    TX(:, end + 1) = TX(:, 1);
    TY(:, end + 1) = TY(:, 1);
    TZ(:, end + 1) = TZ(:, 1);
end

function y_sm = periodic_gaussian(y, win)
    n    = numel(y);
    ypad = [y(:)', y(:)', y(:)'];
    ys   = smoothdata(ypad, 'gaussian', win);
    y_sm = ys(n + 1 : 2 * n);
end

function T = metrics_to_table(rows, n_val)
    N = numel(rows);
    Label           = strings(N, 1);
    FlowLaw_n       = repmat(n_val, N, 1);
    E_GPa           = zeros(N, 1);   Nu              = zeros(N, 1);
    A_prefactor     = zeros(N, 1);   E_prime_GPa     = zeros(N, 1);
    TauG_kPa        = zeros(N, 1);   TauT_weight_MPa = zeros(N, 1);
    Omega_best      = zeros(N, 1);   Tidal_P2P_kPa   = zeros(N, 1);
    E_melange_MPa   = zeros(N, 1);   Melange_R2      = zeros(N, 1);
    SigT_peak_kPa   = zeros(N, 1);   SigTot_pk_kPa   = zeros(N, 1);
    Hyst_Area_Pa    = zeros(N, 1);   RMS_comb        = zeros(N, 1);
    RMS_full        = zeros(N, 1);   RMS_detr        = zeros(N, 1);
    Hit_Boundary    = false(N, 1);

    for k = 1:N
        r = rows{k};
        Label(k)           = r.Label;           E_GPa(k)           = r.E_GPa;
        Nu(k)              = r.Nu;              A_prefactor(k)     = r.A_prefactor;
        E_prime_GPa(k)     = r.E_prime_GPa;     TauG_kPa(k)        = r.TauG_kPa;
        TauT_weight_MPa(k) = r.TauT_weight_MPa; Omega_best(k)      = r.Omega_best;
        Tidal_P2P_kPa(k)   = r.Tidal_P2P_kPa;   E_melange_MPa(k)   = r.E_melange_MPa;
        Melange_R2(k)      = r.Melange_R2;      SigT_peak_kPa(k)   = r.SigT_peak_kPa;
        SigTot_pk_kPa(k)   = r.SigTot_pk_kPa;   Hyst_Area_Pa(k)    = r.Hyst_Area_Pa;
        RMS_comb(k)        = r.RMS_comb;        RMS_full(k)        = r.RMS_full;
        RMS_detr(k)        = r.RMS_detr;        Hit_Boundary(k)    = r.Hit_Boundary;
    end

    T = table(Label, FlowLaw_n, E_GPa, Nu, A_prefactor, E_prime_GPa, ...
              TauG_kPa, TauT_weight_MPa, Omega_best, Tidal_P2P_kPa, ...
              E_melange_MPa, Melange_R2, SigT_peak_kPa, SigTot_pk_kPa, ...
              Hyst_Area_Pa, RMS_comb, RMS_full, RMS_detr, Hit_Boundary);
end