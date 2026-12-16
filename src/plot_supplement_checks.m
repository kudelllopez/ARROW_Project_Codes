%% 08_plot_supplement_checks.m
% Generate two Supplement diagnostic figures:
%   1) CATS2008 tidal elevation model vs. array-mean GPS vertical elevation
%   2) Location RMS residual comparison for rift vs. flank icequake catalogs
%
% Requires:
%   - results/derived/gps_strain_timeseries.mat (from 01_compute_gps_strain.m)
%   - data/external/ARROW_tidalmodel_height.mat & ARROW_tidalmodel_time.mat
%   - data/seismic/rift_catalog.csv & flank_catalog.csv
%
% Replaces:
%   - tidalmodel_vs_gps.m
%   - riftvsflank_rms.m

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'utils'));

cfg = config();

%% 1. Supplement Fig. SX: CATS2008 Tidal Model vs. Mean GPS Elevation
strain_file = fullfile(cfg.paths.derived, 'gps_strain_timeseries.mat');
mod_z_file  = fullfile(cfg.paths.external, 'ARROW_tidalmodel_height.mat');
mod_t_file  = fullfile(cfg.paths.external, 'ARROW_tidalmodel_time.mat');

assert(exist(strain_file, 'file') == 2, 'Missing %s. Run 01_compute_gps_strain.m first.', strain_file);
assert(exist(mod_z_file,  'file') == 2, 'Missing CATS2008 height file: %s', mod_z_file);
assert(exist(mod_t_file,  'file') == 2, 'Missing CATS2008 time file: %s', mod_t_file);

G = load(strain_file);
gps_time = G.strain_time(:);
if isfield(G, 'mean_height') && numel(G.mean_height) == numel(gps_time)
    gps_z = G.mean_height(:);
else
    gps   = load_gps_array(cfg, 'dt', G.dt_sec);
    gps_z = interp1(gps.time, gps.mean_height, gps_time, 'linear');
end

Mz = load(mod_z_file); z_f = fieldnames(Mz); mod_z = Mz.(z_f{1})(:);
Mt = load(mod_t_file); t_f = fieldnames(Mt); mod_t = Mt.(t_f{1})(:);

% Quantitative agreement on overlapping GPS timestamps
mod_z_interp = interp1(mod_t, mod_z, gps_time, 'linear', NaN);
valid        = ~isnan(mod_z_interp) & ~isnan(gps_z);
tide_rmse_m  = sqrt(mean((gps_z(valid) - mod_z_interp(valid)).^2));
tide_corr    = corr(gps_z(valid), mod_z_interp(valid));

fprintf('\n=== 08_plot_supplement_checks Summary ===\n');
fprintf('CATS2008 vs. Mean GPS   : r = %.4f | RMSE = %.3f m (N = %d samples)\n', ...
    tide_corr, tide_rmse_m, sum(valid));

f_tide = figure('Color', 'w', 'Position', [100, 100, 950, 420], ...
    'Name', 'Supplement - Tidal Model vs GPS Elevation');
plot(mod_t, mod_z, 'LineWidth', 2);
hold on;
plot(gps_time, gps_z, 'LineWidth', 2);
box on; grid on;
xlim([gps_time(1), gps_time(end)]);
ylim([-1.1, 1.1]);
xlabel('Date');
ylabel('Elevation (m)');
legend('Tidal Model (CATS2008)', 'Mean GPS Elevation', 'Location', 'best');
title(sprintf('CATS2008 vs. Mean GPS Elevation (r = %.3f, RMSE = %.2f m)', tide_corr, tide_rmse_m));
ax = gca;
ax.FontSize = 16;
if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
    ax.Toolbar.Visible = 'off';
end

exportgraphics(f_tide, fullfile(cfg.paths.figures, 'FigSX_tidal_model_vs_gps.png'), 'Resolution', 300);

%% 2. Supplement Fig. SX: Rift vs. Flank Icequake RMS Distribution
rift_file  = fullfile(cfg.paths.seismic, 'rift_catalog.csv');
flank_file = fullfile(cfg.paths.seismic, 'flank_catalog.csv');
assert(exist(rift_file,  'file') == 2, 'Missing seismic catalog: %s', rift_file);
assert(exist(flank_file, 'file') == 2, 'Missing seismic catalog: %s', flank_file);

rift_ev  = readtable(rift_file,  'VariableNamingRule', 'modify');
flank_ev = readtable(flank_file, 'VariableNamingRule', 'modify');

rift_ev(rift_ev.RMS   > cfg.seismic.max_rms  | rift_ev.Nphs  < cfg.seismic.min_nphs, :) = [];
flank_ev(flank_ev.RMS > cfg.seismic.max_rms  | flank_ev.Nphs < cfg.seismic.min_nphs, :) = [];

n_rift  = height(rift_ev);
n_flank = height(flank_ev);
n_tot   = n_rift + n_flank;

fprintf('Rift  catalog (filtered): %d events (%.1f%%) | Median RMS = %.3f s (Mean = %.3f s)\n', ...
    n_rift,  100 * n_rift  / n_tot, median(rift_ev.RMS),  mean(rift_ev.RMS));
fprintf('Flank catalog (filtered): %d events (%.1f%%) | Median RMS = %.3f s (Mean = %.3f s)\n', ...
    n_flank, 100 * n_flank / n_tot, median(flank_ev.RMS), mean(flank_ev.RMS));

f_rms = figure('Color', 'w', 'Position', [150, 150, 760, 480], ...
    'Name', 'Supplement - Rift vs Flank RMS');
h1 = histogram(flank_ev.RMS);
hold on;
histogram(rift_ev.RMS, 'BinEdges', h1.BinEdges);
box on;
xlabel('Location RMS (s)');
ylabel('Number of Events');
legend('Flank Events', 'Rift Events', 'Location', 'best');
title('Icequake Location RMS: Rift vs. Intact Flank');
ax = gca;
ax.FontSize = 16;
if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
    ax.Toolbar.Visible = 'off';
end

exportgraphics(f_rms, fullfile(cfg.paths.figures, 'FigSX_rift_vs_flank_rms.png'), 'Resolution', 300);