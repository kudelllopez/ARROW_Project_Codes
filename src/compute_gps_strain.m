%% compute_gps_strain.m
% Compute 10-minute normal and shear strain time series for the across-rift
% (5-station) and intact north-ice (6-station) plane fits, calculate exact
% 24-hour accumulated strain rates and diurnal ranges, save canonical derived
% outputs, and generate Main Text Figure 2E, Figure 2F, and the Fig. 2F inset.
%
% Replaces:
%   - mean_strain_rate_triangletest_normshear_v2_new.m
%   - strain_value_compare.m
%   - Strain_Record_Plot.m

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
addpath(fullfile(script_dir, 'utils'));

cfg = config();

%% 1. Load 10-Minute GPS Array Data
gps    = load_gps_array(cfg, 'dt', cfg.gps.dt_sec);
time   = gps.time;
n_time = numel(time);

% Station meshes: [1] 5-node rift, [2] 6-node north intact ice, [3] 4-node south ice
meshes = {cfg.meshes.rift_5, cfg.meshes.north_ice_6, cfg.meshes.south_ice_4};

%% 2. Compute Cumulative Normal & Shear Strain Time Series
rift_normal      = zeros(n_time, 1);
rift_shear       = zeros(n_time, 1);
ice_normal       = zeros(n_time, 1);
ice_shear        = zeros(n_time, 1);
south_ice_normal = zeros(n_time, 1);
south_ice_shear  = zeros(n_time, 1);

pos0 = squeeze(gps.pos(1, 2:3, :))'; % [N_sta x 2] reference positions at t = t(1)

for ii = 1:n_time
    raw_disp = squeeze(gps.pos(ii, 2:3, :))' - pos0; % [N_sta x 2]
    st = compute_plane_strain(gps.x, gps.y, raw_disp, meshes, cfg.gps.rift_orient_deg);

    rift_normal(ii)      = st.normal(1);
    rift_shear(ii)       = st.shear(1);
    ice_normal(ii)       = st.normal(2);
    ice_shear(ii)        = st.shear(2);
    south_ice_normal(ii) = st.normal(3);
    south_ice_shear(ii)  = st.shear(3);
end

%% 3. Detrend and Apply 4-Hour, 2nd-Degree Savitzky-Golay Filter
win_samples = round((cfg.gps.sgolay_hours * 3600) / cfg.gps.dt_sec);
win_samples = 2 * floor(win_samples / 2) + 1; % Enforce odd window (25 at dt = 600 s)

% Long-term smoothed records (used by stress inversion & melange isolation)
rift_normal_sg = smoothdata(rift_normal, 'sgolay', win_samples, 'Degree', cfg.gps.sgolay_degree);
rift_shear_sg  = smoothdata(rift_shear,  'sgolay', win_samples, 'Degree', cfg.gps.sgolay_degree);
ice_normal_sg  = smoothdata(ice_normal,  'sgolay', win_samples, 'Degree', cfg.gps.sgolay_degree);
ice_shear_sg   = smoothdata(ice_shear,   'sgolay', win_samples, 'Degree', cfg.gps.sgolay_degree);

% Detrended tidal records (Main Text Fig. 2E)
rift_normal_detr = smoothdata(detrend(rift_normal - mean(rift_normal)), ...
    'sgolay', win_samples, 'Degree', cfg.gps.sgolay_degree);
rift_shear_detr  = smoothdata(detrend(rift_shear  - mean(rift_shear)), ...
    'sgolay', win_samples, 'Degree', cfg.gps.sgolay_degree);
ice_normal_detr  = smoothdata(detrend(ice_normal  - mean(ice_normal)), ...
    'sgolay', win_samples, 'Degree', cfg.gps.sgolay_degree);
ice_shear_detr   = smoothdata(detrend(ice_shear   - mean(ice_shear)), ...
    'sgolay', win_samples, 'Degree', cfg.gps.sgolay_degree);

%% 4. Exact 24-Hour Accumulated Strain Rates & Diurnal Ranges
% 144 intervals at dt = 600 s = exactly 86,400 s (tiles 1->145, 145->289, ...)
spd     = cfg.gps.samples_per_day;
end_idx = (spd + 1):spd:n_time;
n_days  = numel(end_idx);

daily_rift_normal = zeros(n_days, 1);
daily_rift_shear  = zeros(n_days, 1);
daily_ice_normal  = zeros(n_days, 1);
daily_ice_shear   = zeros(n_days, 1);

for d = 1:n_days
    i1 = end_idx(d) - spd;
    i2 = end_idx(d);
    daily_rift_normal(d) = rift_normal(i2) - rift_normal(i1);
    daily_rift_shear(d)  = rift_shear(i2)  - rift_shear(i1);
    daily_ice_normal(d)  = ice_normal(i2)  - ice_normal(i1);
    daily_ice_shear(d)   = ice_shear(i2)   - ice_shear(i1);
end

stats.n_days                = n_days;
stats.rate_rift_normal_mean = mean(daily_rift_normal) / 86400;
stats.rate_rift_normal_std  = std(daily_rift_normal)  / 86400;
stats.rate_rift_shear_mean  = mean(daily_rift_shear)  / 86400;
stats.rate_rift_shear_std   = std(daily_rift_shear)   / 86400;
stats.rate_ice_normal_mean  = mean(daily_ice_normal)  / 86400;
stats.rate_ice_normal_std   = std(daily_ice_normal)   / 86400;
stats.rate_ice_shear_mean   = mean(daily_ice_shear)   / 86400;
stats.rate_ice_shear_std    = std(daily_ice_shear)    / 86400;

stats.ratio_norm_shear_rift = abs(stats.rate_rift_normal_mean / stats.rate_rift_shear_mean);
stats.ratio_norm_shear_ice  = abs(stats.rate_ice_normal_mean  / stats.rate_ice_shear_mean);

% Average diurnal peak-to-peak ranges (18-hour minimum peak separation)
min_pk_dist = round((18 * 3600) / cfg.gps.dt_sec);
detr_list   = {rift_normal_detr, rift_shear_detr, ice_normal_detr, ice_shear_detr};
avg_ranges  = zeros(1, 4);
for k = 1:4
    pks     = findpeaks( detr_list{k}, 'MinPeakDistance', min_pk_dist);
    troughs = findpeaks(-detr_list{k}, 'MinPeakDistance', min_pk_dist);
    avg_ranges(k) = mean(pks) - mean(-troughs);
end
stats.tidal_range_rift_normal = avg_ranges(1);
stats.tidal_range_rift_shear  = avg_ranges(2);
stats.tidal_range_ice_normal  = avg_ranges(3);
stats.tidal_range_ice_shear   = avg_ranges(4);

fprintf('\n=== compute_gps_strain Summary (%d complete 24 h days) ===\n', n_days);
fprintf('Rift normal rate : % .3e +/- %.3e s^-1 | Diurnal range: %.3e\n', ...
    stats.rate_rift_normal_mean, stats.rate_rift_normal_std, stats.tidal_range_rift_normal);
fprintf('Rift shear rate  : % .3e +/- %.3e s^-1 | Diurnal range: %.3e\n', ...
    stats.rate_rift_shear_mean,  stats.rate_rift_shear_std,  stats.tidal_range_rift_shear);
fprintf('Ice  normal rate : % .3e +/- %.3e s^-1 | Diurnal range: %.3e\n', ...
    stats.rate_ice_normal_mean,  stats.rate_ice_normal_std,  stats.tidal_range_ice_normal);
fprintf('Ice  shear rate  : % .3e +/- %.3e s^-1 | Diurnal range: %.3e\n', ...
    stats.rate_ice_shear_mean,   stats.rate_ice_shear_std,   stats.tidal_range_ice_shear);
fprintf('Normal/Shear ratio -> Rift: %.2f | Intact Ice: %.2f\n', ...
    stats.ratio_norm_shear_rift, stats.ratio_norm_shear_ice);

%% 5. Save Canonical Derived Strain Dataset
strain_time = time;
mean_height = gps.mean_height;
dt_sec      = gps.dt_sec;
gps_x       = gps.x;
gps_y       = gps.y;

out_file = fullfile(cfg.paths.derived, 'gps_strain_timeseries.mat');
save(out_file, ...
    'strain_time', 'mean_height', 'dt_sec', 'gps_x', 'gps_y', ...
    'rift_normal', 'rift_shear', 'ice_normal', 'ice_shear', ...
    'south_ice_normal', 'south_ice_shear', ...
    'rift_normal_sg', 'rift_shear_sg', 'ice_normal_sg', 'ice_shear_sg', ...
    'rift_normal_detr', 'rift_shear_detr', 'ice_normal_detr', 'ice_shear_detr', ...
    'daily_rift_normal', 'daily_rift_shear', 'daily_ice_normal', 'daily_ice_shear', ...
    'stats');
fprintf('Saved canonical strain dataset -> %s\n', out_file);

%% 6. Figure 2E: Detrended Diurnal Tidal Strain
minor_ticks = dateshift(time(1), 'start', 'day'):days(1):time(end);

f_2e = figure('Color', 'w', 'Position', [100, 100, 840, 500], ...
    'Name', 'Figure 2E - Detrended Tidal Strain');
hold on;
plot(time, rift_normal_detr, 'LineWidth', 1.8);
plot(time, rift_shear_detr,  'LineWidth', 1.8);
plot(time, ice_normal_detr,  'LineWidth', 1.8);
plot(time, ice_shear_detr,   'LineWidth', 1.8);
box on; grid on;
xlim([time(1), time(end)]);
ax = gca;
ax.XMinorTick = 'on';
ax.XAxis.MinorTickValues = minor_ticks;
set(ax, 'FontSize', 18, 'LineWidth', 1.5);
title('Detrended Strain', 'FontSize', 18);
%lgd_2e = legend('rift normal', 'rift shear', 'ice normal', 'ice shear', 'Location', 'best');
%lgd_2e.FontSize = 16;
xticklabels({})
ylabel('Strain');
save_figure(f_2e, cfg.paths.figures, 'Fig2E_detrended_strain');

%% 7. Figure 2F: Cumulative Strain with Highlight Box
x_inset = [datetime(2022, 12, 23), datetime(2022, 12, 27)];
y_inset = [2.8e-4, 3.8e-4];

f_2f = figure('Color', 'w', 'Position', [100, 100, 840, 500], ...
    'Name', 'Figure 2F - Cumulative Strain');
hold on;
plot(time, rift_normal - rift_normal(1),    'LineWidth', 2.2);
plot(time, abs(rift_shear - rift_shear(1)), 'LineWidth', 2.2);
plot(time, ice_normal - ice_normal(1),      'LineWidth', 2.2);
plot(time, abs(ice_shear - ice_shear(1)),   'LineWidth', 2.2);

% Highlight box for inset window (excluded from legend cleanly)
patch([x_inset(1), x_inset(2), x_inset(2), x_inset(1)], ...
      [y_inset(1), y_inset(1), y_inset(2), y_inset(2)], ...
      'y', 'FaceAlpha', 0, 'EdgeColor', 'k', 'LineWidth', 1.5, ...
      'HandleVisibility', 'off');

box on; grid on;
xlim([time(1), time(end)]);
ylim([0, 9e-4]);
ax = gca;
ax.XMinorTick = 'on';
ax.XAxis.MinorTickValues = minor_ticks;
set(ax, 'FontSize', 18, 'LineWidth', 1.5);
title('Cumulative Strain', 'FontSize', 18);
lgd_2f = legend('rift normal', 'rift shear', 'ice normal', 'ice shear', 'Location', 'northwest');
lgd_2f.FontSize = 16;
xlabel('Date');
ylabel('Strain');
save_figure(f_2f, cfg.paths.figures, 'Fig2F_cumulative_strain');

%% 8. Figure 2F Inset: Zoom on Dec 23-27, 2022
f_inset = figure('Color', 'w', 'Position', [100, 100, 520, 380], ...
    'Name', 'Figure 2F Inset');
plot(time, rift_normal - rift_normal(1), 'LineWidth', 2.2);
box on; grid on;
xlim(x_inset);
ylim(y_inset);
set(gca, 'FontSize', 28, 'LineWidth', 1.5);
lgd_in = legend('rift normal', 'Location', 'northwest');
lgd_in.FontSize = 28;
xlabel('Date');
ylabel('Strain');
save_figure(f_inset, cfg.paths.figures, 'Fig2F_inset_rift_normal');
