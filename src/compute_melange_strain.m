%% 03_compute_melange_strain.m
% Isolate deformation occurring exclusively within the 200 m rift melange
% from the 2000 m across-rift and intact north-ice GPS strain records.
% Computes both normal and shear melange strain, exact 24-hour accumulated
% strain rates, melange-to-ice ratios, diurnal ranges, and Supplement Fig. SX.
%
% Requires:
%   - results/derived/gps_strain_timeseries.mat (from 01_compute_gps_strain.m)
%
% Replaces:
%   - epsilon_melange_calc_v3.m

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'utils'));

cfg = config();

%% 1. Load Canonical GPS Strain Records
in_file = fullfile(cfg.paths.derived, 'gps_strain_timeseries.mat');
assert(exist(in_file, 'file') == 2, ...
    'Run 01_compute_gps_strain.m first to generate %s.', in_file);
S = load(in_file);

strain_time = S.strain_time;
dt_sec      = S.dt_sec;
n_time      = numel(strain_time);

d_rift    = cfg.melange.dist_rift_m;    % 2000 m
d_melange = cfg.melange.dist_melange_m; % 200 m

%% 2. Diagnostic Check of Across-Rift Station Geometry (Polar Stereo Grid)
% Pairs: AR09(3)-AR03(4), AR06(1)-AR11(2), AR15(5)-AR16(12)
pair_idx  = [3, 4; 1, 2; 5, 12];
pair_dist = hypot(S.gps_x(pair_idx(:,2)) - S.gps_x(pair_idx(:,1)), ...
                  S.gps_y(pair_idx(:,2)) - S.gps_y(pair_idx(:,1)));
fprintf('\n=== Melange Geometry Check ===\n');
fprintf('Configured d_rift = %.0f m | d_melange = %.0f m\n', d_rift, d_melange);
fprintf('Polar-stereo across-rift pair distances: AR09-AR03 = %.1f m, AR06-AR11 = %.1f m, AR15-AR16 = %.1f m (mean = %.1f m)\n', ...
    pair_dist(1), pair_dist(2), pair_dist(3), mean(pair_dist));

%% 3. Isolate Melange Strain (Normal & Shear; Long-Term & Detrended)
% Formula: eps_melange = (eps_rift * d_rift - eps_ice * (d_rift - d_melange)) / d_melange
isolate = @(eps_r, eps_i) (eps_r * d_rift - eps_i * (d_rift - d_melange)) / d_melange;

% Long-term Savitzky-Golay smoothed records (4-hr, 2nd-degree)
ice_normal_lt     = S.ice_normal_sg;
rift_normal_lt    = S.rift_normal_sg;
melange_normal_lt = isolate(rift_normal_lt, ice_normal_lt);

ice_shear_lt      = S.ice_shear_sg;
rift_shear_lt     = S.rift_shear_sg;
melange_shear_lt  = isolate(rift_shear_lt, ice_shear_lt);

% Detrended tidal records (zero-mean diurnal oscillations)
ice_normal_detr     = S.ice_normal_detr;
rift_normal_detr    = S.rift_normal_detr;
melange_normal_detr = isolate(rift_normal_detr, ice_normal_detr);

ice_shear_detr      = S.ice_shear_detr;
rift_shear_detr     = S.rift_shear_detr;
melange_shear_detr  = isolate(rift_shear_detr, ice_shear_detr);

%% 4. Diurnal Peak-to-Peak Tidal Ranges (Normal & Shear)
min_pk_dist = round((18 * 3600) / dt_sec);
calc_p2p = @(x) mean(findpeaks(x, 'MinPeakDistance', min_pk_dist)) ...
              - mean(-findpeaks(-x, 'MinPeakDistance', min_pk_dist));

melange_stats.tidal_range_ice_normal     = calc_p2p(ice_normal_detr);
melange_stats.tidal_range_rift_normal    = calc_p2p(rift_normal_detr);
melange_stats.tidal_range_melange_normal = calc_p2p(melange_normal_detr);
melange_stats.tidal_ratio_normal         = melange_stats.tidal_range_melange_normal / ...
                                           melange_stats.tidal_range_ice_normal;

melange_stats.tidal_range_ice_shear      = calc_p2p(ice_shear_detr);
melange_stats.tidal_range_rift_shear     = calc_p2p(rift_shear_detr);
melange_stats.tidal_range_melange_shear  = calc_p2p(melange_shear_detr);
melange_stats.tidal_ratio_shear          = melange_stats.tidal_range_melange_shear / ...
                                           melange_stats.tidal_range_ice_shear;

%% 5. Exact 24-Hour Accumulated Strain Rates & Glacial Ratios
% 144 intervals = 86,400 s (fixes 240-sample bug in epsilon_melange_calc_v3.m)
spd     = cfg.gps.samples_per_day;
end_idx = (spd + 1):spd:n_time;
n_days  = numel(end_idx);

daily_melange_normal = zeros(n_days, 1);
daily_ice_normal     = zeros(n_days, 1);
daily_melange_shear  = zeros(n_days, 1);
daily_ice_shear      = zeros(n_days, 1);

for d = 1:n_days
    i1 = end_idx(d) - spd;
    i2 = end_idx(d);
    daily_melange_normal(d) = melange_normal_lt(i2) - melange_normal_lt(i1);
    daily_ice_normal(d)     = ice_normal_lt(i2)     - ice_normal_lt(i1);
    daily_melange_shear(d)  = melange_shear_lt(i2)  - melange_shear_lt(i1);
    daily_ice_shear(d)      = ice_shear_lt(i2)      - ice_shear_lt(i1);
end

melange_stats.rate_melange_normal_mean = mean(daily_melange_normal) / 86400;
melange_stats.rate_melange_normal_std  = std(daily_melange_normal)  / 86400;
melange_stats.rate_ice_normal_mean     = mean(daily_ice_normal)     / 86400;

melange_stats.rate_melange_shear_mean  = mean(daily_melange_shear)  / 86400;
melange_stats.rate_melange_shear_std   = std(daily_melange_shear)   / 86400;
melange_stats.rate_ice_shear_mean      = mean(daily_ice_shear)      / 86400;

melange_stats.glacial_ratio_normal = ...
    melange_stats.rate_melange_normal_mean / melange_stats.rate_ice_normal_mean;
melange_stats.glacial_ratio_shear  = ...
    abs(melange_stats.rate_melange_shear_mean / melange_stats.rate_ice_shear_mean);

% Properly scaled instantaneous strain rates (s^-1)
melange_normal_rate = gradient(melange_normal_lt, dt_sec);
rift_normal_rate    = gradient(rift_normal_lt,    dt_sec);
ice_normal_rate     = gradient(ice_normal_lt,     dt_sec);

fprintf('\n=== 03_compute_melange_strain Summary (%d complete 24 h days) ===\n', n_days);
fprintf('Melange normal rate   : % .3e +/- %.3e s^-1\n', ...
    melange_stats.rate_melange_normal_mean, melange_stats.rate_melange_normal_std);
fprintf('Melange shear rate    : % .3e +/- %.3e s^-1\n', ...
    melange_stats.rate_melange_shear_mean,  melange_stats.rate_melange_shear_std);
fprintf('Glacial strain ratios : Normal = %.1fx | Shear = %.1fx (melange / solid ice)\n', ...
    melange_stats.glacial_ratio_normal, melange_stats.glacial_ratio_shear);
fprintf('Tidal normal p2p      : Melange = %.3e | Ice = %.3e (ratio = %.1fx)\n', ...
    melange_stats.tidal_range_melange_normal, melange_stats.tidal_range_ice_normal, ...
    melange_stats.tidal_ratio_normal);
fprintf('Tidal shear p2p       : Melange = %.3e | Ice = %.3e (ratio = %.1fx)\n', ...
    melange_stats.tidal_range_melange_shear,  melange_stats.tidal_range_ice_shear, ...
    melange_stats.tidal_ratio_shear);
%% 6. Save Canonical Melange Strain Dataset
out_file = fullfile(cfg.paths.derived, 'melange_strain.mat');
save(out_file, ...
    'strain_time', 'dt_sec', 'd_rift', 'd_melange', ...
    'melange_normal_lt', 'melange_normal_detr', 'melange_normal_rate', ...
    'melange_shear_lt',  'melange_shear_detr', ...
    'rift_normal_lt', 'rift_normal_detr', 'rift_normal_rate', ...
    'ice_normal_lt',  'ice_normal_detr',  'ice_normal_rate', ...
    'melange_stats');
fprintf('Saved canonical melange strain dataset -> %s\n', out_file);

%% 7. Supplement Fig. S5: Melange Strain Record (Panels A & B)
c_ice     = [0.9290, 0.6940, 0.1250];
c_rift    = [0.0000, 0.4470, 0.7410];
c_melange = [0.6350, 0.0780, 0.1840];

f_sup = figure('Color', 'w', 'Position', [100, 100, 900, 750], ...
    'Name', 'Supplement Fig. S5 - Melange Strain Record');

% Panel A: Detrended tidal strain 
ax1 = subplot(2, 1, 1);
hold on;
plot(strain_time, melange_normal_detr, 'LineWidth', 2, 'Color', c_melange);
plot(strain_time, rift_normal_detr,    'LineWidth', 2, 'Color', c_rift);
plot(strain_time, ice_normal_detr,     'LineWidth', 2, 'Color', c_ice);
box on; grid on;
xlim([strain_time(1), strain_time(end)]);
legend('mélange normal', 'rift normal', 'ice normal', 'Location', 'best');
ylabel('Detrended Strain');
title('(A) Detrended Tidal Strain');
set(ax1, 'FontSize', 14);

% Panel B: Cumulative long-term strain
ax2 = subplot(2, 1, 2);
hold on;
plot(strain_time, melange_normal_lt, 'LineWidth', 2, 'Color', c_melange);
plot(strain_time, rift_normal_lt,    'LineWidth', 2, 'Color', c_rift);
plot(strain_time, ice_normal_lt,     'LineWidth', 2, 'Color', c_ice);
box on; grid on;
xlim([strain_time(1), strain_time(end)]);
ylim([0, 8e-3]);
legend('mélange normal', 'rift normal', 'ice normal', 'Location', 'northwest');
xlabel('Date');
ylabel('Cumulative Strain');
title('(B) Long-Term Cumulative Strain');
set(ax2, 'FontSize', 14);

linkaxes([ax1, ax2], 'x');
exportgraphics(f_sup, fullfile(cfg.paths.figures, 'FigS5_melange_strain_record.png'), 'Resolution', 300);

%% 8. Diagnostic Figure: Instantaneous Strain Rate (Fixed dt & Legend Order)
f_rate = figure('Color', 'w', 'Name', 'Diagnostic - Instantaneous Strain Rate');
hold on;
plot(strain_time, melange_normal_rate, 'LineWidth', 1.5, 'Color', c_melange);
plot(strain_time, rift_normal_rate,    'LineWidth', 1.5, 'Color', c_rift);
plot(strain_time, ice_normal_rate,     'LineWidth', 1.5, 'Color', c_ice);
box on; grid on;
xlim([strain_time(1), strain_time(end)]);
legend('mélange normal', 'rift normal', 'ice normal', 'Location', 'best');
xlabel('Date');
ylabel('Strain Rate (s^{-1})');
title('Instantaneous Normal Strain Rate');
set(gca, 'FontSize', 14);