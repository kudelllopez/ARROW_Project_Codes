%% plot_cumulative_maps.m
% Compute total and differential GPS displacements and 4-node quadrilateral
% cumulative principal strains over the deployment, print summary displacement
% and rift-opening rates, and generate Main Text Figure 2A and Figure 2B.

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
addpath(fullfile(script_dir, 'utils'));

cfg = config();

%% 1. Load 30-Minute GPS Array Data & Compute Cumulative Strain
gps = load_gps_array(cfg, 'dt', cfg.gps.map_dt_sec);

% Total displacement from start to end of deployment [12 x 2]
raw_disp = squeeze(gps.pos(end, 2:3, :) - gps.pos(1, 2:3, :))';

st = compute_plane_strain(gps.x, gps.y, raw_disp, cfg.meshes.quads, cfg.gps.rift_orient_deg);

%% 2. Compute Array-Average Total Displacement & Opening Statistics
time_duration_days = days(gps.time(end) - gps.time(1));

U = st.u;
V = st.v;
total_mag        = hypot(U, V);
displace_m       = mean(total_mag);
displace_rate    = displace_m / time_duration_days;
stdev_disp_rate  = std(total_mag) / time_duration_days;

U_diff           = U - mean(U);
V_diff           = V - mean(V);
diff_mag_opening = 2 * hypot(U_diff, V_diff); % Factor of 2 = full cross-rift opening
diff_displace_m  = mean(diff_mag_opening);
diff_rate        = diff_displace_m / time_duration_days;
stdev_diff_rate  = std(diff_mag_opening) / time_duration_days;

fprintf('\n=== plot_cumulative_maps Summary (%.2f days) ===\n', time_duration_days);
fprintf('Mean total displacement : %.2f m (%.3f +/- %.3f m/day)\n', ...
    displace_m, displace_rate, stdev_disp_rate);
fprintf('Mean cross-rift opening : %.3f m (%.4f +/- %.4f m/day)\n', ...
    diff_displace_m, diff_rate, stdev_diff_rate);

save(fullfile(cfg.paths.derived, 'cumulative_displacement_strain.mat'), ...
    'st', 'time_duration_days', 'displace_m', 'displace_rate', 'stdev_disp_rate', ...
    'diff_displace_m', 'diff_rate', 'stdev_diff_rate');

%% 3. Load WorldView-1 Satellite Imagery
assert(exist(cfg.map.wv1_file, 'file') == 2, ...
    'Missing satellite GeoTIFF: %s', cfg.map.wv1_file);

if exist('readgeoraster', 'file') == 2
    [WV1, RWV1] = readgeoraster(cfg.map.wv1_file);
else
    [WV1, RWV1] = geotiffread(cfg.map.wv1_file); 
end

XX = RWV1.XWorldLimits;
YY = RWV1.YWorldLimits;
dX = RWV1.CellExtentInWorldX;
dY = RWV1.CellExtentInWorldY;

img_x_km = linspace(XX(1) + dX, XX(2), size(WV1, 2)) / 1e3;
img_y_km = (linspace(YY(2) - dY, YY(1), size(WV1, 1)) + cfg.map.wv1_y_offset_m) / 1e3;

sta_x_km = gps.x / 1e3;
sta_y_km = gps.y / 1e3;

%% 4. Figure 2A: Total & Differential Displacement Map
f_2a = figure('Color', 'w', 'Position', [100, 80, 840, 680], ...
    'Name', 'Figure 2A - Total and Differential Displacement');
imagesc(img_x_km, img_y_km, WV1);
colormap('gray');
clim(cfg.map.wv1_clim);
hold on;
axis image;
set(gca, 'XDir', 'reverse', 'YDir', 'reverse'); % 180W Antarctic viewing orientation

% Station labels
for i = 1:numel(gps.labels)
    text(sta_x_km(i) + 0.9, sta_y_km(i), gps.labels{i}, ...
        'FontSize', 19, 'FontWeight', 'bold', 'Color', 'k');
end

% Vector scales (map km per meter of displacement)
qscale1 = 10^2.2; % Total displacement (~158.5 m per km on map)
qscale2 = 10^0.2; % Differential displacement (~1.58 m per km on map)

% Total displacement (Teal)
quiver(sta_x_km, sta_y_km, U / qscale1, V / qscale1, ...
    'off', 'LineWidth', 3, 'Color', '#298c8c');

% Differential displacement (Purple)
quiver(sta_x_km, sta_y_km, U_diff / qscale2, V_diff / qscale2, ...
    'off', 'LineWidth', 3, 'Color', '#800074');

% Station markers
plot(sta_x_km, sta_y_km, 'k.', 'MarkerSize', 40);

% Dual vector scale legend box (top-left)
ref_val1 = 100.0; % m total
ref_val2 = 1.0;   % m differential
bar_len1 = ref_val1 / qscale1;
bar_len2 = ref_val2 / qscale2;

box_x = [-7.85, -5.35, -5.35, -7.85];
box_y = [-1190.8, -1190.8, -1190.1, -1190.1];
patch(box_x, box_y, 'w', 'EdgeColor', 'k', 'LineWidth', 2);

leg_x = -7.5;
leg_y = -1190.25;

plot([leg_x + 1.43, leg_x + bar_len1 + 1.43], [leg_y - 0.30, leg_y - 0.30], ...
    'Color', '#298c8c', 'LineWidth', 4);
text(-6.9, leg_y - 0.52, sprintf('%g m total', ref_val1), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', 20, 'FontWeight', 'bold', 'Color', 'k');

plot([leg_x + 1.43, leg_x + bar_len2 + 1.43], [leg_y - 0.05, leg_y - 0.05], ...
    'Color', '#800074', 'LineWidth', 4);
text(-6.67, leg_y - 0.22, sprintf('%g m diff', ref_val2), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', 20, 'FontWeight', 'bold', 'Color', 'k');

% Final formatting (matched across Panels 2A-2D)
daspect([1, 1, 1]);
xlim(cfg.map.xlim_km);
ylim(cfg.map.ylim_km);
set(gca, 'Position', [0.15, 0.17, 0.78, 0.7226]);
set(gca, 'XTickLabel', [], 'YTickLabel', [-3, -2, -1, 0, 1, 2, 3], ...
    'TickDir', 'in', 'LineWidth', 2, 'FontSize', 24, 'Layer', 'top');
ylabel('Distance from Array Center (km)');
title('Total and Differential Displacement', 'FontSize', 24);
box on;
hold off;

save_figure(f_2a, cfg.paths.figures, 'Fig2A_displacement_map');

%% 5. Figure 2B: Cumulative Principal Strains Map
strain_scale = 1e3; % Map km per unit strain (1e-3 strain = 1 km bar)

f_2b = figure('Color', 'w', 'Position', [100, 80, 840, 680], ...
    'Name', 'Figure 2B - Cumulative Principal Strains');
imagesc(img_x_km, img_y_km, WV1);
colormap('gray');
clim(cfg.map.wv1_clim);
hold on;

% Quadrilateral outlines (convex hull avoids diagonal bowties)
n_quad = size(cfg.meshes.quads, 1);
for k = 1:n_quad
    nodes = cfg.meshes.quads(k, :);
    x_poly = sta_x_km(nodes);
    y_poly = sta_y_km(nodes);
    hull_idx = convhull(x_poly, y_poly);
    patch(x_poly(hull_idx), y_poly(hull_idx), 'k', ...
        'FaceColor', 'none', 'EdgeColor', [0.4, 0.4, 0.4], ...
        'LineWidth', 1.5, 'EdgeAlpha', 0.1, 'LineStyle', '-');
end

set(gca, 'XDir', 'reverse', 'YDir', 'reverse');

% Principal extension bars (Blue, symmetric without arrowheads)
if ~isempty(st.extension)
    ex = st.extension;
    quiver(ex(:,1)/1e3, ex(:,2)/1e3,  ex(:,3)*strain_scale,  ex(:,4)*strain_scale, ...
        'Color', '#1a80bb', 'LineWidth', 5, 'AutoScale', 'off', 'ShowArrowHead', 'off');
    quiver(ex(:,1)/1e3, ex(:,2)/1e3, -ex(:,3)*strain_scale, -ex(:,4)*strain_scale, ...
        'Color', '#1a80bb', 'LineWidth', 5, 'AutoScale', 'off', 'ShowArrowHead', 'off');
end

% Principal contraction bars (Red, symmetric without arrowheads)
if ~isempty(st.contraction)
    co = st.contraction;
    quiver(co(:,1)/1e3, co(:,2)/1e3,  co(:,3)*strain_scale,  co(:,4)*strain_scale, ...
        'Color', '#a00000', 'LineWidth', 5, 'AutoScale', 'off', 'ShowArrowHead', 'off');
    quiver(co(:,1)/1e3, co(:,2)/1e3, -co(:,3)*strain_scale, -co(:,4)*strain_scale, ...
        'Color', '#a00000', 'LineWidth', 5, 'AutoScale', 'off', 'ShowArrowHead', 'off');
end

% Station markers on top
plot(sta_x_km, sta_y_km, 'k.', 'MarkerSize', 40, 'MarkerFaceColor', 'k');

% Strain scale bar (0.1% strain = 1e-3)
ref_strain = 1e-3;
bar_len    = ref_strain * strain_scale;
leg_x      = -7.0;
leg_y      = -1190.5;

plot([leg_x, leg_x + bar_len], [leg_y, leg_y], 'k-', 'LineWidth', 3);
text(leg_x + bar_len / 2, leg_y + 0.1, '0.003% strain / day', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', 20, 'FontWeight', 'bold', 'Color', 'k');

% Final formatting (matched across Panels 2A-2D)
daspect([1, 1, 1]);
xlim(cfg.map.xlim_km);
ylim(cfg.map.ylim_km);
set(gca, 'Position', [0.15, 0.17, 0.78, 0.7226]);
set(gca, 'XTickLabel', [], 'YTickLabel', [], ...
    'TickDir', 'in', 'LineWidth', 2, 'FontSize', 22, 'Layer', 'top');
title('Cumulative Principal Strains', 'FontSize', 24);
box on;
hold off;

save_figure(f_2b, cfg.paths.figures, 'Fig2B_principal_strains_map');