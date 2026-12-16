%% plot_tidal_strain_seismicity_maps.m
% Partition diurnal across-rift strain into rising vs. falling tidal phases,
% compute 11-quadrilateral mean strain tensors (tidal + 12-hr background) and
% 2D icequake kernel density heatmaps, and export Main Text Figures 2C, 2D,
% and their shared standalone horizontal colorbar.
%
% Requires:
%   - results/derived/gps_strain_timeseries.mat (from compute_gps_strain.m)
%   - data/seismic/rift_catalog.csv & flank_catalog.csv
%   - data/external/20221206_WR4.tif
%
% Replaces:
%   - enhancedreduced_seismicity_v2.m

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
addpath(fullfile(script_dir, 'utils'));

cfg = config();

%% 1. Load Canonical Across-Rift Strain & Bandpass-Filter Diurnal Signal
strain_file = fullfile(cfg.paths.derived, 'gps_strain_timeseries.mat');
assert(exist(strain_file, 'file') == 2, ...
    'Missing %s. Run compute_gps_strain.m first.', strain_file);

G           = load(strain_file);
strain_time = G.strain_time(:);
dt_sec      = G.dt_sec;
rift_detr   = detrend(G.rift_normal_detr(:));

% 20-36 hr diurnal bandpass with 7-day reflection padding to avoid edge ringing
fs       = 1 / dt_sec;
f_low    = 1 / (36 * 3600);
f_high   = 1 / (20 * 3600);
pad_size = min(7 * round(86400 / dt_sec), floor(numel(rift_detr) / 2));

padded       = [flipud(rift_detr(1:pad_size)); rift_detr; flipud(rift_detr(end - pad_size + 1:end))];
padded_filt  = bandpass(padded, [f_low, f_high], fs);
rift_diurnal = padded_filt(pad_size + 1 : end - pad_size);

% Detect diurnal peaks and troughs (~20 hr minimum separation)
min_pk_dist = round((20 * 3600) / dt_sec);
[~, p_locs] = findpeaks( rift_diurnal, 'MinPeakProminence', 0.5e-6, 'MinPeakDistance', min_pk_dist);
[~, t_locs] = findpeaks(-rift_diurnal, 'MinPeakProminence', 0.5e-6, 'MinPeakDistance', min_pk_dist);

%% 2. Load Detrended 10-Min GPS Array & Extract 12-Hr Background Trends
gps = load_gps_array(cfg, 'dt', dt_sec, 'detrend_stations', true);
[~, idx_gps, idx_str] = intersect(gps.time, strain_time, 'stable');
assert(numel(idx_str) == numel(strain_time), ...
    'Could not align gps.time (%d) with strain_time (%d).', ...
    numel(gps.time), numel(strain_time));
pos_aligned = gps.pos(idx_gps, :, :);

% Extract 12-hour linear background displacement from raw 30-sec records
gps_raw           = load_gps_array(cfg, 'dt', cfg.gps.raw_dt_sec);
samples_in_12h    = (12 * 3600) / cfg.gps.raw_dt_sec;
n_sta             = numel(gps.labels);
disp_background12 = zeros(n_sta, 2); % [North_trend, East_trend]
t_idx_raw         = (1:size(gps_raw.pos, 1))';

for i = 1:n_sta
    p_n = polyfit(t_idx_raw, gps_raw.pos(:, 2, i), 1);
    p_e = polyfit(t_idx_raw, gps_raw.pos(:, 3, i), 1);
    disp_background12(i, 1) = p_n(1) * samples_in_12h;
    disp_background12(i, 2) = p_e(1) * samples_in_12h;
end

% Mean station horizontal positions at diurnal peaks and troughs
mean_pos_peaks   = squeeze(mean(pos_aligned(p_locs, 2:3, :), 1, 'omitnan'))';
mean_pos_troughs = squeeze(mean(pos_aligned(t_locs, 2:3, :), 1, 'omitnan'))';

tidal_rising  = mean_pos_peaks   - mean_pos_troughs;
tidal_falling = mean_pos_troughs - mean_pos_peaks;

disp_rising   = tidal_rising  + disp_background12;
disp_falling  = tidal_falling + disp_background12;

% Sanity check AR01 horizontal tidal half-cycle displacement vs. other 11 stations
half_cycle_mm = hypot(tidal_rising(:, 1), tidal_rising(:, 2)) * 1e3;
ar01_idx      = find(strcmp(gps.labels, 'AR01'));
other_idx     = setdiff(1:n_sta, ar01_idx);

%% 3. Compute Mean Strain Tensors for Falling (State 1) & Rising (State 2)
states = { ...
    struct('name', 'Falling Strain', 'tag', 'Fig2D_falling', 'disp', disp_falling), ...
    struct('name', 'Rising Strain',  'tag', 'Fig2C_rising',  'disp', disp_rising) ...
};

strain_results = struct();
for state_idx = 1:2
    st = compute_plane_strain(gps.x, gps.y, states{state_idx}.disp, ...
        cfg.meshes.quads, cfg.gps.rift_orient_deg);
    strain_results(state_idx).name        = states{state_idx}.name;
    strain_results(state_idx).extension   = st.extension;
    strain_results(state_idx).contraction = st.contraction;
    strain_results(state_idx).tensor      = st;
end

%% 4. Load Seismic Catalogs & Partition into Rising vs. Falling Strain
rift_file  = fullfile(cfg.paths.seismic, 'rift_catalog.csv');
flank_file = fullfile(cfg.paths.seismic, 'flank_catalog.csv');
assert(exist(rift_file,  'file') == 2, 'Missing seismic catalog: %s', rift_file);
assert(exist(flank_file, 'file') == 2, 'Missing seismic catalog: %s', flank_file);

riftevents  = readtable(rift_file);
flankevents = readtable(flank_file);

riftevents(riftevents.RMS   > cfg.seismic.max_rms,  :) = [];
riftevents(riftevents.Nphs  < cfg.seismic.min_nphs, :) = [];
flankevents(flankevents.RMS > cfg.seismic.max_rms,  :) = [];
flankevents(flankevents.Nphs< cfg.seismic.min_nphs, :) = [];

events_table = [riftevents; flankevents];
event_times  = events_table.date_time;
[event_x, event_y] = polarstereo_fwd(events_table.latitude, events_table.longitude);

% Continuous diurnal strain rate & interpolation at event timestamps
strain_rate     = gradient(rift_diurnal, dt_sec);
slope_at_events = interp1(datenum(strain_time), strain_rate, datenum(event_times), 'linear', NaN);

falling_idx = slope_at_events < 0;
rising_idx  = slope_at_events > 0;

sorted_events = { ...
    [event_x(falling_idx), event_y(falling_idx)], ... % State 1 = Falling
    [event_x(rising_idx),  event_y(rising_idx)]   ... % State 2 = Rising
};

%% 5. Compute 2D Kernel Density Heatmaps (Events / km^2)
grid_x     = linspace(-8, 0, 300);
grid_y     = linspace(-1191, -1185, 300);
[XG, YG]   = meshgrid(grid_x, grid_y);
gridPoints = [XG(:), YG(:)];

densities = cell(1, 2);
for s_idx = 1:2
    cur_ev = sorted_events{s_idx};
    if ~isempty(cur_ev)
        ev_x       = cur_ev(:, 1) / 1e3;
        ev_y       = cur_ev(:, 2) / 1e3;
        num_events = size(cur_ev, 1);
        [f, ~]     = ksdensity([ev_x, ev_y], gridPoints, 'Bandwidth', 0.20);
        densities{s_idx} = reshape(f * num_events, size(XG));
    else
        densities{s_idx} = zeros(size(XG));
    end
end

global_max_density = max([max(densities{1}(:)), max(densities{2}(:)), 1e-5]);

fprintf('\n=== plot_tidal_strain_seismicity_maps Summary ===\n');
fprintf('Diurnal cycles detected : %d peaks, %d troughs\n', numel(p_locs), numel(t_locs));
if ~isempty(ar01_idx)
    fprintf('Mean tidal half-cycle |disp| -> AR01: %.2f mm | Other 11 stations: %.2f +/- %.2f mm\n', ...
        half_cycle_mm(ar01_idx), mean(half_cycle_mm(other_idx)), std(half_cycle_mm(other_idx)));
end
fprintf('Icequakes partitioned   : Rising = %d | Falling = %d (total = %d)\n', ...
    sum(rising_idx), sum(falling_idx), sum(rising_idx) + sum(falling_idx));

out_mat = fullfile(cfg.paths.derived, 'tidal_rising_falling_strain.mat');
save(out_mat, 'strain_results', 'densities', 'grid_x', 'grid_y', ...
    'global_max_density', 'rising_idx', 'falling_idx', 'p_locs', 't_locs');
fprintf('Saved tidal strain/seismicity maps dataset -> %s\n', out_mat);

%% 6. Load WorldView-1 Satellite Imagery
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

WV1_norm = (double(WV1) - cfg.map.wv1_clim(1)) / (cfg.map.wv1_clim(2) - cfg.map.wv1_clim(1));
WV1_norm(WV1_norm < 0) = 0;
WV1_norm(WV1_norm > 1) = 1;
WV1_rgb = cat(3, WV1_norm, WV1_norm, WV1_norm);

sta_x_km = gps.x / 1e3;
sta_y_km = gps.y / 1e3;

%% 7. Plot Figures 2C (Rising) & 2D (Falling)
scale = 1e5; % Map km per unit strain (1e-5 strain = 1 km bar)

if exist('crameri', 'file') == 2
    cmap_kde = crameri('-lajolla');
else
    cmap_kde = flipud(hot(256));
end

for state_idx = 1:2
    extension   = strain_results(state_idx).extension;
    contraction = strain_results(state_idx).contraction;
    state_title = strain_results(state_idx).name;

    fig = figure('Color', 'w', 'Position', [100, 80, 840, 680], ...
        'Name', sprintf('%s - %s', states{state_idx}.tag, state_title));
    hold on;

    % 1. Truecolor satellite background (preserves independent KDE colormap)
    imagesc(img_x_km, img_y_km, WV1_rgb);

    % 2. Translucent linear event-density heatmap
    if max(densities{state_idx}(:)) > 0
        im_density = imagesc(grid_x, grid_y, densities{state_idx});
        alpha_data = 0.60 * ones(size(densities{state_idx}));
        set(im_density, 'AlphaData', alpha_data);
        colormap(gca, cmap_kde);
        clim([0, global_max_density]);
    end

    % 3. Principal strain bars
    set(gca, 'XDir', 'reverse', 'YDir', 'reverse');

    if ~isempty(extension)
        quiver(extension(:,1)/1e3, extension(:,2)/1e3,  extension(:,3)*scale,  extension(:,4)*scale, ...
            'Color', '#1a80bb', 'LineStyle', '-', 'LineWidth', 5, 'AutoScale', 'off', 'ShowArrowHead', 'off');
        quiver(extension(:,1)/1e3, extension(:,2)/1e3, -extension(:,3)*scale, -extension(:,4)*scale, ...
            'Color', '#1a80bb', 'LineStyle', '-', 'LineWidth', 5, 'AutoScale', 'off', 'ShowArrowHead', 'off');
    end

    if ~isempty(contraction)
        quiver(contraction(:,1)/1e3, contraction(:,2)/1e3,  contraction(:,3)*scale,  contraction(:,4)*scale, ...
            'Color', '#a00000', 'LineStyle', '-', 'LineWidth', 5, 'AutoScale', 'off', 'ShowArrowHead', 'off');
        quiver(contraction(:,1)/1e3, contraction(:,2)/1e3, -contraction(:,3)*scale, -contraction(:,4)*scale, ...
            'Color', '#a00000', 'LineStyle', '-', 'LineWidth', 5, 'AutoScale', 'off', 'ShowArrowHead', 'off');
    end

    % 4. Station markers
    plot(sta_x_km, sta_y_km, 'k.', 'MarkerSize', 40, 'MarkerFaceColor', 'k');

    % 5. Strain scale bar (0.001% strain = 1e-5)
    ref_strain_val = 1e-5;
    bar_len        = ref_strain_val * scale;
    leg_x          = -7.0;
    leg_y          = -1190.5;
    plot([leg_x, leg_x + bar_len], [leg_y, leg_y], 'w-', 'LineWidth', 3);
    text(leg_x + bar_len / 2, leg_y + 0.1, '0.001% strain', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', 22, 'FontWeight', 'bold', 'BackgroundColor', 'none', 'EdgeColor', 'none','Color','w');

    % Final formatting (matched across Panels 2A-2D)
    daspect([1, 1, 1]);
    set(gca, 'xlim', [-8, 0]);
    set(gca, 'ylim', [-1191, -1185]);
    set(gca, 'Position', [0.15, 0.17, 0.78, 0.7226]);
    set(gca, 'XTickLabels', [-4, -2, 0, 2, 4]);
    xlabel('Distance from Array Center (km)');
    if state_idx == 1
        set(gca, 'YTickLabels', {});
    else
        set(gca, 'YTickLabels', [-3, -2, -1, 0, 1, 2, 3]);
        ylabel('Distance from Array Center (km)');
    end
    set(gca, 'TickDir', 'in', 'LineWidth', 2, 'FontSize', 24, 'Layer', 'top');
    title(['Mean ', state_title], 'FontSize', 24);
    box on;
    hold off;

    save_figure(fig, cfg.paths.figures, ...
        sprintf('%s_strain_seismicity_map', states{state_idx}.tag));
end

%% 8. Standalone Horizontal Colorbar for Figures 2C & 2D
f_cb = figure('Color', 'w', 'Position', [100, 100, 960, 180], ...
    'Name', 'Figure 2C-D - Icequake Density Colorbar');
ax_cb = axes('Parent', f_cb, 'Visible', 'off', 'Position', [0.06, 0.55, 0.88, 0.30]);

colormap(ax_cb, cmap_kde);
clim(ax_cb, [0, global_max_density]);

cb = colorbar(ax_cb, 'Location', 'southoutside');
cb.Position         = [0.06, 0.58, 0.88, 0.22];
cb.FontSize         = 22;
cb.LineWidth        = 1.8;
cb.TickDirection    = 'out';
cb.Label.String     = 'Icequake Density (Estimated Events / km^2)';
cb.Label.FontSize   = 22;
cb.Label.FontWeight = 'bold';

save_figure(f_cb, cfg.paths.figures, 'Fig2CD_density_colorbar');