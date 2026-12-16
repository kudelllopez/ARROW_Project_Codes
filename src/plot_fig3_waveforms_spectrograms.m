%% plot_fig3_waveforms_spectrograms.m
% Generate Main Text Figure 3C (paired spectrograms for near-rift stations
% 115 and 116) and Figure 3D (16-station across-rift seismic record section
% with a true 200 m / 0.2 km rift band and highlighted 115/116 traces).
%
% Replaces:
%   - getwaveform.m
%
% Inputs:
%   - data/seismic/stations.csv
%   - data/seismic/2022.341.07.10.05.14/disp.2022.341.07.10.05.14.*DPZ.SAC
%   - src/utils/sacpc2mat.m

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'utils'));

cfg  = config();
f3   = cfg.seismic.fig3;
fs   = cfg.seismic.fs;
dt   = 1 / fs;
nwin = cfg.seismic.nwin;
nov  = round(cfg.seismic.overlap_frac * nwin);

assert(exist('sacpc2mat', 'file') == 2, ...
    'sacpc2mat.m not found. Copy sacpc2mat.m into src/utils/.');
assert(exist(cfg.seismic.stations_file, 'file') == 2, ...
    'Missing seismic station table: %s', cfg.seismic.stations_file);

%% 1. Load Station Coordinates & Compute Distances from Event
stations = readtable(cfg.seismic.stations_file);
n_sta    = height(stations);
dist_km  = zeros(n_sta, 1);

use_mapping = (exist('distance', 'file') == 2) && (exist('deg2km', 'file') == 2);
for i = 1:n_sta
    if use_mapping
        dist_deg   = distance(f3.event_lat, f3.event_lon, ...
                              stations.latitude(i), stations.longitude(i));
        dist_km(i) = deg2km(dist_deg);
    else
        dist_km(i) = haversine_km(f3.event_lat, f3.event_lon, ...
                                  stations.latitude(i), stations.longitude(i));
    end
end

%% 2. Load 16 Vertical-Component (DPZ) SAC Waveforms in Deterministic Order
event_dir = fullfile(cfg.paths.seismic, f3.event_name);
sta_files = dir(fullfile(event_dir, sprintf('disp.%s*DPZ.SAC', f3.event_name)));
assert(numel(sta_files) == 16, ...
    'Expected 16 DPZ SAC files in %s, found %d.', event_dir, numel(sta_files));

[~, sort_idx] = sort({sta_files.name});
sta_files     = sta_files(sort_idx);

data1 = cell(16, 1);
t1    = cell(16, 1);
for i = 1:16
    fpath = fullfile(sta_files(i).folder, sta_files(i).name);
    [~, data1{i}] = sacpc2mat(fpath);
    t1{i}         = (0:(numel(data1{i}) - 1)) * dt;
end

%% 3. Figure 3D: 16-Station Record Section with True 0.2 km Rift Band
highlight_blue = [0.0000, 0.4470, 0.7410]; % Blue for highlighted traces (115, 116)
rift_fill      = [0.85, 0.85, 0.85];       % Opaque light gray (vector-safe under painters)
rift_edge      = [0.45, 0.45, 0.45];

y_rift = (dist_km(12) - dist_km(11)) / 2;

f_3d = figure('Color', 'w', 'Position', [100, 100, 720, 820], ...
              'Name', 'Figure 3D - Seismic Record Section');
hold on;

% True 200 m (0.2 km) rift band in y-axis data units
h_rift = patch( ...
    [f3.xlim_sec(1), f3.xlim_sec(2), f3.xlim_sec(2), f3.xlim_sec(1)], ...
    [y_rift - f3.rift_width_km/2, y_rift - f3.rift_width_km/2, ...
     y_rift + f3.rift_width_km/2, y_rift + f3.rift_width_km/2], ...
    rift_fill, ...
    'EdgeColor', rift_edge, ...
    'LineStyle', ':', ...
    'LineWidth', 1.0);
uistack(h_rift, 'bottom');

% Odd-numbered stations (101, 103, ..., 115) sit on south side (-distance)
south_indices = 1:2:15;

for i = 1:16
    selectdist = dist_km(i);
    if ismember(i, south_indices)
        selectdist = -selectdist;
    end

    current_trace = data1{i};
    peak_val      = max(abs(current_trace));
    if peak_val > 0
        normalized_trace = current_trace / peak_val;
    else
        normalized_trace = current_trace;
    end

    t_plot  = t1{i} - f3.t_offset_sec;
    y_plot  = selectdist + normalized_trace * f3.trace_spacing_km;
    x_label = t1{i}(round(numel(t1{i}) / 2.2)) - f3.t_offset_sec;

    if ismember(i, f3.highlight_idx)
        plot(t_plot, y_plot, 'Color', highlight_blue, 'LineWidth', 2.0);
        text(x_label, selectdist, num2str(100 + i), ...
            'Color', highlight_blue, 'FontWeight', 'bold', ...
            'BackgroundColor', 'w', 'Margin', 1, 'FontSize', 16);
    else
        plot(t_plot, y_plot, 'Color', '#333333', 'LineWidth', 1.5);
        text(x_label, selectdist, num2str(100 + i), ...
            'BackgroundColor', 'w', 'Margin', 1, 'FontSize', 16);
    end
end

% Approximate rift label anchored just above top edge of 0.2 km band
x_rift_lbl = t1{1}(round(numel(t1{1}) / 3)) - f3.t_offset_sec;
text(x_rift_lbl, y_rift + f3.rift_width_km/2 + 0.05, ...
    'Approximate Rift Location', ...
    'VerticalAlignment', 'bottom', ...
    'BackgroundColor', 'w', 'Margin', 1, 'FontSize', 12);

% Event origin marker
plot(0, 0, 'r.', 'MarkerSize', 24);

box on;
set(gca, 'FontSize', 16, 'LineWidth', 1.5, 'Layer', 'top');
xlim(f3.xlim_sec);
xticks(f3.xtick_sec);
ylim(f3.ylim_km);
xlabel('Time (seconds)');
ylabel('Station Distance from Event (km)');
f_3d.Renderer = 'painters';
hold off;

save_figure(f_3d, cfg.paths.figures, 'Fig3D_record_section', 'Formats', {'png', 'svg', 'pdf'});

%% 4. Figure 3C: Paired Spectrograms for Stations 115 and 116 (1 s X-Ticks)
[s15, f15, t15] = spectrogram(data1{15}, nwin, nov, [], fs, 'yaxis');
[s16, f16, t16] = spectrogram(data1{16}, nwin, nov, [], fs, 'yaxis');

psd15_db = 20 * log10(abs(s15) + eps);
psd16_db = 20 * log10(abs(s16) + eps);

if isempty(f3.spec_clim_db)
    in15     = (t15 - f3.t_offset_sec >= f3.xlim_sec(1)) & (t15 - f3.t_offset_sec <= f3.xlim_sec(2));
    in16     = (t16 - f3.t_offset_sec >= f3.xlim_sec(1)) & (t16 - f3.t_offset_sec <= f3.xlim_sec(2));
    clim_val = [min([min(psd15_db(:, in15), [], 'all'), min(psd16_db(:, in16), [], 'all')]), ...
                max([max(psd15_db(:, in15), [], 'all'), max(psd16_db(:, in16), [], 'all')])];
else
    clim_val = f3.spec_clim_db;
end

f_3c = figure('Color', 'w', 'Position', [100, 100, 1000, 440], ...
              'Name', 'Figure 3C - Near-Rift Spectrograms (115 & 116)');

if exist('crameri', 'file') == 2
    cmap_spec = crameri('lapaz');
else
    warning('plot_fig3_waveforms_spectrograms:NoCrameri', ...
        'crameri.m not found on path; falling back to parula colormap.');
    cmap_spec = parula(256);
end

% Left Panel: Station 115 (south of rift, same side as event)
axLeft = subplot(1, 2, 1);
imagesc(t15 - f3.t_offset_sec, f15, psd15_db);
axis xy;
colormap(axLeft, cmap_spec);
clim(axLeft, clim_val);
set(axLeft, 'FontSize', 20, 'LineWidth', 1.2, 'XLim', f3.xlim_sec, 'XTick', f3.xtick_sec);
ylim(axLeft, [0, fs/2]);
xlabel(axLeft, 'Time (s)');
ylabel(axLeft, 'Frequency (Hz)');
%title(axLeft, '115');

% Right Panel: Station 116 (north of rift, across melange)
axRight = subplot(1, 2, 2);
imagesc(t16 - f3.t_offset_sec, f16, psd16_db);
axis xy;
colormap(axRight, cmap_spec);
clim(axRight, clim_val);
set(axRight, 'FontSize', 20, 'LineWidth', 1.2, 'XLim', f3.xlim_sec, 'XTick', f3.xtick_sec);
ylim(axRight, [0, fs/2]);
xlabel(axRight, 'Time (s)');
%title(axRight, '116');

cb = colorbar(axRight);
cb.Label.String   = 'Relative Power (dB)';
cb.Label.FontSize = 20;

% Lock square aspect ratio and match left/right inner plot-box geometry
axis(axLeft, 'square');
axis(axRight, 'square');
drawnow;
posRight           = axRight.Position;
axLeft.Position(3) = posRight(3); % Match width
axLeft.Position(4) = posRight(4); % Match height
axLeft.Position(2) = posRight(2); % Match baseline

save_figure(f_3c, cfg.paths.figures, 'Fig3C_spectrograms');

fprintf('\n=== plot_fig3_waveforms_spectrograms Summary ===\n');
fprintf('Event            : %s (%.6f, %.6f)\n', f3.event_name, f3.event_lat, f3.event_lon);
fprintf('Rift band center : %.3f km (width = %.2f km)\n', y_rift, f3.rift_width_km);
fprintf('Station 115 dist : -%.3f km | Station 116 dist : +%.3f km\n', dist_km(15), dist_km(16));
fprintf('Exported Fig3C_spectrograms.png and Fig3D_record_section.{png,pdf}\n');

%% Local Helper: Haversine Great-Circle Distance (Mapping Toolbox Fallback)
function d_km = haversine_km(lat1, lon1, lat2, lon2)
    R    = 6371.0088;
    dlat = deg2rad(lat2 - lat1);
    dlon = deg2rad(lon2 - lon1);
    a    = sin(dlat/2).^2 + cos(deg2rad(lat1)) .* cos(deg2rad(lat2)) .* sin(dlon/2).^2;
    d_km = 2 * R * asin(min(1, sqrt(a)));
end