%% plot_seismicity_strain_timeline.m
% Plot the deployment-wide rift icequake count histogram (3-hour bins) and
% synchronized tidal height, detrended across-rift strain, and across-rift
% strain rate timelines as a single x-aligned two-panel figure (Main Text
% Figure 3A and Figure 3B).
%
% Requires:
%   - results/derived/gps_strain_timeseries.mat (from compute_gps_strain.m)
%   - data/seismic/rift_catalog.csv

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
addpath(fullfile(script_dir, 'utils'));

cfg = config();

%% 1. Load Canonical Across-Rift Strain, Mean Tidal Height, and Rift Catalog
strain_file = fullfile(cfg.paths.derived, 'gps_strain_timeseries.mat');
cat_file    = fullfile(cfg.paths.seismic, 'rift_catalog.csv');

assert(exist(strain_file, 'file') == 2, 'Missing %s. Run compute_gps_strain.m first.', strain_file);
assert(exist(cat_file,    'file') == 2, 'Missing seismic catalog: %s', cat_file);

G = load(strain_file);
strain_time = G.strain_time(:);
dt_sec      = G.dt_sec;

% Detrended & 4-hr Savitzky-Golay smoothed across-rift normal strain
rift_strain = G.rift_normal_detr(:) - mean(G.rift_normal_detr(:), 'omitnan');
rift_rate   = gradient(rift_strain, dt_sec);
rate_plot   = movmean(rift_rate, 20); % Matches smooth(ARstrainrate, 20)

% Array-mean vertical tidal height (11 stations, excluding AR01)
if isfield(G, 'mean_height') && numel(G.mean_height) == numel(strain_time)
    tides = G.mean_height(:) - mean(G.mean_height(:), 'omitnan');
else
    gps   = load_gps_array(cfg, 'dt', dt_sec);
    tides = interp1(gps.time, gps.mean_height, strain_time, 'linear');
    tides = tides - mean(tides, 'omitnan');
end

% Quality-filtered rift icequake catalog
iq = readtable(cat_file, 'VariableNamingRule', 'modify');
iq = sortrows(iq, 'date_time', 'ascend');
iq(iq.RMS  > cfg.seismic.max_rms,  :) = [];
iq(iq.Nphs < cfg.seismic.min_nphs, :) = [];

% Shared x-axis limits and clean weekly major / daily minor ticks
% (Avoids overlapping endpoint labels when start/end is near a weekly tick)
t_xlim = [strain_time(1), iq.date_time(end)];
major_ticks = dateshift(t_xlim(1), 'start', 'day') : days(7) : t_xlim(2);
major_ticks(major_ticks < t_xlim(1)) = [];
if isempty(major_ticks) || (major_ticks(1) - t_xlim(1)) > days(3)
    major_ticks = [t_xlim(1), major_ticks];
end
if (t_xlim(2) - major_ticks(end)) > days(3)
    major_ticks = [major_ticks, t_xlim(2)];
end
minor_ticks = dateshift(t_xlim(1), 'start', 'day') : days(1) : t_xlim(2);

fprintf('\n=== plot_seismicity_strain_timeline Summary ===\n');
fprintf('Filtered rift icequakes : %d events (%s to %s)\n', ...
    height(iq), string(iq.date_time(1)), string(iq.date_time(end)));
fprintf('Across-rift strain rate : [%.2e, %.2e] s^-1\n', min(rate_plot), max(rate_plot));

%% 2. Combined Figure 3A & 3B (X-Aligned & Linked)
lim_rate   = [-max(abs(rate_plot)),   max(abs(rate_plot))]   * 1.1;
lim_tides  = [-max(abs(tides)),       max(abs(tides))]       * 1.1;
lim_strain = [-max(abs(rift_strain)), max(abs(rift_strain))] * 1.1;

% Widen figure slightly so the plot box stays the same size with a wider right margin
f_3ab = figure('Color', 'w', 'Position', [100, 40, 820, 840], ...
    'Name', 'Figure 3A-B - Rift Seismicity, Tidal Height, Strain, and Strain Rate');

panel_height = 0.415; %0.39;
panel_gap    = 0.03; %0.035;
bottom_y     = 0.095; %0.11;

if exist('addaxis', 'file') == 2
    % --- Bottom Panel (Fig. 3B) FIRST so addaxis finalizes the plot box width ---
    % Pull right edge from 0.95 back to 0.84 so right-side addaxis ticks & label fit cleanly
    ax2 = axes('Parent', f_3ab, 'Position', [0.12, bottom_y, 0.72, panel_height]);plot(ax2, strain_time, rate_plot, 'LineWidth', 1.5, 'Color', 'r');
    xlim(ax2, t_xlim);
    ylim(ax2, lim_rate);
    ylabel(ax2, 'Strain Rate (s^{-1})');
    ax2.XAxis.TickValues      = major_ticks;
    ax2.XAxis.MinorTickValues = minor_ticks;
    ax2.XMinorTick            = 'on';
    xtickformat(ax2, 'MMM dd, yyyy');
    hold(ax2, 'on');

    % Ensure ax2 is active for File Exchange addaxis calls
    axes(ax2);
    addaxis(strain_time, tides,       lim_tides,  'LineWidth', 3.5, 'Color', [0.0000, 0.4470, 0.7410]);
    addaxislabel(2, 'Tidal Height (m)');
    addaxis(strain_time, rift_strain, lim_strain, 'LineWidth', 1.5, 'Color', 'k');
    addaxislabel(3, 'Across-Rift Strain');

    ax2.FontName  = 'Helvetica';
    ax2.FontSize  = 14;
    ax2.LineWidth = 1.6;
    box(ax2, 'on');

    hax = getaddaxisdata(ax2, 'axisdata');
    if iscell(hax)
        for k = 1:numel(hax)
            hax{k}(1).FontName = 'Helvetica';
            hax{k}(1).FontSize = 14;
        end
    else
        for k = 1:size(hax, 2)
            hax(1, k).FontName = 'Helvetica';
            hax(1, k).FontSize = 14;
        end
    end

    % --- Top Panel (Fig. 3A) locked to ax2's exact post-addaxis left & width ---
    drawnow;
    pos2 = ax2.Position;
    ax1 = axes('Parent', f_3ab, 'Position', ...
        [pos2(1), pos2(2) + pos2(4) + panel_gap, pos2(3), pos2(4)]);

    histogram(ax1, iq.date_time, 'BinWidth', hours(3), ...
        'FaceColor', [0.0000, 0.4470, 0.7410], 'EdgeColor', 'k');
    xlim(ax1, t_xlim);
    ax1.XAxis.TickValues      = major_ticks;
    ax1.XAxis.MinorTickValues = minor_ticks;
    ax1.XMinorTick            = 'on';
    ax1.XTickLabel            = [];
    ax1.LineWidth             = 1.6;
    ax1.FontName              = 'Helvetica';
    ax1.FontSize              = 14;
    ylabel(ax1, 'Events per 3 hours');
    box(ax1, 'on');

    % Link both panels' x-axes (addaxis curves are plotted inside ax2)
    linkaxes([ax1, ax2], 'x');
else
    % Portable native-MATLAB fallback if File Exchange 'addaxis' is absent
    tl = tiledlayout(f_3ab, 4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax1 = nexttile(tl);
    histogram(ax1, iq.date_time, 'BinWidth', hours(3), ...
        'FaceColor', [0.0000, 0.4470, 0.7410], 'EdgeColor', 'k');
    ylabel(ax1, 'Events / 3 hr'); ax1.XTickLabel = []; grid(ax1, 'on'); ax1.FontSize = 12;

    ax_t = nexttile(tl);
    plot(ax_t, strain_time, tides, 'LineWidth', 2.5, 'Color', [0.0000, 0.4470, 0.7410]);
    ylim(ax_t, lim_tides); ylabel(ax_t, 'Tide (m)'); ax_t.XTickLabel = []; grid(ax_t, 'on'); ax_t.FontSize = 12;

    ax_s = nexttile(tl);
    plot(ax_s, strain_time, rift_strain, 'LineWidth', 1.5, 'Color', 'k');
    ylim(ax_s, lim_strain); ylabel(ax_s, 'Rift Strain'); ax_s.XTickLabel = []; grid(ax_s, 'on'); ax_s.FontSize = 12;

    ax_r = nexttile(tl);
    plot(ax_r, strain_time, rate_plot, 'LineWidth', 1.5, 'Color', 'r');
    ylim(ax_r, lim_rate); ylabel(ax_r, 'Strain Rate (s^{-1})'); xlabel(ax_r, 'Date');
    grid(ax_r, 'on'); ax_r.FontSize = 12;

    linkaxes([ax1, ax_t, ax_s, ax_r], 'x');
    xlim(ax_r, t_xlim);
end

save_figure(f_3ab, cfg.paths.figures, 'Fig3AB_seismicity_strain_timeline');