%% plot_supp_phase_picking.m
% Generate Supplement Section IV.3 Example Phase-Picking Figures:
%   - Panel (a): Side-by-side vertical displacement waveforms (with P-wave,
%                S-wave, and 12 s not-picking cutoff markers), continuous
%                wavelet transforms (CWT), and STFT spectrograms for
%                Stations 105 and 116 (DPZ), event 2022.348.01.29.05.01.
%   - Panel (b): Three-component averaged P- and S-wave picks (+/- 1 SD)
%                ordered by station ID (101-116) and sorted by P arrival time.
%
% Replaces:
%   - plot_waveform_all_2-2.m
%
% Inputs:
%   - data/seismic/2022.348.01.29.05.01/disp.2022.348.01.29.05.01*105*DPZ.SAC
%   - data/seismic/2022.348.01.29.05.01/disp.2022.348.01.29.05.01*116*DPZ.SAC
%   - data/seismic/Pick_2022.348.01.29.05.01.mat
%   - src/utils/sacpc2mat.m

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'utils'));

cfg  = config();
pp   = cfg.seismic.phase_pick;
fs   = cfg.seismic.fs;
dt   = 1 / fs;
nwin = cfg.seismic.nwin;
nov  = round(cfg.seismic.overlap_frac * nwin);

% --- User Display & Workflow Toggles ---
use_crameri            = true;  % true = crameri('lapaz') matching Fig. 3C; false = 'jet'
show_picks_on_tf       = true;  % true = subtle dashed P/S guides on CWT & spectrogram
use_station_mean_picks = true;  % true = 3-comp mean Pave/Save; false = DPZ-only pick if present
run_interactive        = false; % Set true ONLY to re-run manual ginput picking on all 48 traces

assert(exist('sacpc2mat', 'file') == 2, ...
    'sacpc2mat.m not found. Copy sacpc2mat.m into src/utils/.');

%% Optional: Re-Run Interactive Manual Picking Workflow (Disabled for run_all.m)
if run_interactive
    run_interactive_picking(cfg, pp, fs, dt, nwin, nov);
end

%% 1. Load Saved Manual Picks (Used for Both Panel A Overlay and Panel B Summary)
assert(exist(pp.pick_mat_file, 'file') == 2, ...
    ['Missing saved phase-pick file: %s\n' ...
     'Place Pick_%s.mat into data/seismic/ (or set run_interactive = true to re-pick).'], ...
    pp.pick_mat_file, pp.event_name);

pk   = load(pp.pick_mat_file);
Pave = pk.Pave(:);
Save = pk.Save(:);
Pstd = pk.Pstd(:);
Sstd = pk.Sstd(:);
num  = numel(Pave);

if isfield(pk, 'station_list')
    sta_labels = strtrim(cellstr(string(pk.station_list)));
else
    sta_labels = arrayfun(@(k) sprintf('%d', 100 + k), (1:num)', 'UniformOutput', false);
end

% Resolve example stations from config (supports {'105','116'} or legacy single string)
if isfield(pp, 'example_stations')
    example_stations = cellstr(string(pp.example_stations));
elseif isfield(pp, 'example_station')
    example_stations = cellstr(string(pp.example_station));
else
    example_stations = {'105', '116'};
end
n_cols = numel(example_stations);

% Choose colormap
if use_crameri && (exist('crameri', 'file') == 2)
    cmap_tf = crameri('lapaz');
elseif use_crameri
    warning('plot_supp_phase_picking:NoCrameri', ...
        'crameri.m not found on path; falling back to parula.');
    cmap_tf = parula(256);
else
    cmap_tf = jet(256);
end

% Consistent colors for P pick, S pick, and 12 s cutoff
col_P      = [0.0000, 0.4470, 0.7410]; % Blue
col_S      = [0.8500, 0.3250, 0.0980]; % Vermilion

%% 2. Panel (a): Side-by-Side Waveform, CWT, and Spectrogram (Stations 105 & 116)
event_dir = fullfile(cfg.paths.seismic, pp.event_name);

fig_w = 600 * n_cols;
f_a   = figure('Color', 'w', 'Position', [80, 80, fig_w, 780], ...
               'Name', 'Supplement Phase Picking - Panel A');
tl_a  = tiledlayout(f_a, 3, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl_a, sprintf('Event %s — Example Manual Phase Picks (%s)', ...
    pp.event_name, pp.example_channel), ...
    'FontSize', 15, 'FontWeight', 'bold', 'Interpreter', 'none');

all_axes = gobjects(3, n_cols);
tP_used  = nan(1, n_cols);
tS_used  = nan(1, n_cols);

for c = 1:n_cols
    sta_id = example_stations{c};

    % Locate matching SAC file via wildcard
    sac_pattern = sprintf('disp.%s*%s*%s.SAC', ...
        pp.event_name, sta_id, pp.example_channel);
    sac_matches = dir(fullfile(event_dir, sac_pattern));
    assert(~isempty(sac_matches), ...
        'Missing example SAC file matching %s in %s', sac_pattern, event_dir);
    sac_path = fullfile(sac_matches(1).folder, sac_matches(1).name);

    [~, data] = sacpc2mat(sac_path);
    data      = data(:);
    t         = (0:(numel(data) - 1))' * dt;

    % Look up P and S pick times for this station
    [tP, tS]   = lookup_station_picks(pk, sta_labels, sta_id, pp.example_channel, ...
                                      Pave, Save, use_station_mean_picks);
    tP_used(c) = tP;
    tS_used(c) = tS;

    % --- Row 1: Vertical Displacement Waveform + P/S Picks ---
    ax1 = nexttile(tl_a, c);
    hold(ax1, 'on');
    plot(ax1, t, data, 'Color', [0.1, 0.1, 0.1], 'LineWidth', 1.0, 'HandleVisibility', 'off');

    % Compute clean y-limits over visible window with 18% top headroom for P/S tags
    in_win = (t >= pp.xlim_sec(1)) & (t <= pp.xlim_sec(2));
    ymax   = max(abs(data(in_win)));
    if isempty(ymax) || ymax == 0, ymax = 1; end
    ylim(ax1, [-1.10 * ymax, 1.25 * ymax]);

    if ~isnan(tP)
        xline(ax1, tP, '-', 'Color', col_P, 'LineWidth', 2.0, 'DisplayName', 'P-wave pick');
    end
    if ~isnan(tS)
        xline(ax1, tS, '-', 'Color', col_S, 'LineWidth', 2.0, 'DisplayName', 'S-wave pick');
    end
   
    % Direct 'P' and 'S' text labels offset outward so close arrivals never collide
    y_lbl = 1.18 * ymax;
    x_pad = 0.012 * diff(pp.xlim_sec);
    if ~isnan(tP)
        text(ax1, tP - x_pad, y_lbl, 'P', 'Color', col_P, ...
            'FontSize', 13, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    end
    if ~isnan(tS)
        text(ax1, tS + x_pad, y_lbl, 'S', 'Color', col_S, ...
            'FontSize', 13, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end
    hold(ax1, 'off');

    xlim(ax1, pp.xlim_sec);
    title(ax1, sprintf('Station %s (%s)', sta_id, pp.example_channel), ...
        'FontSize', 14, 'FontWeight', 'bold');
    if c == 1
        ylabel(ax1, 'Displacement');
        legend(ax1, 'Location', 'northwest', 'FontSize', 11, 'Box', 'on');
    end
    set(ax1, 'FontSize', 13, 'LineWidth', 1.2, 'XTickLabel', []);
    box(ax1, 'on');

    % --- Row 2: Continuous Wavelet Transform (CWT) ---
    ax2 = nexttile(tl_a, n_cols + c);
    [wt, f_cwt] = cwt(data, fs);
    pcolor(ax2, t, log2(f_cwt), abs(wt));
    shading(ax2, 'interp');
    colormap(ax2, cmap_tf);
    if show_picks_on_tf
        hold(ax2, 'on');
        if ~isnan(tP), xline(ax2, tP, '--', 'Color', [1, 1, 1, 0.85], 'LineWidth', 1.3); end
        if ~isnan(tS), xline(ax2, tS, '--', 'Color', [1, 1, 1, 0.85], 'LineWidth', 1.3); end
        hold(ax2, 'off');
    end
    xlim(ax2, pp.xlim_sec);
    ylim(ax2, [0, 8]);
    if c == 1
        ylabel(ax2, 'log_2(Frequency [Hz])');
    end
    set(ax2, 'FontSize', 13, 'LineWidth', 1.2, 'XTickLabel', [], 'Layer', 'top');
    box(ax2, 'on');

    % --- Row 3: Short-Time Fourier Spectrogram ---
    ax3 = nexttile(tl_a, 2 * n_cols + c);
    [~, f_spec, t_spec, psd] = spectrogram(data, nwin, nov, [], fs, 'yaxis');
    imagesc(ax3, t_spec, f_spec, 10 * log10(abs(psd) + eps));
    axis(ax3, 'xy');
    colormap(ax3, cmap_tf);
    if show_picks_on_tf
        hold(ax3, 'on');
        if ~isnan(tP), xline(ax3, tP, '--', 'Color', [1, 1, 1, 0.85], 'LineWidth', 1.3); end
        if ~isnan(tS), xline(ax3, tS, '--', 'Color', [1, 1, 1, 0.85], 'LineWidth', 1.3); end
        hold(ax3, 'off');
    end
    xlim(ax3, pp.xlim_sec);
    ylim(ax3, [0, fs/2]);
    xlabel(ax3, 'Time (s)');
    if c == 1
        ylabel(ax3, 'Frequency (Hz)');
    end
    set(ax3, 'FontSize', 13, 'LineWidth', 1.2, 'Layer', 'top');
    box(ax3, 'on');

    all_axes(:, c) = [ax1; ax2; ax3];
end

linkaxes(all_axes(:), 'x');

exportgraphics(f_a, fullfile(cfg.paths.figures, 'Supp_PhasePick_PanelA_waveform_cwt_spec.png'), ...
    'Resolution', 300);

%% 3. Panel (b): Averaged P- and S-Wave Picks Across All 16 Stations
f_b = figure('Color', 'w', 'Position', [120, 120, 1080, 560], ...
             'Name', 'Supplement Phase Picking - Panel B');
tl_b = tiledlayout(f_b, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- Left Subplot: Ordered by Station ID (101-116) ---
axL = nexttile(tl_b, 1);
hold(axL, 'on');
errorbar(axL, Pave, 1:num, Pstd, 'horizontal', '.', ...
    'Color', col_P, 'MarkerSize', 22, 'LineWidth', 1.3, 'DisplayName', 'P-wave');
errorbar(axL, Save, 1:num, Sstd, 'horizontal', '.', ...
    'Color', col_S, 'MarkerSize', 22, 'LineWidth', 1.3, 'DisplayName', 'S-wave');
hold(axL, 'off');
xlabel(axL, 'Time (s)');
ylabel(axL, 'Station ID');
title(axL, 'Averaged P/S Picks');
ylim(axL, [0.5, num + 0.5]);
yticks(axL, 1:num);
yticklabels(axL, sta_labels);
legend(axL, 'Location', 'southeast', 'FontSize', 13, 'Box', 'on');
set(axL, 'FontSize', 14, 'LineWidth', 1.2);
grid(axL, 'on');
box(axL, 'on');

% --- Right Subplot: Sorted by P-Wave Arrival Time ---
[~, id] = sort(Pave);

axR = nexttile(tl_b, 2);
hold(axR, 'on');
errorbar(axR, Pave(id), 1:num, Pstd(id), 'horizontal', '.', ...
    'Color', col_P, 'MarkerSize', 22, 'LineWidth', 1.3, 'DisplayName', 'P-wave');
errorbar(axR, Save(id), 1:num, Sstd(id), 'horizontal', '.', ...
    'Color', col_S, 'MarkerSize', 22, 'LineWidth', 1.3, 'DisplayName', 'S-wave');
hold(axR, 'off');
xlabel(axR, 'Time (s)');
ylabel(axR, 'Station ID (Sorted by P Arrival)');
title(axR, 'Sorted by P Arrival Time');
ylim(axR, [0.5, num + 0.5]);
yticks(axR, 1:num);
yticklabels(axR, sta_labels(id));
set(axR, 'FontSize', 14, 'LineWidth', 1.2);
grid(axR, 'on');
box(axR, 'on');

exportgraphics(f_b, fullfile(cfg.paths.figures, 'Supp_PhasePick_PanelB_ps_summary.png'), ...
    'Resolution', 300);

fprintf('\n=== plot_supp_phase_picking Summary ===\n');
fprintf('Event            : %s\n', pp.event_name);
for c = 1:n_cols
    fprintf('  Station %s (%s) : P = %.3f s | S = %.3f s\n', ...
        example_stations{c}, pp.example_channel, tP_used(c), tS_used(c));
end
fprintf('Valid P picks    : %d/%d stations | Valid S picks : %d/%d stations\n', ...
    sum(~isnan(Pave)), num, sum(~isnan(Save)), num);
fprintf('Exported Supp_PhasePick_PanelA_waveform_cwt_spec.png and Supp_PhasePick_PanelB_ps_summary.png\n');

%% Local Helper: Look Up P and S Pick Times for a Target Station
function [tP, tS] = lookup_station_picks(pk, sta_labels, sta_id, channel, Pave, Save, use_mean)
    tP  = NaN;
    tS  = NaN;
    idx = find(strcmp(sta_labels, sta_id), 1);
    if isempty(idx)
        warning('plot_supp_phase_picking:StationNotFound', ...
            'Station %s not found in Pick .mat file; omitting pick markers.', sta_id);
        return;
    end

    if use_mean || ~isfield(pk, 'P') || ~isfield(pk, 'S')
        tP = Pave(idx);
        tS = Save(idx);
        return;
    end

    % Channel-specific pick (defaults to component 3 = DPZ under alphabetical dir order)
    comp_idx = 3;
    if isfield(pk, 'sta') && numel(pk.sta) >= idx * 3
        sub_names = {pk.sta((idx - 1) * 3 + (1:3)).name};
        hit       = find(contains(sub_names, channel), 1);
        if ~isempty(hit), comp_idx = hit; end
    end
    tP = pk.P{idx}(comp_idx);
    tS = pk.S{idx}(comp_idx);
    if isnan(tP), tP = Pave(idx); end
    if isnan(tS), tS = Save(idx); end
end

%% Local Helper: Original Interactive Manual Picking Workflow (Optional)
function run_interactive_picking(cfg, pp, fs, dt, nwin, nov)
    event_dir = fullfile(cfg.paths.seismic, pp.event_name);
    sta       = dir(fullfile(event_dir, sprintf('disp.%s*.SAC', pp.event_name)));
    assert(~isempty(sta), 'No SAC files found in %s for interactive picking.', event_dir);

    [~, sort_idx] = sort({sta.name});
    sta           = sta(sort_idx);

    n_traces = numel(sta);
    tmpP     = nan(n_traces, 2);
    tmpS     = nan(n_traces, 2);
    P_peak   = nan(n_traces, 1);
    S_peak   = nan(n_traces, 1);

    f_pick = figure('Color', 'w', 'Units', 'normalized', 'Position', [0.05, 0.05, 0.9, 0.85]);
    for i = 1:n_traces
        fileName  = sta(i).name;
        [~, data] = sacpc2mat(fullfile(sta(i).folder, fileName));
        t         = (0:(numel(data) - 1)) * dt;

        clf(f_pick);
        subplot(3, 1, 3);
        spectrogram(data, nwin, nov, [], fs, 'yaxis');
        xlim(pp.xlim_sec); xlabel(''); colorbar off; colormap('jet');
        set(gca, 'FontSize', 14);

        subplot(3, 1, 2);
        [wt, f_cwt] = cwt(data, fs);
        pcolor(t, log2(f_cwt), abs(wt)); shading interp;
        ylim([0, 8]); xlim(pp.xlim_sec); colorbar off; colormap('jet');
        set(gca, 'FontSize', 14);

        subplot(3, 1, 1);
        plot(t, data, 'k'); hold on;
        xline(pp.not_picking_line, 'r', 'LineWidth', 2.5);
        xlim(pp.xlim_sec);
        title(sprintf('[%d/%d] %s — Click P then S', i, n_traces, fileName), 'Interpreter', 'none');
        set(gca, 'FontSize', 14);

        tmpP(i, :) = ginput(1);
        tmpS(i, :) = ginput(1);

        p_idx = max(1, round((tmpP(i, 1) - 0.1) * fs)) : min(numel(data), round((tmpP(i, 1) + 0.3) * fs));
        s_idx = max(1, round((tmpS(i, 1) - 0.1) * fs)) : min(numel(data), round((tmpS(i, 1) + 1.0) * fs));
        P_peak(i) = max(abs(data(p_idx)));
        S_peak(i) = max(abs(data(s_idx)));
    end
    close(f_pick);

    num = floor(n_traces / 3);
    P = cell(1, num); S = cell(1, num);
    P_amp = cell(1, num); S_amp = cell(1, num);
    for i = 1:num
        for j = 1:3
            k = (i - 1) * 3 + j;
            if tmpP(k, 1) < pp.not_picking_line
                P{i}(j)     = tmpP(k, 1);
                P_amp{i}(j) = P_peak(k);
            else
                P{i}(j)     = NaN;
                P_amp{i}(j) = NaN;
            end
            if tmpS(k, 1) < pp.not_picking_line
                S{i}(j)     = tmpS(k, 1);
                S_amp{i}(j) = S_peak(k);
            else
                S{i}(j)     = NaN;
                S_amp{i}(j) = NaN;
            end
        end
    end

    station_list = num2str((101:(100 + num))');
    Pave = zeros(1, num); Save = zeros(1, num);
    Pstd = zeros(1, num); Sstd = zeros(1, num);
    Pamp = zeros(1, num); Samp = zeros(1, num);
    for i = 1:num
        Pave(i) = mean(P{i}, 'omitnan');
        Save(i) = mean(S{i}, 'omitnan');
        Pstd(i) = std(P{i},  'omitnan');
        Sstd(i) = std(S{i},  'omitnan');
        Pamp(i) = max(P_amp{i}, [], 'omitnan');
        Samp(i) = max(S_amp{i}, [], 'omitnan');
    end

    event_name = pp.event_name;
    save(pp.pick_mat_file, 'P', 'S', 'Pave', 'Save', 'Pstd', 'Sstd', ...
        'sta', 'station_list', 'event_name', 'Pamp', 'Samp');
    fprintf('Saved interactive picks -> %s\n', pp.pick_mat_file);
end