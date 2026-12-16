%% plot_tidal_phase_and_hysteresis.m
% Compute tidal-phase-binned averages of tidal height, intact-ice strain,
% melange strain, viscoelastic tidal stress, and rift icequake counts,
% estimate the effective melange Young's modulus (0-50 deg), and export
% both vector (.svg) and raster (.png) figures:
%   - Main Text Figure 4A & 4B (n = 4)
%   - Supplement Section V sensitivity Figure 4A & 4B (n = 3)
%
% Requires:
%   - results/derived/gps_strain_timeseries.mat (from compute_gps_strain.m)
%   - results/derived/melange_strain.mat        (from compute_melange_strain.m)
%   - results/derived/stress_inversion_n4.mat   (from invert_viscoelastic_stress.m)
%   - results/derived/stress_inversion_n3.mat   (from invert_viscoelastic_stress.m)
%   - data/seismic/rift_catalog.csv
%

clear; %close all;

script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'utils'));

cfg = config();

% Export both Main Text (n = 4) and Supplement Sec. V sensitivity (n = 3)
for model_n = [4, 3]
    run_tidal_phase_and_hysteresis(cfg, model_n);
    close all;
end

%% ========================================================================
%  Local Function: Run Full Phase-Binned Analysis & Export Figures for One n
%  ========================================================================
function run_tidal_phase_and_hysteresis(cfg, model_n)
    tag = sprintf('n%d', model_n);
    if model_n == 4
        fig_prefix = 'Fig4';
    else
        fig_prefix = 'Supp_Fig4';
    end

    %% 1. Load Canonical Strain, Stress, Tidal Height, and Rift Catalog
    gps_file    = fullfile(cfg.paths.derived, 'gps_strain_timeseries.mat');
    mel_file    = fullfile(cfg.paths.derived, 'melange_strain.mat');
    stress_file = fullfile(cfg.paths.derived, sprintf('stress_inversion_%s.mat', tag));
    cat_file    = fullfile(cfg.paths.seismic, 'rift_catalog.csv');

    assert(exist(gps_file,    'file') == 2, 'Missing %s. Run compute_gps_strain.m first.', gps_file);
    assert(exist(mel_file,    'file') == 2, 'Missing %s. Run compute_melange_strain.m first.', mel_file);
    assert(exist(stress_file, 'file') == 2, 'Missing %s. Run invert_viscoelastic_stress.m first.', stress_file);
    assert(exist(cat_file,    'file') == 2, 'Missing seismic catalog: %s', cat_file);

    G = load(gps_file);
    M = load(mel_file);
    S = load(stress_file);

    strain_time = M.strain_time(:);
    dt_sec      = M.dt_sec;

    % Detrended 10-min intact-ice and melange rift-normal strain
    ice_strain_all = M.ice_normal_detr(:);
    mel_strain_all = M.melange_normal_detr(:);

    % Array-mean vertical tidal height (11 stations, AR01 excluded)
    if isfield(G, 'mean_height') && numel(G.strain_time) == numel(strain_time) && ...
            all(G.strain_time(:) == strain_time)
        tides_all = G.mean_height(:);
    elseif isfield(G, 'mean_height')
        tides_all = interp1(G.strain_time(:), G.mean_height(:), strain_time, 'linear');
    else
        gps       = load_gps_array(cfg, 'dt', dt_sec);
        tides_all = interp1(gps.time, gps.mean_height, strain_time, 'linear');
    end
    tides_all = tides_all - mean(tides_all, 'omitnan');

    % Align strain/tide grid with derived tidal stress timestamps
    [common_time, idx_str, idx_sig] = intersect(strain_time, S.stress_time(:), 'stable');
    assert(~isempty(common_time), 'No overlapping timestamps between strain_time and stress_time (%s).', tag);

    tides_aligned  = tides_all(idx_str);
    ice_aligned    = ice_strain_all(idx_str);
    mel_aligned    = mel_strain_all(idx_str);
    stress_aligned = S.sigma_tidal(idx_sig);
    stress_aligned = stress_aligned(:);

    % Quality-filtered rift icequake catalog
    iq = readtable(cat_file, 'VariableNamingRule', 'modify');
    iq = sortrows(iq, 'date_time', 'ascend');
    iq(iq.RMS  > cfg.seismic.max_rms,  :) = [];
    iq(iq.Nphs < cfg.seismic.min_nphs, :) = [];

    %% 2. Crop to Study Window & Identify Complete Diurnal Tidal Cycles
    t_start = cfg.study.start_date;
    t_end   = cfg.study.end_date;

    in_win    = (common_time >= t_start) & (common_time <= t_end);
    time_win  = common_time(in_win);
    tides_win = tides_aligned(in_win);
    ice_win   = ice_aligned(in_win);
    mel_win   = mel_aligned(in_win);
    sig_win   = stress_aligned(in_win);

    iq_win = iq(iq.date_time >= t_start & iq.date_time <= t_end, :);

    % High-tide peaks spaced at least 18 hours apart
    min_pk_dist = round((18 * 3600) / dt_sec);
    [~, pk_locs] = findpeaks(tides_win, ...
        'MinPeakProminence', 0.2, ...
        'MinPeakDistance',   min_pk_dist);

    peak_times = time_win(pk_locs);
    n_cycles   = numel(peak_times) - 1;
    assert(n_cycles >= 1, 'Insufficient high-tide peaks detected inside study window.');

    %% 3. Bin Each Complete Tidal Cycle into 8-Degree Phase Bins (0-360 deg)
    binwidth  = 8;
    bin_edges = 0:binwidth:360;
    num_bins  = numel(bin_edges) - 1;
    phasetime = (bin_edges(1:end-1) + bin_edges(2:end)) / 2;

    pa_griddy     = nan(n_cycles, num_bins);   % Tidal height (m)
    pb_griddy_ice = nan(n_cycles, num_bins);   % Intact ice-shelf detrended strain
    pb_griddy_m   = nan(n_cycles, num_bins);   % Melange detrended strain
    pd_griddy     = nan(n_cycles, num_bins);   % Tidal stress (Pa)
    pc_griddy     = zeros(n_cycles, num_bins); % Rift icequake count per bin

    for m = 1:n_cycles
        t0 = peak_times(m);
        t1 = peak_times(m + 1);
        cycle_dur_sec = seconds(t1 - t0);

        in_cyc = (time_win >= t0) & (time_win < t1);
        if ~any(in_cyc), continue; end

        phase_deg  = (seconds(time_win(in_cyc) - t0) / cycle_dur_sec) * 360;
        tides_cyc  = tides_win(in_cyc);
        ice_cyc    = ice_win(in_cyc);
        mel_cyc    = mel_win(in_cyc);
        sig_cyc    = sig_win(in_cyc);

        ev_mask = (iq_win.date_time >= t0) & (iq_win.date_time < t1);
        ev_deg  = (seconds(iq_win.date_time(ev_mask) - t0) / cycle_dur_sec) * 360;

        for b = 1:num_bins
            b_lo = bin_edges(b);
            b_hi = bin_edges(b + 1);

            in_bin = (phase_deg >= b_lo) & (phase_deg < b_hi);
            if any(in_bin)
                pa_griddy(m, b)     = mean(tides_cyc(in_bin), 'omitnan');
                pb_griddy_ice(m, b) = mean(ice_cyc(in_bin),   'omitnan');
                pb_griddy_m(m, b)   = mean(mel_cyc(in_bin),   'omitnan');
                pd_griddy(m, b)     = mean(sig_cyc(in_bin),   'omitnan');
            end
            pc_griddy(m, b) = sum((ev_deg >= b_lo) & (ev_deg < b_hi));
        end
    end

    % Cross-cycle phase averages (omitnan guards against empty 10-min bins)
    averagetide       = mean(pa_griddy,     1, 'omitnan');
    averagestrain_ice = mean(pb_griddy_ice, 1, 'omitnan');
    averagestrain_m   = mean(pb_griddy_m,   1, 'omitnan');
    averagestress     = mean(pd_griddy,     1, 'omitnan');
    averageevents     = mean(pc_griddy,     1, 'omitnan');

    %% 4. Effective Melange Young's Modulus (Unwrapped 0-50 deg Regression)
    desired_range = (phasetime >= 0) & (phasetime <= 50);
    elastic_m     = averagestrain_m(desired_range);
    elastic_s     = averagestress(desired_range);

    p_elastic = polyfit(elastic_m, elastic_s, 1);
    fit_s     = polyval(p_elastic, elastic_m);
    E_mel_Pa  = p_elastic(1);
    ss_res    = sum((elastic_s - fit_s).^2);
    ss_tot    = sum((elastic_s - mean(elastic_s)).^2);
    E_mel_R2  = 1 - ss_res / ss_tot;

    [peak_ev, peak_idx] = max(averageevents);
    peak_phase_deg      = phasetime(peak_idx);

    fprintf('\n=== plot_tidal_phase_and_hysteresis Summary (%s, %d full tidal cycles) ===\n', ...
        upper(tag), n_cycles);
    fprintf('Rift icequakes in study window : %d events\n', height(iq_win));
    fprintf('Peak phase-averaged icequakes  : %.2f events per %d-deg bin (at %g deg)\n', ...
        peak_ev, binwidth, peak_phase_deg);
    fprintf('Effective melange E (0-50 deg) : %.2f MPa (%.4f GPa), R^2 = %.4f\n', ...
        E_mel_Pa / 1e6, E_mel_Pa / 1e9, E_mel_R2);

    % Save canonical phase-binned dataset
    out_mat = fullfile(cfg.paths.derived, sprintf('tidal_phase_binned_%s.mat', tag));
    save(out_mat, ...
        'model_n', 'tag', 'n_cycles', 'binwidth', 'phasetime', ...
        'pa_griddy', 'pb_griddy_ice', 'pb_griddy_m', 'pd_griddy', 'pc_griddy', ...
        'averagetide', 'averagestrain_ice', 'averagestrain_m', 'averagestress', 'averageevents', ...
        'E_mel_Pa', 'E_mel_R2', 'p_elastic', 'peak_ev', 'peak_phase_deg');
    fprintf('Saved phase-binned dataset -> %s\n', out_mat);

 %% 5. Panel A: 2D Tidal-Phase Averages (with 0/360 Periodic Continuity)
    tide_sm   = periodic_movmean(averagetide,       3);
    ice_sm    = periodic_movmean(averagestrain_ice, 3);
    mel_sm    = periodic_movmean(averagestrain_m,   3);
    stress_sm = periodic_movmean(averagestress,     3) / 1e3; % kPa
    events_sm = periodic_movmean(averageevents,     3);

    plot_phase = [0, phasetime, 360];
    wrap_edge  = @(v) [0.5 * (v(end) + v(1)), v, 0.5 * (v(end) + v(1))];
    p_tide     = wrap_edge(tide_sm);
    p_ice      = wrap_edge(ice_sm);
    p_mel      = wrap_edge(mel_sm);
    p_stress   = wrap_edge(stress_sm);
    p_events   = wrap_edge(events_sm);

    col_tide   = [0.2000, 0.5000, 0.9000];
    col_mel    = [0.8500, 0.3250, 0.0980];
    col_events = [0.0000, 0.4470, 0.7410];
    col_ice    = [0.4500, 0.4500, 0.4500];

    % Shared vertical layout constants so Panel A and Panel B y-axes match 1:1
    fig_h_px   = 540;          % Identical window height (px) for both panels
    ax_bottom  = 0.14;         % Identical normalized bottom margin
    ax_height  = 0.74;         % Identical normalized plot-box height
    stress_lim = [-2.5, 2.5];  % Shared stress y-limits (kPa)

    f_phase = figure('Color', 'w', 'Position', [100, 100, 920, fig_h_px], ...
        'Name', sprintf('%sA - Tidal Phase Averages (%s)', fig_prefix, upper(tag)));

    target_bottom = ax_bottom;
    target_height = ax_height;
    panel_a_y_px  = NaN;

    if exist('addaxis', 'file') == 2
        ax_p = axes('Parent', f_phase, ...
            'Position', [0.13, ax_bottom, 0.775, ax_height], ...
            'PositionConstraint', 'innerposition');
        axes(ax_p); % Ensure ax_p is active before calling addaxis

        plot(ax_p, plot_phase, p_tide, 'LineWidth', 3.5, 'Color', [col_tide, 0.5]);
        ylabel(ax_p, 'Mean Tidal Height (m)');
        ylim(ax_p, [-1.0, 1.0]);
        xlim(ax_p, [0, 360]);
        xticks(ax_p, 0:60:360);
        xlabel(ax_p, 'Tidal Phase (Degrees)');
        hold(ax_p, 'on');

        addaxis(plot_phase, p_mel,    [-1.5e-5, 1.5e-5], 'Color', col_mel,    'LineWidth', 2.2);
        addaxislabel(2, 'Mean Detrended Melange Strain');

        addaxis(plot_phase, p_events, [0, 5],            'Color', col_events, 'LineWidth', 3.5);
        addaxislabel(3, 'Mean Events');

        addaxis(plot_phase, p_stress, stress_lim, '-',   'Color', 'k',        'LineWidth', 2.2);
        addaxislabel(4, 'Mean Stress (kPa)');

        ax_p.FontName  = 'Helvetica';
        ax_p.FontSize  = 16;
        ax_p.LineWidth = 1.4;
        box(ax_p, 'off');

        hax = getaddaxisdata(ax_p, 'axisdata');
        hax = [hax{:}];
        for k = 1:size(hax, 2)
            hax(1, k).FontName = 'Helvetica';
            hax(1, k).FontSize = 16;
            if isprop(hax(1, k), 'Toolbar') && ~isempty(hax(1, k).Toolbar)
                hax(1, k).Toolbar.Visible = 'off';
            end
        end
        if isprop(ax_p, 'Toolbar') && ~isempty(ax_p.Toolbar)
            ax_p.Toolbar.Visible = 'off';
        end

        % Capture Panel A's exact finalized vertical box for Panel B to match
        drawnow;
        target_bottom = ax_p.Position(2);
        target_height = ax_p.Position(4);
        panel_a_y_px  = f_phase.Position(4) * target_height;
    else
        % Portable native-MATLAB fallback if File Exchange 'addaxis' is absent
        tl = tiledlayout(f_phase, 4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        if model_n == 4
            title(tl, sprintf('Tidal-Phase Averages (%d Cycles)', n_cycles), ...
                'FontSize', 14, 'FontWeight', 'bold');
        else
            title(tl, sprintf('Tidal-Phase Averages (n = %d, %d Cycles)', model_n, n_cycles), ...
                'FontSize', 14, 'FontWeight', 'bold');
        end

        nexttile;
        plot(plot_phase, p_tide, 'LineWidth', 2.5, 'Color', col_tide);
        xlim([0, 360]); xticks(0:60:360); ylim([-1.0, 1.0]);
        ylabel('Tide (m)'); grid on; set(gca, 'FontSize', 12);

        nexttile;
        plot(plot_phase, p_mel * 1e6, 'LineWidth', 2.0, 'Color', col_mel); hold on;
        plot(plot_phase, p_ice * 1e6, '--', 'LineWidth', 1.4, 'Color', col_ice);
        xlim([0, 360]); xticks(0:60:360); ylim([-15, 15]);
        ylabel('Strain (\mu\epsilon)'); legend('Melange', 'Intact Ice', 'Location', 'northeast');
        grid on; set(gca, 'FontSize', 12);

        nexttile;
        plot(plot_phase, p_stress, 'LineWidth', 2.0, 'Color', 'k');
        xlim([0, 360]); xticks(0:60:360); ylim(stress_lim);
        ylabel('Stress (kPa)'); grid on; set(gca, 'FontSize', 12);

        nexttile;
        plot(plot_phase, p_events, 'LineWidth', 3.0, 'Color', col_events);
        xlim([0, 360]); xticks(0:60:360); ylim([0, 5]);
        ylabel('Mean Events'); xlabel('Tidal Phase (Degrees)');
        grid on; set(gca, 'FontSize', 12);
    end

    save_figure(f_phase, cfg.paths.figures, sprintf('%sA_tidal_phase_averages_%s', fig_prefix, tag));

    %% 6. Panel B: Scale-Corrected 3D Stress-Strain-Seismicity Hysteresis Tube
    X = pb_griddy_m;
    Y = pd_griddy;
    Z = pc_griddy;

    mx = mean(X, 1, 'omitnan');
    my = mean(Y, 1, 'omitnan');
    mz = mean(Z, 1, 'omitnan');
    sx = std(X, 0, 1, 'omitnan');
    sy = std(Y, 0, 1, 'omitnan');
    sz = std(Z, 0, 1, 'omitnan');

    % Normalize to [0, 1] for scale-independent tube cross-section geometry
    minVal   = [min(X(:), [], 'omitnan'), min(Y(:), [], 'omitnan'), min(Z(:), [], 'omitnan')];
    maxVal   = [max(X(:), [], 'omitnan'), max(Y(:), [], 'omitnan'), max(Z(:), [], 'omitnan')];
    rangeVal = max(maxVal - minVal, eps);

    mx_n    = (mx - minVal(1)) / rangeVal(1);
    my_n    = (my - minVal(2)) / rangeVal(2);
    mz_n    = (mz - minVal(3)) / rangeVal(3);
    rel_rad = sqrt((sx / rangeVal(1)).^2 + (sy / rangeVal(2)).^2 + (sz / rangeVal(3)).^2) / 3;

    % Enforce periodic loop closure and smooth with triple-wrapped Gaussian padding
    n_pts    = numel(mx_n);
    mx_loop  = [mx_n,    mx_n(1)];
    my_loop  = [my_n,    my_n(1)];
    mz_loop  = [mz_n,    mz_n(1)];
    rad_loop = [rel_rad, rel_rad(1)];

    t_loop = 1:(n_pts + 1);
    resamp = 300;
    t_f    = linspace(1, n_pts + 1, resamp);

    mx_f      = interp1(t_loop, mx_loop,  t_f, 'spline');
    my_f      = interp1(t_loop, my_loop,  t_f, 'spline');
    mz_f      = interp1(t_loop, mz_loop,  t_f, 'spline');
    raw_rad_f = interp1(t_loop, rad_loop, t_f, 'spline');

    mx_f  = periodic_gaussian(mx_f,      30);
    my_f  = periodic_gaussian(my_f,      30);
    mz_f  = periodic_gaussian(mz_f,      30);
    rad_f = periodic_gaussian(raw_rad_f, 30);

    % Construct closed 3D tube surface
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

    % Closed phase-averaged mean trajectory
    mean_strain_closed = [averagestrain_m, averagestrain_m(1)];
    mean_stress_closed = [averagestress,   averagestress(1)] / 1e3; % kPa
    mean_events_closed = [averageevents,   averageevents(1)];

    f_hyst = figure('Color', 'w', 'Position', [150, 100, 760, fig_h_px], ...
        'Name', sprintf('%sB - Stress-Strain-Seismicity Hysteresis (%s)', fig_prefix, upper(tag)));
    ax_h = axes('Parent', f_hyst, ...
        'Position', [0.13, target_bottom, 0.68, target_height], ...
        'PositionConstraint', 'innerposition');

    surf(ax_h, TX, TY / 1e3, TZ, 'FaceAlpha', 1, 'EdgeColor', 'none');
    hold(ax_h, 'on');
    plot3(ax_h, mean_strain_closed, mean_stress_closed, mean_events_closed + 3, ...
        'LineWidth', 2.8, 'Color', 'k');

    xlim(ax_h, [-1.5e-5, 1.5e-5]);
    ylim(ax_h, stress_lim);
    xlabel(ax_h, 'Mean Detrended Melange Strain');
    ylabel(ax_h, 'Tidal Stress (kPa)');
    zlabel(ax_h, 'Events');
    if model_n == 4
        title(ax_h, 'Stress-Strain-Seismicity Relationship');
    else
        title(ax_h, sprintf('Stress-Strain-Seismicity Relationship (n = %d)', model_n));
    end
    shading(ax_h, 'interp');

    if exist('crameri', 'file') == 2
        colormap(ax_h, crameri('-Devon'));
    else
        colormap(ax_h, parula);
    end

    cb = colorbar(ax_h);
    cb.Label.String = sprintf('Events per %d^{\\circ} Tidal Phase', binwidth);
    ax_h.FontName   = 'Helvetica';
    ax_h.FontSize   = 16;
    ax_h.LineWidth  = 1.4;
    box(ax_h, 'off');
    grid(ax_h, 'off');
    view(ax_h, 2);

    % Re-lock vertical plot box after colorbar and view(2)
    ax_h.DataAspectRatioMode    = 'auto';
    ax_h.PlotBoxAspectRatioMode = 'auto';
    drawnow;
    ax_h.Position(2) = target_bottom;
    ax_h.Position(4) = target_height;

    if isprop(ax_h, 'Toolbar') && ~isempty(ax_h.Toolbar)
        ax_h.Toolbar.Visible = 'off';
    end

    if ~isnan(panel_a_y_px)
        drawnow;
        fprintf('Y-axis height check (%s) -> Panel A: %.1f px | Panel B: %.1f px\n', ...
            upper(tag), panel_a_y_px, f_hyst.Position(4) * ax_h.Position(4));
    end

    save_figure(f_hyst, cfg.paths.figures, sprintf('%sB_hysteresis_cloud_%s', fig_prefix, tag));
end

%% ========================================================================
%  Periodic Smoothing Helpers (Preserve 0/360-deg Continuity Without Toolboxes)
%  ========================================================================
function y_sm = periodic_movmean(y, win)
    n    = numel(y);
    ypad = [y(:)', y(:)', y(:)'];
    ys   = movmean(ypad, win, 'omitnan');
    y_sm = ys(n + 1 : 2 * n);
end

function y_sm = periodic_gaussian(y, win)
    n    = numel(y);
    ypad = [y(:)', y(:)', y(:)'];
    ys   = smoothdata(ypad, 'gaussian', win);
    y_sm = ys(n + 1 : 2 * n);
end