function gps = load_gps_array(cfg, varargin)
% LOAD_GPS_ARRAY Load, align, smooth, and downsample the 12 ARROW GPS stations.
% Computes array-mean vertical tidal height using cfg.stations.tidal_height_idx
% (11 stations, excluding AR01 due to a noisy interval in its record).
%
% Usage:
%   gps = load_gps_array(cfg)
%   gps = load_gps_array(cfg, 'dt', 1800)
%   gps = load_gps_array(cfg, 'detrend_stations', true)
%
% Name-Value Options:
%   'dt'               - Target sampling interval in seconds (default: cfg.gps.dt_sec = 600)
%   'smooth_win'       - Moving-average window in 30 s samples (default: cfg.gps.smooth_win = 100)
%   'start_trim'       - Initial 30 s samples to discard (default: cfg.gps.start_trim = 100)
%   'detrend_stations' - Linearly detrend each station's 30 s record before
%                        smoothing/downsampling (default: false; used for tidal-phase maps)
%
% Output struct 'gps':
%   .time_30s        - [N_raw x 1] datetime vector at 30 s (trimmed)
%   .raw             - [N_raw x 3 x 12] trimmed 30 s positions [UD, N_y, E] (m)
%   .time            - [N_dt  x 1] datetime vector at target dt
%   .pos             - [N_dt  x 3 x 12] smoothed & downsampled positions [UD, N_y, E] (m)
%   .mean_height_30s - [N_raw x 1] zero-mean array-averaged vertical elevation at 30 s (m)
%   .mean_height     - [N_dt  x 1] zero-mean array-averaged vertical elevation at dt (m)
%   .x, .y           - [12 x 1] South Polar Stereographic coordinates (m)
%   .lat, .lon       - [12 x 1] WGS84 coordinates (deg)
%   .labels          - [12 x 1] cell array of station names
%   .dt_sec          - Sampling interval of gps.pos and gps.time (s)
    %% Parse optional arguments
    p = inputParser;
    addParameter(p, 'dt',               cfg.gps.dt_sec,     @(x) isnumeric(x) && isscalar(x) && x > 0);
    addParameter(p, 'smooth_win',       cfg.gps.smooth_win, @(x) isnumeric(x) && isscalar(x) && x >= 1);
    addParameter(p, 'start_trim',       cfg.gps.start_trim, @(x) isnumeric(x) && isscalar(x) && x >= 0);
    addParameter(p, 'detrend_stations', false,              @islogical);
    parse(p, varargin{:});

    dt_sec           = p.Results.dt;
    smooth_win       = p.Results.smooth_win;
    start_trim       = p.Results.start_trim;
    detrend_stations = p.Results.detrend_stations;

    dT = dt_sec / cfg.gps.raw_dt_sec;
    assert(abs(dT - round(dT)) < 1e-9, ...
        'Target dt (%g s) must be an integer multiple of raw_dt_sec (%g s).', ...
        dt_sec, cfg.gps.raw_dt_sec);
    dT = round(dT);

    %% 1. Load Common 30-Second Clock and AR01 Clock
    t_struct = load(fullfile(cfg.paths.gps, 'time_downsampled_30sec.mat'));
    time_full = t_struct.time(:);

    ar01_t_struct = load(fullfile(cfg.paths.gps, 'AR01_downsampled_time.mat'));
    time_ar01 = ar01_t_struct.downsampled_AR01_t(:);

    n_sta  = numel(cfg.stations.files);
    n_full = numel(time_full);
    raw_full = nan(n_full, 3, n_sta);

    %% 2. Load All 12 Stations
    for s = 1:n_sta
        fpath = fullfile(cfg.paths.gps, cfg.stations.files{s});
        assert(exist(fpath, 'file') == 2, 'Missing GPS file: %s', fpath);
        S = load(fpath);

        vname = cfg.stations.var_names{s};
        if isfield(S, vname)
            arr = S.(vname);
        else
            fnames = fieldnames(S);
            arr = S.(fnames{1});
        end

        % Interpolate AR01 (station33B) onto the common 30 s time grid
        if s == cfg.stations.ar01_index
            interp_arr = nan(n_full, 3);
            for col = 1:3
                interp_arr(:, col) = interp1(time_ar01, arr(:, col), time_full, 'linear');
            end
            if any(isnan(interp_arr(end, :)))
                interp_arr(end, :) = interp_arr(end - 1, :);
            end
            arr = interp_arr;
        end

        raw_full(:, :, s) = arr(1:n_full, 1:3);
    end

    %% 3. Trim Startup Samples
    keep_idx = (start_trim + 1):n_full;
    time_30s = time_full(keep_idx);
    raw_30s  = raw_full(keep_idx, :, :);

    %% 4. Compute Array-Mean Vertical Tidal Height (11 Stations, Excluding AR01)
    th_idx          = cfg.stations.tidal_height_idx;
    z_clean_30s     = squeeze(raw_30s(:, 1, th_idx));         % [N_raw x 11]
    z_mean_30s      = mean(z_clean_30s, 2, 'omitnan');
    mean_height_30s = z_mean_30s - mean(z_mean_30s, 'omitnan');

    %% 5. Optional Detrend, Smooth, and Downsample to Target dt
    work_30s = raw_30s;
    if detrend_stations
        for s = 1:n_sta
            for col = 1:3
                work_30s(:, col, s) = detrend(work_30s(:, col, s));
            end
        end
    end

    use_cft_smooth = (exist('smooth', 'file') == 2);
    if smooth_win > 1
        for s = 1:n_sta
            for col = 1:3
                if use_cft_smooth
                    work_30s(:, col, s) = smooth(work_30s(:, col, s), smooth_win);
                else
                    span_odd = smooth_win - (mod(smooth_win, 2) == 0);
                    work_30s(:, col, s) = movmean(work_30s(:, col, s), span_odd);
                end
            end
        end
    end

    ds_idx      = 1:dT:size(work_30s, 1);
    time_dt     = time_30s(ds_idx);
    pos_dt      = work_30s(ds_idx, :, :);
    mean_height = mean_height_30s(ds_idx);

    %% 6. Project Station Coordinates to South Polar Stereographic (m)
    assert(exist('polarstereo_fwd', 'file') == 2, ...
        'polarstereo_fwd.m not found on MATLAB path. Add Antarctic Mapping Tools / polarstereo_fwd.');
    [x_ps, y_ps] = polarstereo_fwd(cfg.stations.lat, cfg.stations.lon);

    %% 7. Assemble Output Struct
    gps.time_30s        = time_30s;
    gps.raw             = raw_30s;
    gps.time            = time_dt;
    gps.pos             = pos_dt;
    gps.mean_height_30s = mean_height_30s;
    gps.mean_height     = mean_height;
    gps.x               = x_ps(:);
    gps.y               = y_ps(:);
    gps.lat             = cfg.stations.lat(:);
    gps.lon             = cfg.stations.lon(:);
    gps.labels          = cfg.stations.labels;
    gps.dt_sec          = dt_sec;
end