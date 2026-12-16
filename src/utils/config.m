function cfg = config()
% CONFIG Return centralized paths, station metadata, and analysis parameters
% for the ARROW (West Rift 4, Ross Ice Shelf) replication package.
%
% Note: All 12 deployed GPS stations are loaded for cumulative map views and
% array-mean displacement/opening stats. AR01 (station33B, index 7) is
% excluded from the array-mean vertical tidal height (tidal_height_idx) due
% to an unexplained noisy interval; the strain time-series groupings
% (rift_5, north_ice_6, south_ice_4) already exclude AR01.
%
% Usage:
%   cfg = config();

    %% 1. Portable Directory Paths (anchored to repository root)
    this_dir = fileparts(mfilename('fullpath'));   % .../src/utils
    root_dir = fileparts(fileparts(this_dir));     % repository root

    % Fallback if config.m is temporarily run from the repository root
    if ~exist(fullfile(root_dir, 'data'), 'dir') && exist(fullfile(this_dir, 'data'), 'dir')
        root_dir = this_dir;
    end

    cfg.paths.root     = root_dir;
    cfg.paths.gps      = fullfile(root_dir, 'data', 'gps');
    cfg.paths.seismic  = fullfile(root_dir, 'data', 'seismic');
    cfg.paths.external = fullfile(root_dir, 'data', 'external');
    cfg.paths.active_source = fullfile(root_dir, 'data', 'active_source');
    cfg.paths.derived  = fullfile(root_dir, 'results', 'derived');
    cfg.paths.figures  = fullfile(root_dir, 'results', 'figures');

    % Ensure output directories exist
    if ~exist(cfg.paths.derived, 'dir'), mkdir(cfg.paths.derived); end
    if ~exist(cfg.paths.figures, 'dir'), mkdir(cfg.paths.figures); end

    %% 2. GPS Station Metadata (all 12 deployed stations)
    % Note: station24B_30sec.mat and station23B_30sec.mat store internal
    % variables named station24G and station23G; var_names tracks this cleanly.
    cfg.stations.labels = { ...
        'AR06'; 'AR11'; 'AR09'; 'AR03'; 'AR15'; 'AR04'; ...
        'AR01'; 'AR14'; 'AR05'; 'AR13'; 'AR07'; 'AR16'};

    cfg.stations.files = { ...
        'station11B_30sec.mat'; 'station12B_30sec.mat'; ...
        'station21B_30sec.mat'; 'station22B_30sec.mat'; ...
        'station31B_30sec.mat'; 'station34B_30sec.mat'; ...
        'station33B_30sec.mat'; 'station24B_30sec.mat'; ...
        'station23B_30sec.mat'; 'station13B_30sec.mat'; ...
        'station14B_30sec.mat'; 'station32B_30sec.mat'};

    cfg.stations.var_names = { ...
        'station11B'; 'station12B'; 'station21B'; 'station22B'; ...
        'station31B'; 'station34B'; 'station33B'; 'station24G'; ...
        'station23G'; 'station13B'; 'station14B'; 'station32B'};

    cfg.stations.ar01_index       = 7; % Requires interpolation via AR01_downsampled_time.mat
    cfg.stations.tidal_height_idx = setdiff(1:numel(cfg.stations.files), cfg.stations.ar01_index);

    % WGS84 coordinates [latitude, longitude] (degrees)
    coords = [ ...
        -79.071780, -179.847530; ... %  1: AR06 (S, near-rift)
        -79.054080, -179.823940; ... %  2: AR11 (N, near-rift)
        -79.067310, -179.940960; ... %  3: AR09 (S, near-rift)
        -79.049920, -179.916210; ... %  4: AR03 (N, near-rift)
        -79.080020, -179.666150; ... %  5: AR15 (S, near-rift)
        -79.051910, -179.670490; ... %  6: AR04 (N, far-field)
        -79.087270, -179.719220; ... %  7: AR01 (S, far-field; excluded from tidal height avg)
        -79.043240, -179.862780; ... %  8: AR14 (N, far-field)
        -79.078000, -179.906660; ... %  9: AR05 (S, far-field)
        -79.081820, -179.810230; ... % 10: AR13 (S, far-field)
        -79.047190, -179.766270; ... % 11: AR07 (N, far-field)
        -79.063090, -179.641250];    % 12: AR16 (N, near-rift)

    cfg.stations.lat = coords(:, 1);
    cfg.stations.lon = coords(:, 2);

    %% 3. GPS Processing & Strain Parameters
    cfg.gps.raw_dt_sec      = 30;    % Native downsampled GPS period (s)
    cfg.gps.dt_sec          = 600;   % Primary analysis sampling period (10 min)
    cfg.gps.map_dt_sec      = 1800;  % Sampling period used in cumulative map script (30 min)
    cfg.gps.smooth_win      = 100;   % Moving-average span on 30 s series (samples)
    cfg.gps.start_trim      = 100;   % Initial 30 s samples removed to avoid startup edge effects
    cfg.gps.rift_orient_deg = 15;    % Rift-normal azimuth CW from Polar Stereographic +Y (deg)
    cfg.gps.sgolay_hours    = 4;     % Savitzky-Golay filter window (hours)
    cfg.gps.sgolay_degree   = 2;     % Savitzky-Golay polynomial degree
    cfg.gps.samples_per_day = round(86400 / cfg.gps.dt_sec); % 144 intervals/day at 10 min

    %% 4. Strain Mesh Definitions (1-based indices into the 12 stations)
    % 11 four-node quadrilaterals for spatial strain maps (Fig. 2B, 2C, 2D)
    cfg.meshes.quads = [ ...
        3,  4,  2,  1; ... % AR09, AR03, AR11, AR06 (west across-rift)
        1,  2, 12,  5; ... % AR06, AR11, AR16, AR15 (east across-rift)
        3,  4, 12,  5; ... % AR09, AR03, AR16, AR15 (full across-rift)
        9,  3,  1, 10; ... % AR05, AR09, AR06, AR13 (west south-ice)
       10,  1,  5,  7; ... % AR13, AR06, AR15, AR01 (east south-ice)
        9,  3,  5,  7; ... % AR05, AR09, AR15, AR01 (full south-ice)
        4,  8, 11,  2; ... % AR03, AR14, AR07, AR11 (west north-ice)
        2, 11,  6, 12; ... % AR11, AR07, AR04, AR16 (east north-ice)
        4,  8,  6, 12; ... % AR03, AR14, AR04, AR16 (full north-ice)
        3,  5, 10,  9; ... % AR09, AR15, AR13, AR05 (south-ice subset)
        4,  8, 11, 12];    % AR03, AR14, AR07, AR16 (north-ice subset)

    % Multi-station plane-fit groupings for strain time series (Fig. 2E, 2F)
    cfg.meshes.rift_5            = [3, 5, 12, 2, 4];    % AR09, AR15, AR16, AR11, AR03
    cfg.meshes.north_ice_6       = [12, 2, 4, 6, 11, 8]; % AR16, AR11, AR03, AR04, AR07, AR14
    cfg.meshes.south_ice_4       = [3, 5, 9, 10];       % AR09, AR15, AR05, AR13
    cfg.meshes.across_rift_pairs = [3, 4; 1, 2; 5, 12]; % AR09-AR03, AR06-AR11, AR15-AR16

    %% 5. Melange Isolation Geometry
    cfg.melange.dist_rift_m    = 2000;
    cfg.melange.dist_melange_m = 200;

    %% 6. Viscoelastic Stress Inversion Parameters (Marsh et al., 2025; Millstein et al., 2022)
    cfg.stress.E  = 9e9;            % Young's modulus of solid glacial ice (Pa)
    cfg.stress.nu = 0.3;             % Poisson's ratio of glacial ice

    % Main text model (n = 4)
    cfg.stress.n4.n        = 4;
    cfg.stress.n4.A        = 10e-32; % Glen's flow law prefactor (Pa^-4 s^-1)
    cfg.stress.n4.C2_grid  = linspace(1.25e5, 1.45e5, 150); % Background stress zeta_0 (Pa)
    cfg.stress.n4.C3_grid  = linspace(3.50e7, 6.00e7, 150); % Tidal weight zeta_t' (Pa s m^-1)
    cfg.stress.n4.omega    = 0;

    % Supplement sensitivity model (n = 3)
    cfg.stress.n3.n        = 3;
    cfg.stress.n3.A        = 5.3e-25; % Glen's flow law prefactor (Pa^-3 s^-1)
    cfg.stress.n3.C2_grid  = linspace(3.70e4, 4.30e4, 150);
    cfg.stress.n3.C3_grid  = linspace(3.50e7, 6.00e7, 150);
    cfg.stress.n3.omega    = 0;

    %% 7. Seismic Catalog Filtering & Phase-Analysis Study Window
    cfg.seismic.max_rms  = 0.4;      % Maximum location RMS residual (s)
    cfg.seismic.min_nphs = 8;        % Minimum phase picks

    cfg.study.start_date = datetime(2022, 12, 12, 0, 0, 0);
    cfg.study.end_date   = datetime(2023,  1, 12, 0, 0, 0);

    %% 8. Map Display Defaults (South Polar Stereographic, 180W orientation)
    cfg.map.wv1_file       = fullfile(cfg.paths.external, '20221206_WR4.tif');
    cfg.map.wv1_y_offset_m = 3.6e3;
    cfg.map.wv1_clim       = [1000, 13000];
    cfg.map.xlim_km        = [-8, 0];
    cfg.map.ylim_km        = [-1191, -1185];

    %% 9. Seismic Waveform, Spectrogram & Phase-Picking Parameters
    cfg.seismic.stations_file = fullfile(cfg.paths.seismic, 'stations.csv');
    cfg.seismic.fs            = 500;  % Sampling rate (Hz)
    cfg.seismic.nwin          = 128;  % STFT spectrogram window length (samples)
    cfg.seismic.overlap_frac  = 0.9;  % STFT window overlap fraction

    % Main Text Figure 3C-D (across-rift seismic attenuation event)
    cfg.seismic.fig3.event_name       = '2022.341.07.10.05.14';
    cfg.seismic.fig3.event_lat        = -79.0715229999999973;
    cfg.seismic.fig3.event_lon        = -179.7349419999999986;
    cfg.seismic.fig3.t_offset_sec     = 4;
    cfg.seismic.fig3.xlim_sec         = [0, 6];
    cfg.seismic.fig3.xtick_sec        = 0:1:6;
    cfg.seismic.fig3.ylim_km          = [-5, 5];
    cfg.seismic.fig3.trace_spacing_km = 0.3;
    cfg.seismic.fig3.rift_width_km    = 0.2;    % True 200 m rift width in y-axis km
    cfg.seismic.fig3.highlight_idx    = [15, 16]; % Stations 115 & 116
    cfg.seismic.fig3.spec_clim_db     = [-15, 65]; % Set [] for automatic shared scaling

    % Supplement Section IV.3 (example manual phase pick event)
    cfg.seismic.phase_pick.event_name       = '2022.348.01.29.05.81';
    cfg.seismic.phase_pick.example_station  = {'105', '116'};
    cfg.seismic.phase_pick.example_channel  = 'DPZ';
    cfg.seismic.phase_pick.xlim_sec         = [4, 14];
    cfg.seismic.phase_pick.not_picking_line = 12;
    cfg.seismic.phase_pick.pick_mat_file    = fullfile(cfg.paths.seismic, ...
        sprintf('disp.%s.mat', cfg.seismic.phase_pick.event_name));

    %% 10. Active-Source Reflection Profile (Supplement Fig. S10, Site 02A)
    % Requires the third-party CREWES MATLAB toolbox (seg2load, cmpstack, nmor, kirk_mig):
    % https://www.crewes.org/ResearchLinks/FreeSoftware/
    site02A_dir = fullfile(cfg.paths.active_source, 'site02A');
    cfg.active_source.site02A.dir       = site02A_dir;
    cfg.active_source.site02A.seg2_dir  = fullfile(site02A_dir, 'seg2');
    cfg.active_source.site02A.info_file = fullfile(site02A_dir, 'sources_Site02A.txt');
    cfg.active_source.site02A.recs_file = fullfile(site02A_dir, 'stations_Site02A.txt');
end