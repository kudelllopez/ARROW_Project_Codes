%% run_all.m
% Master replication script for the ARROW (West Rift 4, Ross Ice Shelf) study.
% Runs all geodetic, rheological, passive-seismic, and active-source analyses
% in sequence and exports derived .mat datasets to results/derived/ and
% publication figures (.png + .svg) to results/figures/.
%
% Usage:
%   From the repository root in MATLAB, run:
%       run_all

root_dir = fileparts(mfilename('fullpath'));
if isempty(root_dir), root_dir = pwd; end
addpath(fullfile(root_dir, 'src', 'utils'));
cfg = config();

% Suppress benign table header modification warnings from readtable
warn_state = warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
cleanup_warn = onCleanup(@() warning(warn_state));

scripts = { ...
    'src/compute_gps_strain.m', ...
    'src/plot_cumulative_maps.m', ...
    'src/compute_melange_strain.m', ...
    'src/invert_viscoelastic_stress.m', ...
    'src/plot_tidal_phase_and_hysteresis.m', ...
    'src/plot_tidal_strain_seismicity_maps.m', ...
    'src/plot_seismicity_strain_timeline.m', ...
    'src/plot_supplement_checks.m', ...
    'src/plot_fig3_waveforms_spectrograms.m', ...
    'src/plot_supp_phase_picking.m', ...
    'src/plot_supp_reflection_site02A.m'};

fprintf('==========================================================\n');
fprintf('  ARROW Rift Replication Pipeline (%d Scripts)\n', numel(scripts));
fprintf('==========================================================\n');

t_total = tic;
for k = 1:numel(scripts)
    script_path = fullfile(root_dir, scripts{k});
    assert(exist(script_path, 'file') == 2, 'Script not found: %s', script_path);

    % Optional dependency guard for Step 11 (requires CREWES toolbox + SEG-2 files)
    if strcmp(scripts{k}, 'src/plot_supp_reflection_site02A.m')
        has_crewes = (exist('seg2load', 'file') > 0) && ...
                     (exist('nmor', 'file') > 0) && ...
                     (exist('kirk_mig', 'file') > 0);
        has_data   = (exist(cfg.active_source.site02A.info_file, 'file') == 2) && ...
                     (exist(cfg.active_source.site02A.recs_file, 'file') == 2);
        if ~has_crewes || ~has_data
            fprintf('\n[%d/%d] Skipping %s (requires CREWES toolbox and data/active_source/site02A/).\n', ...
                k, numel(scripts), scripts{k});
            continue;
        end
    end

    fprintf('\n[%d/%d] Running %s ...\n', k, numel(scripts), scripts{k});
    t_step = tic;
    run_isolated(script_path);
    fprintf('[%d/%d] Completed %s in %.1f s.\n', k, numel(scripts), scripts{k}, toc(t_step));
    close all;
end

fprintf('\n==========================================================\n');
fprintf('  Pipeline finished cleanly in %.1f s.\n', toc(t_total));
fprintf('  Derived datasets -> %s\n', fullfile(root_dir, 'results', 'derived'));
fprintf('  Exported figures -> %s\n', fullfile(root_dir, 'results', 'figures'));
fprintf('==========================================================\n');

function run_isolated(script_path)
    % Execute each script inside a function workspace so internal 'clear'
    % calls do not erase the master loop variables.
    run(script_path);
end