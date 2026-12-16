================================================================================
ARROW RIFT GEODETIC, SEISMIC & ACTIVE-SOURCE REPLICATION PACKAGE
================================================================================

Associated Manuscript:
  In-Situ Measurements of Ice Shelf and Melange Deformation Reveal Mechanical
  Properties of an Ice Rift in the Ross Ice Shelf

Authors:
  Kathrine Udell-Lopez, Mong-Han Huang, Nicholas Schmerr, Terry Hurford,
  Kat Dapre, Zoe Schlossnagle, Emily Harkleroad, Simon Eisl
  Corresponding author: kudell@umd.edu

Overview:
  This repository contains the MATLAB replication package for the GPS
  displacement, rift and melange strain, viscoelastic tidal stress inversion,
  tidal-phase seismicity hysteresis, passive-seismic waveform/phase-picking,
  and active-source seismic reflection analyses at West Rift 4 (WR4), Ross Ice
  Shelf, Antarctica (December 2022 - January 2023).


================================================================================
1. QUICK START
================================================================================

1. Place all required input files into data/gps/, data/seismic/,
   data/external/, and (for Fig. S10) data/active_source/site02A/ (see
   Section 2: Directory Structure).
2. Add third-party MATLAB utilities (polarstereo_fwd.m; optionally crameri.m,
   addaxis, and the CREWES toolbox for Step 11) to your MATLAB path.
3. Open MATLAB in the repository root directory and run:

       run_all

All intermediate derived datasets are written automatically to results/derived/,
and all publication figures are exported to results/figures/ via
src/utils/save_figure.m in both 300-DPI PNG and Illustrator-ready vector SVG
formats (plus vector PDF for Fig. 3D).

Note on Step 11 (Active-Source Reflection, Fig. S10):
  run_all.m automatically checks for the third-party CREWES MATLAB toolbox and
  data/active_source/site02A/. If either is absent, Step 11 is skipped with a
  status message while Steps 1-10 complete normally.

If running scripts individually rather than via run_all.m, run
src/compute_gps_strain.m first (and run src/compute_melange_strain.m and
src/invert_viscoelastic_stress.m before src/plot_tidal_phase_and_hysteresis.m).


================================================================================
2. DIRECTORY STRUCTURE
================================================================================

ARROW_Code_Package/
|-- README.txt
|-- run_all.m                                 # Master end-to-end 11-script pipeline
|-- data/
|   |-- gps/
|   |   |-- station*_30sec.mat                # 12 CSRS-PPP 30 s GPS position records
|   |   |-- time_downsampled_30sec.mat        # Common 30 s datetime vector
|   |   `-- AR01_downsampled_time.mat         # AR01 (station33B) datetime vector
|   |-- seismic/
|   |   |-- rift_catalog.csv                  # Spatially filtered rift catalog (n = 3,528)
|   |   |-- flank_catalog.csv                 # Solid-ice flank catalog (n = 3,557; total = 7,085)
|   |   |-- stations.csv                      # 16 seismic node WGS84 coordinates (101-116)
|   |   |-- Pick_2022.348.01.29.05.81.mat     # Saved manual 3-component P/S picks (Fig. S11)
|   |   |-- 2022.341.07.10.05.14/             # 16 *DPZ.SAC waveforms (Main Fig. 3C-D)
|   |   `-- 2022.348.01.29.05.81/             # *DPZ.SAC waveforms for Stas. 105 & 116 (or all 48)
|   |-- active_source/
|   |   `-- site02A/
|   |       |-- sources_Site02A.txt           # Shot locations & SEG-2 filename table (Fig. S10)
|   |       |-- stations_Site02A.txt          # Geophone coordinates & line IDs (Fig. S10)
|   |       `-- seg2/                         # Raw SEG-2 active-source shot files (20230120)
|   `-- external/
|       |-- 20221206_WR4.tif                  # WorldView-1 GeoTIFF (Dec 6, 2022; see Sec. 5)
|       |-- ARROW_tidalmodel_height.mat       # CATS2008 predicted tidal elevation (m)
|       `-- ARROW_tidalmodel_time.mat         # CATS2008 datetime vector
|-- results/
|   |-- derived/                              # Auto-generated canonical .mat datasets
|   `-- figures/                              # Auto-generated PNG / SVG / PDF figures
`-- src/
    |-- compute_gps_strain.m                  # Step 1:  Across-rift & intact-ice strain (Fig. 2E-F)
    |-- plot_cumulative_maps.m                # Step 2:  Cumulative displacement & strain maps (Fig. 2A-B)
    |-- compute_melange_strain.m              # Step 3:  200 m melange strain isolation (Fig. S5)
    |-- invert_viscoelastic_stress.m          # Step 4:  Maxwell/Glen stress inversion, n=3 & n=4 (Figs. S16-S23)
    |-- plot_tidal_phase_and_hysteresis.m     # Step 5:  Phase averages & hysteresis, n=4 (Fig. 4) & n=3 (Fig. S24)
    |-- plot_tidal_strain_seismicity_maps.m   # Step 6:  Rising/falling tidal strain & KDE maps (Fig. 2C-D)
    |-- plot_seismicity_strain_timeline.m     # Step 7:  3-hr icequake histogram & strain/tide timeline (Fig. 3A-B)
    |-- plot_supplement_checks.m              # Step 8:  CATS2008 vs. GPS (Fig. S6) & RMS check (Fig. S15)
    |-- plot_fig3_waveforms_spectrograms.m    # Step 9:  Stas. 115/116 spectrograms & record section (Fig. 3C-D)
    |-- plot_supp_phase_picking.m             # Step 10: Example manual picks, Stas. 105 & 116 (Fig. S11)
    |-- plot_supp_reflection_site02A.m        # Step 11: Site 02A CMP stack & Kirchhoff migration (Fig. S10)
    `-- utils/
        |-- config.m                          # Centralized paths, station metadata, & physical constants
        |-- load_gps_array.m                  # Shared 12-station GPS loader & 11-station vertical tide avg
        |-- compute_plane_strain.m            # Polar Stereographic plane-fit strain & rift-frame projection
        |-- run_stress_gridsearch.m           # Shared Maxwell/Glen viscoelastic grid-search solver
        |-- save_figure.m                     # Shared 300-DPI PNG / vector SVG / PDF figure exporter
        `-- sacpc2mat.m                       # SAC binary waveform reader


================================================================================
3. FIGURE-TO-SCRIPT INDEX
================================================================================

--- Main Text Figures ---

Fig. 1A-C  : MOA Ross Ice Shelf context, WR4 rift, Sentinel-2 array/seismicity
             Source : External (GIS / Satellite imagery)

Fig. 2A-B  : Total & differential GPS displacement; cumulative principal strains
             Script : src/plot_cumulative_maps.m
             Output : Fig2A_displacement_map.{png,svg}
                      Fig2B_principal_strains_map.{png,svg}

Fig. 2C-D  : Rising vs. falling tidal-phase strain tensors & icequake KDE maps
             Script : src/plot_tidal_strain_seismicity_maps.m
             Output : rising_strain_seismicity_map.{png,svg}
                      falling_strain_seismicity_map.{png,svg}

Fig. 2E-F  : Across-rift vs. intact-ice strain time series (+ Fig. 2F inset)
             Script : src/compute_gps_strain.m
             Output : Fig2E_strain_timeseries.{png,svg}
                      Fig2F_detrended_strain.{png,svg}
                      Fig2F_inset.{png,svg}

Fig. 3A-B  : 3-hour rift icequake histogram; tide, across-rift strain & rate
             Script : src/plot_seismicity_strain_timeline.m
             Output : Fig3A_icequake_histogram.{png,svg}
                      Fig3B_strain_tide_timeline.{png,svg}

Fig. 3C-D  : Stas. 115/116 spectrograms & 16-station across-rift record section
             (Event 2022.341.07.10.05.14; true 0.2 km rift band)
             Script : src/plot_fig3_waveforms_spectrograms.m
             Output : Fig3C_spectrograms.{png,svg}
                      Fig3D_record_section.{png,svg,pdf}

Fig. 4A-B  : Tidal-phase averages & 3D stress-strain-seismicity hysteresis (n=4)
             Script : src/plot_tidal_phase_and_hysteresis.m
             Output : Fig4A_tidal_phase_averages_n4.{png,svg}
                      Fig4B_hysteresis_cloud_n4.{png,svg}

--- Supplementary Figures & Tables ---

Fig. S1    : Deployment timing of instruments and array design
             Source : External (GIS / Coauthor)

Fig. S2    : Active-source seismic line orientations (rift-perpendicular &
             rift-parallel lines)
             Source : External (GIS / Coauthor)

Fig. S3    : Instruments and equipment used during deployment (A-C)
             Source : External (Field photography)

Fig. S4    : Schematic illustrating the process of obtaining the melange
             strain record
             Source : External (Illustration)

Fig. S5    : Melange strain record (A: detrended tidal oscillations;
             B: long-term strain accumulation)
             Script : src/compute_melange_strain.m
             Output : Supp_melange_strain_record.{png,svg}

Fig. S6    : Tidal model (CATS2008) vs. GPS recorded ice shelf elevation
             Script : src/plot_supplement_checks.m
             Output : Supp_CATS2008_vs_GPS.{png,svg}

Figs. S7-  : Active-source seismic refraction 1D velocity inversions
S9           (including Fig. S8: survey line perpendicular to ice flow)
             Source : External Bayesian refraction inversion code from
                      Huang et al. (2021), Geochemistry, Geophysics, Geosystems,
                      22, e2020GC009172, https://doi.org/10.1029/2020GC009172

Fig. S10   : Active-source reflection analysis at Site 02A
             (A: raw zero-offset stack; B: Kirchhoff migration; C: average
             stack showing 0.195 s ice-water and 0.868 s seafloor reflections)
             Script : src/plot_supp_reflection_site02A.m (requires CREWES)
             Output : Supp_FigS10_reflection_site02A.{png,svg}
                      results/derived/mean_stack_reflect_02A.mat

Fig. S11   : Example seismograms of event 2022.348.01.29.05.81 at stations
             105 & 116 (vertical waveform, CWT, spectrogram, & P/S picks)
             Script : src/plot_supp_phase_picking.m
             Output : Supp_PhasePick_PanelA_waveform_cwt_spec.{png,svg}
                      (also exports diagnostic 16-station P/S pick summary:
                      Supp_PhasePick_PanelB_ps_summary.{png,svg})

Fig. S12   : Performance metrics for original SeisBench EQT vs. transfer
             learning model evaluated on the 62-event test partition
             Source : External (Python / SeisBench)

Fig. S13   : Human training picks (navy) vs. ML picks (turquoise) for the same
             event (N component, 2-35 Hz) and resulting event locations
             Source : External (Python / SeisBench)

Fig. S14   : Map of the event catalog described in this study (spatially
             separated into rift and flank catalogs)
             Source : External (Python / GIS)

Fig. S15   : Difference in location RMS residual between rift and flank events
             Script : src/plot_supplement_checks.m
             Output : Supp_rift_vs_flank_rms.{png,svg}

Fig. S16   : Viscoelastic stress grid-search misfit surface for n = 3
             Script : src/invert_viscoelastic_stress.m
             Output : Supp_stress_gridsearch_n3.{png,svg}

Fig. S17   : Viscoelastic stress grid-search misfit surface for n = 4
             Script : src/invert_viscoelastic_stress.m
             Output : Supp_stress_gridsearch_n4.{png,svg}

Fig. S18   : Best-fitting modeled strain record for n = 3
             Script : src/invert_viscoelastic_stress.m
             Output : Supp_stress_fullfit_n3.{png,svg}

Fig. S19   : Best-fitting modeled strain record for n = 4
             Script : src/invert_viscoelastic_stress.m
             Output : Supp_stress_fullfit_n4.{png,svg}

Fig. S20   : Best-fitting detrended modeled strain record for n = 3
             Script : src/invert_viscoelastic_stress.m
             Output : Supp_stress_detrended_n3.{png,svg}

Fig. S21   : Best-fitting detrended modeled strain record for n = 4
             Script : src/invert_viscoelastic_stress.m
             Output : Supp_stress_detrended_n4.{png,svg}

Fig. S22   : Derived stress record when n = 3
             Script : src/invert_viscoelastic_stress.m
             Output : Supp_stress_record_n3.{png,svg}

Fig. S23   : Derived stress record when n = 4
             Script : src/invert_viscoelastic_stress.m
             Output : Supp_stress_record_n4.{png,svg}

Fig. S24   : Stress-strain-seismicity results when n = 3
             Script : src/plot_tidal_phase_and_hysteresis.m
             Output : Supp_Fig4A_tidal_phase_averages_n3.{png,svg}
                      Supp_Fig4B_hysteresis_cloud_n3.{png,svg}

Table S1   : 1D Seismic Velocity Model (from active-source refraction &
             reflection constraints)
Table S2   : Physical parameters used in the viscoelastic stress model
Table S3   : Derived stress and melange mechanical properties for n=3 and n=4
             (reproduced by invert_viscoelastic_stress.m and
             plot_tidal_phase_and_hysteresis.m)


================================================================================
4. SOFTWARE REQUIREMENTS & DEPENDENCIES
================================================================================

- MATLAB Release:
    Tested on MATLAB R2022b+ (uses readgeoraster, clim, exportgraphics,
    tiledlayout).

- Required MATLAB Toolboxes:
    * Signal Processing Toolbox (spectrogram, sgolayfilt, findpeaks, bandpass,
      butter, zp2sos, filtfilt, tukeywin, smoothdata)
    * Statistics and Machine Learning Toolbox (ksdensity, corr)
    * Wavelet Toolbox (cwt in plot_supp_phase_picking.m)
    * Mapping Toolbox (readgeoraster, distance, deg2km; a Haversine fallback
      is included in plot_fig3_waveforms_spectrograms.m)
    * Curve Fitting Toolbox (optional; load_gps_array.m falls back to movmean
      if smooth is absent)

- Third-Party MATLAB Utilities:
    * polarstereo_fwd.m (South Polar Stereographic projection, standard
      parallel 71S, central meridian 0E; Antarctic Mapping Tools / NSIDC)
    * sacpc2mat.m (placed in src/utils/ for reading SAC waveforms)
    * CREWES MATLAB Toolbox (required only for Step 11:
      plot_supp_reflection_site02A.m; provides seg2load, cmpstack, nmor, and
      kirk_mig; https://www.crewes.org/ResearchLinks/FreeSoftware/)
    * crameri.m (optional; scientific colormaps; falls back to parula if absent)
    * addaxis (optional; multi-y-axis layout in Fig. 3B and Fig. 4A; falls back
      to native MATLAB axes if absent)

- External Software Used for Non-MATLAB Figures:
    * Active-Source Refraction Inversion (Figs. S7-S9):
      Huang, M.-H., Hudson-Rasmussen, B., Burdick, S., Lekic, V., Nelson,
      M. D., Fauria, K. E., & Schmerr, N. (2021). Bayesian seismic refraction
      inversion for critical zone science and near-surface applications.
      Geochemistry, Geophysics, Geosystems, 22, e2020GC009172.
      https://doi.org/10.1029/2020GC009172
      (First P-wave arrivals picked using Pickwin by Geometrics, Inc.)
    * Machine-Learning Phase Picking & Catalog Benchmarks (Figs. S12-S14):
      Python / SeisBench EQTransformer, GaMMA, and NonLinLoc workflow.


================================================================================
5. DATA PROVENANCE, EXTERNAL MATERIALS & LICENSING
================================================================================

- Raw GPS, Passive Seismic & Active-Source Data:
    Continuous 1 Hz GNSS, passive seismic, and active-source recordings from
    the 2022-2023 ARROW deployment at WR4 are archived at [TBD: EarthScope /
    IRIS FDSN Network Code & DOI; USAP-DC DOI]. Raw 1 Hz GPS files were
    processed via NRCan CSRS-PPP and downsampled to the 30-second .mat files in
    data/gps/. All 12 stations are retained for cumulative displacement and
    strain maps; AR01 (station33B) is excluded solely from the 11-station
    array-mean vertical tidal height due to an unexplained mid-deployment
    vertical noise interval.

- EQT Machine-Learning Catalog & NonLinLoc Inputs:
    The fine-tuned SeisBench Earthquake Transformer (EQT) model weights
    (lr = 1e-3, sigma = 20), the 624-event hand-picked training/validation/test
    pick table (3,555 P and 7,632 S picks), Python training/evaluation/GaMMA
    association scripts, and NonLinLoc 1D velocity model/control files used to
    produce rift_catalog.csv and flank_catalog.csv are archived at
    [TBD: companion Zenodo DOI or /ml_catalog/ subfolder].

- CATS2008 Tidal Model:
    ARROW_tidalmodel_height.mat and ARROW_tidalmodel_time.mat contain
    pre-exported tidal elevations extracted at the WR4 array center from
    CATS2008 (Howard et al., 2019; DOI: 10.15784/601235).

- Satellite Imagery & GIS Layers:
    * Public basemaps (MODIS Mosaic of Antarctica [MOA], Sentinel-2 scene
      [TBD: Scene ID & Date], Landsat) are cited in the manuscript and are not
      redistributed here.
    * Custom vector layers (rift spatial-filter polygon, active-source
      transects) are provided in [TBD: data/gis/ or companion archive].
    * WorldView-1 GeoTIFF (20221206_WR4.tif): Commercial imagery acquired
      2022-12-06 ([TBD: Maxar Catalog ID]) provided via the Polar Geospatial
      Center (PGC). If omitted from the public archive due to Maxar/PGC
      redistribution terms, obtain the scene via PGC or substitute an open
      Sentinel-2 GeoTIFF.

- Manual Phase Picks:
    plot_supp_phase_picking.m loads Pick_2022.348.01.29.05.81.mat
    non-interactively by default so run_all.m executes unattended; the original
    interactive ginput picking workflow is preserved inside the script behind
    run_interactive = true.


================================================================================
6. CODE AUTHORSHIP & AI ASSISTANCE DISCLOSURE
================================================================================

To ensure full transparency in how this replication package was assembled:

- Research Team Role:
    The ARROW research team (Kathrine Udell-Lopez, Mong-Han Huang, Nicholas
    Schmerr, Terry Hurford, Kat Dapre, Zoe Schlossnagle, Emily Harkleroad, and
    Simon Eisl) conceived and designed the field experiment and scientific
    study, collected and processed all raw GNSS, passive seismic, and
    active-source data, developed all original MATLAB/Python analysis scripts,
    performed all manual phase picking, active-source inversions, EQT model
    training, and NonLinLoc relocations, made all scientific and methodological
    decisions, and independently executed, inspected, and validated every
    script, derived dataset, and exported figure in this package.

- AI Assistance Role (Google Gemini 3.1 Pro):
    Google Gemini (model: Gemini 3.1 Pro) was used as a code-auditing,
    refactoring, and documentation assistant to prepare the team's working
    research scripts for public archival and end-to-end reproducibility.
    Specifically, AI assistance was used to:
      1. Audit the original standalone MATLAB scripts for indexing, unit,
         sign, and path inconsistencies (e.g., standardizing 144-sample/day
         24-hour windows, verifying eigenvector-based principal strain
         rotations, removing t0 datum bias in the stress inversion, and
         eliminating hardcoded local file paths).
      2. Refactor and modularize the original scripts into the portable
         11-script pipeline (run_all.m, src/, and shared utilities in
         src/utils/) using a centralized configuration file (config.m).
      3. Standardize non-interactive figure export (.png/.svg/.pdf),
         formatting, and styling across Main Text and Supplementary figures,
         and draft this README.txt.

    All AI-assisted code changes were reviewed, tested against the original
    research outputs and manuscript metrics, and approved by the authors.