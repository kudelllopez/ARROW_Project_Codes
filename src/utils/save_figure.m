function save_figure(fig_h, out_dir, base_name, varargin)
% SAVE_FIGURE Export a MATLAB figure to high-resolution PNG and Illustrator-ready SVG.
%
% Usage:
%   save_figure(fig_h, cfg.paths.figures, 'Fig2A_displacement_map')
%   save_figure(fig_h, cfg.paths.figures, 'Fig3D_record_section', 'Formats', {'png', 'svg', 'pdf'})
%   save_figure(fig_h, cfg.paths.figures, 'Fig4A_tidal_phase_averages_n4', 'Resolution', 300)
%
% Inputs:
%   fig_h     - Figure handle to export
%   out_dir   - Destination directory (created automatically if missing)
%   base_name - Filename stem (any trailing extension such as .png/.svg is stripped)
%
% Optional Name-Value Pairs:
%   'Formats'    - Cell array of formats to write: subset of {'png', 'svg', 'pdf'}
%                  (default: {'png', 'svg'})
%   'Resolution' - DPI for raster PNG export (default: 300)

    p = inputParser;
    addRequired(p, 'fig_h', @(h) ishghandle(h, 'figure'));
    addRequired(p, 'out_dir', @(s) ischar(s) || isstring(s));
    addRequired(p, 'base_name', @(s) ischar(s) || isstring(s));
    addParameter(p, 'Formats', {'png', 'svg'}, @(c) iscellstr(c) || isstring(c));
    addParameter(p, 'Resolution', 300, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parse(p, fig_h, out_dir, base_name, varargin{:});

    out_dir   = char(p.Results.out_dir);
    formats   = lower(cellstr(p.Results.Formats));
    dpi       = p.Results.Resolution;

    % Strip any accidental extension on base_name
    [~, stem, ~] = fileparts(char(p.Results.base_name));

    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    % Ensure layouts (tiledlayout, addaxis, square aspect ratios) finish before export
    drawnow;

    % Hide hover axes toolbars across all axes so they never appear in exports
    ax_list = findall(fig_h, 'Type', 'axes');
    for k = 1:numel(ax_list)
        if isprop(ax_list(k), 'Toolbar') && ~isempty(ax_list(k).Toolbar)
            ax_list(k).Toolbar.Visible = 'off';
        end
    end

    for i = 1:numel(formats)
        fmt = formats{i};
        out_path = fullfile(out_dir, [stem, '.', fmt]);

        switch fmt
            case 'png'
                exportgraphics(fig_h, out_path, 'Resolution', dpi);

            case 'svg'
                % MATLAB R2025a+ supports .svg in exportgraphics; earlier releases use print()
                try
                    exportgraphics(fig_h, out_path);
                catch
                    prev_ppm = fig_h.PaperPositionMode;
                    prev_inv = fig_h.InvertHardcopy;
                    fig_h.PaperPositionMode = 'auto';
                    fig_h.InvertHardcopy    = 'off';
                    try
                        print(fig_h, out_path, '-dsvg', '-painters');
                    catch ME
                        fig_h.PaperPositionMode = prev_ppm;
                        fig_h.InvertHardcopy    = prev_inv;
                        rethrow(ME);
                    end
                    fig_h.PaperPositionMode = prev_ppm;
                    fig_h.InvertHardcopy    = prev_inv;
                end

            case 'pdf'
                exportgraphics(fig_h, out_path, 'ContentType', 'vector');

            otherwise
                warning('save_figure:UnsupportedFormat', ...
                    'Skipping unsupported format "%s" for %s.', fmt, stem);
        end
    end
end