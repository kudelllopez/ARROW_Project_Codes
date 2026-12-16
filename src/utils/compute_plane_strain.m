function out = compute_plane_strain(x, y, raw_disp, meshes, rift_orient_deg)
% COMPUTE_PLANE_STRAIN Least-squares 2D plane-fit strain tensor for station polygons.
%
% Usage:
%   out = compute_plane_strain(x, y, raw_disp, meshes)
%   out = compute_plane_strain(x, y, raw_disp, meshes, rift_orient_deg)
%
% Inputs:
%   x, y            - [N_sta x 1] South Polar Stereographic coordinates (m)
%   raw_disp        - [N_sta x 2] displacements from columns 2:3 of station*_30sec.mat:
%                       col 1: disp_N (already signed along Polar Stereographic +Y;
%                              northward motion is negative, matching polarstereo_fwd y)
%                       col 2: disp_E (positive East = negative Polar Stereographic X at 180W)
%   meshes          - Either an [M x K] matrix of 1-based station indices, OR a
%                     cell array {nodes_1, nodes_2, ...} allowing mixed node counts
%                     (e.g., 5-node across-rift and 6-node north-ice groupings)
%   rift_orient_deg - Rift-normal azimuth CW from Polar Stereographic +Y (deg; default: 15)
%
% Output struct 'out':
%   .u, .v          - [N_sta x 1] grid-aligned displacements in Polar Stereographic (X, Y) (m)
%   .cx, .cy        - [M x 1] centroid coordinates of each polygon (m)
%   .Exx, .Eyy, .Exy - [M x 1] symmetric infinitesimal strain tensor components
%   .e1, .e2        - [M x 1] principal strains (e1 <= e2)
%   .normal, .shear - [M x 1] strain projected onto rift normal and rift tangent
%   .extension      - [K_ext x 4] rows of [cx, cy, vx, vy] for positive principal strains
%   .contraction    - [K_con x 4] rows of [cx, cy, vx, vy] for negative principal strains

    if nargin < 5 || isempty(rift_orient_deg)
        rift_orient_deg = 15;
    end

    %% 1. Map GPS Displacements to South Polar Stereographic (X, Y) Grid
    % Verified against polarstereo_fwd at ~179.8W:
    %   - Moving East moves in -X -> u = -disp_E
    %   - Column 2 (disp_N) increases southward, matching +Y -> v = +disp_N
    u = -raw_disp(:, 2);
    v =  raw_disp(:, 1);

    %% 2. Normalize Mesh Representation to Cell Array
    if isnumeric(meshes)
        n_mesh = size(meshes, 1);
        mesh_cells = cell(n_mesh, 1);
        for k = 1:n_mesh
            mesh_cells{k} = meshes(k, :);
        end
    elseif iscell(meshes)
        mesh_cells = meshes(:);
        n_mesh = numel(mesh_cells);
    else
        error('meshes must be a numeric index matrix or a cell array of station index vectors.');
    end

    %% 3. Unit Vectors for Rift-Normal and Rift-Parallel Projection
    % Azimuth measured clockwise from +Y in the Polar Stereographic (X, Y) plane:
    %   n_vec = [sin(theta); cos(theta)],  t_vec = [cos(theta); -sin(theta)]
    % Direct tensor projections n'*E*n and t'*E*n are algebraically identical to
    % the Mohr's circle equations using d_theta2 = atan2d(ev(1,2), ev(2,2)) - rift_orient.
    n_vec = [ sind(rift_orient_deg);  cosd(rift_orient_deg)];
    t_vec = [ cosd(rift_orient_deg); -sind(rift_orient_deg)];

    %% 4. Preallocate Outputs
    cx     = zeros(n_mesh, 1);
    cy     = zeros(n_mesh, 1);
    Exx    = zeros(n_mesh, 1);
    Eyy    = zeros(n_mesh, 1);
    Exy    = zeros(n_mesh, 1);
    e1     = zeros(n_mesh, 1);
    e2     = zeros(n_mesh, 1);
    normal = zeros(n_mesh, 1);
    shear  = zeros(n_mesh, 1);

    extension   = zeros(0, 4);
    contraction = zeros(0, 4);

    %% 5. Fit Plane and Build Strain Tensor for Each Polygon
    for k = 1:n_mesh
        idx = mesh_cells{k};
        Xk  = x(idx);
        Yk  = y(idx);
        uk  = u(idx);
        vk  = v(idx);

        cx(k) = mean(Xk);
        cy(k) = mean(Yk);

        % Ordinary least-squares plane fit: u = a*X + b*Y + c
        A  = [Xk, Yk, ones(numel(idx), 1)];
        Cx = A \ uk;   % [du/dx; du/dy; u0]
        Cy = A \ vk;   % [dv/dx; dv/dy; v0]

        exx = Cx(1);
        eyy = Cy(2);
        exy = 0.5 * (Cx(2) + Cy(1));

        Exx(k) = exx;
        Eyy(k) = eyy;
        Exy(k) = exy;

        E = [exx, exy; exy, eyy];

        % Direct rift-frame projections
        normal(k) = n_vec' * E * n_vec;
        shear(k)  = t_vec' * E * n_vec;

        % Principal strains & directions (eig returns sorted ascending for symmetric E)
        [V, D] = eig(E);
        vals = [D(1, 1), D(2, 2)];
        e1(k) = vals(1);
        e2(k) = vals(2);

        for p_idx = 1:2
            val = vals(p_idx);
            vec = val * V(:, p_idx); % [vx; vy] scaled by principal strain magnitude
            row = [cx(k), cy(k), vec(1), vec(2)];
            if val >= 0
                extension(end + 1, :) = row; %#ok<AGROW>
            else
                contraction(end + 1, :) = row; %#ok<AGROW>
            end
        end
    end

    %% 6. Pack Results
    out.u           = u;
    out.v           = v;
    out.cx          = cx;
    out.cy          = cy;
    out.Exx         = Exx;
    out.Eyy         = Eyy;
    out.Exy         = Exy;
    out.e1          = e1;
    out.e2          = e2;
    out.normal      = normal;
    out.shear       = shear;
    out.extension   = extension;
    out.contraction = contraction;
end