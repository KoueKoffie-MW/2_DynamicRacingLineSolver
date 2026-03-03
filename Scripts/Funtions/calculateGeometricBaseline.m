function [x_opt, y_opt, aYaw_opt, z_opt_abs, z_opt_rel, theta_bank_opt, Dis_opt, N_track, trackData, x_c, y_c, aYaw_c, z_c_abs] = calculateGeometricBaseline(local, optConfig)
%calculateGeometricBaseline Orchestrates track geometry and path optimization.
% Generates the mathematically ideal, minimum curvature racing line
% irrespective of dynamic velocity profiles.
%
%   INPUTS:
%       local      - The track/terrain arrays extracted from terrainfetcherblender.
%       optConfig  - Optimization configurations struct.
%
%   OUTPUTS:
%       x_opt, y_opt - Cartesian coordinates of the geometrically optimal trajectory.
%       aYaw_opt     - Target yaw angle at each point.
%       z_opt_abs    - Absolute Z elevation aligned to the optimal path.
%       z_opt_rel    - Relative Z elevation aligned to the optimal path.
%       theta_bank_opt- Cross-track banking angle (radians). Positive = Right side higher (Banked Left).
%       Dis_opt      - Total linear distance array representing the 3D track path length.
%       N_track      - Total number of track points (distance steps).
%       trackData    - Structural track data object exported by MCP generator.

    arguments
        local struct
        optConfig OptConfig
    end

    % Extract track boundaries
    x_i = local.xEast_L;
    y_i = local.yNorth_L;
    x_o = local.xEast_R;
    y_o = local.yNorth_R;

    N_track = length(x_i);
    
    % Step 1 & 2: Centerline Calculation via Inner-Boundary Orthogonal Projection
    % Instead of unstructured Delaunay Triangulation, we use the Inner Boundary 
    % as the master spline, and cast orthogonal rays to intersect the Outer Boundary.
    dxi = gradient(x_i);
    dyi = gradient(y_i);
    dLi = hypot(dxi, dyi);

    ray_len = 30; % 30m ray (wider than track width)
    x_o_rs = zeros(1, N_track);
    y_o_rs = zeros(1, N_track);

    for j = 1:N_track
        % Normal vectors pointing orthogonally from the boundary tangent
        nx1 = -dyi(j) / dLi(j); ny1 = dxi(j) / dLi(j);
        nx2 = dyi(j) / dLi(j);  ny2 = -dxi(j) / dLi(j);
        
        ray_x = [x_i(j) + nx1 * ray_len, x_i(j) + nx2 * ray_len];
        ray_y = [y_i(j) + ny1 * ray_len, y_i(j) + ny2 * ray_len];
        
        [xi_int, yi_int] = polyxpoly(ray_x, ray_y, x_o, y_o);
        
        if ~isempty(xi_int)
            d = sqrt((xi_int - x_i(j)).^2 + (yi_int - y_i(j)).^2);
            idx = find(d == min(d), 1);
            x_o_rs(j) = xi_int(idx);
            y_o_rs(j) = yi_int(idx);
        else
            d = sqrt((x_o - x_i(j)).^2 + (y_o - y_i(j)).^2);
            idx = find(d == min(d), 1);
            x_o_rs(j) = x_o(idx);
            y_o_rs(j) = y_o(idx);
        end
    end

    % The perfect geometric centerline is exactly between the inner point and its orthogonal outer partner
    x_c = (x_i + x_o_rs) / 2;
    y_c = (y_i + y_o_rs) / 2;
    
    % Step 1.5 Extract Track Banking Angle
    z_i_abs = interp2(local.xGrid, local.yGrid, local.zGrid_abs, x_i, y_i);
    z_o_abs = interp2(local.xGrid, local.yGrid, local.zGrid_abs, x_o_rs, y_o_rs);
    d_width = sqrt((x_o_rs - x_i).^2 + (y_o_rs - y_i).^2);
    theta_bank = atan2((z_o_abs - z_i_abs), d_width);
    
    % Decimate Centerline Resolution (Resample to 5m spacing)
    d_c = [0, cumsum(hypot(diff(x_c), diff(y_c)))];
    dec_step = 5.0; 
    d_dec = 0:dec_step:d_c(end);
    if d_dec(end) ~= d_c(end)
        d_dec = [d_dec, d_c(end)];
    end
    
    x_c = interp1(d_c, x_c, d_dec, 'makima');
    y_c = interp1(d_c, y_c, d_dec, 'makima');
    
    x_o_rs = interp1(d_c, x_o_rs, d_dec, 'makima');
    y_o_rs = interp1(d_c, y_o_rs, d_dec, 'makima');
    x_i = interp1(d_c, x_i, d_dec, 'makima');
    y_i = interp1(d_c, y_i, d_dec, 'makima');
    theta_bank = interp1(d_c, theta_bank, d_dec, 'makima');
    
    dxc = gradient(x_c);
    dyc = gradient(y_c);
    aYaw_c = atan2(dyc, dxc);
    
    z_c_abs = interp2(local.xGrid, local.yGrid, local.zGrid_abs, x_c, y_c);
    
    centers     = [x_c' y_c'];
    outerBounds = [x_o_rs' y_o_rs'];
    innerBounds = [x_i' y_i'];

    % Step 3: Run MPC
    [trajMCP, trackData, ~, ~, aYaw_opt] = minCurvaturePathGenFunction(...
        centers, outerBounds, innerBounds, optConfig.trackName, ...
        optConfig.offset1, optConfig.offset2, optConfig.flipDirection, optConfig.clockWiseDirection);

    x_opt = trajMCP(:,1)';
    y_opt = trajMCP(:,2)';

    % Combine geometry back through terrain Grid vector 
    z_opt_rel = interp2(local.xGrid, local.yGrid, local.zGrid_rel, x_opt, y_opt);
    z_opt_abs = interp2(local.xGrid, local.yGrid, local.zGrid_abs, x_opt, y_opt);
    
    % The MCP algorithm uses an index offset relative to the original centerline. 
    % We assume the local bank angle of the racing line is identical to the track cross-section it lies on.
    theta_bank_opt = interp1(1:length(theta_bank), theta_bank, linspace(1, length(theta_bank), length(x_opt)), 'nearest');

    Dis_opt = zeros(1, length(x_opt));
    Dis_opt(2:end) = cumsum(sqrt(diff(x_opt).^2 + diff(y_opt).^2 + diff(z_opt_rel).^2));

end
