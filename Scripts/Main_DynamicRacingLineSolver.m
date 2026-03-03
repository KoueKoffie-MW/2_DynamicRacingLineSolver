%% Main Optimize Racing Line
% Refactored entry point for racing line calculations

clear; close all; clc;
addpath(fullfile(fileparts(mfilename('fullpath')), 'Funtions'));
tic;

%% 1. Configuration & Load Data
disp('Step 1: Loading terrain and track data...');

optConfig = getOptConfig(); 

if ~exist(optConfig.outputFolder, 'dir')
    mkdir(optConfig.outputFolder);
end

% Load exported data from TFB 
tfbDataPath = fullfile(fileparts(mfilename('fullpath')), '..', '..', '1_TerrainFetcherBlender', 'Output', [optConfig.trackName, '_all.mat']);
if exist(tfbDataPath, 'file')
    load(tfbDataPath); % Loads: Elev, config, track, combined, local, terrain
else
    error('Could not find TFB output at %s. Ensure 1_TerrainFetcherBlender has been run and shares the same root workspace directory as this module.', tfbDataPath);
end

%% 2. Generate Geometric Baseline (Minimum Curvature Path)
disp('Step 2: Calculating Geometric Baseline...');
[x_opt, y_opt, aYaw_opt, z_opt_abs, z_opt_rel, theta_bank, Dis_opt, N_track, trackData, x_c, y_c, aYaw_c, z_c_abs] = calculateGeometricBaseline(local, optConfig);

trajMCP = [x_opt' y_opt'];

%% 5. Generate Forward/Backward Difference Speed Profile
disp('Step 5: Integrating Dynamic Speed Profile (Forward/Backward passes)...');

% From Step 2, we have: x_opt, y_opt, aYaw_opt, z_opt_abs, Dis_opt.
% We also have `trackData` containing the boundaries

% Step 5a: Precalculate Curvature
dx = diff(x_opt); dy = diff(y_opt);
ds = sqrt(dx.^2 + dy.^2);
dYaw = diff(unwrap(aYaw_opt')); % Signed curvature (negative vs positive representing left vs right turns)
kappa = dYaw ./ (ds + 1e-6); % Curvature

% 3D Dynamics: Incline & Vertical Curvature
dz = diff(z_opt_abs);
theta_incline = atan2(dz, ds); % Positive slope is Uphill
k_vertical = gradient(unwrap(theta_incline)) ./ (ds + 1e-6); % Positive is Compression (Bottom of hill)

% Ensure bank array matches derivatives length
theta_bank = theta_bank(1:end-1);

% Theoretical Max Velocity based on lateral grip limit with 3D Dynamics
% F_z = (m*g)*cos(incline)*cos(bank) + m*v^2*k_vertical + k_df*v^2
v_mcp = zeros(size(kappa));
for i = 1:length(kappa)
    k_mag = abs(kappa(i));
    if k_mag > 1e-4
        % Roots of the lateral force balance polynomial
        % Force_Lateral = F_z * mu_lat + Gravity_Lateral
        % m * v^2 * kappa = [ (m*g)*cos(incline)*cos(bank) + m*v^2*k_vert + k_df*v^2 ] * (anmax/g) + m*g*sin(bank)*sign(kappa)
        g = 9.81;
        mu_lat = optConfig.anmax / g;
        
        % Grouping v^2 terms:
        % m * v^2 * kappa - m * v^2 * k_vert * mu_lat - k_df * v^2 * mu_lat =  (m*g)*cos(incline)*cos(bank)*mu_lat + m*g*sin(bank)*sign(kappa)
        % v^2 * ( m*kappa - m*k_vert*mu_lat - k_df*mu_lat ) = Fixed Forces
        
        fixed_forces = (optConfig.m * g) * cos(theta_incline(i)) * cos(theta_bank(i)) * mu_lat ...
                     + (optConfig.m * g) * sin(theta_bank(i)) * sign(kappa(i));
                     
        velocity_coef = (optConfig.m * k_mag) - (optConfig.m * k_vertical(i) * mu_lat) - (optConfig.k_df * mu_lat);
        
        if velocity_coef > 0 && fixed_forces > 0
            v_mcp(i) = sqrt(fixed_forces / velocity_coef);
        else
            v_mcp(i) = optConfig.max_vel; % Aero dominates entirely
        end
    else
        % Straight line
        v_mcp(i) = optConfig.max_vel;
    end
end
v_mcp = min(v_mcp, optConfig.max_vel); % Cap at top speed
v_mcp = [v_mcp, v_mcp(end)]; % Pad to same length as trajectory

N = length(v_mcp);
v_prof = v_mcp; % Initialize with lateral maximum

% Pad physics out by 1 index so it matches the length of v_prof
kappa_pad = [kappa, kappa(end)];
incline_pad = [theta_incline, theta_incline(end)];
kvert_pad = [k_vertical, k_vertical(end)];
bank_pad = [theta_bank, theta_bank(end)];

% Pad physics out by 1 index so it matches the length of v_prof
kappa_pad = [kappa, kappa(end)];
incline_pad = [theta_incline, theta_incline(end)];
kvert_pad = [k_vertical, k_vertical(end)];
bank_pad = [theta_bank, theta_bank(end)];

% --- Generate Lap Profiles ---
% 1. Middle Laps (Flying lap - continuous speed across finish line)
disp('   -> Integrating Middle Laps (Flying Lap)...');
v_prof_mid = calculateDynamicSpeedProfile(v_mcp, kappa_pad, ds, optConfig, NaN, NaN, incline_pad, kvert_pad, bank_pad);
% Run a second pass to enforce periodic boundary conditions across the start/finish line
v_prof_mid = calculateDynamicSpeedProfile(v_mcp, kappa_pad, ds, optConfig, v_prof_mid(end), v_prof_mid(end), incline_pad, kvert_pad, bank_pad);

% 2. First Lap (Standing Start)
disp('   -> Integrating First Lap (Standing Start)...');
v_prof_1st = calculateDynamicSpeedProfile(v_mcp, kappa_pad, ds, optConfig, 1.0, v_prof_mid(1), incline_pad, kvert_pad, bank_pad);

% 3. Last Lap (Wide Open Throttle Finish / Infinite Straight)
disp('   -> Integrating Last Lap (WOT Finish)...');
v_prof_last = calculateDynamicSpeedProfile(v_mcp, kappa_pad, ds, optConfig, v_prof_mid(end), NaN, incline_pad, kvert_pad, bank_pad);

% Step 5b: Integrate Timestamps
dt_1st = [ds, ds(end)] ./ v_prof_1st;
t_opt_1st = [0, cumsum(dt_1st(1:end-1))];
lapTime_1st = t_opt_1st(end);

dt_mid = [ds, ds(end)] ./ v_prof_mid;
t_opt_mid = [0, cumsum(dt_mid(1:end-1))];
lapTime_mid = t_opt_mid(end);

dt_last = [ds, ds(end)] ./ v_prof_last;
t_opt_last_arr = [0, cumsum(dt_last(1:end-1))];
lapTime_last = t_opt_last_arr(end);

lapTime_Theory = sum(ds ./ v_mcp(1:end-1));

fprintf('\n======================================\n');
fprintf('=> Theoretical Minimum Lap Time: %.3f s\n', lapTime_Theory);
fprintf('=> 1st Lap (Standing Start):     %.3f s\n', lapTime_1st);
fprintf('=> Middle Laps (Flying Lap):     %.3f s\n', lapTime_mid);
fprintf('=> Last Lap (WOT Finish):        %.3f s\n', lapTime_last);
fprintf('======================================\n\n');

%% 6. Exports
disp('Step 6: Exporting scenario CSVs...');

x_adj = 0; y_adj = 0;

% Lap 1 timeline 
RR_mat_abs_lap1 = [x_opt'-x_adj, y_opt'-y_adj, z_opt_abs', t_opt_1st'];
writetable(array2table(RR_mat_abs_lap1, 'VariableNames', {'xpos','ypos','zpos','time'}), ...
    fullfile(optConfig.outputFolder, [optConfig.outputName, '_OptimalPath_RR_1stLap_abs.csv']));

% Middle Lap timeline 
t_opt_mid_abs = t_opt_mid' + lapTime_1st;
RR_mat_abs_lapM = [x_opt'-x_adj, y_opt'-y_adj, z_opt_abs', t_opt_mid_abs];
writetable(array2table(RR_mat_abs_lapM, 'VariableNames', {'xpos','ypos','zpos','time'}), ...
    fullfile(optConfig.outputFolder, [optConfig.outputName, '_OptimalPath_RR_MiddleLaps_abs.csv']));

% Last Lap timeline
t_opt_last_abs = t_opt_last_arr' + lapTime_1st + lapTime_mid;
RR_mat_abs_lapL = [x_opt'-x_adj, y_opt'-y_adj, z_opt_abs', t_opt_last_abs];
writetable(array2table(RR_mat_abs_lapL, 'VariableNames', {'xpos','ypos','zpos','time'}), ...
    fullfile(optConfig.outputFolder, [optConfig.outputName, '_OptimalPath_RR_LastLap_abs.csv']));

% Simscape Multibody Spline representation [x, y, z] Array
disp('   -> Building Simscape Multibody Spline .mat files...');
splineOpt_abs = [x_opt'-x_adj, y_opt'-y_adj, z_opt_abs'];
outputFileName_Spline_abs = fullfile(optConfig.outputFolder, [optConfig.outputName, '_Spline_abs.mat']);
save(outputFileName_Spline_abs, "splineOpt_abs");

splineOpt_rel = [x_opt'-x_adj, y_opt'-y_adj, z_opt_rel'];
outputFileName_Spline_rel = fullfile(optConfig.outputFolder, [optConfig.outputName, '_Spline_rel.mat']);
save(outputFileName_Spline_rel, "splineOpt_rel");

% KML Line Export
disp('   -> Generating Optimal Racing Line KML...');
if isfield(combined, 'origin')
    % Revert ENU local coordinates back to geodetic WGS84 for KML plotting
    [lat_opt, lon_opt, alt_opt] = local2latlon(x_opt, y_opt, z_opt_abs, combined.origin);
    
    kmlFile = fullfile(optConfig.outputFolder, [optConfig.outputName, '_Line.kml']);
    % Only write if mapping toolbox is loaded correctly
    try
        kmlwriteline(kmlFile, lat_opt, lon_opt, 'Name', 'Optimal Racing Line', 'Color', 'r', 'LineWidth', 3);
    catch E
        warning('Failed to write KML (usually requires robust Mapping Toolbox permissions): %s', E.message);
    end
else
    warning('No geographic combined.origin found in TFB data. Skipping KML export.');
end

disp('Optimal MCP Racing Line Processing Complete.');
toc;

%% 7. Lap Time Analysis & Plotting Results
close all;
disp('Step 7: Plotting resulting optimal paths...');

figure('Name', sprintf('Optimal Racing Line 3D - %.2fs Flying Lap', lapTime_mid), 'NumberTitle', 'off', 'Color', 'w');
hold on; grid on; view(3);


% Plot 3D Asphalt Track Surface using Patch (Weaving inner and outer boundaries)
z_i = interp2(local.xGrid, local.yGrid, local.zGrid_abs, local.xEast_L, local.yNorth_L);
z_o = interp2(local.xGrid, local.yGrid, local.zGrid_abs, local.xEast_R, local.yNorth_R);

% Interleave vertices for the polygon patch: [Inside1, Outside1, Outside2, Inside2]
X_patch = [local.xEast_L(1:end-1)'; local.xEast_R(1:end-1)'; local.xEast_R(2:end)'; local.xEast_L(2:end)'];
Y_patch = [local.yNorth_L(1:end-1)'; local.yNorth_R(1:end-1)'; local.yNorth_R(2:end)'; local.yNorth_L(2:end)'];
% Z_patch = [z_i(1:end-1)'; z_o(1:end-1)'; z_o(2:end)'; z_i(2:end)'];

% Plot Geometric Baseline (Minimum Curvature)
scatter3(x_opt, y_opt, z_opt_abs + 0.1, 15, v_prof_mid(1:length(x_opt)), 'filled', 'DisplayName', 'MCP Flying Lap Path');
colormap(gca, 'jet');
c = colorbar;
c.Label.String = 'Velocity (m/s)';

% Constrain the Z-axis to the immediate vicinity of the track
zlim([min(z_opt_abs) - 50, max(z_opt_abs) + 50]);

% Constrain the color scale to the track's true speed range
clim([min(v_prof_mid(1:length(x_opt))), max(v_prof_mid(1:length(x_opt)))]);

title(sprintf('Optimal 3D Racing Line [%s]\n1st: %.2fs | Mid: %.2fs | Last: %.2fs (Theory: %.2fs)', ...
    optConfig.trackName, lapTime_1st, lapTime_mid, lapTime_last, lapTime_Theory), 'FontSize', 12, 'FontWeight', 'bold');
xlabel('East (m)');
ylabel('North (m)');
zlabel('Elevation (m)');
legend('Location', 'best');
axis equal
% Plot Terrain
t_surf = surf(local.xGrid, local.yGrid, local.zGrid_abs-0.9, ...
    'FaceColor', [0.3 0.5 0.3], 'EdgeColor', 'none', 'FaceAlpha', 1, 'DisplayName', 'Terrain');
material(t_surf, 'dull');
% shading interp;
camlight left;
lighting gouraud;
% Plot Road
p_road = patch(X_patch, Y_patch, Z_patch+0.1, [0.3 0.3 0.3], 'EdgeColor', 'none', 'DisplayName', 'Asphalt Track');
material(p_road, 'dull');
p_road.FaceLighting = 'gouraud';
camlight left;

hold off;

%% 8. Yaw and Velocity Comparison Plots
figure('Name', sprintf('Target Yaw & Velocity Profiles - %.2fs Flying Lap', lapTime_mid), 'NumberTitle', 'off', 'Color', 'w', 'Position', [100 100 1000 600]);

sgtitle(sprintf('Target Yaw & Velocity Profiles [%s]\n1st: %.2fs | Mid: %.2fs | Last: %.2fs (Theory: %.2fs)', ...
    optConfig.trackName, lapTime_1st, lapTime_mid, lapTime_last, lapTime_Theory), 'FontSize', 12, 'FontWeight', 'bold');

% Subplot 1: Velocity
subplot(2,1,1);
hold on; grid on;
plot(Dis_opt(:), v_mcp(:), 'k--', 'LineWidth', 1.5, 'DisplayName', 'MCP Theoretical Lateral Max');

plot(Dis_opt(:), v_prof_1st(1:length(Dis_opt))', 'g-', 'LineWidth', 1.5, 'DisplayName', '1st Lap (Standing Start)');
plot(Dis_opt(:), v_prof_mid(1:length(Dis_opt))', 'b-', 'LineWidth', 2.0, 'DisplayName', 'Middle Laps (Flying Lap)');
plot(Dis_opt(:), v_prof_last(1:length(Dis_opt))', 'r-', 'LineWidth', 1.5, 'DisplayName', 'Last Lap (WOT)');
title('Velocity Profile Comparison');
ylabel('Velocity (m/s)');
legend('Location', 'best');
hold off;

% Subplot 2: Target Yaw Angle
subplot(2,1,2);
hold on; grid on;
% Wrap the Yaw signal explicitly from -pi to pi
plot(Dis_opt, wrapToPi(aYaw_opt), 'b-', 'LineWidth', 1.5, 'DisplayName', 'MCP Target Yaw');
title('Yaw Angle Tracking Comparison');
xlabel('Track Distance (m)');
ylabel('Yaw Angle (rad)');
legend('Location', 'best');
hold off;

%% 9. GGV Diagram (Friction Ellipse)
% Calculate actual realized accelerations from the speed profile
v_prof_plot = v_prof_mid(1:length(x_opt));
Ay_realized = (v_prof_plot.^2) .* [kappa, kappa(end)]; 
Ax_realized = gradient(v_prof_plot) ./ (dt_mid(1:length(x_opt)) + 1e-6);

% Scatter plot mapping Ax, Ay, and V
figure('Name', sprintf('GGV Diagram - %.2fs Flying Lap', lapTime_mid), 'NumberTitle', 'off', 'Color', 'w', 'Position', [100 100 800 800]);
scatter3(Ay_realized / 9.81, Ax_realized / 9.81, v_prof_plot, 15, v_prof_plot, 'filled', 'DisplayName', 'Mid Lap Trace Data');
hold on; grid on;

% Add First and Last lap traces for comparison
Ay_1st = (v_prof_1st(1:length(x_opt)).^2) .* [kappa, kappa(end)];
Ax_1st = gradient(v_prof_1st(1:length(x_opt))) ./ (dt_1st(1:length(x_opt)) + 1e-6);
scatter3(Ay_1st / 9.81, Ax_1st / 9.81, v_prof_1st(1:length(x_opt)), 10, v_prof_1st(1:length(x_opt)), 'filled', 'DisplayName', '1st Lap Trace Data', 'MarkerFaceAlpha', 0.5);

Ay_last = (v_prof_last(1:length(x_opt)).^2) .* [kappa, kappa(end)];
Ax_last = gradient(v_prof_last(1:length(x_opt))) ./ (dt_last(1:length(x_opt)) + 1e-6);
scatter3(Ay_last / 9.81, Ax_last / 9.81, v_prof_last(1:length(x_opt)), 10, v_prof_last(1:length(x_opt)), 'filled', 'DisplayName', 'Last Lap Trace Data', 'MarkerFaceAlpha', 0.5);

colormap(gca, 'jet');

% Generate 3D Friction Surface Envelope
v_range = linspace(0, optConfig.max_vel, 20); 
theta = linspace(0, 2*pi, 40);
[THETA, V_surf] = meshgrid(theta, v_range);
AY_surf = zeros(size(V_surf));
AX_surf = zeros(size(V_surf));

for i = 1:length(v_range)
    [ay_max, at_max, ab_max] = getDynamicGGV(v_range(i), optConfig);
    for j = 1:length(theta)
        t = theta(j);
        AY_surf(i,j) = ay_max * cos(t);
        if sin(t) >= 0
            AX_surf(i,j) = at_max * sin(t);  % Acceleration
        else
            AX_surf(i,j) = -abs(ab_max) * abs(sin(t)); % Braking
        end
    end
end

% Plot Transparent Surface
surf(AY_surf / 9.81, AX_surf / 9.81, V_surf, ...
    'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.5, ...
    'DisplayName', 'Dynamic Capability Envelope');

title(sprintf('Vehicle GGV Diagram (Accelerations in G)\n1st: %.2fs | Mid: %.2fs | Last: %.2fs (Theory: %.2fs)', ...
    lapTime_1st, lapTime_mid, lapTime_last, lapTime_Theory), 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Lateral Acceleration (G)');
ylabel('Longitudinal Acceleration (G)');
zlabel('Velocity (m/s)');
legend('Location', 'best');
view(-30, 30);
hold off;

%% 10. GGV Diagram - 1st Lap Trajectory
figure('Name', sprintf('GGV Diagram - %.2fs 1st Lap', lapTime_1st), 'NumberTitle', 'off', 'Color', 'w', 'Position', [100 100 800 800]);
hold on; grid on;

% Plot Transparent Surface
surf(AY_surf / 9.81, AX_surf / 9.81, V_surf, ...
    'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.5, ...
    'DisplayName', 'Dynamic Capability Envelope');

% Plot 1st lap data and connecting line
scatter3(Ay_1st / 9.81, Ax_1st / 9.81, v_prof_1st(1:length(x_opt)), 15, v_prof_1st(1:length(x_opt)), 'filled', 'DisplayName', '1st Lap Trace Data');
plot3(Ay_1st / 9.81, Ax_1st / 9.81, v_prof_1st(1:length(x_opt)), 'k-', 'LineWidth', 1.0, 'DisplayName', '1st Lap Trajectory');

colormap(gca, 'jet');
title(sprintf('1st Lap GGV Trajectory (Accelerations in G)\n1st Lap Time: %.2fs', lapTime_1st), 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Lateral Acceleration (G)');
ylabel('Longitudinal Acceleration (G)');
zlabel('Velocity (m/s)');
legend('Location', 'best');
view(-30, 30);
hold off;
