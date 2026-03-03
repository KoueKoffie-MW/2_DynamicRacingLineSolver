function [ay_max, at_max, ab_max] = getDynamicGGV(v, optConfig, theta_incline, k_vertical, theta_bank, kappa)
%getDynamicGGV Evaluates the friction ellipse boundaries at velocity v factoring in 3D Track Dynamics.
%   Inputs:
%       v             - Current track velocity (m/s)
%       optConfig     - OptConfig class holding vehicle dynamic limits
%       theta_incline - Longitudinal Grade (rad, + Uphill) (Default 0)
%       k_vertical    - Vertical Curvature (rad/m, + Compression) (Default 0)
%       theta_bank    - Track Banking (rad, + Right side higher) (Default 0)
%       kappa         - Horizontal Curvature (rad/m, + Right hand turn) (Default 0)
%   Outputs:
%       ay_max        - Maximum possible lateral acceleration (m/s^2)
%       at_max        - Maximum possible forward acceleration (throttle limit or grip limited)
%       ab_max        - Maximum possible deceleration (braking)

    % Handle omitted optional array inputs natively
    if nargin < 3 || isnan(theta_incline), theta_incline = 0; end
    if nargin < 4 || isnan(k_vertical), k_vertical = 0; end
    if nargin < 5 || isnan(theta_bank), theta_bank = 0; end
    if nargin < 6 || isnan(kappa), kappa = 0; end

    g = 9.81;
    m = optConfig.m;
    
    % Static Baseline parameters from OptConfig
    % Assuming original `anmax`, `abmax`, `atmax` were calibrated at 1g flat load
    mu_lat = optConfig.anmax / g; 
    mu_brk = optConfig.abmax / g;
    mu_acc = optConfig.atmax / g;
    
    %% Base Physical Forces
    
    % 1. Aerodynamic Downforce & Drag
    F_aero_dz = optConfig.k_df * v^2 * m; % Normalize back to Force scale since k_df is in acceleration equivalents (m/s^2) inside config
    F_aero_drag = optConfig.k_drag * v^2 * m;

    % 2. Centripetal Force from Vertical Curvature (Weight Transfer)
    % Positive k_vertical means the car is driving INTO an incline (Compression = Heavier).
    F_z_dyn = m * v^2 * k_vertical;
    
    % 3. Total Normal Load (F_z)
    % Mass * gravity split by local pitch and roll.
    F_z_static = (m * g) * cos(theta_incline) * cos(theta_bank);
    F_z_total = max(F_z_static + F_aero_dz + F_z_dyn, 0); % Load cannot be negative (car is flying)
    
    % 4. Gravity Vectors (Longitudinal and Lateral biases)
    F_gx = (m * g) * sin(theta_incline); % Positive pulls car backwards (Uphill)
    
    % Bank sign alignment: 
    % Positive kappa = Right turn. Positive Bank = Right side higher (Banked Leftward).
    % If kappa > 0 (Turning Right) and Bank < 0 (Banked Rightward inward), gravity HELPS turning.
    % So lateral gravity 'pulling' into the corner is a positive offset to grip limit:
    F_gy = (m * g) * sin(theta_bank) * sign(kappa); 
    
    %% Compute Accelerations from Force Balance
    
    % -------------------------------------------------------------
    % Lateral (Cornering) Grip
    % -------------------------------------------------------------
    % Available Cornering Force = Total Load * Mu + Helpful Gravity Vector
    F_y_avail = F_z_total * mu_lat - F_gy;
    ay_max = max(F_y_avail / m, 0.0); % Covert back to Acceleration
    
    % -------------------------------------------------------------
    % Longitudinal Braking 
    % -------------------------------------------------------------
    % Braking limit = Load * Mu + Aero Drag + Uphill Gravity dragging the car back
    F_b_limit = (F_z_total * mu_brk) + F_aero_drag + F_gx;
    ab_max = max(F_b_limit / m, 0.0);
    
    % -------------------------------------------------------------
    % Longitudinal Acceleration (Throttle)
    % -------------------------------------------------------------
    % Propulsion limit = Load * Mu - Uphill Gravity
    F_t_traction = (F_z_total * mu_acc) - F_gx;
    
    % Throttle Power Limitation
    if v < 1
        at_power = optConfig.atmax; % Avoid infinite launch
    else
        at_power = (optConfig.P_max / m) / v; % Acceleration available from motor power
    end
    
    % Combined Forward Acceleration = Min(Traction, Power) - Drag - Gravity Penalty
    % Motor pushes forward, must fight Drag and Uphill Gravity.
    F_t_motor_avail = (at_power * m) - F_aero_drag - F_gx;

    at_max = min(F_t_traction/m, F_t_motor_avail/m);
    
    % Cap at top speed physically
    if v >= optConfig.max_vel
        at_max = 0;
    end
    at_max = max(at_max, 0); 
    
end
