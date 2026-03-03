function [ay_max, at_max, ab_max] = getDynamicGGV(v, optConfig)
%getDynamicGGV Evaluates the friction ellipse boundaries at velocity v
%   Inputs:
%       v          - Current track velocity (m/s)
%       optConfig  - OptConfig class holding vehicle dynamic limits
%   Outputs:
%       ay_max     - Maximum possible lateral acceleration (m/s^2)
%       at_max     - Maximum possible forward acceleration (throttle)
%       ab_max     - Maximum possible deceleration (braking)

    % 1. Lateral Grip: Increases quadratically with aerodynamic downforce
    ay_max = optConfig.anmax + (optConfig.k_df * v^2);
    
    % 2. Braking Deceleration: Augmented by aero grip and natural drag
    ab_max = optConfig.abmax + (optConfig.k_df * v^2) + (optConfig.k_drag * v^2);
    
    % 3. Throttle Acceleration: Motor power curve vs. Aerodynamic drag
    if v < 1
        at_power = optConfig.atmax; % Avoid division by zero at standing launch
    else
        % Power = Mass * Accel * Velocity => Accel = Power / (Mass * Velocity)
        at_power = (optConfig.P_max / optConfig.m) / v; 
    end
    
    % Available acceleration is bounded by available mechanical+aero traction OR motor power
    traction_limit = optConfig.atmax + (optConfig.k_df * v^2);
    at_max = min(traction_limit, at_power) - (optConfig.k_drag * v^2);
    
    % Cap at v_max (Acceleration hits absolute 0)
    if v >= optConfig.max_vel
        at_max = 0;
    end
    
    % Ensure forward accel doesn't become randomly negative due to drag model
    at_max = max(at_max, 0); 

end
