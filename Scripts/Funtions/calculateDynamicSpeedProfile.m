function v_prof = calculateDynamicSpeedProfile(v_mcp, kappa_pad, ds, optConfig, v_start, v_end, incline_pad, kvert_pad, bank_pad)
%calculateDynamicSpeedProfile Runs forward/backward integration for dynamic limits
    
    N = length(v_mcp);
    v_prof = v_mcp; % Initialize with lateral geometric maximum

    % Apply start constraint (if provided)
    if ~isnan(v_start)
        v_prof(1) = min(v_prof(1), v_start);
    end

    % --- Forward Pass (Acceleration Limits) ---
    for i = 1:N-1
        [ay_max, at_max, ~] = getDynamicGGV(v_prof(i), optConfig, incline_pad(i), kvert_pad(i), bank_pad(i), kappa_pad(i));
        
        Ay = (v_prof(i)^2) * kappa_pad(i);
        Ay_ratio = min(abs(Ay) / ay_max, 1.0); 
        Ax_avail = at_max * sqrt(1 - Ay_ratio^2);
        
        v_accel = sqrt(v_prof(i)^2 + 2 * Ax_avail * ds(i));
        v_prof(i+1) = min(v_prof(i+1), v_accel);
    end

    % Apply end constraint (if provided)
    if ~isnan(v_end)
        v_prof(N) = min(v_prof(N), v_end);
    end

    % --- Backward Pass (Braking Limits) ---
    for i = N-1:-1:1
        [ay_max, ~, ab_max] = getDynamicGGV(v_prof(i+1), optConfig, incline_pad(i+1), kvert_pad(i+1), bank_pad(i+1), kappa_pad(i+1));
        
        Ay = (v_prof(i+1)^2) * kappa_pad(i+1);
        Ay_ratio = min(abs(Ay) / ay_max, 1.0);
        Ax_decel_avail = abs(ab_max) * sqrt(1 - Ay_ratio^2);
        
        v_brake = sqrt(v_prof(i+1)^2 + 2 * Ax_decel_avail * ds(i));
        v_prof(i) = min(v_prof(i), v_brake);
    end

    % 1 m/s floor to prevent inf time mapping
    v_prof = max(v_prof, 1.0); 
end
