function [x_rs, y_rs] = resamplePerpendicularBounds(x_c, y_c, x_bound, y_bound, dxc, dyc, dLc, offset)
%resamplePerpendicularBounds Resamples inner or outer boundary limits.
% Enforces that lines connecting the boundary strictly intersect 
% the centerline perpendicularly.
%
%   INPUTS:
%       x_c, y_c     - Coordinates of the centerline.
%       x_bound, y_bound - Original boundary coordinates. 
%       dxc, dyc     - Gradients of the centerline.
%       dLc          - Hypotenuse of the centerline gradients.
%       offset       - Maximum expected static radial offset constraint.
%
%   OUTPUTS:
%       x_rs, y_rs   - The recalculated perpendicular boundary arrays.

    arguments
        x_c (1,:) double
        y_c (1,:) double
        x_bound (1,:) double
        y_bound (1,:) double
        dxc (1,:) double
        dyc (1,:) double
        dLc (1,:) double
        offset (1,1) double
    end

    N_track = length(x_c);
    x_rs = zeros(1, N_track);
    y_rs = zeros(1, N_track);

    % Define a segment spanning across both sides of the centerline
    offset = abs(offset); % Ensure positive span
    x_g1 = (-offset .* dyc ./ dLc) + x_c;
    y_g1 =  (offset .* dxc ./ dLc) + y_c;
    x_g2 = (offset .* dyc ./ dLc) + x_c;
    y_g2 = (-offset .* dxc ./ dLc) + y_c;

    for i = 1:N_track
        % Calculate geometric intersection with true physical boundary crossing the centerline
        [xi, yi] = polyxpoly([x_g1(i) x_g2(i)], [y_g1(i) y_g2(i)], x_bound, y_bound);
        
        if ~isempty(xi)
            % If multiple intersections occur, find the shortest distance from centerline
            d = sqrt((xi - x_c(i)).^2 + (yi - y_c(i)).^2);
            idx = find(d == min(d), 1);
            x_rs(i) = xi(idx);
            y_rs(i) = yi(idx);
        else
            % Fallback to nearest point on the original unconstrained physical boundary
            d = sqrt((x_bound - x_c(i)).^2 + (y_bound - y_c(i)).^2);
            idx = find(d == min(d), 1);
            x_rs(i) = x_bound(idx);
            y_rs(i) = y_bound(idx);
        end
    end
end
