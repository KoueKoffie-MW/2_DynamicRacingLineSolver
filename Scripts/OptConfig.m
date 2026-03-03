classdef OptConfig
    %OptConfig Configuration class for DynamicRacingLineSolver calculations.
    %   This object holds all constant parameters used to calculate
    %   the optimal racing line and velocity profile.

    properties
        % --- File Settings ---
        trackName (1,:) char = 'ThunderHill'
        outputFolder (1,:) char
        outputName (1,:) char
        
        flipDirection (1,1) double {mustBeMember(flipDirection, [0, 1])} = 0
        clockWiseDirection (1,:) char = 'clockwise'
        
        % --- Vehicle Settings ---
        m (1,1) double = 310                 % Mass of vehicle [kg]
        max_vel (1,1) double = 83.333        % Maximum velocity [m/s] (300 km/h)
        offset3 (1,1) double = 1.903         % Vehicle width [m]
        abmax (1,1) double = 8.7103          % Min acceleration (m/s^2)
        anmax (1,1) double = 13.786          % Max cornering acceleration (m/s^2)
        atmax (1,1) double = 4.6126          % Max acceleration (m/s^2)
        drag_acc (1,1) double = 0.00072397   % Drag deceleration
        
        % --- Dynamic Aero & Power Settings ---
        P_max (1,1) double = 124000;         % Max electric motor power [Watts]
        k_df  (1,1) double = 0.001;          % Downforce grip coefficient
        k_drag (1,1) double;                 % Drag coefficient [Calculated]

        % --- Driver Settings ---
        HighSpeed_agressiveness (1,1) double = 0.3298
        slight_turn_aggresiveness (1,1) double = 0.00013351
        
        % --- Process Settings ---
        Triangulation_numberOfSegments (1,1) double {mustBeGreaterThan(Triangulation_numberOfSegments, 0)} = 3
    end
    
    methods
        function obj = OptConfig(trackNameIn)
            %OptConfig Construct an instance of this class
            if nargin > 0
                obj.trackName = trackNameIn;
            end
            
            % Derive dynamic drag required to force acceleration to 0 at v_max
            at_power_vmax = (obj.P_max / obj.m) / obj.max_vel; 
            obj.k_drag = at_power_vmax / (obj.max_vel^2); 
            
            % Derive output name and explicit root folder structure
            obj.outputName = [obj.trackName, '_Opt'];
            obj.outputFolder = fullfile(fileparts(mfilename('fullpath')), '..', 'Output');
        end
        
        % Dependent getters for offset bounds
        function offset1 = get.offset1(obj)
            offset1 = [-0.5 0.5] * obj.offset3;
        end
        function offset2 = get.offset2(obj)
            offset2 = [0.5 -0.5] * obj.offset3;
        end
    end

    properties (Dependent)
        offset1 (1,2) double
        offset2 (1,2) double
    end
end
