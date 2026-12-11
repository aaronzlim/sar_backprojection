function position_ecef = positionGeodetic2Ecef(position_lla)
    % POSITIONGEODETIC2ECEF - Convert geodetic positions to Earth-Centered, Earth-Fixed (ECEF) Cartesian coordinates on
    % the WGS-84 ellipsoid.
    %
    % Inputs:
    % - position_lla:
    %   - (3, :) double.
    %   - The set of three-dimensional position vectors in geodetic coordinates [lat, lon, alt]^T.
    %   - Units: [degrees, degrees, meters]^T.
    %
    % Outputs:
    % - position_ecef:
    %   - (3, :) double.
    %   - The set of three-dimensional position vectors in ECEF coordinates [x, y, z]^T.
    %   - Units: [meters, meters, meters]^T.
    %
    % References:
    % - Groves, P. D. (2013). Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems (2nd ed.). 
    %   Artech House. ISBN 9781608070053.
    %
    % See also:
    %   POSITIONECEF2GEODETIC
    arguments(Input)
        position_lla(3, :) double
    end

    arguments(Output)
        position_ecef(3, :) double
    end

    % Unpack the geodetic components, converting angles to radians.
    latitude  = deg2rad(position_lla(1, :));
    longitude = deg2rad(position_lla(2, :));
    altitude  = position_lla(3, :);

    % WGS-84 ellipsoid parameters.
    equatorial_radius = WGS84Constants.EQUATORIAL_RADIUS;
    eccentricity      = WGS84Constants.ECCENTRICITY;

    % Prime vertical (transverse) radius of curvature at each latitude [m].
    transverse_radius = equatorial_radius ./ (sqrt(1 - eccentricity^2 .* sin(latitude) .* sin(latitude)));

    % ECEF components [m]
    x = (transverse_radius + altitude) .* cos(latitude) .* cos(longitude);
    y = (transverse_radius + altitude) .* cos(latitude) .* sin(longitude);
    z = ((1 - eccentricity^2) * transverse_radius + altitude) .* sin(latitude);

    % Pack the output.
    position_ecef = [x;
                     y;
                     z];
end