function position_lla = positionEcef2Geodetic(position_ecef)
    % POSITIONECEF2GEODETIC - Convert Earth-Centered, Earth-Fixed (ECEF) Cartesian positions to geodetic coordinates on
    % the WGS-84 ellipsoid.
    %
    % Inputs:
    % - position_ecef:
    %   - (3, :) double.
    %   - The set of three-dimensional position vectors in ECEF coordinates [x, y, z]^T.
    %   - Units: [meters, meters, meters]^T.
    %
    % Outputs:
    % - position_lla:
    %   - (3 , :) double.
    %   - The set of three-dimensional position vectors in geodetic coordinates [lat, lon, alt]^T.
    %   - Units: [degrees, degrees, meters]^T.
    %
    % References:
    % - Groves, P. D. (2013). Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems (2nd ed.). 
    %   Artech House. ISBN 9781608070053.
    %
    % See also:
    %   POSITIONGEODETIC2ECEF
    arguments(Input)
        position_ecef(3, :) double
    end
    
    arguments(Output)
        position_lla(3, :) double
    end

    % Unpack the ECEF components [m].
    x = position_ecef(1, :);
    y = position_ecef(2, :);
    z = position_ecef(3, :);

    % WGS-84 ellipsoid parameters.
    equatorial_radius = WGS84Constants.EQUATORIAL_RADIUS;
    eccentricity      = WGS84Constants.ECCENTRICITY;
    
    % Parametric (reduced) latitude.
    zeta = atan2(z, (sqrt(1 - eccentricity^2) * sqrt(x.^2 + y.^2)));

    % Geodetic latitude [rad].
    latitude = atan2((z * sqrt(1 - eccentricity^2) + eccentricity^2 * equatorial_radius * sin(zeta).^3), ...
        (sqrt(1 - eccentricity^2) * (sqrt(x.^2 + y.^2) - eccentricity^2 * equatorial_radius * cos(zeta).^3)));

    % Geodetic longitude, measured east from the prime meridian [rad].
    longitude = atan2(y, x);

    % Height above the ellipsoid [m]. Valid at all latitudes, including the poles.
    altitude = sqrt(x.^2 + y.^2) .* cos(latitude) + z .* sin(latitude) ...
        - equatorial_radius .* sqrt(1 - eccentricity^2 .* sin(latitude).^2);

    % Pack the output, converting angles to degrees.
    position_lla = [
        rad2deg(latitude); 
        rad2deg(longitude); 
        altitude
    ];
end