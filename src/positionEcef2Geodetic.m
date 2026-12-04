function position_lla = positionEcef2Geodetic(position_ecef)
    % POSITIONECEF2GEODETIC - 
    %
    % INPUTS:
    % - position_ecef:
    %   - (3, :) double.
    %   - The set of three-dimensional position vectors in ECEF coordinates.
    % OUTPUTS:
    % - position_lla:
    %   - (3 , :) double.
    %   - The set of three-dimensional position vectors in geodetic coordinates.
    arguments(Input)
        position_ecef(3, :) double
    end
    
    arguments(Output)
        position_lla(3, :) double
    end

    x = position_ecef(1, :);
    y = position_ecef(2, :);
    z = position_ecef(3, :);

    equitorial_radius = 6378137.0;
    eccentricity      = 0.0818191908425;
    
    zeta = atan2(z, (sqrt(1 - eccentricity^2) * sqrt(x^2 + y^2)));

    latitude = atan2((z * sqrt(1 - eccentricity^2) + eccentricity^2 * equitorial_radius * sin(zeta)^3), ...
        (sqrt(1 - eccentricity^2) * (sqrt(x^2 + y^2) - eccentricity^2 * equitorial_radius * cos(zeta)^3)));

    transverse_radius = equitorial_radius ./ (sqrt(1 - eccentricity^2 .* sin(latitude) .* sin(latitude)));

    longitude = atan2(y, x);

    altitude  = sqrt(x^2 + y^2) / cos(latitude) - transverse_radius;

    position_lla = [rad2deg(latitude);
                    rad2deg(longitude);
                    altitude ];
end