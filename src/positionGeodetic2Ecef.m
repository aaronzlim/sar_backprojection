function position_ecef = positionGeodetic2Ecef(position_lla)
    % POSITIONGEODETIC2ECEF - 
    %
    % INPUTS:
    % - position_lla:
    %   - (3 , :) double.
    %   - The set of three-dimensional position vectors in geodetic coordinates.
    % OUTPUTS:
    % - position_ecef:
    %   - (3, :) double.
    %   - The set of three-dimensional position vectors in ECEF coordinates.
    arguments(Input)
        position_lla(3, :) double
    end

    arguments(Output)
        position_ecef(3, :)
    end

    latitude  = deg2rad(position_lla(1, :));
    longitude = deg2rad(position_lla(2, :));
    altitude  = position_lla(3, :);

    equitorial_radius = 6378137.0;
    eccentricity      = 0.0818191908425;
    transverse_radius = equitorial_radius ./ (sqrt(1 - eccentricity^2 .* sin(latitude) .* sin(latitude)));

    x = (transverse_radius + altitude) .* cos(latitude) .* cos(longitude);
    y = (transverse_radius + altitude) .* cos(latitude) .* sin(longitude);
    z = ((1 - eccentricity^2) * transverse_radius + altitude) .* sin(latitude);

    position_ecef = [x;
                     y;
                     z];
end