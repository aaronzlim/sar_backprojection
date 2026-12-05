function [x, y, z] = lla2ecef_wgs84(lat_deg, lon_deg, h)
    a = 6378137.0;              % WGS84 semi-major axis (m)
    f = 1 / 298.257223563;      % WGS84 flattening
    e2 = f * (2 - f);           % First eccentricity squared
    
    lat = deg2rad(lat_deg);
    lon = deg2rad(lon_deg);
    
    N = a ./ sqrt(1 - e2 * sin(lat).^2);
    
    x = (N + h) .* cos(lat) .* cos(lon);
    y = (N + h) .* cos(lat) .* sin(lon);
    z = (N .* (1 - e2) + h) .* sin(lat);
end