function [x, y, z] = enu2ecef_wgs84(e, n, u, lat0_deg, lon0_deg, h0)
    % 1. Convert the reference center point (Lat0, Lon0, h0) to ECEF
    [x0, y0, z0] = lla2ecef_wgs84(lat0_deg, lon0_deg, h0);
    
    % 2. Compute rotation matrix elements from ENU to ECEF
    lat0 = deg2rad(lat0_deg);
    lon0 = deg2rad(lon0_deg);
    
    sin_lat = sin(lat0);
    cos_lat = cos(lat0);
    sin_lon = sin(lon0);
    cos_lon = cos(lon0);
    
    % 3. Rotate ENU offsets and translate by reference ECEF origin
    x = x0 + (-sin_lon .* e) + (-sin_lat * cos_lon .* n) + (cos_lat * cos_lon .* u);
    y = y0 + ( cos_lon .* e) + (-sin_lat * sin_lon .* n) + (cos_lat * sin_lon .* u);
    z = z0 + (       0 .* e) + (          cos_lat .* n) + (          sin_lat .* u);
end