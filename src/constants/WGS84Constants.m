classdef (Abstract) WGS84Constants
    properties (Constant, GetAccess = public)
        EQUATORIAL_RADIUS   = 6378137.0;
        POLAR_RADIUS        = 6356752.314245
        ECCENTRICITY        = 0.0818191908425;
    end
end