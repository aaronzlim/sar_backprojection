classdef TestPositionGeodetic2Ecef < matlab.unittest.TestCase

    methods (Test)
        function testAtNullIsland(test)
            % Test at Null Island on the ellipsoid.
            position_geodetic = transpose([0, 0, 0]);

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);
            position_ecef_expected = transpose([WGS84Constants.EQUATORIAL_RADIUS, 0, 0]);
            test.verifyEqual(position_ecef_actual, position_ecef_expected);

            % Test at Null Island above the ellipsoid.
            height = 10000;
            position_geodetic = transpose([0, 0, height]);

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);
            position_ecef_expected = transpose([WGS84Constants.EQUATORIAL_RADIUS + height, 0, 0]);
            test.verifyEqual(position_ecef_actual, position_ecef_expected);

            % Test opposite of Null Island on the ellipsoid.
            position_geodetic = transpose([0, 180, 0]);

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);
            position_ecef_expected = transpose([-WGS84Constants.EQUATORIAL_RADIUS, 0, 0]);
            test.verifyEqual(position_ecef_actual, position_ecef_expected, "AbsTol", 1e-6);
        end

        function testAlongECEFYAxis(test)
            % Test along ECEF Y Axis on the ellipsoid.
            position_geodetic = transpose([0, 90, 0]);

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);
            position_ecef_expected = transpose([0, WGS84Constants.EQUATORIAL_RADIUS, 0]);
            test.verifyEqual(position_ecef_actual, position_ecef_expected, "AbsTol", 1e-6);

            % Test along ECEF Y Axis above the ellipsoid.
            height = 5000;
            position_geodetic = transpose([0, 90, height]);

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);
            position_ecef_expected = transpose([0, WGS84Constants.EQUATORIAL_RADIUS + height, 0]);
            test.verifyEqual(position_ecef_actual, position_ecef_expected, "AbsTol", 1e-6);

            % Test along ECEF Y Axis on the ellipsoid.
            position_geodetic = transpose([0, -90, 0]);

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);
            position_ecef_expected = transpose([0, -WGS84Constants.EQUATORIAL_RADIUS, 0]);
            test.verifyEqual(position_ecef_actual, position_ecef_expected, "AbsTol", 1e-6);

        end

        function testAtPoles(test)
            % Test at North pole.
            position_geodetic = transpose([90, 0, 0]);

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);
            position_ecef_expected = transpose([0, 0, WGS84Constants.POLAR_RADIUS]);
            test.verifyEqual(position_ecef_actual, position_ecef_expected, "AbsTol", 1e-6);

            % Test at South pole.
            position_geodetic = transpose([-90, 0, 0]);

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);
            position_ecef_expected = transpose([0, 0, -WGS84Constants.POLAR_RADIUS]);
            test.verifyEqual(position_ecef_actual, position_ecef_expected, "AbsTol", 1e-6);
        end

        function testMatrixSizing(test)
            % Test size is accepted and same size is passed out.
            position_geodetic = [
                transpose([0, 0, 0]), ...
                transpose([0, 180, 0]), ...
                transpose([90, 0, 1000]), ...
                transpose([0, -180, 1000])
            ];

            position_ecef_actual   = positionGeodetic2Ecef(position_geodetic);

            position_ecef_expected = [
                transpose([WGS84Constants.EQUATORIAL_RADIUS, 0, 0]), ...
                transpose([-WGS84Constants.EQUATORIAL_RADIUS, 0, 0]), ...
                transpose([0, 0, WGS84Constants.POLAR_RADIUS + 1000]), ...
                transpose([-WGS84Constants.EQUATORIAL_RADIUS - 1000, 0, 0]) ...
            ];

            test.verifyEqual(position_ecef_actual, position_ecef_expected, "AbsTol", 1e-6);

            % Test size is not accepted.
            position_geodetic = transpose(position_geodetic);
            test.verifyError(@() positionEcef2Geodetic(position_geodetic), "MATLAB:validation:IncompatibleSize");
        end

    end

end