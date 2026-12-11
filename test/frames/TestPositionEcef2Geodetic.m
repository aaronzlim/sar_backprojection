classdef TestPositionEcef2Geodetic < matlab.unittest.TestCase

    methods (Test)
        function testAtNullIsland(test)
            % Test at Null Island on the ellipsoid.
            position_ecef = transpose([WGS84Constants.EQUATORIAL_RADIUS, 0, 0]);

            position_geodetic_actual = positionEcef2Geodetic(position_ecef);
            position_geodetic_expected = transpose([0, 0, 0]);

            test.verifyEqual(position_geodetic_actual, position_geodetic_expected);

            % Test at Null Island above the ellipsoid.
            height = 10000;
            position_ecef = transpose([WGS84Constants.EQUATORIAL_RADIUS + height, 0, 0]);

            position_geodetic_actual = positionEcef2Geodetic(position_ecef);
            position_geodetic_expected = transpose([0, 0, height]);

            test.verifyEqual(position_geodetic_actual, position_geodetic_expected);
        end

        function testAlongECEFYAxis(test)
            % Test along ECEF Y Axis on the ellipsoid.
            position_ecef = transpose([0, WGS84Constants.EQUATORIAL_RADIUS, 0]);

            position_geodetic_actual = positionEcef2Geodetic(position_ecef);
            position_geodetic_expected = transpose([0, 90, 0]);

            test.verifyEqual(position_geodetic_actual, position_geodetic_expected);

            % Test along ECEF Y Axis above the ellipsoid.
            height = 10000;
            position_ecef = transpose([0, WGS84Constants.EQUATORIAL_RADIUS + height, 0]);

            position_geodetic_actual = positionEcef2Geodetic(position_ecef);
            position_geodetic_expected = transpose([0, 90, height]);

            test.verifyEqual(position_geodetic_actual, position_geodetic_expected);
        end

        function testAtPoles(test)
            % Test at North pole.
            position_ecef = transpose([0, 0, WGS84Constants.POLAR_RADIUS]);

            position_geodetic_actual = positionEcef2Geodetic(position_ecef);
            position_geodetic_expected = transpose([90, 0, 0]);

            test.verifyEqual(position_geodetic_actual, position_geodetic_expected, "AbsTol", 1e-6);

            % Test at South pole.
            position_ecef = transpose([0, 0, -WGS84Constants.POLAR_RADIUS]);

            position_geodetic_actual = positionEcef2Geodetic(position_ecef);
            position_geodetic_expected = transpose([-90, 0, 0]);

            test.verifyEqual(position_geodetic_actual, position_geodetic_expected, "AbsTol", 1e-6);
        end

        function testMatrixSizing(test)
            % Test size is accepted and same size is passed out.
            position_ecef = [
                transpose([WGS84Constants.EQUATORIAL_RADIUS, 0, 0]), ...
                transpose([WGS84Constants.EQUATORIAL_RADIUS, 0, 0]), ...
                transpose([WGS84Constants.EQUATORIAL_RADIUS, 0, 0]), ...
                transpose([WGS84Constants.EQUATORIAL_RADIUS, 0, 0]), ...
            ];

            position_geodetic_actual = positionEcef2Geodetic(position_ecef);
            test.verifyEqual(position_geodetic_actual, zeros(3, 4));

            % Test size is not accepted.
            position_ecef = transpose(position_ecef);
            test.verifyError(@() positionEcef2Geodetic(position_ecef), "MATLAB:validation:IncompatibleSize");
        end

    end

end