classdef TestPositionEcef2Geodetic < matlab.unittest.TestCase
    % TESTPOSITIONECEF2GEODETIC - Unit tests for positionEcef2Geodetic.

    properties (Constant)
        EquatorialRadius = 6378137.0;         % [m]
        PolarRadius      = 6356752.314245244; % [m]
        AngleTolerance   = 1e-8;              % [deg]
        AltitudeTolerance = 1e-3;             % [m]
    end

    properties (TestParameter)
        % Each case is {ecef, expected lla}.
        equator_point = struct( ...
            'PrimeMeridian', {{[ 6378137.0;          0; 0], [0;    0; 0]}}, ...
            'East90',        {{[         0;  6378137.0; 0], [0;   90; 0]}}, ...
            'AntiMeridian',  {{[-6378137.0;          0; 0], [0;  180; 0]}}, ...
            'West90',        {{[         0; -6378137.0; 0], [0;  -90; 0]}});
    end

    methods (Test)
        function testEquatorPoints(test_case, equator_point)
            actual = positionEcef2Geodetic(equator_point{1});
            test_case.verifyLla(actual, equator_point{2});
        end

        function testAltitudeAtEquator(test_case)
            actual = positionEcef2Geodetic([test_case.EquatorialRadius + 1000; 0; 0]);
            test_case.verifyLla(actual, [0; 0; 1000]);
        end

        function testBelowEllipsoidGivesNegativeAltitude(test_case)
            actual = positionEcef2Geodetic([test_case.EquatorialRadius - 100; 0; 0]);
            test_case.verifyLla(actual, [0; 0; -100]);
        end

        function testHemisphereSymmetry(test_case)
            north = positionEcef2Geodetic([-1497519.82;  -5007238.16;  3646463.61]);
            south = positionEcef2Geodetic([-1497519.82;  -5007238.16; -3646463.61]);
            test_case.verifyLla(south, north .* [-1; 1; 1]);
        end

        function testLongitudeRange(test_case)
            position_lla = positionEcef2Geodetic(test_case.randomEcef(1000));
            test_case.verifyGreaterThan(position_lla(2, :), -180);
            test_case.verifyLessThanOrEqual(position_lla(2, :), 180);
        end

        function testNearPoles(test_case)
            expected      = [89.9999, -89.9999; 45, -120; 100, 5000];
            position_ecef = lla2ecef(expected.')';
            test_case.verifyLla(positionEcef2Geodetic(position_ecef), expected);
        end

        function testVectorizedMatchesPerColumn(test_case)
            position_ecef = test_case.randomEcef(10);
            actual        = positionEcef2Geodetic(position_ecef);

            test_case.verifySize(actual, [3, 10]);
            for k = 1:size(position_ecef, 2)
                test_case.verifyLla(actual(:, k), positionEcef2Geodetic(position_ecef(:, k)));
            end
        end

        function testEmptyInputReturnsEmpty(test_case)
            test_case.verifySize(positionEcef2Geodetic(zeros(3, 0)), [3, 0]);
        end

        function testRejectsWrongNumberOfRows(test_case)
            test_case.verifyError(@() positionEcef2Geodetic([0; 0]), 'MATLAB:validation:IncompatibleSize');
        end

        function testRoundTripWithGeodetic2Ecef(test_case)
            expected = test_case.randomLla(1000);
            actual   = positionEcef2Geodetic(positionGeodetic2Ecef(expected));
            test_case.verifyLla(actual, expected);
        end

        function testMatchesEcef2lla(test_case)
            position_ecef = test_case.randomEcef(1000);
            expected      = ecef2lla(position_ecef.')';
            actual        = positionEcef2Geodetic(position_ecef);
            test_case.verifyLla(actual, expected);
        end
    end

    methods (Access = private)
        function verifyLla(test_case, actual, expected)
            test_case.verifyEqual(actual(1:2, :), expected(1:2, :), 'AbsTol', test_case.AngleTolerance);
            test_case.verifyEqual(actual(3, :),   expected(3, :),   'AbsTol', test_case.AltitudeTolerance);
        end
    end

    methods (Static, Access = private)
        function position_lla = randomLla(n)
            stream    = RandStream('mt19937ar', 'Seed', 42);
            latitude  = -89.9 + 179.8 * rand(stream, 1, n);   % [deg]
            longitude = -180  + 360   * rand(stream, 1, n);   % [deg]
            altitude  = -500  + 100500 * rand(stream, 1, n);  % [m], up to 100 km
            position_lla = [latitude; longitude; altitude];
        end

        function position_ecef = randomEcef(n)
            position_ecef = lla2ecef(TestPositionEcef2Geodetic.randomLla(n).')';
        end
    end
end