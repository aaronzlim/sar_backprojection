classdef TestPositionGeodetic2Ecef < matlab.unittest.TestCase
    % TESTPOSITIONGEODETIC2ECEF - Unit tests for positionGeodetic2Ecef.

    properties (Constant)
        EquatorialRadius = 6378137.0;         % [m]
        PolarRadius      = 6356752.314245244; % [m]
        Tolerance        = 1e-6;              % [m]
        ToolboxTolerance = 1e-5;              % [m]
    end

    properties (TestParameter)
        % Each case is {lla, expected ecef}.
        cardinal_point = struct( ...
            'PrimeMeridian', {{[  0;    0; 0], [ 6378137.0;         0;                 0]}}, ...
            'East90',        {{[  0;   90; 0], [         0;  6378137.0;                 0]}}, ...
            'AntiMeridian',  {{[  0;  180; 0], [-6378137.0;         0;                 0]}}, ...
            'West90',        {{[  0;  -90; 0], [         0; -6378137.0;                 0]}}, ...
            'NorthPole',     {{[ 90;    0; 0], [         0;         0;  6356752.314245244]}}, ...
            'SouthPole',     {{[-90;    0; 0], [         0;         0; -6356752.314245244]}});
    end

    methods (Test)
        function testCardinalPoints(test_case, cardinal_point)
            actual = positionGeodetic2Ecef(cardinal_point{1});
            test_case.verifyEqual(actual, cardinal_point{2}, 'AbsTol', test_case.Tolerance);
        end

        function testAltitudeAddsRadiallyAtEquator(test_case)
            actual   = positionGeodetic2Ecef([0; 0; 1000]);
            expected = [test_case.EquatorialRadius + 1000; 0; 0];
            test_case.verifyEqual(actual, expected, 'AbsTol', test_case.Tolerance);
        end

        function testAltitudeAddsRadiallyAtPole(test_case)
            actual   = positionGeodetic2Ecef([90; 0; 1000]);
            expected = [0; 0; test_case.PolarRadius + 1000];
            test_case.verifyEqual(actual, expected, 'AbsTol', test_case.Tolerance);
        end

        function testHemisphereSymmetry(test_case)
            north = positionGeodetic2Ecef([ 35; -106; 1500]);
            south = positionGeodetic2Ecef([-35; -106; 1500]);
            test_case.verifyEqual(south, north .* [1; 1; -1], 'AbsTol', test_case.Tolerance);
        end

        function testLongitudeWrapsAt360(test_case)
            actual   = positionGeodetic2Ecef([35; 360 - 106; 1500]);
            expected = positionGeodetic2Ecef([35;      -106; 1500]);
            test_case.verifyEqual(actual, expected, 'AbsTol', test_case.Tolerance);
        end

        function testVectorizedMatchesPerColumn(test_case)
            position_lla = test_case.randomLla(10);
            actual       = positionGeodetic2Ecef(position_lla);

            test_case.verifySize(actual, [3, 10]);
            for k = 1:size(position_lla, 2)
                test_case.verifyEqual(actual(:, k), positionGeodetic2Ecef(position_lla(:, k)), ...
                    'AbsTol', test_case.Tolerance);
            end
        end

        function testEmptyInputReturnsEmpty(test_case)
            test_case.verifySize(positionGeodetic2Ecef(zeros(3, 0)), [3, 0]);
        end

        function testRejectsWrongNumberOfRows(test_case)
            test_case.verifyError(@() positionGeodetic2Ecef([0; 0]), 'MATLAB:validation:IncompatibleSize');
        end

        function testMatchesLla2ecef(test_case)
            position_lla = test_case.randomLla(1000);
            expected     = transpose(lla2ecef(transpose(position_lla)));
            actual       = positionGeodetic2Ecef(position_lla);
            test_case.verifyEqual(actual, expected, 'AbsTol', test_case.ToolboxTolerance);
        end

        function testMatchesLla2ecefNearPoles(test_case)
            position_lla = [ 89.9999,  -89.9999,  89.99999999;
                             45,       -120,      10;
                             100,       5000,     0];
            expected = transpose(lla2ecef(transpose(position_lla)));
            actual   = positionGeodetic2Ecef(position_lla);
            test_case.verifyEqual(actual, expected, 'AbsTol', test_case.ToolboxTolerance);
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
    end
end