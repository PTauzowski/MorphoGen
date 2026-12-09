classdef TestManipulatorArmMesh < matlab.unittest.TestCase
    % The assembled arm must be one closed tube carrying the requested tip
    % force, whatever the joint angles. A thick wall keeps the mesh small.

    properties (TestParameter)
        betas = struct( ...
            'bending',   [0 0 0 180 180 180 180], ...
            'torsion',   [0 45 45 45 270 180 180], ...
            'shear',     [0 0 180 0 180 180 180], ...
            'curled',    [0 0 0 0 0 0 0], ...
            'arbitrary', [0 17.3 211.4 98.6 301.9 142.2 63.7]);
    end

    methods (TestClassSetup)
        function addLibrary(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root, 'IncludingSubfolders', true));
        end
    end

    methods (Test)
        function armIsClosedAndLoaded(testCase, betas)
            Pz = 100;
            m = ManipulatorModel3D(2.0e9, 0.35, 0.15, 0.14, 0.11, 15, 1, 22.5, betas, ShapeFunctionH8, true, Pz);
            X = m.mesh.nodes;

            testCase.verifyEqual(size(unique(round(X * 1e6), 'rows'), 1), size(X, 1), ...
                'coincident nodes: a seam is open');

            % an element connected to a wrong node spans the tube
            d2 = zeros(size(m.elems));
            for c = 1:3
                x = reshape(X(m.elems, c), size(m.elems));
                d2 = d2 + (x - mean(x, 2)).^2;
            end
            testCase.verifyLessThan(sqrt(max(d2, [], 'all')), 0.05, 'element connected to a wrong node');

            % 1 %: the loaded face is a polygon with few sides, not an ellipse
            testCase.verifyEqual(sum(m.analysis.Pnodal, 1), [0 0 -Pz], 'AbsTol', 0.01 * Pz, 'tip force');
        end
    end
end
