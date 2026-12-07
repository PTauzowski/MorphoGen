classdef TestElementWeights < matlab.unittest.TestCase
%TESTELEMENTWEIGHTS solve(x) scales the stiffness of every element type (D10).
%
%   A scalar weight c means c for every element, so displacements scale by 1/c.

    methods (TestClassSetup)
        function addRepoToPath(testCase)
            here = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture( ...
                matlab.unittest.fixtures.PathFixture(here, 'IncludingSubfolders', true));
        end
    end

    methods (Test)
        function scalarWeightAppliesToEveryElement(testCase)
            for isConst = [false true]
                full   = testCase.plane(isConst).solve(1);
                scalar = testCase.plane(isConst).solve(0.5);
                vector = testCase.plane(isConst).solve(0.5 * ones(8, 1));
                testCase.verifyEqual(scalar, 2 * full, 'RelTol', 1e-9, 'AbsTol', 1e-12);
                testCase.verifyEqual(scalar, vector, 'RelTol', 1e-9, 'AbsTol', 1e-12);
            end
        end

        function solveReturnsTheGlobalVector(testCase)
            analysis = testCase.plane(false);
            [q, ~] = analysis.solve(1);
            testCase.verifySize(q, [analysis.getTaskDim() 1]);
            testCase.verifyEqual(analysis.fromFEMVector(q), analysis.qnodal);
        end

        function frame2DMatchesTheCantileverFormula(testCase)
            % P*l^3/(3*E*J) for a tip load normal to the beam, at any angle.
            for angle = [0 pi/6 pi/2]
                [analysis, tip, n] = testCase.frame2D(angle);
                analysis.solve();
                testCase.verifyEqual(analysis.qnodal(tip, 1:2) * n', 2^3 / (3 * 100 * 0.5), 'RelTol', 1e-8);
            end
        end

        function frame2DAppliesTheWeight(testCase)
            a = testCase.frame2D(pi/6);
            b = testCase.frame2D(pi/6);
            testCase.verifyEqual(b.solve([0.5; 0.5]), 2 * a.solve(), 'RelTol', 1e-8, 'AbsTol', 1e-12);
        end

        function frame3DAppliesTheWeight(testCase)
            a = testCase.frame3D();
            b = testCase.frame3D();
            testCase.verifyEqual(b.solve([0.5; 0.5]), 2 * a.solve(), 'RelTol', 1e-8, 'AbsTol', 1e-15);
        end

        function frame3DForcesBalanceTheLoadForAnyWeight(testCase)
            % Statically determinate: internal forces must not depend on x.
            a = testCase.frame3D();
            b = testCase.frame3D();
            x = [0.3; 0.8];
            a.solve();
            b.solve(x);
            expected = a.felems{1}.computeResults(a.mesh.nodes, a.qnodal);
            actual   = b.felems{1}.computeResults(b.mesh.nodes, b.qnodal, x);
            testCase.verifyEqual(actual, expected, 'AbsTol', 1e-6 * max(abs(expected(:))));
        end
    end

    methods (Access = private)
        function analysis = plane(~, isConst)
            sf = ShapeFunctionQ4;
            mesh = Mesh();
            elems = mesh.addRectMesh2D(0, 0, 4, 2, 4, 2, sf.pattern);
            mat = PlaneStressMaterial('mat');
            mat.setElasticIzo(1.0E3, 0.3);
            fe = PlaneStressElem(sf, elems);
            fe.props.h = 1;
            fe.setMaterial(mat);
            analysis = LinearElasticity(fe, mesh, isConst);
            analysis.fixNodes(Selector(@(p) abs(p(:,1)) < 1e-6), ["ux" "uy"]);
            analysis.loadClosestNode([4 1], ["ux" "uy"], [0 -1]);
        end

        function [analysis, tip, n] = frame2D(~, angle)
            t = [cos(angle) sin(angle)];
            n = [-sin(angle) cos(angle)];
            mesh = Mesh();
            mesh.nodes = [0; 1; 2] * t;
            fe = Frame2D([1 2; 2 3]);
            fe.E = 100; fe.A = 1; fe.J = 0.5;
            analysis = LinearElasticity(fe, mesh);
            analysis.fixClosestNode([0 0], ["ux" "uy" "fiz"], [0 0 0]);
            analysis.loadClosestNode(2 * t, ["ux" "uy"], n);
            tip = 3;
        end

        function analysis = frame3D(~)
            mesh = Mesh();
            mesh.nodes = [0 0 0; 1 0 0; 2 0.5 0.3];
            analysis = LinearElasticity(Frame3D([1 2; 2 3], 2.0E5, 0.3, 0.1, 0.08), mesh);
            analysis.fixClosestNode([0 0 0], ["ux" "uy" "uz" "fix" "fiy" "fiz"], zeros(1, 6));
            analysis.loadClosestNode([2 0.5 0.3], ["ux" "uy" "uz"], [1 2 -3]);
        end
    end
end
