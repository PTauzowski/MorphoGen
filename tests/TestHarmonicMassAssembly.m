classdef TestHarmonicMassAssembly < matlab.unittest.TestCase
%TESTHARMONICMASSASSEMBLY The uniform-mesh flag must not change the physics.
%
%   isMeshConst = true is a shortcut for meshes of identical elements. It once
%   returned the stiffness in place of the mass matrix, which made every
%   eigenvalue of the harmonic analysis equal to one without any error.

    properties
        mesh
        fe
        x
    end

    methods (TestClassSetup)
        function addRepoToPath(testCase)
            here = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture( ...
                matlab.unittest.fixtures.PathFixture(here, 'IncludingSubfolders', true));
        end
    end

    methods (TestMethodSetup)
        function buildCantilever(testCase)
            sf = ShapeFunctionQ4;
            testCase.mesh = Mesh();
            elems = testCase.mesh.addRectMesh2D(0, 0, 4, 1, 16, 4, sf.pattern);
            mat = PlaneStressMaterial('mat');
            mat.setElasticIzo(1.0E5, 0.3);
            mat.setMassIzoMatrix(2.0);
            testCase.fe = PlaneStressElem(sf, elems);
            testCase.fe.props.h = 1;
            testCase.fe.setMaterial(mat);
            testCase.x = linspace(0.3, 1, size(elems, 1))';
        end
    end

    methods (Test)
        function eigenvaluesDoNotDependOnTheUniformMeshFlag(testCase)
            general = testCase.harmonic(false);
            uniform = testCase.harmonic(true);
            general.solve(testCase.x);
            uniform.solve(testCase.x);
            testCase.verifyEqual(uniform.lambdas(1:5), general.lambdas(1:5), 'RelTol', 1e-8);
        end
    end

    methods (Access = private)
        function analysis = harmonic(testCase, isMeshConst)
            analysis = ElasticHarmonicVibrations(testCase.fe, testCase.mesh, 1, isMeshConst, true);
            analysis.fixNodes(Selector(@(p) abs(p(:,1)) < 1e-6), ["ux" "uy"]);
        end
    end
end
