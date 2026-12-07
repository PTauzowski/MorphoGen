classdef TestWoodburyOptimiser < matlab.unittest.TestCase
%TESTWOODBURYOPTIMISER Woodbury reanalysis inside the stress-intensity optimiser.
%
%   TestWoodburyReanalysis covers the algebra. This checks that the optimiser
%   reaches it: a failure there is caught and replaced by a direct solve, so a
%   broken path gives correct topologies and only a warning.

    methods (TestClassSetup)
        function addRepoToPath(testCase)
            here = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture( ...
                matlab.unittest.fixtures.PathFixture(here, 'IncludingSubfolders', true));
        end
    end

    methods (Test)
        function reanalysisIsUsedAndMatchesTheDirectSolve(testCase)
            direct   = testCase.optimiser();
            woodbury = testCase.optimiser();
            woodbury.configureWoodburyReanalysis(true);
            for k = 1:4
                direct.updateDesign();
                woodbury.updateDesign();
            end
            testCase.verifyEqual(woodbury.x, direct.x, 'RelTol', 1e-6);
            history = woodbury.getWoodburyMonitorTable();
            testCase.verifyTrue(all(history.usedWoodbury(2:end)), ...
                'every step after the first must use the reanalysis');
        end
    end

    methods (Access = private)
        function topOpt = optimiser(~)
            sf = ShapeFunctionQ4;
            mesh = Mesh();
            elems = mesh.addRectMesh2D(0, 0, 4, 1, 24, 6, sf.pattern);
            mat = PlaneStressMaterial('mat');
            mat.setElasticIzo(1.0E5, 0.3);
            fe = PlaneStressElem(sf, elems);
            fe.props.h = 1;
            fe.setMaterial(mat);
            analysis = LinearElasticity(fe, mesh, false);
            analysis.fixNodes(Selector(@(p) abs(p(:,1)) < 1e-6), ["ux" "uy"]);
            analysis.loadClosestNode([4 0.5], ["ux" "uy"], [0 -1]);
            topOpt = StressIntensityTopologyOptimizationVol(0.3, analysis, 0.005, 3, 0.5, true);
        end
    end
end
