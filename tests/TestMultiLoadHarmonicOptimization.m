classdef TestMultiLoadHarmonicOptimization < matlab.unittest.TestCase
%TESTMULTILOADHARMONICOPTIMIZATION The vibration study's alpha sweep (D3).
%
%   The study optimises for two harmonic load cases weighted by alphas. The
%   weights are the experiment: if they were ignored the sweep would still run
%   and every topology would be plausible, so assert that they matter.

    properties
        mesh
        fe
    end

    methods (TestClassSetup)
        function addRepoToPath(testCase)
            here = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture( ...
                matlab.unittest.fixtures.PathFixture(here, 'IncludingSubfolders', true));
            previous = get(0, 'DefaultFigureVisible');
            set(0, 'DefaultFigureVisible', 'off');
            testCase.addTeardown(@() set(0, 'DefaultFigureVisible', previous));
            testCase.addTeardown(@close, 'all');
        end
    end

    methods (TestMethodSetup)
        function buildCantilever(testCase)
            sf = ShapeFunctionQ4;
            testCase.mesh = Mesh();
            elems = testCase.mesh.addRectMesh2D(0, 0, 4, 1, 24, 6, sf.pattern);
            mat = PlaneStressMaterial('mat');
            mat.setElasticIzo(1.0E5, 0.3);
            mat.setMassIzoMatrix(2.0);
            testCase.fe = PlaneStressElem(sf, elems);
            testCase.fe.props.h = 1;
            testCase.fe.setMaterial(mat);
        end
    end

    methods (Test)
        function bothAggregationsRunOnHarmonicLoadCases(testCase)
            for aggregation = ["Max" "Av"]
                topOpt = testCase.optimiser(aggregation, [0.5 0.5], 0.8);
                evalc('[~, x] = topOpt.solve();');
                testCase.verifyLessThanOrEqual(sum(x) / numel(x), 0.8 + 1e-12);
                testCase.verifyTrue(all(isfinite(x)));
            end
        end

        function loadCaseWeightsChangeTheIntensities(testCase)
            for aggregation = ["Max" "Av"]
                uniform = testCase.optimiser(aggregation, [0.5 0.5], 0.8).computeAverageIntensities();
                skewed  = testCase.optimiser(aggregation, [0.9 0.1], 0.8).computeAverageIntensities();
                testCase.verifyGreaterThan(norm(uniform - skewed) / norm(uniform), 1e-3);
            end
        end
    end

    methods (Access = private)
        function topOpt = optimiser(testCase, aggregation, alphas, volumeFraction)
            analyses = [testCase.harmonic(1) testCase.harmonic(2)];
            create = str2func("StressIntensityMulti" + aggregation + "TopologyOptimization");
            topOpt = create(0.3, analyses, alphas, 0.005, 3, volumeFraction, true);
        end

        function analysis = harmonic(testCase, mode)
            analysis = ElasticHarmonicVibrations(testCase.fe, testCase.mesh, mode, false, true);
            analysis.fixNodes(Selector(@(p) abs(p(:,1)) < 1e-6), ["ux" "uy"]);
        end
    end
end
