# Beam vibrations and buckling

Topology optimisation with eigenvalue constraints — natural frequency and linear buckling.
Developed on the `Vibrations` branch, which also carries the earlier `Buckling` and
`CASXsubmission` work as ancestors.

**Publication:** *TODO — paper and DOI.* Two studies are recorded here; see the note on
`Buckling/` below if they belong to different papers.

## Layout

| | |
|---|---|
| `*.m`, `*.json` at this level | The beam study: self-weight topology optimisation of beams and a building, plus the `BeamFromPaper*` reproductions |
| `Buckling/` | The buckling study — cantilever and manipulator-arm buckling-constrained optimisation |
| `fromPaper/` | Literature reproductions used to validate the frequency formulation: `Olhoff/`, `Yuksel/`, `Huang/` |
| `beam_results_const/`, `building_results/`, `selfWeight_passiveHeight3/` | Result archives from the runs behind the paper |

`Buckling/` was assembled from two places the work had been left in — five drivers under
`examples/topologyOpt/tests/` and three arm-buckling files under
`examples/topologyOpt/ManipulatorArm/`. The second path is why the integration recorded
modify/delete conflicts against `CAS_Arm`, which deleted it when relocating its own arm study.
Folding them in here does not remove those conflicts — it makes their resolution obvious: keep
this copy, because the other side deleted a file it had moved, not one it had abandoned.

## Library capability this study added

`LinearStability`, `LinearNaturalVibration`, `ElasticHarmonicVibrations`,
`SecondOrderDynamicElasticityWeighted`, and the geometry-letter shape-function naming adopted
repository-wide as decision D8.

## Running

Scripts assume the repository root is on the MATLAB path:

```matlab
addpath(genpath('<repo root>'));
```
