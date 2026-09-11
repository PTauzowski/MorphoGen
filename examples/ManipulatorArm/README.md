# Robotic manipulator arm

Robust topology and shape optimisation of a multi-segment manipulator arm: SIMP and
stress-intensity formulations, linked and unlinked segment parametrisations, and worst-case
(adversarial β) configuration search over the arm's reachable poses.

**Publication:** in preparation —
[Overleaf project](https://www.overleaf.com/project/688de221e7936ceed901d5a6).
*TODO — replace with the DOI once published; an Overleaf URL is access-controlled, not a
citation.*

## Layout

| | |
|---|---|
| `test*.m`, `stage*.m`, `run*.m` | The study's drivers, 32 scripts |
| `HelperFunctions/` | 74 functions supporting them, including the five demoted from `design/` |
| `FilletAudit.txt` | Design note: why the joint bevels needed filleting, and how |

## Why the helpers live here

Five functions sat in the shared `design/` folder but were called only from this study:
`pullbackFullArmSensitivity`, `pullbackFullArmAverageIntensity`, `buildLinkedSensitivityMap`,
`SIMP_MMA_ReferenceModuleMultiLoadCompliance` and `solveSIMPVolumeComplianceMMA`. They were
moved here during the branch integration. Nothing outside this folder called them, so nothing
else could break — which is the test that decides where a file belongs.

## The fillet work

`FilletAudit.txt` records a diagnosis and a decision. The finding was that joint stress
concentration, not mid-body stress, sets the binding constraint: both configurations put their
global peak in the joint zone at the bevel interface, with Kt reaching 1.81× under worst-case β
against 1.32× nominal. The recommendation — node morphing onto a toroidal surface rather than
inserted fillet ring elements, at ρ ≈ 1–2 mm for a 4 mm wall — was implemented.
`ManipulatorModel3D` takes a `filletR` argument (0 = sharp), `armModelDefaults` sets it, and
`diagJointStressConcentration.m` case 4 measures the reduction.

The note also argues for promoting ρ to a design variable in a second phase, with the caveat
that the `constEndRing` / `constMiddleRing` elements are pinned at the same bevel faces the
fillet morphing moves. That part is not implemented.

## Note on `ManipulatorModel3D`

The arm's geometry generator stays in the shared `examples/models/` rather than moving here,
despite being 876 lines of largely arm-specific code. It has callers outside this study —
`examples/elasticity/solidProblems/TwistedCylinder/TwistedCylinder.m` here, and two
`Manipulator3D.m` examples on `develop` — so moving it would leave two same-named files
shadowing each other on the MATLAB path. It is a shared fixture that this study grew, and it is
reconciled as a content merge during integration rather than by a move.

## Running

Scripts assume the repository root is on the MATLAB path:

```matlab
addpath(genpath('<repo root>'));
```
