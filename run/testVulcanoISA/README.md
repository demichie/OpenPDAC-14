# testVulcanoISA

Simulate the three-dimensional phreatic explosion of [testVulcano](../testVulcano/README.md)
in a resting atmosphere. The International Standard Atmosphere (ISA) sets
temperature as a function of elevation and pressure at the **actual mesh roof**.
OpenPDAC solves for pressure inside the domain with its gas equation of state
and the gas composition from the base case. This is a no-wind reference for
[testVulcanoERA5](../testVulcanoERA5/README.md).

## Requirements

Use OpenFOAM Foundation 14 (double precision, 32-bit labels), OpenPDAC,
the matching `topoGrid`, MPI, `unzip` and the repository's `OpenPDACconda`
environment. Install FFmpeg for videos. Keep the sibling `testVulcano`
directory in place. No weather service account is needed.

## Quick start

From the repository root, with OpenFOAM loaded and OpenPDAC built:

```bash
conda activate OpenPDACconda
cd run/testVulcanoISA
./Allrun
```

Edit `geometryParameters` before meshing. The file `atmosphereDict` supplies
the following entries to `PIMPLE.atmosphericInitialisation` in both stages.

```cpp
type static;
profile ISA;
```

Inspect the `ISA roof` line in `log.foamRun0` for elevation (m), temperature
(K) and pressure (Pa). Terrain deformation can move the roof relative to the
height specified in the block mesh.

## Step-by-step workflow

Instead of `./Allrun`, run the stages separately to inspect the results.

| Command | Operation and checks |
| --- | --- |
| `./01_run_meshing.sh` | Read the shared inputs, extract `../testVulcano/constant/DEM/dsm.zip` locally, smooth the crater, then run `blockMesh`, `createZones`, `topoGrid` and `checkMesh`. Inspect `log.checkMesh`. |
| `./02_run_fieldInitialization.sh` | Initialize gas alone at time zero. Save the reference fields, open the lateral and upper boundaries, set the crater state and decompose the case. See `log.foamRun0` and `log.setFields`. |
| `./03_run_simulation.sh` | Run the transient explosion in parallel and analyze `log.foamRun`. The two ballistic injectors start at the first physical step. |
| `./04_run_postprocessing.sh` | Render isosurfaces and prepare VTK time series for ParaView from `postProcessing/`. |

Meshing and initialization are serial. Allow enough memory for the whole
mesh. The transient defaults to eight ranks and 60 s. To change these, edit
`system/decomposeParDict` and `system/controlDict.run` **after stage 1 and
before stage 2**. The case uses face momentum by default. To use cell
momentum set `faceMomentum no;` in both `system/fvSolution.init` and
`system/fvSolution.run` at the same point.

The crater starts at 5 MPa, 523 K and particle volume fraction 0.4. The
surrounding atmosphere retains its initialized fields. Incoming gas uses
the local atmospheric values and carries no particles. The plume can leave
through the sides and roof. Keep `baseHydroP` and `baseHydroRho` with the
case. See the [initialization guide](../../docs/model/hydrostatic.md).

## Cleaning and repeating a run

Save any results and local dictionary edits first. `./Allclean` deletes
the generated `system/`, `constant/`, `0/`, processor directories, logs
and post-processing output. It preserves the input files at the case root
and leaves the original Vulcano case untouched.
