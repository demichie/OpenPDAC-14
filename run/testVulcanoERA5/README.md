# testVulcanoERA5

Simulate the three-dimensional phreatic explosion of [testVulcano](../testVulcano/README.md)
in an atmosphere initialized from **one user-selected ERA5 analysis**. The
boundary reference is held constant during the explosion. Compare with
[testVulcanoISA](../testVulcanoISA/README.md) for a resting standard atmosphere.
Temperature, humidity and pressure also differ between these two cases.

## Requirements

Use OpenFOAM Foundation 14 (double precision, 32-bit labels), OpenPDAC,
the matching `topoGrid`, MPI, `unzip` and the repository's `OpenPDACconda`
environment. Install FFmpeg for videos. Keep the sibling `testVulcano`
directory in place.

## Quick start

1. Register with the Copernicus Climate Data Store (CDS), sign in and accept
   the applicable [ERA5 complete terms](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-complete).
2. Follow the [CDS API setup](https://cds.climate.copernicus.eu/how-to-api)
   to put your personal credentials in `~/.cdsapirc`. Keep that file private.
3. From the repository root, with OpenFOAM loaded and OpenPDAC built, run:

```bash
conda activate OpenPDACconda
cd run/testVulcanoERA5
python3 -m pip install -r requirements.txt
python3 download_era5.py 2021-10-01 12
./Allrun
```

Replace the example date and hour with `YYYY-MM-DD` and an integer from
0 to 23 in **UTC**. The script requests surface geopotential and log surface
pressure, plus temperature, specific humidity and horizontal wind at all
137 model levels on a 0.25° grid (38–39° N, 14.5–15.5° E). CDS may queue
both requests. Wait for the `Saved` message before running the case.

Only a complete download replaces the local `meteo.npz`. GRIB files are
temporary. No meteorological data are distributed with this tutorial.
After a failed request the previous analysis may still be present. Check it
before proceeding:

```bash
python3 -c 'import numpy as np; print(np.load("meteo.npz")["utc"])'
```

## From weather data to the initial fields

The script reconstructs pressure and geopotential height on hybrid levels.
The sounding interpolated at the vent supplies temperature, water vapour
mass fraction and roof pressure. Below the lowest sampled level, the
interpolator uses the lowest available value. OpenPDAC computes interior
pressure and density. Winds are rotated into UTM zone 33N, interpolated in
height and across the projected grid, then tapered using a logarithmic
profile below 100 m above terrain (roughness length 0.1 m).

The solver projects the mass flux and performs 60 momentum correction
iterations with temperature fixed. During this step the terrain and roof
have zero normal flux. Edit `atmosphereDict` to change the iteration count,
pseudo-time step or pressure relaxation. Inspect `0/Umet` for the mapped
wind and `0/U.gas` for the corrected gas velocity after source insertion.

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
It also preserves `meteo.npz`. To change the weather, run `./Allclean`,
repeat the download with the new UTC instant and run `./Allrun` again.
Replacing the file alone does not update an initialized mesh.
