# Vulcano with ISA or ERA5

The two cases use the same terrain, crater and explosion as `testVulcano`.
Choose the atmosphere before meshing. Run the commands from the repository
root with OpenFOAM Foundation 14 (DP, 32-bit labels), OpenPDAC and the
matching `topoGrid` loaded. Both cases require MPI, `unzip` and the
[Python environment](../getting-started/installation.md).

## Standard atmosphere

Use [testVulcanoISA](https://github.com/demichie/OpenPDAC-14/tree/main/run/testVulcanoISA)
for a resting background. The actual roof elevation after mesh deformation
sets the ISA pressure. OpenPDAC uses ISA temperature and solves for interior
pressure with the gas equation of state.

```bash
conda activate OpenPDACconda
cd run/testVulcanoISA
./Allrun
```

Check `ISA roof` in `log.foamRun0` for the elevation, temperature and pressure.

## ERA5 wind

Use [testVulcanoERA5](https://github.com/demichie/OpenPDAC-14/tree/main/run/testVulcanoERA5)
for a reanalysis-based scenario. Sign in to the Copernicus Climate Data
Store, accept the [ERA5 complete terms](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-complete)
and follow the [CDS API instructions](https://cds.climate.copernicus.eu/how-to-api)
to configure `~/.cdsapirc`.

```bash
conda activate OpenPDACconda
cd run/testVulcanoERA5
python3 -m pip install -r requirements.txt
python3 download_era5.py 2021-10-01 12
./Allrun
```

Replace the example with the desired date and whole hour (0–23 UTC).
Wait for the download to finish. Both GRIB requests must succeed before
the script updates the local `meteo.npz`. No weather data are included
in the repository. The snapshot is fixed for the duration of the simulation.

The 137 hybrid levels supply a thermodynamic sounding at the vent and a
three-dimensional horizontal wind field. The mesh mapping rotates winds
into UTM 33N, interpolates the surrounding columns at each elevation and
applies a logarithmic profile in the first 100 m above terrain. OpenPDAC
then projects the mass flux and corrects momentum at fixed temperature.
Inspect `WIND iter` in `log.foamRun0` for the divergence and roof flux.

## Inspect the stages

Keep both directories next to `run/testVulcano`. To inspect intermediate
results, replace `./Allrun` with these commands.

| Stage | What to inspect |
| --- | --- |
| `./01_run_meshing.sh` | The shared DEM is extracted into the new case. Check `log.checkMesh` and adjust `system/decomposeParDict` or `system/controlDict.run` now. |
| `./02_run_fieldInitialization.sh` | Inspect the [hydrostatic initialization](../model/hydrostatic.md), open boundaries and crater fields in `0/`. The case is then ready for MPI. |
| `./03_run_simulation.sh` | Inspect `log.foamRun` and `log_analysis/`. The default run uses eight ranks for 60 s of simulated time. |
| `./04_run_postprocessing.sh` | Review isosurfaces and VTK time series in `postProcessing/`. |

Allow memory for serial meshing and initialization. To compare plume
transport use the same output times and slice planes. Different temperature,
pressure and humidity profiles also contribute to differences between cases.

Save results before `./Allclean`. This removes the generated case, including
the local DEM and dictionaries. It preserves `geometryParameters`,
`atmosphereDict` and any downloaded `meteo.npz`. For another UTC instant,
repeat the download and run the workflow again.
