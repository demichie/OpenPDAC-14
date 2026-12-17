# Column Collapse and Pyroclastic Current Initiation Tutorial

## 1. Case Summary

A column of air and particles descends through a 25 m wide inlet at the top left of a two-dimensional domain. The mixture strikes a flat surface and spreads along the ground. The case follows the experimental design of G. A. Valentine (2020), *Initiation of dilute and concentrated pyroclastic currents from collapsing mixtures and origin of their proximal deposits*, Bulletin of Volcanology, 82, article 20.

To locate the impact zone and follow the current front, plot `alpha.particles1 + alpha.particles2`. Compare the individual fractions and velocities to see how the fine and coarse particles respond to the change in flow direction at the ground.

______________________________________________________________________

## 2. Case Features

- **Mesh** — Two blocks span 400 m horizontally and 100 m vertically. The mesh contains 400 × 100 cells, with one cell through the thickness and `empty` front and back patches.
- **Particle classes** — The fine particles (`particles1`) have a diameter of 0.1 mm. The coarse particles (`particles2`) have a diameter of 10 mm. Both have a material density of 2500 kg/m³.
- **Inlet** — All phases enter at 50 m/s downward and 293 K. The inlet volume fractions are 0.99 for air, 0.009 for fine particles and 0.001 for coarse particles. The fine particles therefore account for 90% of the incoming solids by volume.
- **Interphase drag** — The gas couples to each particle class through `SyamlalOBrien`. The two solids interact through `solidSolidDrag`.
- **Granular flow** — OpenPDAC solves a granular temperature equation for each solid (`equilibrium off`). On `groundAndWall`, the Johnson–Jackson slip and granular temperature conditions share a specularity coefficient of 0.01. The wall restitution coefficient is 0.8.
- **Discretization** — The face momentum corrector uses `Gauss deferred limitedLinearV 1` for the momentum of each solid and direct `Gauss limitedLinearV 1` for the gas. Each time step includes two volume fraction subcycles.
- **Main run** — PIMPLE allows up to 15 outer corrections with a pressure residual tolerance of `1e-6`. The time step adapts to a maximum Courant number of 0.25. The simulation runs to 6 s and writes fields every 0.1 s.

______________________________________________________________________

## 3. How to Run the Case

Load OpenFOAM 14 and the OpenPDAC solver libraries. Run the commands from `run/Valentine2020_twoP`. Both stages run in serial. Save any results you want to keep before starting because `Allrun` calls `Allclean` first.

The log analysis requires Python 3 with Pandas and Matplotlib. Both packages are included in the repository’s `OpenPDACconda` environment.

### Automated Execution

```bash
chmod +x Allrun Allclean
./Allrun
```

1. **Mesh preparation** — `blockMesh` creates the domain, `checkMesh` checks its quality and `changeDictionary` assigns the boundary groups.
1. **Hydrostatic initialization** — The script copies `org.0/` to `0/` and selects the `.init` dictionaries and fields. OpenPDAC initializes the atmosphere at time zero with no inlet flow. Check `log.foamRun0` for this stage.
1. **Column collapse** — The script selects the `.run` dictionaries and loads the inlet conditions from the `alpha`, `T` and `U` field templates for all three phases. The main simulation starts from the initialized pressure field. Follow its progress in `log.foamRun`.
1. `analyzeLog.py` reads the main simulation log (`log.foamRun`) and writes `log_analysis/log_diagnostics.csv` and the available diagnostic plots in PNG and PDF format. To repeat the analysis independently, run `python3 analyzeLog.py log.foamRun`.

______________________________________________________________________

## 4. Cleaning the Case

Save any diagnostics you want to keep. `Allclean` removes the generated `log_analysis/` directory.

Run the following command from the case directory to remove the generated mesh, output times, logs, working `0/` directory and active copies of `system/controlDict` and `system/fvSolution`. The templates in `org.0/` and the stage-specific dictionaries are retained.

```bash
./Allclean
```

______________________________________________________________________

## 5. Description of Key Files

- **`Allrun` / `Allclean`** — Run both stages in sequence and clean the case.
- **`system/blockMeshDict` / `system/changeDictionaryDict`** — Define the two blocks, boundary patches and patch groups.
- **`system/controlDict.init` / `system/controlDict.run`** — Control the time-zero initialization and the duration, time stepping and output of the main run.
- **`system/fvSolution.init` / `system/fvSolution.run`** — Select hydrostatic initialization, linear solvers and PIMPLE controls for each stage.
- **`system/fvSchemes`** — Defines the shared discretization and the two phase-specific solid momentum schemes.
- **`org.0/`** — Contains the stage-specific field templates and the fields shared by both stages. Each `Theta` field uses its own phase flux at the open boundaries.
- **`constant/phaseProperties` / `constant/momentumTransfer`** — Specify the particle diameters, Carnahan–Starling radial distribution and drag models.
- **`constant/momentumTransport.particles1` / `constant/momentumTransport.particles2`** — Define the kinetic theory models and the Johnson–Jackson–Schaeffer strain-rate regularization, `gammaDot0 = 1e-6` s⁻¹.
