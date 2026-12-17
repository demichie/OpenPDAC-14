# Polydisperse Fluidized Bed Simulation Tutorial

## 1. Case Summary

Air flows upward through a bed of two particle sizes in a vertical channel. Both solid phases start in the bottom 0.15 m of the channel. The inlet velocity rises from 0.10 m/s at startup to 0.55 m/s at 0.2 s and 1.10 m/s at 0.5 s.

To follow bed expansion, plot the total solids volume fraction, `alpha.particles1 + alpha.particles2`. To examine segregation, compare the two fields separately. The particles have different diameters and densities, so their local volume fractions can evolve differently even though they start at equal values.

______________________________________________________________________

## 2. Case Features

- **Mesh** — The 0.57 m wide, 1.00 m high domain has 57 × 100 cells and one cell through the thickness. The front and back patches are `empty`.
- **Particles** — `particles1` has a diameter of 1.5 mm and a density of 2523 kg/m³. For `particles2`, the values are 2.5 mm and 2526 kg/m³.
- **Initial bed** — In the bottom 15 cell rows, each solid occupies 0.29 of the cell volume and air occupies 0.42. The rest of the channel initially contains only air.
- **Momentum and pressure** — OpenPDAC uses the face momentum corrector and direct `Gauss limitedLinearV 1` convection. The inlet uses `fixedFluxExtrapolatedPressure` for `p_rgh` with the prescribed air velocity.
- **Granular flow** — Each solid has a transport equation for granular temperature (`equilibrium off`). The Johnson–Jackson wall conditions for velocity and granular temperature share a specularity coefficient of 0.01.
- **Convergence** — PIMPLE allows 4 to 15 outer corrections and up to 10 pressure corrections per outer iteration. Early convergence requires both the pressure and mass balance criteria. The absolute mass balance tolerance is `1e-8`. If the target is missed at the iteration limit, OpenPDAC issues a warning and continues.
- **Time stepping** — The run lasts 10 s. The time step adapts to a maximum Courant number of 0.1 and a maximum step of 0.01 s. Fields are written every 0.1 s.

______________________________________________________________________

## 3. How to Run the Case

Load OpenFOAM 14 and the OpenPDAC solver libraries. Run the commands from `run/fluidisedBed` with six MPI processes available. Save any results you want to keep before starting because `Allrun` calls `Allclean` first.

The log analysis requires Python 3 with Pandas and Matplotlib. Both packages are included in the repository’s `OpenPDACconda` environment.

### Automated Execution

```bash
chmod +x Allrun Allclean
./Allrun
```

1. `blockMesh` creates the channel.
1. `setFields` assigns the three volume fractions from the `defaultValues` and `zones` entries. Check `log.setFields` for the `bed` zone and all three fields.
1. `decomposePar` divides the mesh into six subdomains along the horizontal direction.
1. `runParallel` launches `foamRun` with the `OpenPDAC` solver. Follow the iterations in `log.foamRun`.
1. `reconstructPar` assembles the fields for visualization.
1. `analyzeLog.py` reads the main simulation log (`log.foamRun`) and writes `log_analysis/log_diagnostics.csv` and the available diagnostic plots in PNG and PDF format. To repeat the analysis independently, run `python3 analyzeLog.py log.foamRun`.

______________________________________________________________________

## 4. Cleaning the Case

Save any diagnostics you want to keep. `Allclean` removes the generated `log_analysis/` directory.

Run the following command from the case directory to remove the generated mesh, processor directories, output times and logs.

```bash
./Allclean
```

______________________________________________________________________

## 5. Description of Key Files

- **`Allrun` / `Allclean`** — Run the parallel workflow and clean the case.
- **`system/blockMeshDict` / `system/decomposeParDict`** — Define the mesh and parallel decomposition.
- **`system/setFieldsDict`** — Sets the background gas fraction and the bed geometry and composition.
- **`0/U.air` / `0/p_rgh`** — Specify the inlet velocity ramp and pressure boundary conditions.
- **`constant/phaseProperties`** — Defines particle diameters, packing parameters and the Sinclair–Jackson radial distribution model. The two `constant/physicalProperties.particles*` files specify the material densities.
- **`constant/momentumTransfer`** — Selects `GidaspowErgunWenYu` with the OpenPDAC Huilin–Gidaspow transition for gas–solid drag and `solidSolidDrag` for particle interactions.
- **`constant/momentumTransport.particles1` / `constant/momentumTransport.particles2`** — Define the kinetic theory models and the Johnson–Jackson–Schaeffer strain-rate regularization, `gammaDot0 = 1e-6` s⁻¹.
- **`system/fvSchemes` / `system/fvSolution`** — Set the discretization, implicit phase pressure treatment, linear solver tolerances and PIMPLE convergence controls.
- **`system/controlDict`** — Sets the solver, time limits and output schedule.
