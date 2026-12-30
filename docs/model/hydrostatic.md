# Hydrostatic initialization

Atmospheric pressure varies substantially over the large vertical domains used
in volcanic-flow simulations. Directly starting from uniform pressure can
produce a strong artificial adjustment that contaminates the initial transient.

OpenPDAC therefore includes a hydrostatic initialization procedure for
stratified atmospheres. The pressure and thermodynamic fields are iteratively
adjusted before the physical simulation begins.

In the supplied atmospheric tutorials, initialization and simulation are
usually separated:

1. `.init` dictionaries establish the atmosphere;
2. the initialized state is written at the starting time;
3. `.run` dictionaries activate the physical source or inlet conditions;
4. the transient simulation starts from the initialized state.

This arrangement also permits atmospheric inflow/outflow boundary conditions
to operate around a consistent background state.


## Fixed-mesh atmospheric initialization

The [Vulcano variants](../tutorials/vulcano.md) use a gas-only precursor at
time zero. In the initialization dictionary the resting case uses these
entries inside `PIMPLE`:

```cpp
hydrostaticInitialisation true;
nHydrostaticCorrectors 28;
faceMomentum yes;
atmosphericInitialisation
{
    type static;
    profile ISA;
}
```

With `profile ISA`, OpenPDAC evaluates the standard temperature profile at
cell and boundary elevations. It assigns standard pressure at the level
roof. The internal hydrostatic solve still uses the gas thermodynamics of
the case. Omit `profile ISA` to retain the supplied temperature field, for
example for an isothermal atmosphere.

For a prescribed wind replace the inner dictionary with:

```cpp
atmosphericInitialisation
{
    type wind;
    iterations 60;
    pseudoDeltaT 2;
    pressureRelaxation 0.35;
}
```

The ERA5 scripts supply `Umet`, temperature, gas mass fractions and roof
pressure on the deformed mesh. They also prepare the two auxiliary fields
`windLambda` and `windPi`, solver entries for those fields and `windQ`, and
the `div(windMass,U.gas)` scheme. The projection enforces mass continuity
with no normal flow at the roof or terrain. The subsequent momentum
iterations keep temperature fixed. These iterations do not advance the
physical explosion time.

## Hand-off to the explosion

1. Save `baseHydroP` and `baseHydroRho` before applying the wind correction.
   Leave both in `0/` and in each decomposed initial directory for restarts.
2. Use the initialized roof pressure for `prghPressure`. On the sides,
   `prghTotalPressure` includes the incoming normal kinetic head. Both
   pressure conditions use the evolving mixture density `rho`. Inflow and
   outflow are determined locally. Incoming gas takes the initialized
   composition and temperature with zero particle fraction. During the
   transient, plume material may escape through the roof and the sides.
3. Set only the crater fields. In the transient dictionary set
   `hydrostaticInitialisation false;` and retain `atmosphericInitialisation`.
   This activates hydrostatic face balancing automatically on the fixed mesh.
   Keep the same `faceMomentum` setting in both stages (`yes` for face,
   `no` for cell). No separate `balanceHydroFaces` setting is needed.
4. Start the physical transient. Energy transport and particle injection
   now operate with the explosion model.

## Outer PIMPLE iterations

The two examples set `minOuterCorrectors 4;`, `residualRatioPressure 0.99;`
and `residualRatioMass 0.99;` in the transient `PIMPLE` block. The ratios
compare consecutive outer iterations. Two consecutive ratios above a
limit indicate stagnation for that quantity. With both checks active,
the solver schedules a final iteration when both stagnate or when one
stagnates and the other meets its tolerance, subject to the minimum count.
This early exit does not guarantee both tolerances were reached. Inspect
the pressure and mass diagnostics alongside the iteration count.

Omitting a ratio disables that check. The legacy `residualRatio` supplies
the pressure limit only if `residualRatioPressure` is absent.
