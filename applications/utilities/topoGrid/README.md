# topoGrid

`topoGrid` maps an existing OpenFOAM mesh onto an ESRI ASCII digital
elevation model (DEM). Optional smoothing improves mesh quality while
holding the terrain fixed. The utility writes the result to
`constant/polyMesh`. Regenerate the base mesh before repeating a deformation.

## Build and run

With the OpenFOAM 14 environment loaded, run `wmake` in
`applications/utilities/topoGrid`. The executable goes to
`$FOAM_USER_APPBIN`. From a prepared serial case, run

```bash
topoGrid > log.topoGrid 2>&1
checkMesh -allGeometry -allTopology -writeSets > log.checkMesh 2>&1
```

Look for `Mesh OK` in the log. OpenFOAM 14 can report failed checks and
still exit with status zero. Inspect the reported sets, including
`lowQualityTetFaces`, before using a mesh with failed checks.

Use each tutorial's meshing script for DEM preparation, zone creation and
parallel execution. The examples share the same smoothing defaults.

| Case | Setup |
| --- | --- |
| [testVulcanoISA](../../../run/testVulcanoISA/README.md) and [testVulcanoERA5](../../../run/testVulcanoERA5/README.md) | Both extract the base Vulcano DEM during meshing and initialize the atmosphere on the deformed serial mesh. |
| [testVulcano](../../../run/testVulcano/system/topoGridDict) | The preprocessing script generates `output_file.asc`. The mesh includes points below the reference plane. |
| [Etna_refinement](../../../run/Etna_refinement/system/topoGridDict) | A multilevel mesh uses the Etna DEM and horizontal correction. |
| [axisymmetricCrater](../../../run/axisymmetricCrater/system/topoGridDict) | Run `extrudeMesh` before deformation. The two wedge planes meet on the axis. |

## Deformation settings

Set `deform true;` in `system/topoGridDict` to read `rasterFile` from
`constant/DEM`. With `deform false;` (the default), smoothing can still
operate on the existing mesh. Use consistent metric units throughout.

- **Coordinates.** The mesh origin maps to `xVent`, `yVent` in the raster.
  Provide a patch named `top` and a reference surface at `z = 0`. The DEM
  must cover the interpolation stencil. Missing raster values marked
  `NODATA` are treated as zero elevation.
- **Surface interpolation.** Bilinear sampling gives elevations at face
  centres near the reference plane. For internal faces split across MPI
  ranks, only the owner side of the processor patch contributes elevation,
  area and normal. These faces remain internal for the adaptive test.
  Point interpolation uses inverse
  squared horizontal distance within `interpRelRadius` times the nearest
  centre distance (default 4). A nearly coincident sample is used directly.
  Changing this radius can change the terrain represented by the mesh.
- **Adaptive surface interpolation (optional).** Set `interpRelRadius 4;`
  and `maxInterpRelRadius 8;` to start at 4 and allow local increases up to
  8. Omitting the maximum or setting it equal to the initial radius keeps
  interpolation uniform. Both radii are dimensionless and must be positive.
  The maximum must be at least the initial radius.
  Before volume deformation, topoGrid checks boundary quadrilaterals on
  the reference plane. It flags a face when the normal separation of its
  diagonal midpoints exceeds the projected first-layer height, estimated
  from twice the original vertical face-to-cell-centre distance.
  Each pass adds 1 at flagged vertices below the cap, then 0.5 and 0.25
  along the next two rings of surface edges. Overlapping requests use the
  maximum, including across processor boundaries. Updated points are
  interpolated from the original face samples. Passes stop when no radius
  increases. The log may still show flagged faces at the cap. This
  geometric estimate does not guarantee valid tetrahedra. Check the
  final mesh with `checkMesh -allGeometry -allTopology`.
- **Interior interpolation.** The utility combines surface points and top
  face centres, accounting for shared points on processor boundaries.
  For source area A and distance d, the weight is
  `A * ((L/d)^3 + (alpha*L/d)^5)`. L is half the horizontal domain diagonal.
  Alpha is five times the largest absolute deviation from the area-weighted
  mean vertical displacement, divided by L. For vertical interpolation,
  `coeffVertDeformation` below 1 reduces the contribution of squared vertical
  separation to squared distance.
- **Horizontal motion.** `orthogonalCorrection` uses lifted surface normals.
  `dist_rel1` and `dist_rel2` control the transition away from the lateral
  boundaries. `distC1` and `distC2` control the radial transition around
  the local origin. `noDeformCoeff * L` sets the height where tapering
  towards the top begins. `noDeformExp` sets the taper exponent.
  By default `raiseTop` lifts the top by the maximum bottom displacement.
- **Below the reference surface.** Optional lists `zNeg`, `dxNeg`, `dyNeg`
  specify horizontal offsets at decreasing depths. Use equal list lengths.
  `flattenBottom true;` blends the vertical displacement towards the DEM
  elevation sampled at local coordinates `flattenBottomX`, `flattenBottomY`.
  It requires points below zero and a positive `flattenBottomExp`.
- **Output.** `saveCrop` writes `constant/DEM/DEMcropped.asc`. `saveSTL`
  exports a subsampled surface and `saveBinary` selects binary STL.
  `shiftMinZToZero` translates the entire mesh after smoothing, including
  terrain points. The optional dictionary entry `checkMesh` prints limited
  surface diagnostics during deformation. Run the separate OpenFOAM
  utility for full validation.

## Final mesh smoothing

In `system/topoGridDict`, omit the block to disable smoothing. To enable it
with the standard settings, use the following block.

```foam
smoothing
{
    enabled true;
}
```

The previous flat syntax has been removed. Move smoothing controls into
the block below. Replace the old Boolean entry and remove obsolete flat controls. Leave deformation, raster and output entries at top level.
Unknown keys inside either smoothing dictionary cause an input error.

```foam
smoothing
{
    enabled             true;
    maxIterations       3000;
    maxNonOrthogonality 35;
    maxSkewness         0.8;
    maxEdgeVariation    0.25;
    maxVolumeVariation  0.30;
    protectedLayers     2;
}
```

Apart from `enabled`, which defaults to false, the example gives all defaults.

| Entry | Meaning |
| --- | --- |
| `maxIterations` | Nonnegative upper limit on sweeps. Zero leaves the deformed mesh unchanged. |
| `maxNonOrthogonality` | Target maximum angle in degrees, from 0 to 180. |
| `maxSkewness` | Nonnegative dimensionless target for the maximum OpenFOAM face skewness. |
| `maxEdgeVariation` | Fraction in [0,1). At 0.25 each edge must stay within 75–125% of its reference length. |
| `maxVolumeVariation` | Fraction in [0,1). At 0.30 each cell must stay within 70–130% of its reference volume. |
| `protectedLayers` | Number of point layers propagated from terrain patches. Normal displacement is reduced by 10% there. Zero disables attenuation. |

Smoothing fixes every point on a patch named `terrain` or in the `terrain`
group. Add terrain patches with other names to this group in the mesh.
Other physical patches, including non-terrain walls, allow tangential
motion. Each patch contributes its area-weighted point normal from the
deformed mesh. At intersections the displacement must satisfy all incident
patch constraints. Two independent normals allow sliding along their
intersection (including the wedge axis), while three fix the point.
For curved surfaces this constrains the local tangent plane only.

The reference is the deformed mesh before smoothing. Both size bounds
apply throughout the run. Zero variation locks the corresponding size.
The two quality targets are stopping objectives and may remain unmet.

### Optional numerical controls

Place this optional block **inside** `smoothing`. The example gives the
defaults for a 35 degree target.

```foam
advanced
{
    rotationAngle       0.1;
    rotationThreshold   30;
    laplacianFrequency  20;
    laplacianRelaxation 0.05;
    skewnessRelaxation  0.02;
    sizeLimiter         local;
}
```

- `rotationAngle` caps the adaptive rotation per face in degrees, in (0,180].
- `rotationThreshold` selects faces for rotation. It defaults to the angular
  target minus 5 degrees, floored at zero. The RMS reference is the target
  minus 15 degrees, floored at zero. Rotation weights use the smaller of
  the RMS reference and the activation threshold.
- `laplacianFrequency` sets the interval between local centroidal sweeps.
  A rejected rotation can trigger one earlier. Zero disables these sweeps.
- Both relaxation factors lie in (0,1]. They scale the centroidal motion
  and skewness translation respectively.
- `sizeLimiter local` rolls back offending vertices for up to four passes.
  `continuous` scales displacements for up to six passes. `hybrid` follows
  these with up to four local rollback passes. The three modes use the
  same limits and recheck adjacent elements after each pass.

### Parallel smoothing and reproducibility

When propagating terrain normals through protected layers, each processor
weights a shared edge by `1/N`, where `N` processors hold that edge. The
sum across processors then counts each edge once.

In both serial and parallel runs, a face seeds local Laplacian smoothing
through the angle criterion only when its orthogonality cosine is below
`cos(activation angle) - 1e-7`. This fixed tolerance reduces sensitivity
to rounding near the cutoff. It can change which points move even in
serial runs. Concave cells still seed smoothing independently. Neither
correction requires a dictionary change.

In full runs with the example defaults, the maximum distance between
corresponding final points and the serial reference was below 35 nm for
`testVulcano` (2, 4 and 8 ranks) and `Etna_refinement` (2 and 6 ranks).
On 4 ranks, `Etna_refinement` reached 1.968 mm, with two points above
1 mm. Shared point copies agreed exactly in all six runs. All serial,
decomposed and reconstructed meshes passed
`checkMesh -allGeometry -allTopology`. These results describe the tested
decompositions. Other partitions may produce different coordinates.

### Acceptance, stopping and tetrahedral repair

The score is the maximum angle plus RMS angle excess plus four times
the positive excess of maximum skewness over its target. Rotation trials
must improve this score. Local centroidal trials may temporarily increase it.
All trials check signed tetrahedral quality, concavity count, size bounds
and angular drift. Backtracking is automatic. A state with no detected
concavities and adequate signed tetrahedral quality takes precedence over
one that fails either check.

The main loop stops when both targets and internal checks are satisfied, when
the iteration budget is exhausted, after two periods without improvement
(40 sweeps if the Laplacian is disabled), or when no admissible correction
is available.

After restoring the best state, topoGrid runs OpenFOAM's
`polyMeshTetDecomposition::checkFaceTets`, including the shared triangulation
test. With a positive iteration budget, up to eight additional local passes
move vertices of failed faces towards their face planes. Each pass tries
fractions 1/8, 1/4, 1/2 and 1, respecting the same boundary and size
constraints. Acceptance requires fewer failed faces, no newly failed face,
no increase in concavity count, adequate signed tetrahedral quality and
at most 0.25 degrees of additional maximum non-orthogonality overall.
The best iteration refers to the main loop. Saved metrics include repairs.
Unresolved faces trigger a warning and the stop reason
`unresolvedFaceTets`. Always verify the resulting mesh using
`checkMesh -allGeometry -allTopology`.

A warped internal face can pass the face-centre test while neither diagonal
works for both cells. Repair needs only one compatible triangulation.
Several defects close to fixed terrain may remain unresolved under the
size and angle limits. Inspect the flagged faces and review DEM sampling
and local resolution before changing those limits.
