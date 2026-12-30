# topoGrid

`topoGrid` deforms an OpenFOAM mesh using an ESRI ASCII elevation raster.
It can also smooth an existing mesh independently of the deformation stage.

## Prepare a case

Load the OpenFOAM 14 environment and run `wmake` in
`applications/utilities/topoGrid`. The executable is installed in
`$FOAM_USER_APPBIN`.

The tutorials in `run/testVulcano`, `run/Etna_refinement` and
`run/axisymmetricCrater` contain complete dictionaries and meshing scripts.
Use the case script to prepare the DEM and mesh. The axisymmetric example
extrudes the wedge before calling `topoGrid`. For decomposed meshes, run
the utility and the final mesh checks in parallel as shown in the case scripts.

The [two atmospheric Vulcano variants](../tutorials/vulcano.md) read the
same DEM archive from `run/testVulcano`. They run `topoGrid` in serial so
the atmosphere is mapped onto the final geometry before decomposition.

## Configure deformation and smoothing

Edit `system/topoGridDict`. For deformation, set `deform true;`, supply
`rasterFile` under `constant/DEM` and set `xVent` and `yVent` to the
raster coordinates of the local origin. The mesh needs a reference surface
at zero elevation and a patch named `top`.

The tutorials enable smoothing with this block.

```text
smoothing
{
    enabled true;
}
```

Replace the old `smoothing true;` entry and remove the old flat smoothing
controls. Omitting the block disables smoothing. Keep raster and deformation
settings outside the block.

The defaults allow up to 3,000 main iterations and target a maximum
non-orthogonality of 35 degrees and skewness of 0.8. The targets are
objectives, not guarantees. Edge lengths may vary by 25% and cell volumes
by 30% from the deformed mesh before smoothing.

Mark the terrain with a patch named `terrain` or the patch group `terrain`.
The smoothing stage fixes those points. Other physical patches allow
tangential motion, including the wedge planes. The optional final vertical
translation applies to the whole mesh.

## Verify the result

On a prepared serial case, run

```bash
topoGrid > log.topoGrid 2>&1
checkMesh -allGeometry -allTopology -writeSets > log.checkMesh 2>&1
```

The utility writes to `constant/polyMesh`. Start from a fresh base mesh
when repeating the deformation.

Check the saved metrics and the final `checkMesh` summary. The best
iteration describes the main smoothing loop. A separate local repair
step checks the tetrahedral decomposition of the restored mesh.
`unresolvedFaceTets` means some faces still failed this check. Inspect
`lowQualityTetFaces` and the adjacent cells. A successful process exit
alone does not establish that the mesh passed.

The [topoGrid reference](https://github.com/demichie/OpenPDAC-14/blob/main/applications/utilities/topoGrid/README.md)
covers the interpolation method, advanced settings, stopping criteria and
repair limits.
