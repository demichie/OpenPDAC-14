#!/usr/bin/env bash
# Called from the variant directory. Only copy inputs from the base case.
set -e
base=../testVulcano
tools=$base/atmosphere
if [ "$1" != clean ]; then
    : "${WM_PROJECT_DIR:?Source OpenFOAM 14 first}"
fi
if [ "$(uname)" = Darwin ]; then
    export DYLD_LIBRARY_PATH="${FOAM_USER_LIBBIN}:${FOAM_LIBBIN}/${FOAM_MPI}:${FOAM_LIBBIN}:${DYLD_LIBRARY_PATH:-}"
fi
if [[ "$1" != clean && "$WM_OPTIONS" != *DPInt32* ]]; then
    echo "Use a double-precision OpenFOAM build with 32-bit labels." >&2
    exit 1
fi
run() {
    echo "Running $1 (log.$1)"
    "$@" > "log.$1" 2>&1 || { tail -40 "log.$1" >&2; exit 1; }
}
case "$1" in
    mesh)
        for dir in system constant 0 processor0; do
            if [ -e "$dir" ]; then
                echo "Existing case. Save results and run ./Allclean before remeshing." >&2
                exit 1
            fi
        done
        mkdir -p constant/DEM system
        cp "$base"/constant/{cloudProperties.init,cloudProperties.run,g,heatTransfer,momentumTransfer,momentumTransport.*,pRef,phaseProperties,thermophysicalProperties.*} constant/
        cp geometryParameters constant/
        cp "$base"/system/{blockMeshDict,controlDict.init,controlDict.run,createZonesDict,cutPlane,decomposeParDict,functions,fvConstraints,fvSchemes,fvSolution.init,fvSolution.run,isoSurfaces,meshQualityDict,sampleLagrangian,sampleSurface,sampleSurfaceAlpha,setFieldsDict,topoGridDict} system/
        cp -R "$base/org.0" 0
        mv 0/p.orig 0/p
        cp system/controlDict.init system/controlDict
        cp system/fvSolution.init system/fvSolution
        cp constant/cloudProperties.run constant/cloudProperties
        unzip -p "$base/constant/DEM/dsm.zip" dsm_vulc_5m.asc > constant/DEM/dsm_vulc_5m.asc
        MPLBACKEND=Agg python3 "$base/smoothCraterArea.py" > log.smoothCraterArea
        run blockMesh
        run createZones
        run topoGrid
        run checkMesh
        grep -q "Mesh OK" log.checkMesh || { tail -20 log.checkMesh; exit 1; }
        ;;
    init)
        test ! -e 0/baseHydroP || { echo "Atmosphere already initialized"; exit 1; }
        if [ -f download_era5.py ]; then
            test -s meteo.npz || { echo "Run python3 download_era5.py DATE HOUR first"; exit 1; }
            run foamPostProcess -func writeCellCentres -time 0
        fi
        python3 "$tools/prepare.py"
        run foamRun -noFunctionObjects
        mv log.foamRun log.foamRun0
        python3 "$tools/open_boundaries.py"
        run setFields
        if [ -f download_era5.py ]; then
            rm -f 0/C 0/Ccx 0/Ccy 0/Ccz
        fi
        cp system/controlDict.run system/controlDict
        cp system/fvSolution.run system/fvSolution
        run decomposePar
        ;;
    simulate)
        test -f processor0/0/baseHydroP || { echo "Run stage 2 first"; exit 1; }
        . "$WM_PROJECT_DIR/bin/tools/RunFunctions"
        runParallel foamRun
        python3 "$base/analyzeLog.py" log.foamRun
        ;;
    post)
        python3 "$base/plotIso.py" --np 10 --fr 10 --ps 50 > log.plotiso
        foamVTKSeries
        python3 "$base/VTKballistics_series.py"
        ;;
    clean)
        test -f atmosphereDict && test -f geometryParameters || exit 1
        rm -rf 0 constant system processor[0-9]* postProcessing dynamicCode log.* log_analysis
        ;;
esac
