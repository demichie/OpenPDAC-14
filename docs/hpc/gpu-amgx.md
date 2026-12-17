# GPU-accelerated linear solvers with NVIDIA AmgX

!!! warning "Experimental GPU support · one GPU per linear system"
    OpenPDAC-14 can offload selected scalar linear solves to an NVIDIA GPU.
    In an MPI run the adapter gathers each system on the master rank, so the
    matrix and solver data must fit on a single GPU. Validate accuracy and
    performance on your case before using this configuration for production.

The external [coupledSimpleFoam adapter](https://github.com/dhanninacs/coupledSimpleFoam/blob/main/doc/GPU-AMGX.md)
provides `libamgxSolvers`, which loads [NVIDIA AmgX](https://github.com/NVIDIA/AMGX)
at run time. The integration requires no source changes to OpenPDAC or OpenFOAM.

## How a linear solve fits into PIMPLE

![CPU assembles the matrix and right-hand side. The GPU solves the selected system. The CPU receives the solution and continues PIMPLE.](../assets/images/amgx-solve.svg)

Each selected equation follows this path whenever its solver is called.
The CPU retains control of time stepping, multiphase coupling and PIMPLE.
Begin with pressure alone so that you can measure the effect of one change
before moving energy equations to the GPU.

## 1. Prerequisites

Complete the [OpenPDAC installation](../getting-started/installation.md) and run a CPU case first.

- Linux, a supported NVIDIA GPU and a working NVIDIA driver.
- CUDA Toolkit, CMake, GCC/G++, Git and standard build tools.
- A working OpenFOAM 14 and OpenPDAC-14 installation.
- OpenFOAM double precision and 32-bit labels (`DPInt32`) are recommended for this procedure.

The installation procedure was tested on Ubuntu 24.04 with an NVIDIA RTX A4000 (16 GB, compute capability 8.6), driver 595.112.07, CUDA Toolkit 12.9.86, GCC 13.3, CMake 3.28.3 and OpenFOAM 14 (`linux64GccDPInt32Opt`). Other configurations have not been validated here.

Check the environment:

```bash
nvidia-smi
nvcc --version
cmake --version
gcc --version
nvidia-smi --query-gpu=name,compute_cap,memory.total --format=csv
```

The CUDA version displayed by `nvidia-smi` is the maximum supported by the driver, not necessarily the installed Toolkit version. Use `nvcc --version` to identify the latter.

If `nvidia-smi` reports a driver/library version mismatch, compare `cat /proc/driver/nvidia/version` with `modinfo -F version nvidia`. After a driver update, a reboot may be sufficient to load the new module. Resolve this issue before testing GPU solves.

## 2. Build NVIDIA AmgX

Use a normal shell with the system compiler and CUDA Toolkit available. If a Conda environment overrides the build tools or libraries, deactivate it before building AmgX.

```bash
mkdir -p "$HOME/software" "$HOME/local"
cd "$HOME/software"
git clone --recursive https://github.com/NVIDIA/AMGX.git
cd AMGX
export AMGX_DIR="$HOME/local/amgx"
```

Set the CUDA architecture to match your GPU. For example, use `86` for the RTX A4000, `80` for A100, `89` for RTX 4090/L40S, or `90` for H100. The installed CUDA Toolkit must support the selected architecture.

```bash
cmake -S . -B build \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CUDA_ARCHITECTURES=86 \
    -DCMAKE_NO_MPI=ON \
    -DCMAKE_INSTALL_PREFIX="$AMGX_DIR"

set -o pipefail
cmake --build build --target amgxsh -j 4 2>&1 | tee log.build
```

Adjust the build parallelism to the available host memory. CUDA template compilation can be memory intensive. MPI is deliberately disabled in AmgX because this particular OpenFOAM adapter handles MPI communication itself.

### Install the shared library

```bash
cmake --install build
```

When only `amgxsh` has been built, the install command may stop because the static library `build/libamgx.a` is missing. This occurred in the tested installation, after the headers and configuration files had already been installed. In that specific situation, there is no need to build the static library: complete the installation manually.

```bash
mkdir -p "$AMGX_DIR/lib"
cp -a build/libamgxsh.so "$AMGX_DIR/lib/"
```

If installation failed earlier, inspect the error and ensure the headers are installed before proceeding. Alternatively, build all targets and repeat `cmake --install build`.

Verify the installation:

```bash
ls -lh "$AMGX_DIR/lib/libamgxsh.so"
ls -l "$AMGX_DIR/include/amgx_c.h" "$AMGX_DIR/include/amgx_config.h"
ldd "$AMGX_DIR/lib/libamgxsh.so"
git rev-parse HEAD
```

No dependency should be reported as `not found`. Record the Git revision for reproducibility.

## 3. Build the OpenFOAM adapter

Activate your usual OpenFOAM 14 environment (adapt the path to your installation):

```bash
source /opt/openfoam14/etc/bashrc
echo "$WM_PROJECT_VERSION"
echo "$WM_OPTIONS"
echo "$FOAM_USER_LIBBIN"
```

The tested configuration is `linux64GccDPInt32Opt`. Use the same OpenFOAM environment used to build and run OpenPDAC.

```bash
cd "$HOME/software"
git clone https://github.com/dhanninacs/coupledSimpleFoam.git
cd coupledSimpleFoam/src/amgxSolvers

export AMGX_DIR="$HOME/local/amgx"
export LD_LIBRARY_PATH="$AMGX_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

set -o pipefail
wmake libso 2>&1 | tee log.wmake
```

Only the adapter is required. There is no need to build the coupled flow solver or install PETSc. The adapter's `Make/files` builds `amgxCommon.C` and `amgxLduSolver.C` from the neighbouring `coupledSimpleFoam` directory.

Verify the resulting library:

```bash
ls -lh "$FOAM_USER_LIBBIN/libamgxSolvers.so"
ldd "$FOAM_USER_LIBBIN/libamgxSolvers.so"
ldd -r "$FOAM_USER_LIBBIN/libamgxSolvers.so" 2>&1 | grep -E 'undefined symbol|not found'
git rev-parse HEAD
```

The last dependency check should produce no output (grep returns status 1 when no matches are found). MPI libraries in this output are normal because OpenFOAM itself uses MPI. Record the adapter revision as well. The tested adapter compiled without source changes; future upstream revisions may require compatibility adjustments.

### Record the build environment

The two dependency revisions for the reported workstation test are unavailable.
For a repeatable comparison, save the revisions you actually built alongside
the case dictionaries and logs. Run these commands from the case directory
with the same OpenFOAM environment loaded.

```bash
{
    printf 'OpenFOAM %s (%s)\n' "$WM_PROJECT_VERSION" "$WM_OPTIONS"
    git -C "$HOME/software/AMGX" rev-parse HEAD
    git -C "$HOME/software/coupledSimpleFoam" rev-parse HEAD
    nvcc --version
    nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv
} > amgx-environment.txt
```

Record the OpenPDAC commit as well, using `git rev-parse HEAD` in its
checkout. Document any local edits to the three repositories.

## 4. Enable AmgX in an OpenPDAC case

Start with a copy of an existing working case. Keep the CPU configuration for comparison. Ensure the OpenFOAM environment and the AmgX library path are available in every run shell or batch job:

```bash
export AMGX_DIR="$HOME/local/amgx"
export LD_LIBRARY_PATH="$AMGX_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
```

### `system/controlDict`

Add the adapter to the existing `libs` list (do not remove other libraries):

```cpp
libs
(
    "libamgxSolvers.so"
);
```

For an OpenPDAC-14 case using `application foamRun;` and `solver OpenPDAC;`, the normal launch command remains `foamRun`.

!!! tip "Preserve the CPU convergence criteria"
    The tolerances below are examples. Copy the CPU case’s `tolerance`,
    `relTol`, `minIter` and `maxIter` where specified, including any
    tighter settings for the final pressure solve. Keep the PIMPLE
    corrector counts, stopping criteria and phase mass checks unchanged.
    Compare the actual final residuals and accepted outer iterations.

### Pressure equation in `system/fvSolution`

Replace the existing `p_rgh` solver entry inside `solvers` with, for example:

```cpp
p_rgh
{
    solver              AmgX;
    tolerance           1e-8;
    relTol              0;
    minIter             1;
    amgxSolver          PBICGSTAB;
    amgxSmoother        GS;
    amgxSetupInterval   10;
    amgxTiming          yes;
    amgxVerbose         no;
}

p_rghFinal
{
    $p_rgh;
    relTol              0;
}
```

Retain the original case tolerances and iteration limits when benchmarking. Remove GAMG-specific settings from the replaced entry. Any other entry inheriting `$p_rgh` (such as `ph_rgh`) also inherits AmgX; give it an independent CPU configuration if that is not intended.

OpenPDAC assembles one scalar pressure system including the contributions of all phases. Both the cell- and face-based pressure correctors call `pEqn.solve()`, so the adapter can be selected without changing PIMPLE or the multiphase equations.

`amgxSetupInterval` controls periodic rebuilding of the AMG hierarchy; coefficients are refreshed between rebuilds. `amgxTiming` reports adapter timing information. `amgxVerbose yes` can be useful for troubleshooting but should normally be disabled for benchmarking.

### Energy equations

The energy predictor solves scalar enthalpy/internal-energy systems for the thermal phases. To test GPU acceleration of these equations, replace the corresponding solver entry, for example:

```cpp
"(h|e).*"
{
    solver              AmgX;
    tolerance           1e-7;
    relTol              0.01;
    maxIter             100;
    minIter             1;
    amgxSolver          PBICGSTAB;
    amgxSmoother        DILU;
    amgxSetupInterval   10;
    amgxTiming          yes;
    amgxVerbose         no;
}
```

The AMG setup may be unnecessarily expensive for diagonally dominant transport equations, particularly for dispersed phases that are absent from most of the domain. AmgX may also report warnings about degraded coarsener performance. These warnings do not by themselves indicate an incorrect solution.

An alternative configuration, tested successfully in the OpenPDAC case used for this guide, uses PBICGSTAB with block Jacobi and no multigrid hierarchy:

```cpp
"(h|e).*"
{
    solver          AmgX;
    tolerance       1e-7;
    relTol          0.01;
    maxIter         100;
    minIter         1;
    amgxTiming      yes;
    amgxVerbose     no;
    amgxConfig "config_version=2, exception_handling=1, solver(main)=PBICGSTAB, main:convergence=RELATIVE_INI_CORE, main:norm=L2, main:monitor_residual=1, main:print_solve_stats=0, main:preconditioner=BLOCK_JACOBI";
}
```

**Keep the entire quoted `amgxConfig` string on one physical line.** OpenFOAM rejects literal newlines inside quoted strings. A custom configuration replaces the adapter's default AmgX configuration. The scalar block Jacobi preconditioner does not couple different physical phases into a single system.

The adapter reports OpenFOAM-style residuals, but its internal convergence criteria and iteration handling need not be identical to those of the original CPU solver. Check actual residuals and convergence behaviour, including `minIter`, rather than assuming exact equivalence.

### Other equations

AmgX can be considered for other compatible scalar linear systems, including species, granular temperature and turbulence equations, and implicit parts of the volume-fraction equations. Explicit transport, MULES limiting, constitutive models, interphase exchange and thermodynamic updates remain on the CPU. Changing the `U.*` solver may have no effect in the face-momentum formulation, where momentum matrices are assembled and used in pressure correction without a separate global momentum solve. Check which solver calls are actually executed before changing additional entries.

## 5. Run and verify

Use a case copy with a short `endTime` in `system/controlDict`. Check dictionary syntax and start a serial test.

```bash
set -o pipefail
foamDictionary system/fvSolution > /dev/null
foamRun 2>&1 | tee log.amgx
```

In another terminal:

```bash
watch -n 0.5 nvidia-smi
```

Inspect the log:

```bash
grep -E 'AmgX:.*Solving for' log.amgx | head -n 30
grep -i 'timing' log.amgx | tail -n 30
```

Check that the intended fields are solved by AmgX, residuals reach the requested targets, and GPU memory/utilisation changes during solves. A successful build alone does not establish numerical equivalence or a performance improvement.

## 6. MPI and limitations

The scalar adapter supports MPI runs by gathering the distributed matrix on the master rank, solving on one GPU and scattering the solution back. After validating the serial case, test the usual OpenFOAM parallel workflow, for example:

```bash
decomposePar
mpirun -np 4 foamRun -parallel 2>&1 | tee log.amgx.parallel
```

Use a fresh case copy and a matching `decomposeParDict`. On a cluster, the master rank must have access to the allocated GPU. This adapter does not distribute one linear system across multiple GPUs; gathering the matrix can limit scalability and memory capacity. Processor and conformal cyclic interfaces are supported by the documented adapter; non-conformal interfaces and rotational cyclic vector-component solves have limitations. Mesh topology changes are supported upstream but should be validated for the particular OpenPDAC case. Mixed precision is not recommended by the upstream adapter documentation.

## 7. Performance and numerical validation

GPU acceleration is not guaranteed. The adapter incurs matrix conversion, communication, transfer, setup and residual-check costs. Small or easy-to-solve systems may be faster on the CPU. GPUs such as the RTX A4000 also have limited FP64 throughput compared with HPC GPUs.

Use identical meshes, initial conditions, numerical controls, output settings and CPU rank counts for comparisons. Suggested experiments:

| Test | Pressure | Energy |
| --- | --- | --- |
| A | Original CPU solver | Original CPU solver |
| B | AmgX | CPU |
| C | CPU | AmgX |
| D | AmgX | AmgX |

For pressure, compare GS, DILU and JACOBI smoothers and different setup intervals. PCG is an option only for matrices satisfying its symmetry and positive-definiteness requirements, with a compatible preconditioner. For energy, compare AMG and block Jacobi without AMG. Keep tolerances fixed initially.

Compare wall-clock time per step and per unit of simulated physical time, linear iterations, PIMPLE and energy-corrector counts, time-step evolution, mass conservation, pressure, temperature and phase velocities/fractions. For controlled comparisons, consider a fixed time step in a separate validation test. Use `amgxTiming yes` to identify transfer, setup and solve costs; disable verbose output for timing runs. Multiple cached field states can increase GPU memory usage when many dispersed phases are present.

The installation and GPU execution described here were tested successfully on the workstation specified above. No quantitative speedup or comprehensive numerical equivalence is claimed. MPI, alternative hardware, additional equation types and the split test below require separate validation.

### Check invariance under phase splitting

Use the CPU and GPU configurations in the table above. For each configuration,
run a parent case and a split case from the same physical state. Replace one
solid phase by two classes with identical particle properties. Start with
50/50 and repeat with 70/30 and 90/10. Partition the parent volume fraction,
imposed solid fluxes and phase-specific residual fractions by the same weights.
Copy intensive fields such as velocity and granular temperature to both classes.
Keep the other phases, total loading and boundary conditions consistent.

At each common output time, compare corresponding cells on the same mesh.
For a first test, use a fixed time step and disable mesh adaptation in both cases.

| Comparison | Quantity to evaluate | What it isolates |
| --- | --- | --- |
| Parent vs split on CPU | Absolute difference between the parent solid fraction and the sum of its two daughters | CPU split error |
| Parent vs split on GPU | The same difference using the GPU parent as the reference | GPU split error |
| CPU vs GPU, parent only | Differences in pressure, solid fraction, velocity and granular temperature | Effect of changing the linear solver |

Report the maximum and volume-weighted mean absolute differences over all
cells as functions of time. Also check the maximum departure of the sum of
all phase fractions from one and the final mass error of each phase.
Compare the two split-error histories before drawing conclusions about the
GPU solver. For rapidly diverging flows, compare early-time growth and
time-averaged observables over the same physical window. Set acceptance
criteria for the application before comparing timings.

## References

- [NVIDIA AmgX source and build instructions](https://github.com/NVIDIA/AMGX)
- [coupledSimpleFoam GPU-AmgX documentation](https://github.com/dhanninacs/coupledSimpleFoam/blob/main/doc/GPU-AMGX.md)
- [OpenPDAC-14](https://github.com/demichie/OpenPDAC-14)
