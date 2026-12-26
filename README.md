# Welcome to xfemm

Welcome to the xfemm project. xfemm is a software project intended to
create a direct interface to a high quality magnetics finite element code
based on FEMM. The objective of xfemm is to create a cross-platform
command line magnetics finite element solver written in standard C++, a
set of magnetics problem definition and post-processing functions in
native Matlab/Octave code, and a mex interface to the solvers

## NOTE TO USERS

If you use xfemm, particularly for industrial work, but also academic, 
it will be greatly appreciated if you could write an email stating this 
and how it has supported your work. This is a low-cost way to ensure 
further development and maintenance will continue! Contact the authors 
on the discussion forum, or you will find an email address in the source 
files.

If you wish to cite xfemm in your work, please use the following:

Crozier, R, Mueller, M., "A New MATLAB and Octave Interface to a 
Popular Magnetics Finite Element Code", Proceedings of the 22nd 
International Conference on Electric Machines (ICEM 2016), September 
2016.

We would also suggest you cite the original FEMM program.

## License

Except for files and components that carry a separate third-party licence,
XFEMM is available under the GNU General Public License, version 3, or (at
your option) any later version (`GPL-3.0-or-later`). See [LICENSE](LICENSE)
for the complete GPLv3 text and [LICENSING.md](LICENSING.md) for the
relicensing history, David C. Meeker's additional licence grant, and
third-party exceptions.

Bundled third-party components retain their own licences. In particular,
the GPL relicensing does **not** relicense Triangle; see
[`cfemm/LICENSE-triangle.txt`](cfemm/LICENSE-triangle.txt). The bundled Lua
sources remain under the terms in
[`cfemm/LICENSE-Lua.txt`](cfemm/LICENSE-Lua.txt). Files carrying other
explicit third-party licence notices retain those terms.

## Installation and Setup

There are two ways to make use of the xfemm project. One is to use it as
a collections of standalone programs run from the command line. The other
is to use it through the Matlab/Octave programming language.

The standalone programs are fmesher and fsolver. There is also a library
of post-processing functions called fpproc, but no standalone program
interface is provided to this at this time, you will have to create your
own (note that the Matlab/Octave interface does, however, provide full
access to fpproc). 

## Compiling Standalone Binary Programs

Released versions of xfemm come with pre-built binaries. But if you want
to compile xfemm on your platform, you can do so quite easily with cmake
and your compiler of choice. Run cmake on the CMakeLists.txt in the cfemm
directory to create the build system, and then build the project. On Linux
this would be done as

    cd <install dir>/xfemm/cfemm
    cmake .
    make

the binary files are found in the xfemm/cfemm/bin directory

### Selecting the default mesher backend

The CMake test build uses Triangle by default. To run the complete standard test
suite with the Tangle backend selected wherever xfemm constructs its default
mesher, use a separate build directory:

    cmake -S cfemm -B build-tangle -DXFEMM_MESHER_BACKEND=Tangle
    cmake --build build-tangle
    ctest --test-dir build-tangle --output-on-failure

`XFEMM_MESHER_BACKEND` accepts only `Triangle` or `Tangle`. It controls the
default used by the fmesher executable, femmcli meshing commands, and
`AnalysisSession`, so the normal mesher/solver/post-processor tests exercise the
selected path rather than a backend-specific subset. The fmesher command line can
override the configured default for an individual run with
`--mesher-backend=triangle` or `--mesher-backend=tangle`.


### Side-note: Compiling with an external triangle

Xfemm ships with triangle 1.6 by Jonathan Shewchuk of the Carnegie Mellon
University, which was released in 2005.  There is a newer (unofficial) version
available, that also incorporates the aCute mesher developed at the University
of Florida, Gainesville.  This version has the main goal "to turn Triangle into
a re-usable library and the introduction of a simplified C API."

You can get the new triangle code here:
https://github.com/wo80/Triangle

If you install the external triangle to a standard location (e.g. /usr/local),
xfemm will automatically pick it up. You can notice this by the line "Found
triangle <version>" when you run cmake.  If you install the external triangle
in a different location, you'll need to tell cmake where to find it:

    cd <install dir>/xfemm/cfemm
    cmake . -DCMAKE_PREFIX_PATH=<triangle install dir>
    make

## Optional PETSc linear solver backend

The linear systems that the solvers build can optionally be solved with
PETSc instead of the built-in conjugate-gradient solver.  This gives access
to the PETSc solver/preconditioner catalogue (CG, GMRES, BiCGStab, ... ;
Jacobi, SOR, ILU, Hypre AMG, and direct solves via LU/MUMPS/SuperLU) and to
better convergence diagnostics.

A PETSc build with complex scalars is required (e.g. the Debian/Ubuntu
package `libpetsc-complex-dev`).  Enable it at configure time:

    cd <install dir>/xfemm/cfemm
    cmake . -DXFEMM_USE_PETSc=ON
    make

The PETSc backend is then selected at run time with the
`XFEMM_SOLVER_BACKEND` environment variable:

    XFEMM_SOLVER_BACKEND=petsc fsolver <problem>

The legacy solver remains the default, so existing scripts are unaffected.
The PETSc solver/PC choices can be tuned with the standard `PETSC_OPTIONS`
environment variable, e.g.:

    PETSC_OPTIONS="-ksp_type cg -pc_type hypre -pc_hypre_type boomeramg" \
        XFEMM_SOLVER_BACKEND=petsc fsolver <problem>
    PETSC_OPTIONS="-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type mumps" \
        XFEMM_SOLVER_BACKEND=petsc fsolver <problem>

For compatible real CG/GAMG solves on PETSc 3.22 or later, xfemm now
[guards the finest Chebyshev interval](docs/native-multigrid.md#spectral-guard)
by default. To retain PETSc's automatic estimates, append
`-xfemm_gamg_guard false` to `PETSC_OPTIONS` before PETSc initializes.
For example, to select GAMG with the guard off, use

    PETSC_OPTIONS="-pc_type gamg -xfemm_gamg_guard false" \
        XFEMM_SOLVER_BACKEND=petsc fsolver <problem>

See the [five-repeat comparisons](docs/benchmarks/gamg-repeats.md)
for measured benefits and slowdowns.

Known limitation: harmonic problems that use the Newton iteration
(`ACSolver = 1` in the problem file) are not yet supported by the PETSc
backend; use the legacy backend for those.

### Legacy real PCG storage

Real legacy PCG uses packed rows by default. The initial residual check
uses the assembled linked lists, so a zero load or an already converged
starting guess avoids copying the matrix. When iterations are needed,
each solve builds a fresh contiguous copy for matrix products and SSOR.
Both representations occupy memory during iteration.

Set `XFEMM_LEGACY_PCG_STORAGE=linked` to keep only the original linked
lists for memory-constrained runs or reference comparisons. Set it to
`packed` or leave it unset for the default. Complex solvers, PETSc linear
systems and node ordering are unchanged.

## Tiled meshes and repeated magnetic solves

For planar magnetostatic machines, a tiled mesh stores repeated rotor and
stator pieces once. Use a Tangle-enabled build and a tiled JSON model.
Tiled JSON v2 uses the same [block mesh diameter](docs/native-session-options.md#block-mesh-size)
as a conventional `.fem` file. Existing v1 files retain their area limits.
The [session guide](docs/native-session-options.md) includes Python,
MATLAB and Octave examples, build instructions and supported combinations.
See the [performance report](docs/benchmarks/performance-guide.md) for
matched coarse and dense sector, full-ring and eccentric machine timings,
iteration counts and peak memory.

For full-ring eccentric rotor force sweeps see the
[conforming air and session examples](docs/annular-motion.md) and
[large-displacement measurements](docs/benchmarks/annular-sweep.md).
These distinguish physical clearance from element quality and force
convergence. Use a fixed mechanical angle for a conforming displacement
sweep. Reconnecting the strip during rotation can introduce torque steps.

Start with `setNativeInstanced(true)` and the default `ordinary` method.
Use `setNativeSolver` to select an alternative for this session.

| Problem | Methods to consider |
|---|---|
| Linear materials | `linear` checks the full residual. `explicit` and `implicit` eliminate tile interiors and solve for interface values. |
| Nonlinear steel | `newton` performs exact elimination. `hybrid` keeps nonlinear regions global. `lagged` uses earlier factors to precondition the current equations. |
| Nonlinear steel with a direct interface solve | `newton-amd` uses panels locally. `newton-gram` uses sparse Gram products. Both use CHOLMOD on the tile interface. |

The two direct methods require `-DXFEMM_ENABLE_NEWTON_CHOLMOD=ON` in
CMake or `'UseNewtonCholmod', true` in `mfemm_setup` on glibc Linux.
The Gram path also needs METIS. Unsupported selections raise an error.
The experimental traversal and extraction switches in the report are
benchmark options, separate from the session methods.

Use `setTemplateOrdering` before the first solve. Enable
`setNativeWarmStart` for eligible repeats, `setNativeStiffnessCache`
for reusable stiffness terms and `setNativeVolumeBatching` for batched
assembly. For the ordinary PETSc path, `setNativeMultigrid` enables
[reusable GAMG interpolation](docs/native-multigrid.md). After a solve,
`machineOutputs` reads circuit quantities and optional air-gap loads
without expanding the mesh. It works without CHOLMOD. All these
optimisations are opt-in. Existing solver and mesher defaults remain unchanged.

## Compiling Matlab Interface

Detailed instructions for compiling the Matlab inteface can be found in
the README file provided in the mfemm directory. The process is fairly well 
automated.

### PETSc in MATLAB and Octave

On Linux, install the shared complex PETSc development package, Open MPI
development files and pkg-config. Use `PETSC_DIR` and `PETSC_ARCH` or
`PKG_CONFIG_PATH` to select matching PETSc and MPI installations. In a fresh
MATLAB or Octave process, add the `mfemm` directory to the path and run

```matlab
mfemm_setup('UsePETSc', true)
setenv('XFEMM_SOLVER_BACKEND', 'petsc')
```

The PETSc-enabled gateways support both `petsc` and `legacy` at runtime.
The legacy solver remains the default. Set `PETSC_OPTIONS` before the first
PETSc solve in the process to configure PETSc. The gateway that initializes
PETSc stays loaded for the life of that process so other gateways can safely
use the same PETSc and MPI state.

Call `mfemm_setup('UsePETSc', true)` in subsequent sessions to load this build.
The default `mfemm_setup()` loads the separate PETSc-free build. Start a new
process before rebuilding or switching the MEX build. After changing PETSc
installations, recompile the full set with
`mfemm_setup('UsePETSc', true, 'ForceMexRecompile', true)`.

On Ubuntu 22.04 x86-64, the packaged PETSc uses LP64 BLAS and LAPACK,
while MATLAB R2024b uses ILP64 MKL. Mixing these can crash MATLAB during
a solve. PETSc's HDF5 dependency also requires `CURL_OPENSSL_4`, which
MATLAB's bundled libcurl lacks. For this configuration, start MATLAB
with the system libraries preloaded for that process only.

```sh
lib=/usr/lib/x86_64-linux-gnu
LD_PRELOAD="$lib/libblas.so.3:$lib/liblapack.so.3:$lib/libcurl.so.4" matlab
```
