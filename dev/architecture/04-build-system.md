## 4. Build System

- Fortran 90; CMake out-of-source build in `build/`
- Compiler set via `$FC` (must match HDF5-compiled compiler)
- Install prefix via `$IMAGO_DIR`
- HDF5 required for primary I/O in imago
- Supported compilers: gfortran, ifort
- `src/atomicBasis/` is built after `src/imago/`, because its
  test program `radialIntegralTest` links the Gaussian integral
  library defined there. Its executables (`basisContract`, the
  test programs `radialIntegralTest` and `atomXCTest`, and
  `atomRSCF` when its sources exist) each have a module
  directory of their own, since they compile source files in
  common: the directory's shared files, and `src/kinds.f90`,
  `src/constants.f90` and `src/xcFunctionals.f90`.
- `src/xcFunctionals.f90` is named in five source lists: the
  engine's two (`src/imago/complex/` and `src/imago/real/`,
  directly after `constants.f90` so that it is compiled
  before `potentialUpdate.F90`), the test program
  `xcFunctionalTest` (`src/imago/auxiliary/`), and
  `atomRSCF` and `atomXCTest` (`src/atomicBasis/`).

### 4.1 Debug instrumentation and build flavors

The top-level `CMakeLists.txt` carries opt-in instrumentation
options -- `IMAGO_CHECKS`, `IMAGO_FPE_TRAP`, `IMAGO_INIT_SNAN`,
`IMAGO_WARN_EXTRA`, and `IMAGO_SANITIZE` -- all default OFF.  With
every one of these off they add nothing to the compile and link
flags, so the production default is never disturbed; the
instrumentation is only ever appended. (The processor level of 4.3
is a separate setting, and is on by default.)
`CMakePresets.json` bundles the common combinations as named
presets (`gfortran-serial` / `-mpi` / `-debug` / `-audit` / `-asan`
/ `-profile` / `-gprof`), each
building into its own tree and installing to a per-preset sandbox,
so a preset can never overwrite the production install.

A *build flavor* is an alternative build of the engine kept under
`$IMAGO_DIR/envs/<flavor>/bin` -- e.g. `asan` for leak hunting,
`audit` for checks + traps + warnings, and later profiling and
parallel-debug builds.  Because only the compiled Fortran
executables differ between flavors (the Python helper scripts and
the `share/` database are compiler-agnostic and identical), a
flavor bin is just symlinks to the production bin with the engine
executables overlaid.  The `envs.sh` switcher (tracked in `.imago/`
from the clone and sourced into the shell, alongside `imagorc`,
never installed as a program) provides `imago_env <flavor>`, which
activates a flavor by repointing only `IMAGO_BIN` (and
`PATH` / `PYTHONPATH`) at it -- `share/` and `.imago/` are reused,
so no data is duplicated and the production install is untouched.
This is the durable replacement for ad-hoc overlay directories.
Activation is per-shell, so different terminals can run different
flavors at once without interference.  Operational details live in
`BUILD.md`; the bug-squashing campaign that motivates the
instrumented flavors is in `dev/campaigns/debug.md`.

### 4.2 Default toolchain: parallel by default (direction)

This section records a decision, not its execution -- none of the
changes below are in the code yet. The intended default build is
the parallel one: MPI with the ELPA eigensolver (the `gfortran-mpi`
preset -- `FC=h5pfc`, `IMAGO_MPI` and `IMAGO_ELPA` on), rather than
the serial build. This follows VISION Goal 7: intra-problem
parallelism is the path a large secular problem needs, and the
teaching and research environments Imago targets (a provisioned
Ubuntu VM or a teaching cluster) carry the parallel stack, so the
parallel toolchain is the common case. A serial build is kept as an
explicit, named fallback for a host that lacks the parallel
libraries; the nanoHUB path is deferred until its own
parallelization is investigated and does not constrain this.

Naming follows from that. The serial preset is renamed from the
vague `gfortran-release` to `gfortran-serial` -- "release" named an
optimization level, not the axis that now matters, which is serial
versus parallel. Both `gfortran-serial` and `gfortran-mpi` are
optimized builds and differ only in whether the MPI/ELPA paths are
compiled in. The production install (`$IMAGO_DIR/bin`) is then built
with the parallel settings -- the `gfortran-mpi` configuration
installed to `$IMAGO_DIR` rather than to a per-preset sandbox -- and
`gfortran-serial` is reached as a flavor (`imago_env serial`).

Two consequences a reader must not miss. First, the default
eigensolver changes. The serial build calls LAPACK's `ZHEGV`, while
the MPI build uses ELPA even at a single rank, so making MPI the
default changes the default solver from `ZHEGV` to ELPA. These are
different algorithms, so the acceptance gate for the change is
physical agreement within the convergence noise floor across the
reference cells -- not bit-for-bit identity. (The electrostatic
setup is already known bit-identical from the performance campaign;
it is the solve that differs.) A one-rank MPI run needs no `mpirun`
and reproduces the serial user experience -- the launcher appears
only when a job asks for ranks -- but "one rank" is one ELPA rank,
not the serial `ZHEGV` path.

Second, the switcher's reserved names were decoupled from the build
name ahead of the flip (done). `envs.sh` reaches the installed
default only through no-argument / `prod` / `production` -- whatever
build is installed -- and every other name, `serial` and `mpi`
included, is an ordinary flavor. No build name is conflated with the
default, so the switcher stays correct whichever build production
becomes. The retired `release` alias had no callers.

Retiring `gfortran-debug`. Its flags come entirely from
`CMAKE_BUILD_TYPE=Debug` (`-Og -g -fcheck=all -fimplicit-none
-Wall -fbacktrace -DDEBUG`), and both `gfortran-audit` and
`gfortran-asan` build with that same Debug type and then add
instrumentation on top -- so every check `gfortran-debug` provides
is already contained in them. Its checks are fully superseded. The
only property it uniquely offers is mildness: audit adds
floating-point traps, signaling-NaN initialization, and an extra
warning set that can halt or add noise on benign conditions, and
asan is heavyweight. The direction is to retire the generic
`gfortran-debug` in favor of the explicit builds -- `gfortran-audit`
for checks and traps, `gfortran-asan` for memory errors -- with
audit as the everyday interactive-debug build. The one thing a
clean deletion loses is a plain gdb build with no traps; a reader
who wants that can instead keep a minimal build under a name that
says so.

Implementation order, when this is taken up: (1) rename the serial
preset and build the production install from the `gfortran-mpi`
configuration; (2) prove the noise-floor agreement gate above;
(3) update the `envs.sh` reserved-name mapping (done -- the switcher
no longer conflates a build name with the installed default);
(4) update `BUILD.md` and the preset list in 4.1; (5) retire or
rename `gfortran-debug`.

### 4.3 The processor level of the build

**One build serves every node, at a named processor level.** The
programs are compiled for the level `x86-64-v3` unless the builder
says otherwise (ruled by the programmer 2027-01-01). The setting is
`IMAGO_MARCH` in the top-level `CMakeLists.txt`, and its value is
given to gfortran as `-march=<value>`.

**Why a level is named at all.** With no such flag a compiler
writes for the first processor of the x86-64 family and uses nothing
added since. The level `x86-64-v3` admits vectors of four double
precision numbers (AVX2) and the fused multiply and add. Measured on
a 72-atom quartz cell, the electronic potential integrals are 16%
faster and the run 9% faster than with no level
(`dev/notes/lattice-sum-factorization-2026-12-31.md`, section 12.6).

**Why this level and not the machine's own.** The cluster this code
is developed on is mixed: AMD nodes and three generations of Intel
nodes. A build for the machine it is made on (`native`) may stop
with "Illegal instruction" on another kind of node, and to avoid
that it would take a build for each kind and a way to choose among
them at run time. `x86-64-v3` is held by Intel processors since 2013
and AMD processors since about 2015, so one build runs on all of
them; and where `native` was measured it gave nothing more. Builds
for each kind of node are not made unless a measurement shows a gain
that is worth that machinery.

**The values.** `x86-64-v3` (default); `native`; `none` (no flag, for
a machine older than the level); any other name goes to `-march` as
it stands.

**What a user can meet.**

- On a processor older than the level a program stops at once with
  "Illegal instruction". The cure is `-DIMAGO_MARCH=none` and a
  rebuild. `BUILD.md` says so.
- Results differ in their last digits between levels (2e-11 Hartree
  in the total energy of the measured cell), because the fused
  instruction rounds once where two instructions round twice. A
  comparison of energies between builds at different levels needs a
  tolerance.

**Limits.** The flag is applied for gfortran on x86-64 only; for
another compiler or processor the setting is reported and ignored
(ifort has a like flag, not wired in). A level the compiler does not
know is reported and left out. The machines of nanoHUB have not been
examined; if they are older than the level, that build sets `none`.
The linear algebra libraries are outside this setting: they are
built by others and choose their own instructions.

---

