# Building Imago

This note covers how to build the Imago engine: the normal
production build, and the opt-in debugging builds used by the
bug-squashing campaign in `dev/campaigns/debug.md`. It is meant to be read
cold -- you should be able to pick "I want a leak-checking build"
without reading any CMake.

It is written for developers on the group's cluster, where the
compilers come from the `cpg` and `cpgp` conda environments named
below. If you simply want to install and use Imago on your own
machine, the step-by-step version with nothing site-specific in it
is the Setup section of the documentation site,
<https://umkc-cpg.github.io/imago/overview/setup.html>; the two
agree on every command, and this note adds the toolchain detail
behind them. That section's Software Environment page is the one
place that explains how to create `cpg`, `cpgp` and the Python
virtual environment from the recipes in `dev/env/` and what the
`cpg` and `cpgp` shell shortcuts do; its Imago Configuration page
does the same for `imagorc` and the `simago` shortcut.

## Prerequisites (environment)

Imago is built with CMake and a Fortran compiler that **must match
the compiler that built the HDF5 library** -- the two cannot read
each other's `.mod` files. On this system the compiler is reached
through an HDF5 wrapper around gfortran, and **which wrapper depends
on the environment**: `cpg` carries the serial HDF5 and so supplies
`h5fc`, while `cpgp` carries the MPI-enabled build and supplies
`h5pfc` instead -- neither environment has the other's. So `FC` is
not a constant to be set once in a shell startup file; a hardcoded
`FC=h5fc` is correct in `cpg` and names a missing program in `cpgp`.
The build also reads `IMAGO_DIR` to know where to install.

The normal session setup (the shell aliases expand to this):

- `cpg` -- activate the conda environment and set
  `LD_LIBRARY_PATH`.
- `simago` -- activate the project virtualenv and `source
  .imago/imagorc` (which sets `IMAGO_DIR`, `IMAGO_BIN`, etc.).

With that done, `h5fc`, `cmake`, and the databases are all on the
path.

The recipes behind those environments are in `dev/env/`: `cpg.yml`
and `cpgp.yml` for the two conda environments and
`imago-requirements.txt` for the virtualenv, each with loose version
constraints. `dev/env/hellbender/` holds the same three files with
every version written out, as captured from this cluster.

## Normal (production) build

The hand-driven production trees live in `build/base` and
`build/debug`. The `base` tree is the visible foundation the build
flavors overlay (`gfortran-base` today, `intel-base` in the future);
it is named for that role, not for a build type, so the name stays
accurate as the default toolchain changes. From a configured
session:

```
cdbase               # cd $IMAGO_DIR/build/base
cmake ../..          # configure (defaults to an optimized build)
make install         # build and install into $IMAGO_DIR/bin
```

For a debug build use `build/debug` and
`cmake -DCMAKE_BUILD_TYPE=Debug ../..`. These two trees, and the
installed `bin/`, are the known-good production artifacts.

The two executables produced are `imago` (the general multi-k,
complex build) and `imagoG` (the gamma-point-only, real build,
which is faster and uses about half the memory). `imago.py`
selects between them automatically from the k-point files.

### The processor level (`IMAGO_MARCH`)

The programs are compiled for processors of the level `x86-64-v3`:
those with AVX2 and the fused multiply and add, which is every
Intel processor since 2013 and every AMD processor since about
2015. This makes a calculation about 9% faster than a build that
assumes nothing, and one build still runs on every node of a mixed
cluster.

**If a program stops at once with `Illegal instruction`,** the
processor it is running on is older than the level. Configure again
without a level and rebuild:

```
cmake -DIMAGO_MARCH=none ../..
make install
```

Other values: `-DIMAGO_MARCH=native` compiles for the machine doing
the build alone (the programs may then fail on a different machine),
and any other name is passed to the compiler's `-march` as it
stands. The default is `x86-64-v3`. The setting applies to gfortran;
it needs gfortran 11 or later, and an older compiler is told to go
on without it. Total energies differ in about the eleventh decimal
place between levels.

### Updating only the scripts and data files

The scripts, the `kaleidoscope` package, and the `.imago/` rc files
are pure Python/bash, and the data files in `share/` are plain files,
so refreshing them needs no compile and no flavor. The
`imago_scripts` shell function -- defined in `envs.sh`, which
`imagorc` sources for you -- does exactly that:

```
imago_scripts                    # scripts + kaleidoscope + data + rc
imago_scripts --no-rc            # leave the .imago/ rc files alone
imago_scripts --no-kaleidoscope  # skip the kaleidoscope package
imago_scripts --no-data          # leave the share/ data files alone
```

The data files go with the scripts because the scripts read them and
show them to the user (`makeinput.py` prints `share/xc_code.dat` when
given an exchange-correlation code that is not in it), so the two
must not be left out of step. The packed databases (`*.tgz`) are
copied as they are and are not unpacked.

It drives CMake's install step for only the install components that
need no compiling, so the Fortran engine is never rebuilt -- the engine is
compiled per *flavor* (see the section below), which has nothing to
do with installing a script. The first call configures the
production tree `build/base` if it is missing; that step is a
configure, not a build, but CMake still probes the compiler, so an
HDF5 wrapper has to be on the path for it.

Either environment supplies one, and `imago_scripts` picks from what
is actually present rather than trusting `$FC` -- `$FC` if it
resolves, else `h5fc`, else `h5pfc` -- and reports the choice. That
matters because the two environments carry different wrappers, so an
`$FC` naming `cpg`'s `h5fc` is simply absent under `cpgp`: a
configure failure with nothing actually wrong behind it. When the
wrapper chosen is not `h5fc` the run says so, because `build/base`
is the *production* tree and whatever is cached in it is what a
later `make install` there would link the engine against. Use `cpg`
for that first call if you want the serial production binary. After
the configure, every refresh is instant and needs no compiler.

## Debugging builds (the bug-squashing campaign)

The top-level `CMakeLists.txt` adds opt-in instrumentation options,
all **default OFF**. With every option off, the build is
byte-for-byte identical to the production build above -- the
instrumentation is only ever *added*, never substituted, so the
known-good default is never disturbed.

| Option             | Adds                                       |
| ------------------ | ------------------------------------------ |
| `IMAGO_CHECKS`     | runtime checks: array bounds, etc.         |
| `IMAGO_FPE_TRAP`   | trap FP exceptions (invalid / divide-by-   |
|                    | zero / overflow) at the point of origin    |
| `IMAGO_INIT_SNAN`  | initialize reals to signaling NaN, so any  |
|                    | use of an uninitialized value traps        |
| `IMAGO_WARN_EXTRA` | the extra, audit-grade compiler warnings,  |
|                    | CORRECTNESS diagnostics only               |
| `IMAGO_WARN_PERF`  | performance warnings: hidden array copies. |
|                    | Kept apart from the audit set on purpose;  |
|                    | see the note below                         |
| `IMAGO_SANITIZE`   | a sanitizer: `address`, `undefined`, or    |
|                    | `leak` (default `none`)                     |
| `IMAGO_PROFILE`    | `-g -fno-omit-frame-pointer`: symbols and  |
|                    | stack frames for profilers, code unchanged |
| `IMAGO_GPROF`      | `-pg` on compile and link: gprof hooks     |
|                    | (call counts / call graph; perturbs time)  |
| `IMAGO_MPI`        | `-DIMAGO_MPI`; FC must be an MPI wrapper   |
|                    | (`h5pfc`); see "Parallel toolchain"        |
| `IMAGO_ELPA`       | `-DIMAGO_ELPA` + ELPA/ScaLAPACK include and|
|                    | link lines via pkg-config; needs IMAGO_MPI |

**Why the two warning options are separate.** `IMAGO_WARN_PERF`
turns on `-Warray-temporaries`, which reports hidden array copies.
Those are a COST, not a defect. One sweep produced 187 of them
against 4 genuine correctness warnings, so bundling the two makes
the correctness warnings impossible to find -- which is the whole
purpose of the audit build. Turn `IMAGO_WARN_PERF` on when you are
hunting for speed, and leave it off when you are hunting for bugs.

You can compose these by hand onto any build, e.g.:

```
cmake -DCMAKE_BUILD_TYPE=Debug -DIMAGO_SANITIZE=address ../..
```

### Presets (the easy way)

`CMakePresets.json` bundles the common combinations. Each preset
builds into its **own** tree `build/<preset-name>/` and installs to
a throwaway prefix inside that tree, so a preset can never overwrite
the production install or the `build/base` / `build/debug` trees.

```
cmake --preset gfortran-asan     # configure
cmake --build --preset gfortran-asan   # build (or: make -C build/gfortran-asan)
```

| Preset             | What you get                               |
| ------------------ | ------------------------------------------ |
| `gfortran-serial`  | optimized serial, no MPI/ELPA (reference)  |
| `gfortran-debug`   | the historical debug flags                 |
| `gfortran-audit`   | debug + checks + FP traps + signaling NaN  |
|                    | + extra warnings (static/runtime hunting)  |
| `gfortran-asan`    | debug + AddressSanitizer (+ leak) + checks |
| `gfortran-profile` | RELEASE code + symbols + frame pointers    |
|                    | (timings and callgrind; see the ledger,    |
|                    | `dev/campaigns/performance.md`)            |
| `gfortran-gprof`   | profile preset + `-pg` (gprof call counts  |
|                    | and call graph; its timings are perturbed) |

So: "I want a leak-checking build" -> `gfortran-asan`; "I want
every warning the compiler can give" -> `gfortran-audit`; "I want
to know where the time goes" -> `gfortran-profile` under
`valgrind --tool=callgrind`, and `gfortran-gprof` only when a
call count or the call graph is the question.  The profile
preset's binaries run at full optimized speed, so a wall-clock
baseline taken with them is a baseline for the production build.

Intel (`ifort`) presets are deferred: they need an `h5fc` that
wraps `ifort` (a matching HDF5 build), tracked as step 0c in
`dev/campaigns/debug.md`.

## Parallel toolchain (the `cpgp` environment)

The MPI + ELPA build (ARCHITECTURE 6.5-6.6, `dev/campaigns/performance.md`)
compiles against a second conda environment, **`cpgp`** -- the
group's general `cpg` env plus a trailing `p` for *parallel*.
It exists because conda cannot hold the serial (`nompi`) and the
MPI builds of HDF5 in one environment: `cpg` keeps the serial
HDF5 that the serial binaries and the performance baselines were
built with, and `cpgp` carries the MPI-enabled HDF5 (`h5pfc`, a
wrapper around `mpifort`), openmpi, ScaLAPACK and ELPA, on the
same gfortran major and the same OpenBLAS family, so a binary
from `cpgp` differs from a `cpg` build only in the parallel
libraries. The recipe is `dev/env/cpgp.yml`:

```
mamba env create -f dev/env/cpgp.yml     # first time
conda activate cpgp
h5pfc -showconfig | grep -i "parallel hdf5"   # -> yes
```

The Python side does not move: imago's venv is self-contained
and links neither HDF5 nor MPI, so one venv serves both envs.

**Build rule: both environments must carry the same sysroot
(`sysroot_linux-64=2.28`).** The sysroot is not a formality.
glibc 2.28's sysroot ships `finclude/math-vector-fortran.h`,
which gfortran pre-includes so that `exp`, `sin`, `cos` and
`pow` inside vectorizable loops become calls into libmvec, the
SIMD math library; a 2.17 sysroot predates that library, and a
compiler sitting on one emits scalar `libm` calls whatever
flags it is given. The difference is worth 1.7x on imago's
electrostatic setup and nothing on any other stage
(`dev/campaigns/performance.md`, "The two toolchains are not equally
fast"). `cpg` was raised to 2.28 on 2026-08-25 to match
`cpgp`; if either is ever rebuilt, check with
`gfortran -v -c -x f95 /dev/null -o /dev/null 2>&1 | grep
fpre-include` that the pre-include is present in both.

Build with the preset, which sets `FC=h5pfc` and turns on
`IMAGO_MPI` and `IMAGO_ELPA` (plus `IMAGO_PROFILE`, so parallel
runs profile like serial ones):

```
conda activate cpgp
cmake --preset gfortran-mpi
cmake --build --preset gfortran-mpi
```

`IMAGO_MPI` refuses to configure unless `FC -show` expands to an
MPI command line -- the "compiler must match HDF5" rule of the
prerequisites section, applied to the parallel HDF5. `IMAGO_ELPA`
finds ELPA through pkg-config (`elpa.pc` also names ScaLAPACK,
LAPACK and BLAS on its link line). Neither option adds compiler
flags of its own beyond `-DIMAGO_MPI` / `-DIMAGO_ELPA` and the
ELPA include path; the MPI flags come from the wrapper.

Launch (verified on two nodes, 2026-08-19): `mpirun -np
"$SLURM_NTASKS" …` inside the batch script -- the group's LAMMPS
precedent -- spans nodes correctly, and the cross-node ELPA
handshake (`elpa_init` / `elpa_allocate`) succeeds under it.
`srun --mpi=pmix` behaves identically and is the working
alternative. Do NOT use `srun --mpi=pmi2`: OpenMPI 5 dropped
PMI-2 support, so it silently launches N independent one-rank
worlds AND returns exit code 0 -- only a rank/size printout
betrays the fragmentation. (A benign PMIx stderr warning about
a missing `munge` component accompanies every launch; PMIx
falls back to its native security plugin and the runs are
unaffected.) Note also that `mpirun` inside a SLURM job takes
its slot count from the allocation: request `-n` at least as
large as the widest `-np` you will launch, or mpirun refuses
with "not enough slots" before any rank starts.

Logs under many ranks: rank 0 writes `fort.20` exactly as the
serial program does, and it is the only log a normal parallel
run leaves -- the other ranks' copies of the same output are
discarded. Set `IMAGO_RANK_LOGS=1` in the environment to give
every worker rank its own `fort.20.rNNNN` file instead, for
debugging sessions where one rank's view of events is the
question. Error messages never depend on this switch: aborts
are rank-stamped and written to standard error, which the
launcher aggregates into the job's error file.

## Build flavors: running an instrumented binary on a real job

The instrumented builds are never installed over the production
`bin/`. Instead they live as **flavors** under
`$IMAGO_DIR/envs/<flavor>/bin`, and you switch the active toolchain
to one with a single command. A flavor's bin is just symlinks to
the production `bin/` with the engine executables (`imago`,
`imagoG`, ...) overlaid by the flavor build -- so every helper
script and the `share/` database are reused unchanged, nothing is
duplicated, and the production install is never touched.

The two halves come from different places, which is what decides
what has to exist first. The engine half is taken from the preset's
own build tree, so a flavor can be added before the production
engine has ever been compiled. The script half is symlinked from
`bin/`, so run `imago_scripts` before adding a flavor if `bin/` is
still empty -- otherwise the flavor gets its engine but none of the
Python drivers that call it, and `envs.sh` says so when it happens.

The switcher is `envs.sh`. Like the `imagorc` file, it is tracked
in `.imago/` from the clone and sourced in place -- it is never
installed as a program. In fact `imagorc` sources it for you at the
end, so the single rc line you already have is enough to make the
`imago_env` function available:

```
source "$IMAGO_DIR/.imago/imagorc"
```

Then:

```
imago_env --add asan      # build the gfortran-asan preset and
                          #   assemble envs/asan/bin (one-time)
imago_env asan            # activate it: repoints IMAGO_BIN at the
                          #   asan flavor for this shell
imago.py                  # now runs the instrumented engine
imago_env                 # back to the production install
imago_env --list          # show which flavors are built
imago_env --update asan   # recompile it after a source change or
                          #   a git pull, and reassemble its bin
imago_env --update        # the same for every flavor that is built
```

`--add` creates a flavor and `--update` maintains one. The two do
the same work -- an incremental preset build followed by reassembling
the flavor bin -- but `--update` refuses a name that is not built, so
a mistyped name is reported rather than starting a fresh build of
another preset. Reassembly matters because the bin holds one link per
file: a script or program that is new since the flavor was assembled
does not appear in it until then.

A flavor has to be updated from the environment it was built in
(`cpgp` for `mpi`, `cpg` for the rest), so the form with no name
cannot rebuild every flavor in one go when both kinds exist. It
rebuilds the ones the active environment allows, leaves the others
with their previous build, and names the ones that failed. When
iterating on Fortran, `cmake --build --preset gfortran-<name>` run
from `$IMAGO_DIR` recompiles without reassembling, which is enough
because the engine entries in the flavor bin are links into that
build tree.

`imago.py` launches the engine as `$IMAGO_BIN/imagoG`, so activating
a flavor selects which build runs with no code changes. Activation
is per-shell, so different terminals can run different flavors at
once. For an `asan` flavor, `envs.sh` sets a sensible default
`ASAN_OPTIONS` (leak detection on) that you can override. `imago.py`
also has a built-in `-valgrind` flag for running the stock binary
under valgrind without any rebuild.

A worked example (a full Gamma SCF under AddressSanitizer) is
recorded in `dev/campaigns/debug.md` (Phase 0d).
