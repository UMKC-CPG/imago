---
# Fourth page of the Setup group: the optional second builds of the
# engine (parallel, debugging, profiling) kept beside production.
layout: default
title: Engine Flavors
parent: Setup
nav_order: 4
---

# Other builds of the engine: flavors

[Building and Installing](installation.html) gives you one engine, the
production build in `$IMAGO_DIR/bin`. Sometimes you want a second
engine compiled differently without giving up the first: a parallel
build for a large cell, a build full of runtime checks to locate a
crash, a build with profiling symbols to see where the time goes.
Imago calls each of these a *flavor*. You do not need one to follow
the tutorials; come back to this page when you do.

A flavor lives in its own directory, `$IMAGO_DIR/envs/<name>/bin`,
and never touches the production install. Only the compiled Fortran
programs differ from one flavor to the next. The Python scripts and
the databases do not depend on how the engine was compiled, so a
flavor's `bin` is a set of symbolic links to the production `bin/`
with the engine programs replaced by the flavor's own. Nothing is
copied twice, and a script you reinstall in production is updated in
every flavor at the same moment. (A script that is entirely *new* is
the exception: a flavor holds one link per file, so it gains the new
one only when the flavor is next updated, as described below.)

## The flavors available

| Name      | What is compiled | Use it when |
|:----------|:-----------------|:------------|
|`serial`   | Optimised code, serial HDF5, no MPI. This is the same engine as a production build made by the installation steps. | Production was built some other way (in parallel, say) and you want a serial engine beside it. On a standard install it adds nothing. |
|`mpi`      | Optimised code with MPI and the ELPA parallel eigensolver, plus profiling symbols. | The cell is large enough that one core is too slow. |
|`debug`    | Low optimisation, debugging symbols, every runtime check gfortran offers, and a backtrace on failure. | A run crashes and you need to know where. |
|`audit`    | The debug build plus floating-point exception traps, reals initialised to signaling NaN, and extra compiler warnings. | You suspect an uninitialised variable or a numerical error such as a division by zero. |
|`asan`     | The debug build plus AddressSanitizer, which includes leak detection. | You suspect memory is being overrun or leaked. |
|`profile`  | Optimised code plus symbols and stack frames; the generated code is the production code. | You want timings, or a profile from a tool such as callgrind. |
|`gprof`    | The profile build plus gprof instrumentation. | You want call counts or a call graph. Its timings are disturbed by the instrumentation, so take timings from `profile`. |

Each name corresponds to a CMake *preset* called `gfortran-<name>`,
defined in `CMakePresets.json` at the top of the repository. That
file is the place to look for the exact compiler options behind each
row. `BUILD.md`, also at the top of the repository, adds the
developer detail: the individual instrumentation options behind the
presets.

## What a flavor needs

* **CMake 3.21 or later.** Presets are a newer CMake feature than the
  plain production build requires. Check with `cmake --version`.
* **The production scripts installed.** A flavor borrows its scripts
  from `$IMAGO_DIR/bin`, so complete the production build first (or
  at least run `imago_scripts`). The engine half of a flavor does not
  depend on the production engine at all.
* **The compiler wrapper the preset names.** A preset chooses its own
  compiler and does not consult your `FC`: `h5fc` for every flavor
  except `mpi`, which uses `h5pfc`, the wrapper that an MPI-enabled
  HDF5 provides.

The `mpi` flavor needs more than the others: an MPI library, an HDF5
built against it, ScaLAPACK, and ELPA, with ELPA visible to
`pkg-config`. A serial HDF5 and an MPI-enabled HDF5 generally cannot
share one environment, so the parallel libraries live in a second
environment that you activate in place of the serial one. The
[Software Environment](environment.html#the-parallel-environment-cpgp) page
gives the recipe for it, `cpgp`. With that environment active, two
checks tell you it is complete:

```
h5pfc -showconfig | grep -i "parallel hdf5"   # should say yes
pkg-config --modversion elpa                  # should print a version
```

## Building a flavor

The `imago_env` shell function, defined by `envs.sh` like
`imago_scripts`, does the whole job. To build the `mpi` flavor:

```
imago_env --add mpi
```

This configures and compiles the `gfortran-mpi` preset in its own
tree, `build/gfortran-mpi`, and then assembles `envs/mpi/bin`. It
finishes by reporting how many programs the flavor holds. Any other
name from the table works the same way, for example
`imago_env --add asan`. Run the command in the environment whose
libraries the flavor links against: the parallel environment
(`cpgp`) for `mpi`, the ordinary one (`cpg`) for the rest.

Two messages are worth recognising. If `imago_env` notes that
`$IMAGO_DIR/bin` is empty, the flavor has an engine but no scripts;
run `imago_scripts` and add the flavor again. If it reports that the
flavor has no engine, the compile failed, and the cause is in the
CMake output just above the message.

## Using a flavor

Activating a flavor points `IMAGO_BIN`, `PATH` and `PYTHONPATH` at
its `bin` for the current shell only:

```
imago_env mpi       # this shell now runs the mpi engine
imago_env --list    # show production and every flavor that is built
imago_env           # back to the production build
```

`imago.py` starts whichever engine `$IMAGO_BIN` holds, so nothing
else changes in how you work. Because activation belongs to one
shell, two terminals can run two different flavors at once. A new
shell always starts on production, since `imagorc` sets `IMAGO_BIN`
afresh.

An engine finds its libraries when it starts, so the environment a
flavor was built in must also be active wherever it runs. For the
`mpi` flavor that means the parallel environment, both in your shell
and in a batch job.

Batch jobs deserve one more remark, because a job starts in a new
shell and would otherwise fall back to production. `makeinput.py`
handles this for you: when a flavor is active in the shell where you
run it, the submission file it writes selects the same flavor before
starting the engine, and stops the job at once if that flavor is not
built on the machine the job lands on. So activate the flavor
*before* running `makeinput.py`, not afterwards. When you also ask
`makeinput.py` for more than one core, the submission file starts
the engine through `mpirun` with that many processes; that request
only makes sense with the `mpi` flavor active.

## After changing the source

`--add` creates a flavor once. From then on, bring it up to date
with `--update`:

```
imago_env --update mpi    # recompile one flavor
imago_env --update        # recompile every flavor that is built
```

The compile is incremental, so only the source files that changed
are rebuilt, and there is no separate install step. `--update` also
reassembles the flavor's `bin`, which is how a newly added script or
program reaches it. Given a name that is not built, it stops and
tells you to use `--add`, so a mistyped name cannot start an
unintended build.

As with `--add`, the environment the flavor was built in must be
active. This matters for the form with no name: if you keep both
the `mpi` flavor and others, no single environment can rebuild them
all. `imago_env --update` then rebuilds the ones it can, leaves the
rest exactly as they were, and lists the flavors that failed so you
can update those by name from their own environment.

If you are editing Fortran and recompiling repeatedly, you can skip
the reassembly and compile the flavor's build tree directly. A
flavor's engine programs are links into that tree, so the flavor
sees the new programs as soon as the compile finishes:

```
cd $IMAGO_DIR
cmake --build --preset gfortran-mpi
```

The `cd` is required: CMake looks for `CMakePresets.json` in the
directory it is run from.
