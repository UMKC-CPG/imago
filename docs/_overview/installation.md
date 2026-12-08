---
# Fourth page of the Setup group: build, databases, checks, updating,
# and what to look at when it fails.  It assumes the software
# environment (environment.md), Imago's settings (configuration.md)
# and the shell shortcuts (shell.md) are in place and explains none.
layout: default
title: Building and Installing
parent: Setup
nav_order: 4
---

# Building and installing Imago

This page compiles the engine and installs it, with every script,
inside your clone. It assumes the two pages before it are done: the
[software environment](environment.html) provides a compiler, an
`h5fc` that wraps it and the Python packages, and
[Imago's configuration](configuration.html) has set the `IMAGO_*`
variables in your shell.

It describes an install under your own home directory, which is the
normal arrangement for a student or a single researcher. A group
install differs only in where the clone lives: one person clones
and builds it in a shared location, and everyone else sources that
install's `imagorc` file instead of their own. The steps below are
the same in both cases.

By the end you will have the engine compiled, every script on your
path and the databases unpacked.

## 1. Check the shell you are building in

Three things must be true of the terminal you build in, and each
has a one-line check:

```
echo $FC           # h5fc
which h5fc         # found, inside the compiler environment
echo $IMAGO_DIR    # your clone
```

The build reads the `FC` environment variable for the Fortran
compiler, and it must name the HDF5 wrapper so that the engine links
against an HDF5 built with the same compiler. The `cpg` shortcut of
the [software environment](environment.html#shell-shortcuts) sets it
for you. Without the shortcuts, set it yourself:

```
export FC=h5fc
```

Put that line in `~/.bashrc` only if `h5fc` is always the right
choice on your machine. On a machine with both a serial and a
parallel HDF5, the wrapper differs between the two environments, so
set `FC` in the shell where you build rather than globally.

The build reads `IMAGO_DIR` to learn where to install. If it is
empty, go back to [Imago Configuration](configuration.html).

## 2. Configure and build

Imago builds out of source, in a directory under `build/`. The
production tree is `build/base`:

```
mkdir -p $IMAGO_DIR/build/base
cd $IMAGO_DIR/build/base
cmake ../..
make install
```

`cmake ../..` configures an optimised build by default. (For a build
with debugging checks in its own tree, `build/debug`, the configure
line is `cmake -DCMAKE_BUILD_TYPE=Debug ../..`.) `make install`
compiles the engine and copies the executables, every script, and
the resource-control files into `$IMAGO_DIR/bin` and
`$IMAGO_DIR/.imago`. Two engine executables are produced: `imago`,
the general build for any k-point mesh, and `imagoG`, the
Gamma-point-only build that is faster and uses about half the
memory. `imago.py` picks between them for you.

What you have just built is the *production* build, the one every
shell uses unless told otherwise. Built as above, with `FC=h5fc` and
no extra options, it is an optimised serial engine: full compiler
optimisation, the serial HDF5, and no MPI. The word "production" names
the place the build is installed, `$IMAGO_DIR/bin`, and not a
particular way of compiling it. A second engine compiled differently
(in parallel, or with debugging checks) is kept beside it as a
*flavor* rather than built over it; see
[Engine Flavors](flavors.html) once the production build is working.

Later, after editing source files, go to the build directory and run
`make install` again; it re-runs CMake if needed. If you only ever
change scripts, there is no need to recompile. The `imago_scripts`
shell command reinstalls just the Python side:

```
imago_scripts
```

## 3. Unpack the databases

The basis sets, potentials, space groups and band paths ship as
compressed archives in `share/`. Unpack them once:

```
unpackImagoDB.py
```

This takes a few seconds and prints nothing on success. Afterwards
`$IMAGO_DATA` holds `atomicBDB/`, `atomicPDB/`, `precursorDB/`,
`spaceDB/` and `sybdDB/`. Errors here mean `$IMAGO_DATA` is wrong or
the scripts are not on your path.

## 4. Check the install

Three quick checks, each confirming one piece:

```
which imago.py makeinput.py      # both under $IMAGO_BIN
ls $IMAGO_BIN/imago $IMAGO_BIN/imagoG   # the two engines exist
ls $IMAGO_DATA/atomicBDB | head   # element directories
```

The Python test suite exercises the scripts without running the
engine. With the virtual environment active and `IMAGO_DATA` set:

```
cd $IMAGO_DIR
python src/tests/test_o.py -m "not fortran"
```

The first real test of the engine is the tutorial
[Your first calculation](../tutorials/first_calculation.html), which
runs a small silicon crystal end to end in under a minute.

## Keeping it up to date

Imago is developed in the open. If you cloned from the group's
repository and are not doing development yourself, pulling the
latest version is a three-step routine:

```
cd $IMAGO_DIR
git pull
cd build/base && make install
```

Two things are worth checking first if the pull does not behave:
`git remote -v` should show `github.com:umkc-cpg/imago.git` or the
HTTPS equivalent, and you should be on the `main` branch
(`git checkout main` if not). `git fetch origin` shows what has
changed without merging it.

`make install` re-runs CMake if the source tree's build files
changed. Re-run `unpackImagoDB.py` only if the `share/*.tgz`
archives changed in the pull; `git pull` lists the files it updated.

`make install` in `build/base` rebuilds the production engine only.
If you keep [flavors](flavors.html), update each one you use after a
pull as well, or it will go on running the engine from before the
pull:

```
imago_env --update mpi   # one flavor, from its own environment
```

## If something is wrong

Nearly every problem on first use is a setting that is missing from
the shell. The checks below are grouped by where the cure is.

In the [software environment](environment.html):

1. `echo $FC` prints `h5fc` and `which h5fc` finds it. If it does
   not, the compiler environment is not active (type `cpg` if you use
   the shortcuts). If the build failed with errors about `.mod`
   files, HDF5 was built with a different compiler.
2. `python3 -c "import numpy, pandas, matplotlib"` succeeds in the
   shell you run scripts from. If it does not, the Python virtual
   environment is not active, or the packages were not installed
   into it.

(If a shortcut such as `cpg` is itself not found, or does not do
what it should, see
[Shell Start-up Files](shell.html#mistakes-worth-knowing-about).)

In [Imago's configuration](configuration.html):

3. `echo $IMAGO_DIR` prints your clone. If it is empty, `imagorc`
   has not been sourced: the `simago` shortcut was not typed in this
   shell, or the `imagorc` line is not in `~/.bashrc`, or the shell
   has not been restarted.
4. `echo $IMAGO_TEMP` names a directory that exists and is writable.
   `imago.py` creates its scratch there.
5. A script fails to import another Imago script. The virtual
   environment must be activated **before** sourcing `imagorc`,
   because activation resets `PYTHONPATH` and `imagorc` needs to add
   `$IMAGO_BIN` to it afterwards.

Among the [engine flavors](flavors.html):

6. `echo $IMAGO_BIN` names the build you mean to run. It ends in
   `/bin` directly under `$IMAGO_DIR` for production and in
   `envs/<name>/bin` for a flavor. If `imago_env <name>` says the
   flavor is not built, add it with `imago_env --add <name>`.

If things are still not working, contact your system administrator
or Dr. Rulis. When asking for help, send the output of
`env | grep IMAGO`, a copy of any errors that appeared on screen,
the `runtime` file from the job directory if a run got that far, the
`intermediate/fort.20` file if present, and the directory where you
are doing the work.
