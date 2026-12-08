---
# Second page of the Setup group: clone, environment file, build,
# databases, checks, updating, and what to look at when it fails.
layout: default
title: Installing Imago
parent: Setup
nav_order: 2
---

# Installing Imago

This page installs Imago under your own home directory, which is
the normal arrangement for a student or a single researcher. A group
install differs only in where the clone lives: one person clones
and builds it in a shared location, and everyone else sources that
install's `imagorc` file instead of their own. The steps below are
the same in both cases.

By the end you will have the engine compiled, every script on your
path, the databases unpacked, and a shell that knows where all of it
is. It assumes the [environment](environment.html) is ready: a
compiler, an `h5fc` that wraps it, and the Python packages.

## 1. Clone the repository

If you cloned Imago while setting up the environment, skip to step
2. Otherwise:

```
cd ~
git clone git@github.com:umkc-cpg/imago.git
```

or, over HTTPS, `git clone https://github.com/umkc-cpg/imago.git`.
This creates `~/imago`. For a different directory name, add it to
the command: `git clone <url> <directoryName>`. The environment file
assumes the name `imago` and the location `$HOME` by default, so
keeping them saves an edit later. If you clone elsewhere, note the
path; you will put it in the environment file.

## 2. Set up the environment file

Everything Imago does is located through a handful of environment
variables, and all of them are set by one file that you source,
`~/imago/.imago/imagorc`. (Edit that file, not any of the `*rc.py`
files beside it; those hold the defaults of individual scripts.)
Open it and check the first few definitions:

| Variable      | Default                       | Meaning |
|:--------------|:------------------------------|:--------|
|`IMAGO_BRANCH` | `imago`                       | The name of the clone directory. |
|`IMAGO_DIR`    | `$HOME/$IMAGO_BRANCH`         | The root of the install: the clone. Change this if you cloned elsewhere. |
|`IMAGO_RC`     | `$IMAGO_DIR/.imago`           | Where the scripts look for their resource-control files, the `*rc.py` files holding each script's defaults. It may differ from `$IMAGO_DIR/.imago` if you keep personal defaults elsewhere. |
|`IMAGO_BIN`    | `$IMAGO_DIR/bin`              | Where the engine and the scripts are installed. Added to your `PATH`. |
|`IMAGO_DATA`   | `$IMAGO_DIR/share`            | The databases: basis sets, potentials, space groups, band paths. |
|`IMAGO_TEMP`   | `$HOME/data/scratch/imago`    | Scratch space for the engine's large working files. Point this at a filesystem with room; a run can leave tens of megabytes here and a campaign gigabytes. |
|`IMAGO_QUEUE`  | `3`                           | The batch system: 0 for plain bash scripts, 1 PBS, 2 LSF, 3 SLURM. Controls what kind of submission script `makeinput.py` writes. |

The `GRASP_DIR` and `VASPPOT_*` variables point at external packages
and can be left alone until you need them.

Create the scratch directory the file names:

```
mkdir -p ~/data/scratch/imago
```

Then arrange for your shell to source the file. If you added the
shortcuts from the
[environment recipe](environment.html#shell-shortcuts), the `simago`
shortcut already does it, after activating the Python
environment. Otherwise add one line to `~/.bashrc`:

```
source "$HOME/imago/.imago/imagorc"
```

If you use a Python virtual environment, it must be activated
**before** this line runs: activation resets `PYTHONPATH`, and
`imagorc` needs to add `$IMAGO_BIN` to it afterwards.

The file ends by sourcing `envs.sh` from the same directory, which
defines two helper functions, `imago_env` and `imago_scripts`, that
you will meet below. Open a new shell (and type `cpg` and `simago`
if you use the shortcuts), then confirm:

```
echo $IMAGO_DIR $IMAGO_BIN $IMAGO_DATA
```

Some people also add shortcuts for the directories and batch
commands they use most. These are examples, not requirements:

```
alias cdbase='cd $IMAGO_DIR/build/base/'
alias cddebug='cd $IMAGO_DIR/build/debug/'
alias cdsrc='cd $IMAGO_DIR/src/imago/'
alias cdjobs='cd $IMAGO_DIR/jobs/'
alias interactive='srun -p interactive --mem=8G --pty /bin/bash'
alias la='ls -latr'
```

## 3. Tell the build which compiler to use

The build reads the `FC` environment variable for the Fortran
compiler, and it must name the HDF5 wrapper so that the engine links
against an HDF5 built with the same compiler:

```
export FC=h5fc
```

The `cpg` shortcut of the environment recipe sets this for you, so
with that shortcut there is nothing to do here beyond checking that
`echo $FC` prints `h5fc`. Without the shortcuts, put the line in
`~/.bashrc` if `h5fc` is always the right choice on your machine. On
a machine with both a serial and a parallel HDF5, the wrapper
differs between the two environments, so set `FC` in the shell where
you build rather than globally.

## 4. Configure and build

Imago builds out of source, in a directory under `build/`. The
production tree is `build/base`:

```
mkdir -p $IMAGO_DIR/build/base
cd $IMAGO_DIR/build/base
cmake ../..
make install
```

`cmake ../..` configures an optimised build by default and reads
`IMAGO_DIR` to learn where to install. (For a build with debugging
checks in its own tree, `build/debug`, the configure line is
`cmake -DCMAKE_BUILD_TYPE=Debug ../..`.) `make install` compiles the
engine and copies the executables, every script, and the
resource-control files into `$IMAGO_DIR/bin` and `$IMAGO_DIR/.imago`.
Two engine executables are produced: `imago`, the general build for
any k-point mesh, and `imagoG`, the Gamma-point-only build that is
faster and uses about half the memory. `imago.py` picks between them
for you.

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
shell function that `envs.sh` defined reinstalls just the Python
side:

```
imago_scripts
```

## 5. Unpack the databases

The basis sets, potentials, space groups and band paths ship as
compressed archives in `share/`. Unpack them once:

```
unpackImagoDB.py
```

This takes a few seconds and prints nothing on success. Afterwards
`$IMAGO_DATA` holds `atomicBDB/`, `atomicPDB/`, `precursorDB/`,
`spaceDB/` and `sybdDB/`. Errors here mean `$IMAGO_DATA` is wrong or
the scripts are not on your path.

## 6. Check the install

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

Nearly every problem on first use is an environment variable.
Check, in this order:

1. `echo $IMAGO_DIR` prints your clone. If it is empty, `imagorc`
   has not been sourced: the `simago` shortcut was not typed in this
   shell, or the `imagorc` line is not in `~/.bashrc`, or the shell
   has not been restarted.
2. `echo $FC` prints `h5fc` and `which h5fc` finds it. If it does
   not, the compiler environment is not active (type `cpg` if you use
   the shortcuts). If the build failed with errors about `.mod`
   files, HDF5 was built with a different compiler.
3. `echo $IMAGO_TEMP` names a directory that exists and is writable.
   `imago.py` creates its scratch there.
4. `python3 -c "import numpy, pandas, matplotlib"` succeeds in the
   shell you run scripts from. The virtual environment must be
   activated **before** sourcing `imagorc`, because activation
   resets `PYTHONPATH` and `imagorc` needs to add `$IMAGO_BIN` to
   it afterwards.
5. `echo $IMAGO_BIN` names the build you mean to run. It ends in
   `/bin` directly under `$IMAGO_DIR` for production and in
   `envs/<name>/bin` for a flavor. If `imago_env <name>` says the
   flavor is not built, add it with `imago_env --add <name>`.

If things are still not working, contact your system administrator
or Dr. Rulis. When asking for help, send the output of
`env | grep IMAGO`, a copy of any errors that appeared on screen,
the `runtime` file from the job directory if a run got that far, the
`intermediate/fort.20` file if present, and the directory where you
are doing the work.
