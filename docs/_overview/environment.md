---
# First page of the Setup group.  It covers ONLY the software that is
# not part of the Imago repository: compilers, libraries, Python
# packages, and the shell shortcuts that switch them on.  Imago's own
# settings (imagorc and the IMAGO_* variables) are the next page,
# configuration.md; keep the two apart when editing either.
layout: default
title: Software Environment
parent: Setup
nav_order: 1
---

# The software environment Imago needs

Imago is built from source. Before it can be built, the machine needs
three things: a Fortran compiler, an HDF5 library built with that same
compiler, and a Python 3 interpreter with a handful of packages. This
page explains what each is for and how to check it, and then gives a
recipe that provides all of them at once.

Everything on this page is software that is *not* part of Imago:
programs, compilers and libraries that other people wrote, and the
few lines in your `~/.bashrc` that switch them on. Imago's own
settings, the `imagorc` file and the `IMAGO_*` variables it defines,
are a separate matter with a page of their own,
[Imago Configuration](configuration.html), which comes next.

There are three ways to arrive at a working environment. Pick the one
that describes you:

| You are...                                   | Go to |
|:---------------------------------------------|:------|
|On your own machine or a cluster new to Imago | [The recipe](#the-recipe-a-ready-made-environment), which builds everything below from three files shipped with Imago. This is the easiest route. |
|A member of the group on its own cluster      | [On the group's cluster](#on-the-groups-cluster), where the environments already exist. |
|On a machine that already supplies compilers and HDF5 | [What is needed](#what-is-needed), to check each item, then [Without conda](#without-conda). |

## What is needed

### A Fortran and C compiler

The engine is Fortran 90; the build also compiles a little C. Any of
`gfortran` or `ifort` works, with the matching C compiler. Check:

```
gfortran --version
gcc --version
```

Imago is built with CMake, version 3.1 or later, and GNU make. On
some machines the CMake executable is called `cmake3`.

```
cmake --version    # or: cmake3 --version
make --version
```

The optional [flavors](flavors.html) of the engine need CMake 3.21 or
later.

### HDF5, built with your compiler

Imago stores its matrices in HDF5 files and reads them back through
HDF5's Fortran interface. That interface produces Fortran module
files, and **module files from one compiler cannot be read by
another**. So the HDF5 library must have been built with the same
Fortran compiler you will build Imago with. If HDF5 was built with
gfortran but your system has ifort, or the reverse, the build fails.
This is the single most common cause of a failed build.

HDF5 ships a compiler wrapper, `h5fc`, that knows where its headers
and libraries are. Imago's build is told to use that wrapper as the
Fortran compiler, which is how the two stay matched. Check what it
wraps:

```
h5fc -showconfig
```

In the output, look for three things:

* the **Fortran compiler** it was built with, which must be the same
  kind as yours (gfortran with gfortran, ifort with ifort);
* the **Fortran interface**, which must be enabled;
* the **deflate filter**, which must be on. Imago compresses its
  matrices with it.

If there is no `h5fc`, HDF5 is either absent or installed without
its Fortran interface. Use the recipe below, ask your system
administrator to install it, or build it yourself in your home
directory.

The parallel build of Imago needs an MPI-enabled HDF5 instead, which
provides the wrapper `h5pfc` in place of `h5fc`. The two builds of
HDF5 cannot coexist in one conda environment, which is why the
recipe below has a separate environment for the parallel toolchain.

### Linear algebra

The engine links against BLAS and LAPACK. Any implementation works:
the reference libraries, OpenBLAS, MKL or ATLAS. CMake finds them
automatically; if it cannot, point it at them when you configure.

### Python 3 and its packages

Every user-facing tool in Imago is a Python 3 script. Python 3.11 or
later is required: some tools read TOML files with the standard
library's `tomllib`, which arrived in 3.11. Beyond the standard
library, the scripts import these packages:

| Package       | Used by |
|:--------------|:--------|
|numpy, scipy   | Structure handling, fitting, the k-point and integral tools. |
|pandas         | plotgraph and the relativistic orbital tools. |
|matplotlib     | plotgraph's default backend, plot_deadmd, hdf5Comp. |
|mplcursors     | Hover labels in plotgraph's matplotlib figures. |
|h5py           | hdf5Comp, the HDF5 comparison tool. |
|sympy          | The integral code generator osrecurintg. |
|vedo           | viewCell, the 3D cell and k-point viewer. |
|ase            | cif2skl, which converts CIF files to skeletons. |
|parsl          | kaleidoscope, which dispatches campaigns of many calculations. |
|pytest         | The test suite under `src/tests`. |
|plotly         | Optional: plotgraph's plotly backend. |
|veusz          | Optional: plotgraph's veusz backend and make_veusz_graph. |

Install them into a virtual environment rather than the system
Python so that nothing else on the machine is disturbed.

Perl is not required. Earlier versions of the code used it; every
tool is now Python or bash.

### Optional external programs

A few scripts drive other codes and need them on the path only when
you use those scripts: LAMMPS (`lmp`) and packmol for the
condensation and DEAD-MD tools, Grasp2K for the relativistic basis
tools, and Veusz, openDX, Paraview or OpenSCAD to view some of the
visualisation outputs.

## The recipe: a ready-made environment

Imago ships the recipes for the environments its own developers
work in, in the `dev/env/` directory of the repository. Following
them gives you every item above without asking anything of the
machine beyond a conda installation. There are three pieces:

| Name     | Kind                        | What it provides | Needed for |
|:---------|:----------------------------|:-----------------|:-----------|
|`cpg`     | conda environment           | gfortran, a serial HDF5 with `h5fc`, OpenBLAS, CMake, make, and a Python interpreter. | Building and running the engine. |
|`imago-venv` | Python virtual environment | The Python packages in the table above. | Running every script. |
|`cpgp`    | conda environment           | The same compiler with MPI, an MPI-enabled HDF5 with `h5pfc`, ScaLAPACK and ELPA. | The parallel `mpi` flavor only. Skip it until you want that. |

The compiler environments and the Python environment are kept
apart on purpose. The Python packages link neither HDF5 nor MPI, so
one virtual environment serves both `cpg` and `cpgp`, and swapping
the compiler toolchain never disturbs the scripts.

### 1. Install conda

If the machine has no `conda` command, install
[Miniforge](https://conda-forge.org/download/), which needs no
administrator rights and comes set up for the conda-forge channel
the recipes use. It also provides `mamba`, a faster drop-in for the
`conda` command; either name works in every command below.

The recipe files are in the Imago repository, so the commands below
are run from the top of your clone. If you have not cloned Imago
yet, the [Setup](setup.html) page shows how.

### 2. Create the compiler environment, `cpg`

```
cd ~/imago
mamba env create -f dev/env/cpg.yml
conda activate cpg
```

This downloads about a dozen named packages and what they depend on.
Confirm that the result is what Imago needs:

```
h5fc -showconfig | grep -iE "fortran|deflate"
```

The output should name a gfortran Fortran compiler, show the Fortran
interface enabled, and show the deflate (zlib) filter on.

### 3. Create the Python environment

Make the virtual environment from the Python that `cpg` just
installed, and install the packages into it:

```
python -m venv ~/imago-venv
source ~/imago-venv/bin/activate
pip install -r dev/env/imago-requirements.txt
```

The location `~/imago-venv` is only a suggestion; a group would put
it somewhere all its members can read. The virtual environment goes
on using the interpreter inside `cpg`, so do not remove `cpg`
afterwards.

### 4. Add the shell shortcuts
{: #shell-shortcuts}

Each new terminal needs a compiler environment switched on, with a
few variables set alongside. Two one-word shortcuts do it, one for
each toolchain. Add these lines to `~/.bashrc`, below the lines that
conda's installer added:

```
# Switch on one conda toolchain and point the build at it.  The first
# argument is the environment's name, the second the HDF5 compiler
# wrapper that environment provides.
imago_toolchain() {
    conda activate "$1" || return
    export LD_LIBRARY_PATH="$CONDA_PREFIX/lib"
    export LIBRARY_PATH="$CONDA_PREFIX/lib"
    export FC="$2"
}
alias cpg='imago_toolchain cpg h5fc'
alias cpgp='imago_toolchain cpgp h5pfc'
```

From then on, typing `cpg` in a new terminal switches on the serial
toolchain. A third shortcut, `simago`, switches on the Python
environment together with Imago's own settings; because it involves
both, it is defined on the next page,
[Imago Configuration](configuration.html#the-simago-shortcut). A
working session then begins with two words:

```
cpg
simago
```

If you would rather not maintain these lines by hand, Imago ships an
optional file that defines the same shortcuts; it is introduced,
with the whole of the `~/.bashrc` setup assembled in one place, on
the [Shell Start-up Files](shell.html) page.

The shortcuts are short, but each line in them is there for a
reason, and knowing the reasons will save you an afternoon the day
something does not work:

* **`FC` is set with the environment, not once for all.** The build
  reads `FC` to learn which Fortran compiler to use, and the right
  answer is the HDF5 wrapper of whichever environment is active:
  `h5fc` in `cpg`, `h5pfc` in `cpgp`. Neither environment has the
  other's wrapper, so a fixed `export FC=h5fc` in `~/.bashrc` names a
  program that does not exist as soon as you switch to `cpgp`.
* **The two library paths are set together.** `LIBRARY_PATH` is what
  the linker reads when the engine is built; `LD_LIBRARY_PATH` is
  what the loader reads when the engine starts. If they name
  different environments, the engine is linked against one set of
  libraries and run against another. That mismatch does not announce
  itself. It appears as a build that works in some terminals and not
  in others.
* **The compiler environment comes before the Python environment.**
  Both put a `python` on your path, and the one activated last wins.
  It must be the virtual environment's, which has the packages. That
  is why `cpg` is typed before `simago`.

With the compiler environment and the Python environment made, go on
to [Imago Configuration](configuration.html); the rest of this page
is for later.

### The parallel environment, `cpgp`

The `mpi` [flavor](flavors.html) of the engine needs an MPI library,
an HDF5 built against it, ScaLAPACK and the ELPA eigensolver. They
come from a second environment, made the same way as the first:

```
mamba env create -f dev/env/cpgp.yml
cpgp
h5pfc -showconfig | grep -i "parallel hdf5"   # should say yes
pkg-config --modversion elpa                  # should print a version
```

Use `cpgp` *in place of* `cpg`, never on top of it: a terminal has
one toolchain active at a time. `simago` is used with either, and
nothing needs reinstalling on the Python side.

The two recipes hold the compiler, OpenBLAS and the system C library
to the same versions on purpose, so that an engine built in `cpgp`
differs from one built in `cpg` only in the parallel libraries.
Comparing a serial timing with a parallel one is then a comparison
of the code and not of two toolchains.

### Exact versions: the Hellbender example

The three recipe files constrain versions loosely, so that they go
on working as the packages they name are updated. The price is that
two people who follow them a year apart get different versions. For
the day that matters, `dev/env/hellbender/` holds the same three
files with every version written out, captured from the environments
the developers actually run on the University of Missouri's
Hellbender cluster (AlmaLinux 8, x86-64):

| Loose recipe (follow this)          | Exact record (compare against this) |
|:------------------------------------|:------------------------------------|
|`dev/env/cpg.yml`                    | `dev/env/hellbender/cpg.yml` |
|`dev/env/cpgp.yml`                   | `dev/env/hellbender/cpgp.yml` |
|`dev/env/imago-requirements.txt`     | `dev/env/hellbender/imago-requirements.txt` |

Reach for the exact files in two situations. If a build from a loose
recipe fails or the engine misbehaves, compare `conda list` and
`pip freeze` against them to see which versions differ from a known
working set. And if you want that known working set itself on
another x86-64 Linux machine, the exact files can be given to
`mamba env create -f` and `pip install -r` just as the loose ones
are. They will not work on other platforms. Each file's opening
comment says how it was captured and what it leaves out; the
Hellbender `cpg` in particular is the group's general-purpose
environment and lists a good deal that Imago does not use.

## On the group's cluster

Members of the Computational Physics Group do not need to create
anything. The `cpg` and `cpgp` conda environments and the Python
virtual environment already exist in the group's shared space, one
copy for everyone, and the group's login files define the `cpg`,
`cpgp` and `simago` shortcuts to use them. Copy those login files
into your home directory as the README beside them describes; any
member of the group can tell you where they are. Then clone Imago
into `~/imago`, which is where the group's `simago` shortcut expects
to find it, and carry on with
[Imago Configuration](configuration.html).

## Without conda

If the machine already has a compiler and an HDF5 that pass the
checks under [What is needed](#what-is-needed), whether through
environment modules or a system install, there is no need for the
conda environments. Load whatever makes `h5fc` available, set

```
export FC=h5fc
```

in the terminal where you build, and make only the Python
environment, from any Python 3.11 or later:

```
python3 -m venv ~/imago-venv
source ~/imago-venv/bin/activate
pip install -r dev/env/imago-requirements.txt
```

## What to do next

With a compiler, an `h5fc` that wraps it, and the Python packages
installed, go on to [Imago Configuration](configuration.html).
