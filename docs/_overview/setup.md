---
# Landing page of the Setup group.  The five pages that name this
# one as their `parent` appear beneath it in the sidebar, in the
# order a new user should read them.  This is the ONE place the site
# describes setting Imago up; the Tutorials collection points here.
#
# The division of labour among the child pages is deliberate.  The
# first covers software that is NOT part of Imago, the second covers
# Imago's own settings, the third assembles the ~/.bashrc lines the
# first two introduce, and the fourth assumes all of that and only
# builds.  Cloning sits on this page because every one of them needs
# it.
layout: default
title: Setup
nav_order: 2
---
# Setting up Imago

Imago is intended to be cloned from GitHub, built on the local
machine, and run from source. There are no downloadable release
builds. Setting it up is a one-time job.

## Start by cloning the repository

Everything that follows needs the clone, including the recipes for
the software environment, so get it first:

```
cd ~
git clone git@github.com:umkc-cpg/imago.git
```

or, over HTTPS, `git clone https://github.com/umkc-cpg/imago.git`.
This creates `~/imago`. For a different directory name, add it to
the command: `git clone <url> <directoryName>`. Imago's settings
file assumes the name `imago` and the location `$HOME` by default,
so keeping them saves an edit later. If you clone elsewhere, note
the path; you will put it in the settings file.

## Then follow the pages in order

| Page | What it covers | What you will have at the end |
|:-----|:---------------|:------------------------------|
|[Software Environment](environment.html) | Software that is *not* part of Imago: the compiler, HDF5, Python and its packages, and the shell shortcuts that switch them on. Includes ready-made recipes (the `cpg` and `cpgp` conda environments and a Python virtual environment). | A terminal in which `h5fc` and the Python packages are available. |
|[Imago Configuration](configuration.html) | Imago's own settings: the `imagorc` file, the `IMAGO_*` variables and the scratch directory, and the `simago` shortcut that switches them on. | A terminal that knows where the clone, its programs and its databases are. |
|[Shell Start-up Files](shell.html) | The lines the first two pages add to `~/.bashrc`, assembled in one place; an optional file, `dev/env/imago-shell.sh`, that supplies them in one line; and the mistakes that are easy to make. | The `cpg`, `cpgp` and `simago` shortcuts working in every new terminal. |
|[Building and Installing](installation.html) | Compiling the engine, installing the scripts, unpacking the databases, checking the result. Also updating, and what to check when something is wrong. | A working Imago. |
|[Engine Flavors](flavors.html) | Optional. A second engine beside the first, compiled in parallel or with debugging or profiling support. | Not needed for the tutorials. |

## The whole process at a glance

With the recipes, setup is short enough to see in one listing:

```
# The clone.
git clone https://github.com/umkc-cpg/imago.git ~/imago
cd ~/imago

# The software environment: compiler and HDF5, then Python packages.
mamba env create -f dev/env/cpg.yml
conda activate cpg
python -m venv ~/imago-venv
source ~/imago-venv/bin/activate
pip install -r dev/env/imago-requirements.txt

# Imago's configuration: its settings file and scratch directory.
source ~/imago/.imago/imagorc
mkdir -p $IMAGO_TEMP

# The build.
mkdir -p $IMAGO_DIR/build/base
cd $IMAGO_DIR/build/base
FC=h5fc cmake ../..
make install
unpackImagoDB.py
```

That listing is a summary, not a substitute: the pages explain each
line, set up the shortcuts that make later sessions two words long,
and say how to check each step. When the install is done, the
[first calculation tutorial](../tutorials/first_calculation.html)
runs silicon end to end in under a minute and is the real test that
everything works.
