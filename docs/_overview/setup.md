---
# Landing page of the Setup group.  The three pages that name this
# one as their `parent` appear beneath it in the sidebar, in the
# order a new user should read them.  This is the ONE place the site
# describes setting Imago up; the Tutorials collection points here.
layout: default
title: Setup
nav_order: 2
---
# Setting up Imago

Imago is intended to be cloned from GitHub, built on the local
machine, and run from source. There are no downloadable release
builds. Setting it up is a one-time job in two parts, with an
optional third:

| Page | What you will have at the end |
|:-----|:------------------------------|
|[Environment](environment.html)        | A Fortran compiler, an HDF5 library built with it, and a Python environment with the packages the scripts need. Includes ready-made recipes (`cpg`, `cpgp` and the `simago` Python environment) for getting all of it at once. |
|[Installing Imago](installation.html)  | The engine compiled, every script on your path, the databases unpacked, and a shell that knows where all of it is. Also covers updating and what to check when something is wrong. |
|[Engine Flavors](flavors.html)         | Optional. A second engine beside the first, compiled in parallel or with debugging or profiling support. Not needed for the tutorials. |

Read the first two in order. With the recipes, the whole process is
short enough to see at a glance:

```
git clone https://github.com/umkc-cpg/imago.git ~/imago
cd ~/imago

# The compiler environment and the Python environment.
mamba env create -f dev/env/cpg.yml
conda activate cpg
python -m venv ~/imago-venv
source ~/imago-venv/bin/activate
pip install -r dev/env/imago-requirements.txt

# Imago's own environment file, then the build.
source ~/imago/.imago/imagorc
mkdir -p $IMAGO_TEMP $IMAGO_DIR/build/base
cd $IMAGO_DIR/build/base
FC=h5fc cmake ../..
make install
unpackImagoDB.py
```

That listing is a summary, not a substitute: the two pages explain
each line, set up the shortcuts that make later sessions two words
long, and say how to check each step. When the install is done, the
[first calculation tutorial](../tutorials/first_calculation.html)
runs silicon end to end in under a minute and is the real test that
everything works.
