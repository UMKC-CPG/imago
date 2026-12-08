---
# Second page of the Setup group.  It covers ONLY Imago's own
# settings: the imagorc file, the IMAGO_* variables, the scratch
# directory, and the simago shortcut that sources them.  Compilers,
# libraries and Python packages are the previous page,
# environment.md; keep the two apart when editing either.
layout: default
title: Imago Configuration
parent: Setup
nav_order: 2
---

# Imago configuration

The [previous page](environment.html) dealt with software that is
not part of Imago: a compiler, HDF5, Python and its packages. This
page deals with what *is* part of Imago: the settings that tell your
shell, and every Imago script, where the clone is, where its programs
and databases are, and where it may write.

All of those settings are environment variables whose names begin
with `IMAGO_`, and all of them are set by one file inside the clone,
`.imago/imagorc`. Configuring Imago means checking that file once
and arranging for your shell to source it.

The word "environment" is used for three different things around
Imago, and it helps to keep them apart:

| What                    | Where it lives                        | Covered on |
|:------------------------|:--------------------------------------|:-----------|
|The software environment | Outside the clone: the `cpg` and `cpgp` conda environments and the Python virtual environment. | [Software Environment](environment.html) |
|Imago's configuration    | Inside the clone: `.imago/imagorc` and the `IMAGO_*` variables it sets. | This page |
|Engine flavors           | Inside the clone, under `envs/`: second builds of the engine, chosen with the `imago_env` command. | [Engine Flavors](flavors.html) |

## 1. Check the settings file

Open `~/imago/.imago/imagorc` in an editor. (Edit that file, not any
of the `*rc.py` files beside it; those hold the defaults of
individual scripts, and a script's page in the
[Script Catalog](../reference_manual/script_cat/index.html) says
what its file controls.) Check the first few definitions:

| Variable      | Default                       | Meaning |
|:--------------|:------------------------------|:--------|
|`IMAGO_BRANCH` | `imago`                       | The name of the clone directory. |
|`IMAGO_DIR`    | `$HOME/$IMAGO_BRANCH`         | The root of the install: the clone. Change this if you cloned elsewhere. |
|`IMAGO_RC`     | `$IMAGO_DIR/.imago`           | Where the scripts look for their resource-control files, the `*rc.py` files holding each script's defaults. It may differ from `$IMAGO_DIR/.imago` if you keep personal defaults elsewhere. |
|`IMAGO_BIN`    | `$IMAGO_DIR/bin`              | Where the engine and the scripts are installed. Added to your `PATH`. |
|`IMAGO_DATA`   | `$IMAGO_DIR/share`            | The databases: basis sets, potentials, space groups, band paths. |
|`IMAGO_TEMP`   | `$HOME/data/scratch/imago`    | Scratch space for the engine's large working files. Point this at a filesystem with room; a run can leave tens of megabytes here and a campaign gigabytes. |
|`IMAGO_QUEUE`  | `3`                           | The batch system: 0 for plain bash scripts, 1 PBS, 2 LSF, 3 SLURM. Controls what kind of submission script `makeinput.py` writes. |

If you cloned into `~/imago` and your machine uses SLURM, the only
setting likely to need a change is `IMAGO_TEMP`.

The `GRASP_DIR` and `VASPPOT_*` variables point at external packages
and can be left alone until you need them.

## 2. Create the scratch directory

Create the directory that `IMAGO_TEMP` names. With the default:

```
mkdir -p ~/data/scratch/imago
```

## 3. Source the file in every shell
{: #the-simago-shortcut}

The settings take effect only in a shell that has sourced the file.
There is one rule about when: **the Python virtual environment must
be activated first.** Activating a virtual environment resets
`PYTHONPATH`, and `imagorc` needs to add `$IMAGO_BIN` to it
afterwards so that the scripts can import one another.

The `simago` shortcut does both steps in the right order, so that
you do not have to remember the rule. Add it to `~/.bashrc`, beside
the `cpg` and `cpgp` shortcuts from the previous page:

```
# Switch on the Python environment, then Imago's own settings.
alias simago='source ~/imago-venv/bin/activate && source ~/imago/.imago/imagorc'
```

Change the two paths if your virtual environment or your clone is
somewhere else. (Imago also ships an optional file that defines all
three shortcuts for you; see
[Shell Start-up Files](shell.html#imago-shell).) A working session
then begins with two words, the first for the software environment
and the second for Imago:

```
cpg
simago
```

If you would rather have every shell ready without typing anything,
put the same commands directly in `~/.bashrc` in place of the
shortcut, in the same order:

```
source ~/imago-venv/bin/activate
source "$HOME/imago/.imago/imagorc"
```

## 4. Confirm

Open a new shell, type `cpg` and `simago` (if you use the
shortcuts), and check that the variables are set:

```
echo $IMAGO_DIR $IMAGO_BIN $IMAGO_DATA
```

Each should print a path inside your clone.

## What else the file gives you

`imagorc` ends by sourcing `envs.sh` from the same directory, which
defines two shell commands you will meet on the following pages:

* `imago_scripts` reinstalls Imago's Python scripts without
  compiling anything; see
  [Building and Installing](installation.html).
* `imago_env` builds, lists and selects alternative builds of the
  engine; see [Engine Flavors](flavors.html).

## What to do next

With the variables set, go on to
[Shell Start-up Files](shell.html). It shows the `~/.bashrc` lines
from this page and the previous one assembled in order, adds some
optional shortcuts for moving around the clone, and lists the
mistakes that are easy to make in a start-up file. If your shortcuts
already work and you would rather get on, skip to
[Building and Installing](installation.html).
