---
# Third page of the Setup group.  The two pages before it each explain
# one piece of shell setup where that piece belongs (the toolchain
# shortcuts with the software, simago with imagorc).  This page shows
# the pieces ASSEMBLED in ~/.bashrc, introduces the optional
# dev/env/imago-shell.sh that provides the same thing in one line, and
# collects the mistakes that are easy to make.  When a shortcut
# changes, change it here, on the page that explains it, and in
# dev/env/imago-shell.sh together.
layout: default
title: Shell Start-up Files
parent: Setup
nav_order: 3
---

# Shell start-up files

The two pages before this one each ended by adding a few lines to
`~/.bashrc`: the `cpg` and `cpgp` shortcuts for the
[software environment](environment.html), and `simago` for
[Imago's configuration](configuration.html). Those few lines are
where setup most often goes wrong, because a start-up file fails
quietly: a line in the wrong place or with the wrong quotes produces
no error, only a shell that is subtly not what you expect.

This page puts the pieces together in one place, offers a ready-made
file that replaces them with a single line, and lists the mistakes
worth knowing about before you make them.

## Which file bash reads, and when

Bash has two start-up files in your home directory and reads them on
different occasions:

| File              | Read when |
|:------------------|:----------|
|`~/.bash_profile`  | You log in: a new SSH connection, or a batch-system interactive session started with a login shell. |
|`~/.bashrc`        | You start any other interactive shell: a new terminal tab, a `tmux` window, typing `bash`. |

Everything on this page goes in `~/.bashrc`. For it to apply to login
shells as well, `~/.bash_profile` must read `~/.bashrc` in turn. Most
systems set that up for you; check that `~/.bash_profile` contains
these lines, and add them if it does not:

```
if [ -f ~/.bashrc ]; then
    . ~/.bashrc
fi
```

Without them, the shortcuts exist in a second terminal tab but not
in the terminal you logged in with, which is a confusing way to
discover the difference.

A change to either file takes effect in shells started afterwards.
To apply it to the shell you are in, type `source ~/.bashrc`.

## The lines for `~/.bashrc`, assembled

This is everything the previous two pages asked for, in the order it
should appear. Put it *below* the block that begins
`# >>> conda initialize >>>`. That block is written by conda itself
(run `conda init bash` once if your `~/.bashrc` has no such block),
and the shortcuts cannot work until it has run.

```
# --- Imago: the software environment ---------------------------------

# Fortran compiler for a shell with no toolchain switched on yet.
# The cpg and cpgp shortcuts reset it to their own HDF5 wrapper.
export FC=h5fc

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

# --- Imago: its own settings -----------------------------------------

# Switch on the Python environment, then Imago's own settings.
alias simago='source ~/imago-venv/bin/activate && source ~/imago/.imago/imagorc'

# --- Imago: optional conveniences ------------------------------------

# Moving around the clone.
alias cdbase='cd $IMAGO_DIR/build/base/'
alias cddebug='cd $IMAGO_DIR/build/debug/'
alias cdsrc='cd $IMAGO_DIR/src/imago/'
alias cdjobs='cd $IMAGO_DIR/jobs/'

# The configure step of a hand-driven build, typed inside the build
# tree (build/base or build/debug).
alias cmakerelease='cmake ../.. -DCMAKE_BUILD_TYPE=RELEASE'
alias cmakedebug='cmake ../.. -DCMAKE_BUILD_TYPE=DEBUG'
```

Change the two paths in the `simago` line if your virtual
environment or your clone is somewhere else. Then open a new
terminal and begin a session with

```
cpg
simago
```

## The same thing in one line (optional)
{: #imago-shell}

Imago ships the block above as a file, `dev/env/imago-shell.sh`. If
you would rather not copy a dozen lines into `~/.bashrc` and keep
them correct by hand, source that file instead, again below conda's
block:

```
source "$HOME/imago/dev/env/imago-shell.sh"
```

**This file is optional, and you can ignore it entirely.** It does
nothing that the lines above do not do, and many people prefer to
see and control every line of their own `~/.bashrc`. Choose one way
or the other, not both: a `cpg` defined by hand in `~/.bashrc` would
quietly take the place of the one the file defines.

What the file gives you beyond saving the typing:

* **It finds the clone itself.** `simago` sources the `imagorc` of
  the clone the file sits in, so there is no path to keep in step.
* **Its commands work in scripts.** It defines `cpg`, `cpgp` and
  `simago` as shell functions and not as aliases, for the reason
  given under [Aliases do nothing in a script](#aliases-in-scripts)
  below.
* **It says what is wrong.** If conda has not been initialised, or
  the virtual environment is not where it expects, it prints a
  sentence saying so and what to do.

Sourcing it activates nothing. It only defines the commands, which
do their work when you type them. Four variables adjust it; set any
of them in `~/.bashrc` *above* the `source` line:

| Variable                   | Default               | Meaning |
|:---------------------------|:----------------------|:--------|
|`IMAGO_SHELL_VENV`          | `$HOME/imago-venv`    | The Python virtual environment that `simago` activates. |
|`IMAGO_SHELL_SERIAL_ENV`    | `cpg`                 | The name of the serial conda environment that `cpg` activates. |
|`IMAGO_SHELL_PARALLEL_ENV`  | `cpgp`                | The name of the parallel conda environment that `cpgp` activates. |
|`IMAGO_SHELL_CLONE`         | The clone the file is in | The clone whose `imagorc` `simago` sources. |

The file is commented throughout, and reading it is a reasonable way
to learn what each line is for even if you then type your own.

## Checking that it worked

In a new terminal, before and after typing the two shortcuts:

```
type cpg simago          # each is found, as an alias or a function
cpg
echo $CONDA_DEFAULT_ENV  # cpg
echo $FC                 # h5fc
which h5fc               # inside the conda environment
simago
which python             # inside the Python virtual environment
echo $IMAGO_DIR          # your clone
```

## Mistakes worth knowing about

### `conda activate` does not work

The message is `conda: command not found`, or a request to run
`conda init`. Conda's own start-up block has not run in this shell.
Run `conda init bash` once, open a new terminal, and make sure the
Imago lines sit below the block it wrote. On a cluster where conda
comes from an environment module, the `module load` line for it has
to appear in `~/.bashrc` above that block.

### Conda's `base` environment is active in every shell

A fresh conda installation activates its `base` environment in every
new shell, and your prompt begins with `(base)`. It is harmless once
`cpg` has replaced it, but until then `base` supplies its own
`python`, and possibly its own compilers, to anything you run. Turn
that off once, and every new shell starts with no environment at
all:

```
conda config --set auto_activate_base false
```

### Double quotes around an alias

The aliases above use single quotes, and it matters. In

```
alias cdsrc='cd $IMAGO_DIR/src/imago/'
```

the variable is looked up when you *type* `cdsrc`. With double
quotes it is looked up when `~/.bashrc` is *read*, which is before
`simago` has given `IMAGO_DIR` a value, and the alias is fixed for
the life of the shell as `cd /src/imago/`.

### Aliases do nothing in a script
{: #aliases-in-scripts}

Bash expands an alias only in a shell that someone is typing into.
Inside a script, including a batch submission script, the word `cpg`
is an unknown command. There are three ways round it:

* **Rely on the submitting shell.** A batch system normally starts a
  job with a copy of the environment of the shell that submitted it
  (this is SLURM's default). Type `cpg` and `simago` *before* running
  `makeinput.py` and submitting, and the job inherits the result.
  This is what the tutorials assume.
* **Write the commands out.** In a script of your own, use what the
  shortcuts stand for: `conda activate cpg`, the three `export`
  lines, `source ~/imago-venv/bin/activate`, and
  `source ~/imago/.imago/imagorc`.
* **Use the optional file.** A script that sources
  `dev/env/imago-shell.sh` can call `cpg`, `cpgp` and `simago`
  directly, because there they are functions.

### The toolchain shortcut replaced `LD_LIBRARY_PATH`

`cpg` and `cpgp` *assign* `LD_LIBRARY_PATH` and `LIBRARY_PATH`; they
do not append to them. Whatever those variables held before, from an
environment module for instance, is dropped. That is deliberate: it
guarantees that nothing left over from another toolchain is found
first. If you need a further directory on either path, add it after
typing `cpg`, not before.

### The shortcuts typed in the wrong order

`cpg` first, `simago` second. Both put a `python` on your path and
the one activated last is found first; it has to be the virtual
environment's, which holds the packages. `which python` tells you
which you have. If it names the conda environment, type `simago`
again.

### A fixed `FC` further down the file

An `export FC=...` line placed *below* the Imago lines, perhaps left
over from another code, does no harm in a new shell, where the
shortcut resets it. But anything that re-reads `~/.bashrc` later (a
`source ~/.bashrc`, or a nested `bash`) puts the fixed value back
while the conda environment stays active, and the next build under
`cpgp` then asks for a compiler that environment does not have.
Keep one default, above the shortcuts.

### Switching everything on automatically

It is tempting to end `~/.bashrc` with the commands themselves, so
that every shell is ready without typing anything. It works, with
two costs: every new shell takes a second or two longer to start,
and every shell begins on the same toolchain, so a parallel build
means remembering to type `cpgp` to replace it. If you do this,
write the commands out in full, so that they work whether or not
the shell reading the file expands aliases:

```
imago_toolchain cpg h5fc
source ~/imago-venv/bin/activate && source ~/imago/.imago/imagorc
```

## Other conveniences

None of these is needed by Imago. They are the kind of shortcut that
accumulates in a `~/.bashrc` on a cluster, shown here for SLURM;
adjust the partition name and limits to your machine.

```
# One node on the interactive partition for four hours.
alias interactive='salloc -p interactive --mem=20G --time=4:00:00 -N 1'

# My jobs in the queue.
alias sq='squeue -u $USER'

# Since yesterday: what ran, how long it took, how much memory it used.
alias shist='sacct --starttime $(date -d yesterday +%D-%R) --format=User,JobID,Jobname,partition,state,start,end,elapsed,MaxRSS,ncpus,nodelist'

alias la='ls -latr'
```

One setting concerns Imago's plots. If `plotgraph.py` runs but its
window fails to open over an SSH connection with X forwarding, and
matplotlib is using a Qt backend, this line has cured it on the
group's cluster:

```
export QT_XCB_GL_INTEGRATION=xcb_egl
```

## What to do next

With the shortcuts working, go on to
[Building and Installing](installation.html).
