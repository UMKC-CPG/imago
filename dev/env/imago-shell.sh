## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

# imago-shell.sh -- OPTIONAL shell shortcuts for working with Imago.
#
# This file defines the one-word commands that switch on the software
#   Imago needs and Imago's own settings:
##     cpg      the serial compiler toolchain  (conda environment "cpg")
##     cpgp     the parallel compiler toolchain (conda environment "cpgp")
##     simago   the Python virtual environment, then Imago's imagorc
#   together with a few shortcuts for moving around the clone.
#
# It is a convenience and nothing more.  Everything in it can instead
#   be typed into your own ~/.bashrc by hand; the documentation site's
#   Setup pages show each piece and explain it.  Use this file if you
#   would rather have one line in ~/.bashrc than a dozen, and ignore it
#   if you prefer to see and control every line yourself.  Do not use
#   both: a second definition of "cpg" in ~/.bashrc would quietly take
#   the place of the one made here.
#
# HOW TO USE IT
# -------------
# This file is meant to be *sourced* (not executed), from ~/.bashrc,
#   BELOW the block that "conda init" wrote there:
#
##     source "$HOME/imago/dev/env/imago-shell.sh"
#
#   Sourcing it changes nothing about the shell.  It activates no
#   environment and sets one variable (FC, and only if FC is unset); it
#   only defines commands, which do their work when you type them.  A
#   working session then begins with
#
##     cpg
##     simago
#
# SETTINGS
# --------
# Four variables adjust it.  Set any of them in ~/.bashrc ABOVE the
#   "source" line; each has a default that suits an install made by
#   following the Setup pages.
##     IMAGO_SHELL_VENV          The Python virtual environment.
##                               Default: $HOME/imago-venv
##     IMAGO_SHELL_SERIAL_ENV    Name of the serial conda environment.
##                               Default: cpg
##     IMAGO_SHELL_PARALLEL_ENV  Name of the parallel conda environment.
##                               Default: cpgp
##     IMAGO_SHELL_CLONE         The Imago clone whose imagorc "simago"
##                               sources.  Default: the clone that this
##                               very file sits in.
#
# WHY FUNCTIONS AND NOT ALIASES
# -----------------------------
# The three commands are shell functions.  Written by hand in ~/.bashrc
#   they are usually aliases, which is shorter; but bash expands an
#   alias only in a shell someone is typing into, so an alias named in
#   a batch script does nothing at all.  A function works in both, which
#   lets a script source this file and then call "cpgp" or "simago".
#
# This file requires bash.

# ---------------------------------------------------------------------
# Settings, each with its default.
# ---------------------------------------------------------------------

# The clone this file belongs to is two directories above it
#   (<clone>/dev/env/imago-shell.sh), which bash can work out from the
#   path it was sourced by.  Resolving it here, once, means "simago"
#   keeps working whatever directory it is later typed in.
imago_shell_this_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${IMAGO_SHELL_CLONE:=$(cd "$imago_shell_this_dir/../.." && pwd)}"
unset imago_shell_this_dir

: "${IMAGO_SHELL_VENV:=$HOME/imago-venv}"
: "${IMAGO_SHELL_SERIAL_ENV:=cpg}"
: "${IMAGO_SHELL_PARALLEL_ENV:=cpgp}"

# Default Fortran compiler for a shell in which no toolchain has been
#   switched on yet: the serial HDF5 wrapper.  The toolchain commands
#   below reset it to the wrapper their own environment provides, so
#   this value matters only until one of them is typed.  A value you
#   set yourself before sourcing this file is left alone.
export FC="${FC:-h5fc}"

# ---------------------------------------------------------------------
# The compiler toolchains (software that is not part of Imago).
# ---------------------------------------------------------------------

# imago_toolchain <conda environment name> <HDF5 Fortran wrapper>
#
# Switch on one conda environment and point the build at it.  Three
#   variables are set alongside the activation, and each is there for a
#   reason:
#
#   FC is the Fortran compiler Imago's build uses.  It must be the HDF5
#     wrapper of the environment that is active, because the serial
#     environment provides only h5fc and the parallel one only h5pfc.
#     Setting it here, beside the activation, is what stops a fixed
#     value from naming a program the active environment does not have.
#
#   LIBRARY_PATH is what the linker searches when the engine is built,
#     and LD_LIBRARY_PATH is what the loader searches when the engine
#     starts.  They are set TOGETHER to the same environment.  If only
#     one of them changed, the engine would be linked against one set
#     of libraries and run against another, and that mismatch never
#     announces itself: it shows up as a build that works in some
#     terminals and not in others.
#
#   Both library variables are ASSIGNED, not appended to.  Whatever
#     they held before (from an environment module, for instance) is
#     dropped on purpose, so that nothing left over from an earlier
#     toolchain can be found first.  If you need another directory on
#     either path, add it AFTER typing cpg or cpgp.
imago_toolchain() {
    local conda_env_name="$1"
    local hdf5_fortran_wrapper="$2"

    # "conda activate" exists only after conda's own start-up block has
    #   run in this shell.  Say so plainly when it has not, because the
    #   bare error from bash ("conda: command not found") does not hint
    #   at the cure.
    if ! command -v conda > /dev/null 2>&1; then
        echo "imago-shell: the 'conda' command is not available in" \
             "this shell." >&2
        echo "imago-shell: run 'conda init bash' once, open a new" \
             "terminal, and make sure this file is sourced BELOW the" \
             "block that command adds to ~/.bashrc." >&2
        return 1
    fi

    # Stop here if the environment cannot be activated (it has not been
    #   created, or its name is different), leaving the three variables
    #   as they were rather than pointing them at nothing.
    conda activate "$conda_env_name" || return 1

    export LD_LIBRARY_PATH="$CONDA_PREFIX/lib"
    export LIBRARY_PATH="$CONDA_PREFIX/lib"
    export FC="$hdf5_fortran_wrapper"
}

# The serial toolchain: gfortran with the serial HDF5 (h5fc).  This is
#   the one the ordinary production build of Imago uses.
cpg() {
    imago_toolchain "$IMAGO_SHELL_SERIAL_ENV" h5fc
}

# The parallel toolchain: the same gfortran with MPI, the MPI-enabled
#   HDF5 (h5pfc), ScaLAPACK and ELPA.  Needed only for the "mpi" flavor
#   of the engine.  Type it IN PLACE OF cpg, not after it: a shell has
#   one toolchain active at a time.
cpgp() {
    imago_toolchain "$IMAGO_SHELL_PARALLEL_ENV" h5pfc
}

# ---------------------------------------------------------------------
# Python packages and Imago's own settings.
# ---------------------------------------------------------------------

# simago -- activate the Python virtual environment, THEN source
#   Imago's settings file.
#
# The order is the whole point of this command.  Activating a virtual
#   environment resets PYTHONPATH, and imagorc must add $IMAGO_BIN to
#   PYTHONPATH afterwards so that Imago's scripts can import one
#   another.  Done the other way round, the scripts start and then fail
#   on their first import of a sibling script.
#
# Type it AFTER cpg (or cpgp).  Both a conda environment and a virtual
#   environment put a "python" on the path and the one activated last
#   is found first; it has to be the virtual environment's, which is
#   the one holding the packages.
#
# imagorc treats a first argument as the location of the clone (a
#   feature used by the nanoHUB installation), and a file sourced from
#   inside a function sees that function's arguments.  simago takes no
#   arguments, and refuses any, so that a stray word typed after it
#   cannot be mistaken by imagorc for a path.
simago() {
    if [ "$#" -ne 0 ]; then
        echo "imago-shell: simago takes no arguments." >&2
        return 1
    fi

    local venv_activate="$IMAGO_SHELL_VENV/bin/activate"
    local imago_settings="$IMAGO_SHELL_CLONE/.imago/imagorc"

    if [ ! -f "$venv_activate" ]; then
        echo "imago-shell: no Python virtual environment at" \
             "$IMAGO_SHELL_VENV" >&2
        echo "imago-shell: create it, or set IMAGO_SHELL_VENV above" \
             "the line in ~/.bashrc that sources imago-shell.sh." >&2
        return 1
    fi
    if [ ! -f "$imago_settings" ]; then
        echo "imago-shell: no settings file at $imago_settings" >&2
        return 1
    fi

    source "$venv_activate" && source "$imago_settings"
}

# ---------------------------------------------------------------------
# Moving around the clone, and configuring a build by hand.
# ---------------------------------------------------------------------
# These are aliases because they are only ever typed.  They are quoted
#   with SINGLE quotes so that $IMAGO_DIR is looked up when the alias
#   is used; in double quotes it would be looked up now, while this
#   file is being read, which is before simago has given it a value.
alias cdbase='cd $IMAGO_DIR/build/base/'
alias cddebug='cd $IMAGO_DIR/build/debug/'
alias cdsrc='cd $IMAGO_DIR/src/imago/'
alias cdjobs='cd $IMAGO_DIR/jobs/'

# The configure step of a hand-driven build, run from inside the build
#   tree (build/base for the optimised build, build/debug for the one
#   with runtime checks).
alias cmakerelease='cmake ../.. -DCMAKE_BUILD_TYPE=RELEASE'
alias cmakedebug='cmake ../.. -DCMAKE_BUILD_TYPE=DEBUG'
