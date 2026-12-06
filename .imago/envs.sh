#!/usr/bin/env bash
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

# envs.sh -- shell helpers for the Imago toolchain.  It defines two
#   functions: imago_env, which switches the active toolchain between
#   build "flavors", and imago_scripts, which refreshes the production
#   scripts in bin/ and the data files in share/ without recompiling the
#   Fortran engine.
#
# This file is meant to be *sourced* (not executed), normally from your
# shell startup right after sourcing the Imago rc file, e.g.:
#
#     source "$IMAGO_DIR/.imago/imagorc"
#     source "$IMAGO_DIR/.imago/envs.sh"
#
# WHAT A FLAVOR IS
# ---------------
# The production install lives at $IMAGO_DIR/bin (the normal
# `make install` target).  A *flavor* is an alternative build of the
# Fortran engine -- e.g. an AddressSanitizer build for leak hunting, or
# an audit build with runtime checks and traps -- kept in its own
# directory under $IMAGO_DIR/envs/<flavor>/bin.  These exist to support
# the bug-squashing campaign (see dev/campaigns/debug.md) and, later, profiling
# and parallel-debug builds.
#
# Only the compiled Fortran executables differ between flavors; the
# Python helper scripts and the share/ database are compiler-agnostic
# and identical.  So a flavor's bin is just a set of symlinks to the
# production bin with the engine executables (imago, imagoG, ...)
# overlaid by the flavor build.  Activating a flavor therefore only
# repoints IMAGO_BIN (and PATH / PYTHONPATH) at that bin; the shared
# share/ and .imago/ are reused as-is.  No data is duplicated, and the
# production install is never modified.
#
# USAGE
# -----
#     imago_env [flavor]      activate a flavor; no arg (or "prod" /
#                             "production") restores the production build
#     imago_env --list        list the flavors that are built
#     imago_env --add NAME    build preset gfortran-NAME and assemble
#                             the flavor bin, so `imago_env NAME` works
#     imago_env --update [NAME]
#                             recompile flavor NAME and reassemble its
#                             bin, after a source change or a git pull;
#                             with no NAME, every flavor that is built
#     imago_env --rebuild NAME
#                             throw away flavor NAME's whole build tree
#                             and compile it again from nothing (the
#                             "make clean" of a flavor, and more
#                             thorough); NAME is required
#     imago_env --help        show this usage
#
# Examples:
#     imago_env mpi           # the parallel build (MPI + ELPA)
#     imago_env serial        # the serial fallback build
#     imago_env asan          # run the engine under AddressSanitizer
#     imago_env audit         # run with checks + FP traps + warnings
#     imago_env               # back to the installed production build
#     imago_env --update mpi  # recompile the mpi flavor after an edit
#     imago_env --rebuild mpi # recompile the mpi flavor from scratch


# Internal helper: echo $1 (a colon-separated PATH-like list) with every
#   occurrence of the directory $2 removed.  Used to strip a previously
#   activated flavor bin before prepending the new one, so repeated
#   switches never accumulate stale entries.
_imago_path_drop() {
    local list="$1" want="$2" out="" entry
    local IFS=:
    for entry in $list; do
        [ "$entry" = "$want" ] && continue
        out="${out:+$out:}$entry"
    done
    printf '%s' "$out"
}


# Internal helper: echo the HDF5 Fortran compiler wrapper that this
#   environment actually provides.  The two supported environments ship
#   different wrappers -- cpg carries the serial HDF5 build (h5fc) and
#   cpgp the MPI-enabled one (h5pfc) -- so a single hardcoded $FC names
#   a program that exists in one of them and not in the other.  Order
#   of preference: an $FC that resolves on PATH is honored as the
#   user's explicit choice, then the serial wrapper, then the parallel
#   one.  Echoes nothing and returns 1 when none of the three resolve.
_imago_pick_fortran_wrapper() {
    if [ -n "$FC" ] && command -v "$FC" > /dev/null 2>&1; then
        printf '%s' "$FC"
        return 0
    fi
    local candidate
    for candidate in h5fc h5pfc; do
        if command -v "$candidate" > /dev/null 2>&1; then
            printf '%s' "$candidate"
            return 0
        fi
    done
    return 1
}


imago_env() {
    if [ -z "$IMAGO_DIR" ]; then
        echo "imago_env: IMAGO_DIR is not set; source the Imago rc" \
             "file first." >&2
        return 1
    fi

    case "$1" in
        --help|-h)
            # Print the usage block from the header of this file.
            sed -n '/^# USAGE/,/^$/p' \
                "${BASH_SOURCE[0]:-$IMAGO_DIR/.imago/envs.sh}" \
                | sed 's/^# \{0,1\}//'
            return 0
            ;;
        --list|-l)
            echo "Production: $IMAGO_DIR/bin"
            if [ -d "$IMAGO_DIR/envs" ]; then
                local d
                for d in "$IMAGO_DIR"/envs/*/bin; do
                    [ -d "$d" ] && echo "Flavor:    $d"
                done
            fi
            return 0
            ;;
        --add|-a)
            _imago_env_add "$2"
            return $?
            ;;
        --update|-u)
            _imago_env_update "$2"
            return $?
            ;;
        --rebuild|-r)
            _imago_env_rebuild "$2"
            return $?
            ;;
    esac

    # Resolve the requested flavor to a bin directory.  With no
    #   argument, or "prod"/"production", the target is the installed
    #   production build -- whatever it happens to be (serial today,
    #   parallel once the default flips; ARCHITECTURE 4.2).  Every other
    #   name, including "serial" and "mpi", is a flavor under
    #   envs/<name>/bin.  The switcher deliberately makes no assumption
    #   about which build production is, so a build name is never
    #   conflated with "the installed default".
    local flavor="${1:-prod}"
    local target_bin
    case "$flavor" in
        prod|production)
            flavor="prod"
            target_bin="$IMAGO_DIR/bin"
            ;;
        *)
            target_bin="$IMAGO_DIR/envs/$flavor/bin"
            ;;
    esac

    if [ ! -d "$target_bin" ]; then
        echo "imago_env: flavor '$flavor' is not built ($target_bin)." >&2
        echo "           add it with:  imago_env --add $flavor" >&2
        return 1
    fi

    # Strip the previously activated Imago bin (production or a prior
    #   flavor) from PATH / PYTHONPATH, then prepend the new one.
    #   IMAGO_BIN is the single source of truth imago.py uses to find
    #   the engine and the helper scripts.
    local previous="${_IMAGO_ACTIVE_BIN:-$IMAGO_DIR/bin}"
    PATH="$(_imago_path_drop "$PATH" "$previous")"
    PYTHONPATH="$(_imago_path_drop "$PYTHONPATH" "$previous")"

    export IMAGO_BIN="$target_bin"
    export PATH="$target_bin${PATH:+:$PATH}"
    export PYTHONPATH="$target_bin${PYTHONPATH:+:$PYTHONPATH}"
    export _IMAGO_ACTIVE_BIN="$target_bin"

    # AddressSanitizer flavors want LeakSanitizer at exit; set a sane
    #   default the user can still override beforehand.
    if [ "$flavor" != "${flavor%asan*}" ] && [ -z "$ASAN_OPTIONS" ]; then
        export ASAN_OPTIONS="detect_leaks=1:abort_on_error=1"
    fi

    echo "imago_env: active flavor = $flavor"
    echo "           IMAGO_BIN     = $IMAGO_BIN"
}


# Add flavor $1: build it from the matching CMake preset (gfortran-$1)
#   and (re)assemble its bin as symlinks to the production toolchain
#   with the freshly built engine executables overlaid.  A full preset
#   build is run so every engine executable (not just imago/imagoG) is
#   the instrumented one.
#
# The engine half of a flavor stands on its own: the overlay takes what
#   the preset build produced, so a flavor can be added before the
#   production engine has ever been installed.  Only the script half
#   comes from $IMAGO_DIR/bin, since the Python drivers and the share/
#   database are compiler-agnostic and are deliberately not rebuilt
#   per flavor.
_imago_env_add() {
    local flavor="$1"
    if [ -z "$flavor" ]; then
        echo "imago_env --add: a flavor name is required" \
             "(e.g. asan, audit)." >&2
        return 1
    fi
    local preset="gfortran-$flavor"
    local tree="$IMAGO_DIR/build/$preset"

    echo "imago_env: building preset '$preset' ..."
    cmake --preset "$preset" || return 1
    cmake --build --preset "$preset" -j || return 1

    local envbin="$IMAGO_DIR/envs/$flavor/bin"
    echo "imago_env: assembling $envbin ..."
    rm -rf "$envbin"
    mkdir -p "$envbin"
    # Symlink the whole production toolchain (scripts + helper exes) so
    #   every helper resolves and tracks production automatically.  An
    #   empty production bin is worth saying out loud rather than
    #   swallowing: the flavor still gets its engine below, but none of
    #   the Python drivers that call it, so imago.py would be missing.
    if [ -n "$(ls -A "$IMAGO_DIR/bin" 2>/dev/null)" ]; then
        ln -s "$IMAGO_DIR"/bin/* "$envbin"/ 2>/dev/null
    else
        echo "imago_env: note -- $IMAGO_DIR/bin is empty, so this" \
             "flavor gets no scripts." >&2
        echo "           Run imago_scripts to populate it, then" \
             "add the flavor again." >&2
    fi

    # Overlay every freshly built executable (the Fortran engine and
    #   its auxiliaries) onto the flavor bin.  The search is confined
    #   to the build tree's src/ subtree because that is where the
    #   project's own programs land; everything CMake builds for its
    #   own purposes -- the compiler-identification a.out files and the
    #   ABI-detection binaries -- sits under CMakeFiles/ instead, so
    #   naming src/ separates real programs from probe artifacts
    #   without consulting anything outside this build.
    local exe name overlaid=0
    while IFS= read -r exe; do
        name="$(basename "$exe")"
        ln -sf "$exe" "$envbin/$name"
        overlaid=$((overlaid + 1))
    done < <(find "$tree/src" -type f -executable \
                  ! -name '*.so' ! -name '*.so.*' ! -name '*.a' \
                  2>/dev/null)

    # Linking nothing means the build produced no programs, which the
    #   loop above cannot distinguish from success on its own.  Report
    #   it rather than announcing a flavor that has no engine in it.
    if [ "$overlaid" -eq 0 ]; then
        echo "imago_env: flavor '$flavor' has NO engine -- no built" \
             "programs were found under" >&2
        echo "           $tree/src.  The preset build may have" \
             "failed; check its output above." >&2
        return 1
    fi

    echo "imago_env: flavor '$flavor' ready ($overlaid programs)." \
         " Activate with:  imago_env $flavor"
}


# Update flavor $1: recompile it and reassemble its bin.  This is the
#   command for a flavor that already exists and has fallen behind the
#   source tree -- after editing Fortran, or after a git pull.  With no
#   name, every flavor found under $IMAGO_DIR/envs is updated in turn.
#
# The work is exactly what --add does, and is done by calling it: the
#   preset build is incremental, so only the changed sources recompile,
#   and reassembling the bin picks up any script or program that has
#   appeared since the flavor was last put together (the bin holds one
#   link per file, so a NEW file is not seen until it is rebuilt).  The
#   two verbs differ only in intent.  --add creates; --update refuses a
#   name that is not built, so a mistyped name is reported instead of
#   quietly starting a fresh build of some other preset.
#
# A flavor links against the libraries of the environment it was built
#   in, so that environment must be the active one here too.  That is
#   what makes the no-name form able to fail in part: with the serial
#   environment active the mpi flavor cannot be rebuilt, and the other
#   way round.  A flavor whose build fails keeps its previous bin and
#   engine untouched (the bin is only replaced after a successful
#   compile), the remaining flavors are still attempted, and the ones
#   that failed are named at the end so they can be redone from the
#   environment they need.
_imago_env_update() {
    local flavor="$1"

    # One named flavor: it must already exist.
    if [ -n "$flavor" ]; then
        if [ ! -d "$IMAGO_DIR/envs/$flavor/bin" ]; then
            echo "imago_env --update: flavor '$flavor' is not built" \
                 "yet, so there is nothing to update." >&2
            echo "           create it with:  imago_env --add $flavor" >&2
            return 1
        fi
        _imago_env_add "$flavor"
        return $?
    fi

    # No name: walk every flavor that is built.  The flavor name is the
    #   directory that holds each bin, envs/<name>/bin.
    local flavor_bin flavor_name
    local updated_names="" failed_names=""
    for flavor_bin in "$IMAGO_DIR"/envs/*/bin; do
        [ -d "$flavor_bin" ] || continue
        flavor_name="$(basename "$(dirname "$flavor_bin")")"
        if _imago_env_add "$flavor_name"; then
            updated_names="${updated_names:+$updated_names }$flavor_name"
        else
            failed_names="${failed_names:+$failed_names }$flavor_name"
        fi
    done

    if [ -z "$updated_names" ] && [ -z "$failed_names" ]; then
        echo "imago_env --update: no flavors are built; create one" \
             "with:  imago_env --add NAME" >&2
        return 1
    fi

    echo "imago_env: updated: ${updated_names:-(none)}"
    if [ -n "$failed_names" ]; then
        echo "imago_env: FAILED to update: $failed_names" >&2
        echo "           These keep their previous build.  A flavor" \
             "must be updated from the environment" >&2
        echo "           it was built in; activate that environment" \
             "and run:  imago_env --update NAME" >&2
        return 1
    fi
}


# Rebuild flavor $1 from nothing: remove its whole build tree, then do
#   what --add does.  This is the answer to "I want a clean recompile".
#
# Why remove the tree rather than run the build system's own "clean"
#   target: "clean" deletes only the files that a current build rule
#   claims to have produced.  A file left behind by an older version of
#   the build rules belongs to no rule and survives it.  That is not a
#   hypothetical: on 2026-12-06 the mpi flavor stopped compiling because
#   module files (*.mod) written months earlier still lay in a directory
#   the compiler searches first, and it read those in place of the
#   current ones.  Removing the tree is the one clean that cannot miss.
#
# What it costs, and the two things checked before anything is removed:
#
#   * The flavor's bin holds links INTO this build tree, so from the
#     moment the tree is removed until the compile finishes the flavor
#     has no engine.  Do not rebuild a flavor that running or queued
#     jobs are using.  And unlike --update, a rebuild that FAILS leaves
#     the flavor without an engine, because the old one is already gone.
#   * So the compiler is looked for first.  A flavor can only be built
#     in the environment it was built in (cpg for the serial HDF5
#     wrapper, cpgp for the parallel one).  The tree records which
#     wrapper it was configured with; if a program of that name is not
#     on PATH now, the rebuild would remove the tree and then fail at
#     its first step, so it is refused with the tree untouched.
#   * And the flavor must already exist, as for --update, so that a
#     mistyped name is reported rather than acted on.
#
# A name is required.  There is deliberately no "rebuild everything"
#   form: no single environment can build every flavor, so that form
#   would be certain to leave some flavors removed and not rebuilt.
_imago_env_rebuild() {
    local flavor="$1"
    if [ -z "$flavor" ]; then
        echo "imago_env --rebuild: a flavor name is required" \
             "(e.g. serial, mpi)." >&2
        return 1
    fi
    # The name becomes part of a path that is about to be removed, so
    #   it may hold nothing that could point that path somewhere else.
    case "$flavor" in
        */*|.*)
            echo "imago_env --rebuild: '$flavor' is not a flavor" \
                 "name." >&2
            return 1
            ;;
    esac
    if [ ! -d "$IMAGO_DIR/envs/$flavor/bin" ]; then
        echo "imago_env --rebuild: flavor '$flavor' is not built" \
             "yet, so there is nothing to rebuild." >&2
        echo "           create it with:  imago_env --add $flavor" >&2
        return 1
    fi

    local tree="$IMAGO_DIR/build/gfortran-$flavor"

    # Which compiler wrapper was this tree configured with?  CMake
    #   records it in the tree's cache as a full path; only the program
    #   name is wanted, since the question is whether THIS environment
    #   provides a wrapper of that name.
    local recorded_compiler wrapper_name
    if [ -f "$tree/CMakeCache.txt" ]; then
        recorded_compiler="$(sed -n \
            's/^CMAKE_Fortran_COMPILER:[A-Z]*=//p' \
            "$tree/CMakeCache.txt" | head -n 1)"
        wrapper_name="$(basename "$recorded_compiler" 2>/dev/null)"
        if [ -n "$wrapper_name" ] \
           && ! command -v "$wrapper_name" > /dev/null 2>&1; then
            echo "imago_env --rebuild: flavor '$flavor' was built" \
                 "with $wrapper_name, which this environment" >&2
            echo "           does not provide.  Nothing was removed." \
                 "Activate the environment the flavor" >&2
            echo "           was built in (cpg for h5fc, cpgp for" \
                 "h5pfc) and run the command again." >&2
            return 1
        fi
    fi

    if [ -d "$tree" ]; then
        echo "imago_env: removing the build tree $tree ..."
        rm -rf "$tree" || return 1
    fi

    if ! _imago_env_add "$flavor"; then
        echo "imago_env --rebuild: the build of '$flavor' FAILED" \
             "after its old build tree was removed, so" >&2
        echo "           this flavor has no working engine now." \
             "Fix the cause shown above and run" >&2
        echo "           imago_env --rebuild $flavor  again." >&2
        return 1
    fi
}


# imago_scripts -- refresh the production toolchain (the Python/bash
#   scripts, the kaleidoscope package, the data files, and the .imago/
#   resource-control files) into $IMAGO_DIR/bin, $IMAGO_DIR/share and
#   $IMAGO_DIR/.imago WITHOUT recompiling the Fortran engine.
#
# The engine is compiled per *flavor* (see imago_env); rebuilding it has
#   nothing to do with updating a script, so this path never invokes the
#   compiler.  It drives CMake's install step for only the install
#   components that need no compiling -- "scripts", "kaleidoscope" and
#   "rc", tagged in src/scripts/CMakeLists.txt, and "data", tagged in
#   src/data/CMakeLists.txt -- and "cmake --install" only runs install
#   rules, it never builds a target.  Routing through CMake keeps a single
#   source of truth for "what is a script" and "what is a data file" (the
#   SCRIPTS and DATABASES lists in those two files), so there is no
#   parallel copy list here to drift out of step with them.
#
# The data files travel with the scripts because the scripts read them
#   and show them: makeinput.py, for example, prints share/xc_code.dat
#   when it is given an exchange-correlation code that is not in it.  A
#   refreshed script beside a stale data file would mislead.  The packed
#   databases (*.tgz) are copied as they are and are NOT unpacked here.
#
# Options:
#     --no-rc            leave the .imago/ resource-control files alone
#     --no-kaleidoscope  skip the kaleidoscope flight-runner package
#     --no-data          leave the data files in share/ alone
#
# The first call configures the production tree build/base if it does
#   not exist yet.  That is a *configure*, not a build: CMake still probes
#   the Fortran compiler when it configures the project, so an HDF5
#   compiler wrapper must be on PATH for that one step.  Either supported
#   environment supplies one -- cpg has h5fc, cpgp has h5pfc -- and the
#   wrapper that gets used is chosen from what is actually present and
#   then reported.  Every later call skips straight to the install and
#   is instant.
imago_scripts() {
    if [ -z "$IMAGO_DIR" ]; then
        echo "imago_scripts: IMAGO_DIR is not set; source the Imago" \
             "rc file first." >&2
        return 1
    fi

    # Parse the three opt-out switches.  All default to "on" so that a
    #   bare "imago_scripts" refreshes the whole toolchain.
    local install_rc=1 install_kaleidoscope=1 install_data=1 arg
    for arg in "$@"; do
        case "$arg" in
            --no-rc)           install_rc=0 ;;
            --no-kaleidoscope) install_kaleidoscope=0 ;;
            --no-data)         install_data=0 ;;
            *)
                echo "imago_scripts: unknown option '$arg'" >&2
                echo "  usage: imago_scripts [--no-rc]" \
                     "[--no-kaleidoscope] [--no-data]" >&2
                return 1
                ;;
        esac
    done

    # The production install lives in the hand-driven build/base tree,
    #   whose install prefix is $IMAGO_DIR (BUILD.md).  It is the visible
    #   foundation the flavors overlay -- named for that role rather than
    #   a build type, so it stays accurate as the default toolchain
    #   changes.  Configure it once if it is missing; configure builds
    #   nothing, so the engine is never compiled on this path.
    # A configure that fails partway still leaves CMakeCache.txt behind,
    #   so the presence of that file does not answer "is this tree ready
    #   to install from?".  cmake_install.cmake is written only once
    #   generation completes, and it is the very file the install step
    #   below reads, so it is both the honest marker and the one whose
    #   absence would otherwise surface much later as a bare "Error
    #   processing file" with no hint that configuring is what failed.
    local tree="$IMAGO_DIR/build/base"
    if [ ! -f "$tree/cmake_install.cmake" ]; then
        # CMake probes the Fortran compiler even for a configure that
        #   compiles nothing, so a wrapper has to resolve right here.
        #   Ask the environment which one it has rather than trusting a
        #   $FC that may name the other environment's wrapper.
        local wrapper
        if ! wrapper="$(_imago_pick_fortran_wrapper)"; then
            echo "imago_scripts: no HDF5 compiler wrapper found" \
                 "(tried \$FC, h5fc, h5pfc).  Activate cpg for the" >&2
            echo "               serial toolchain or cpgp for the" \
                 "parallel one, then retry." >&2
            return 1
        fi
        # build/base is the production tree, so whichever wrapper is
        #   used here is cached in it, and a later "make install" links
        #   the engine against that environment's HDF5.  Say so plainly
        #   whenever the serial wrapper is not the one being cached.
        if [ "$wrapper" != "h5fc" ]; then
            echo "imago_scripts: note -- caching FC=$wrapper in the" \
                 "production tree build/base.  A later 'make install'" >&2
            echo "               there links the engine against this" \
                 "environment's HDF5, not the serial one." >&2
        fi
        echo "imago_scripts: configuring $tree with FC=$wrapper" \
             "(one-time) ..."
        mkdir -p "$tree" || return 1
        if ! ( cd "$tree" && FC="$wrapper" cmake ../.. ); then
            echo "imago_scripts: configure failed even though" \
                 "$wrapper is on PATH; see the CMake output above." >&2
            return 1
        fi
    fi

    # Bring the tree up to date before anything is installed from it.
    #   "cmake --install" only replays the lists that the last configure
    #   wrote down; it never looks at the CMakeLists.txt files again.  So
    #   a script newly added to src/scripts/CMakeLists.txt, or a new
    #   install rule in src/data/CMakeLists.txt, is silently left out
    #   until the tree is configured again -- and the install still
    #   reports success.  (That happened on 2026-12-06: three scripts
    #   added to the list were not installed, and one already-installed
    #   script that imports them was left unable to start.)  This re-runs
    #   the configure step only: it takes about a second, uses the
    #   compiler already recorded in the tree, and compiles nothing.
    cmake "$tree" > /dev/null || return 1

    # Install only the requested components.  "--prefix $IMAGO_DIR" makes
    #   the destination explicit and independent of how the tree happened
    #   to be configured, so scripts always land in the production bin.
    echo "imago_scripts: installing scripts into $IMAGO_DIR/bin ..."
    cmake --install "$tree" --prefix "$IMAGO_DIR" \
          --component scripts || return 1

    if [ "$install_kaleidoscope" -eq 1 ]; then
        echo "imago_scripts: installing the kaleidoscope package ..."
        cmake --install "$tree" --prefix "$IMAGO_DIR" \
              --component kaleidoscope || return 1
    fi

    # The data component exists only in a tree configured after
    #   src/data/CMakeLists.txt gained its COMPONENT tag.  Asking an
    #   older tree for a component it does not know installs nothing and
    #   reports success; the configure step at the top of the installs
    #   above is what guarantees this tree knows the component.
    if [ "$install_data" -eq 1 ]; then
        echo "imago_scripts: installing data files into" \
             "$IMAGO_DIR/share ..."
        cmake --install "$tree" --prefix "$IMAGO_DIR" \
              --component data || return 1
    fi

    if [ "$install_rc" -eq 1 ]; then
        echo "imago_scripts: installing rc files into" \
             "$IMAGO_DIR/.imago ..."
        cmake --install "$tree" --prefix "$IMAGO_DIR" \
              --component rc || return 1
    fi

    echo "imago_scripts: done."
}
