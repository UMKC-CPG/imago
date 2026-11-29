# Top level CMake file for Imago

# Set the minimum required version, the project name, and enable Fortran.
#   3.21 is what CMakePresets.json already requires, and CMake 4 refuses
#   a minimum below 3.5, so this is the floor the presets and the cpgp
#   toolchain's CMake both accept.
cmake_minimum_required(VERSION 3.21)
project(Imago)
enable_language (Fortran)

# Make sure that the default build type is a RELEASE
if (NOT CMAKE_BUILD_TYPE)
   set (CMAKE_BUILD_TYPE RELEASE CACHE STRING
      "Choose the type of build, options are: None Debug Release." FORCE)
endif (NOT CMAKE_BUILD_TYPE)

#option(BUILD_SHARED_LIBS "Build using shared libraries" ON)

# Establish the installation location on the basis of the $IMAGO_DIR
#   environment variable that is defined in the .imagorc file. Make sure that
#   you source this file (source .imagorc) before you try to build.
if (CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
   set (CMAKE_INSTALL_PREFIX $ENV{IMAGO_DIR})
   set_property (CACHE CMAKE_INSTALL_PREFIX PROPERTY VALUE $ENV{IMAGO_DIR})
endif (CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
message("CMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX}")

# Get the full path of the compiler from the FC environment variable and
#   extract the compiler name from that. Then report the name and the ID (which
#   is found by cmake itself). The idea is that FC may be equal to h5fc but
#   the underlying compiler that h5fc wraps may be gfortran, intel, pgf90,
#   etc. We need all of those pieces of information. (Note that FC should be
#   defined before attempting to build.)
# Another tricky note is that the Fortran compiler that was used to compile
#   the HDF5 library must also be used as the compiler for Imago. Otherwise the
#   module files will not be properly recognized. (At least it is the case that
#   gfortran and intel cannot read eachother's .mod files. I.e. the HDF5.mod
#   file that is created when HDF5 is compiled must be readable by the compiler
#   that you are using to compile Imago.)
get_filename_component (CMAKE_Fortran_COMPILER $ENV{FC} PROGRAM)
get_filename_component (Fortran_COMPILER_NAME ${CMAKE_Fortran_COMPILER} NAME)
message("Fortran_COMPILER_NAME= ${Fortran_COMPILER_NAME}")
message("CMAKE_Fortran_COMPLIER= ${CMAKE_Fortran_COMPILER}")
message("CMAKE_Fortran_COMPILER_ID= ${CMAKE_Fortran_COMPILER_ID}")

# Define the compiler and linker flags that are needed for the different
#   compilers. So far only gfortran and ifort are considered. You can just
#   change the appropriate line or add a new elseif block as you see fit if
#   you have a particular compiler requirement. I think that this might be
#   easier than attempting to read the user's $FCFLAGS and $LDFLAGS variables
#   because the user may change those to compile other programs and may not
#   retain a record of what they were when he/she compiles Imago. If the user
#   stores it here then he/she will have a record. I guess just be careful to
#   retain that information if you get a new version from github. Or something.
if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
   set (CMAKE_Fortran_FLAGS_DEBUG "-Og -g -fcheck=all -fimplicit-none -Wall -fbacktrace -DDEBUG")
   #   if (DEFINED ENV{MKLROOT})
   #   set (CMAKE_Fortran_FLAGS_RELEASE "-O3 -fimplicit-none -Wall -fdefault-integer-8 -m64 -I$ENV{MKLROOT}/include")
   #   set (CMAKE_EXE_LINKER_FLAGS " -L$ENV{MKLROOT}/lib -Wl,--no-as-needed -lmkl_gf_ilp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl")
   #else()
      set (CMAKE_Fortran_FLAGS_RELEASE "-O3 -fimplicit-none -Wall")
      set (CMAKE_EXE_LINKER_FLAGS "-L/usr/lib -I/usr/include -llapack -lblas") # -L,-I for nanoHUB
      #set (CMAKE_EXE_LINKER_FLAGS "-L/usr/lib -I/usr/include") # -L,-I for nanoHUB
      #endif (DEFINED ENV{MKLROOT})
elseif (CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
   set (CMAKE_Fortran_FLAGS_RELEASE "-ipo -O3 -heap-arrays")
#   set (CMAKE_Fortran_FLAGS_RELEASE "-ipo -O3 -no-prec-div -fp-model fast=2 -heap-arrays")
#   set (CMAKE_Fortran_FLAGS_RELEASE "-ipo -O3 -no-prec-div -fp-model fast=2 -heap-arrays -xHost")
#   set (CMAKE_Fortran_FLAGS_RELEASE "-warn all -pad -ipo -O3 -no-prec-div -fp-model fast=2 -heap-arrays -xHost")
   #   set (CMAKE_Fortran_FLAGS_RELEASE "-warn all -pad -ipo -O3 -no-prec-div -fp-model fast=2 -heap-arrays -xHost -qopt-report=5 -qopt-report-annotate=text -qopt-report-annotate-position=both")
#   set (CMAKE_Fortran_FLAGS_RELEASE "-O3 -heap-arrays")
   set (CMAKE_Fortran_FLAGS_DEBUG "-g -check all -traceback -fp-stack-check -heap-arrays -DDEBUG")
   set (CMAKE_EXE_LINKER_FLAGS "-mkl=sequential")
endif (CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
message("CMAKE_Fortran_FLAGS_RELEASE= ${CMAKE_Fortran_FLAGS_RELEASE}")
message("CMAKE_Fortran_FLAGS_DEBUG= ${CMAKE_Fortran_FLAGS_DEBUG}")
message("CMAKE_EXE_LINKER_FLAGS= ${CMAKE_EXE_LINKER_FLAGS}")

# ----------------------------------------------------------------------
# Phase 0a -- opt-in debug instrumentation (default OFF).
#
# These options ADD instrumentation on top of the normal build-type
#   flags set above.  They exist to support the bug-squashing campaign
#   documented in dev/campaigns/debug.md: they produce instrumented binaries for
#   runtime leak / uninitialized-value / floating-point hunting without
#   disturbing the known-good default build.
#
# Crucially, with every option left at its default (OFF / "none") the
#   compile and link flags are byte-for-byte identical to the historical
#   build.  The instrumentation is only ever appended, never substituted,
#   and the append itself is skipped when nothing is enabled.  Turn the
#   options on only for a throwaway / instrumented build tree, e.g.:
#     cmake -DCMAKE_BUILD_TYPE=Debug -DIMAGO_SANITIZE=address ../..
#
# Each option maps to one debugging capability:
#   IMAGO_CHECKS     runtime checks: array bounds, etc.
#   IMAGO_FPE_TRAP   trap floating-point exceptions (invalid, divide-by-
#                      zero, overflow) so a bad value halts at its origin
#   IMAGO_INIT_SNAN  initialize reals to a signaling NaN so that any use
#                      of an uninitialized value traps instead of silently
#                      producing a wrong answer
#   IMAGO_WARN_EXTRA the extra, audit-grade compiler warning set --
#                      CORRECTNESS diagnostics only
#   IMAGO_WARN_PERF  performance diagnostics: warnings about hidden
#                      array copies.  Deliberately SEPARATE from
#                      IMAGO_WARN_EXTRA, because they report nothing
#                      about correctness.  A single sweep emitted 187
#                      of them against 4 genuine correctness warnings,
#                      so bundling the two makes the correctness
#                      warnings unfindable.  See dev/campaigns/debug.md's
#                      drive-to-zero doctrine and dev/campaigns/performance.md.
#   IMAGO_SANITIZE   select a sanitizer: none, address, undefined, leak
#
# Two further options serve the PERFORMANCE campaign
#   (dev/campaigns/performance.md) rather than the bug hunt.  They are meant to
#   be combined with the Release build type, so that what is measured
#   is the production code path at production optimization:
#   IMAGO_PROFILE    keep debug symbols and frame pointers in an
#                      optimized build (-g -fno-omit-frame-pointer).
#                      Symbols let a sampling or simulating profiler
#                      (valgrind's callgrind, perf) attribute cost to
#                      routines and lines; frame pointers let it
#                      unwind call stacks.  Neither changes the
#                      generated arithmetic, so timings stay
#                      representative of the release binary.
#   IMAGO_GPROF      instrument every routine entry for gprof (-pg on
#                      compile AND link).  Unlike IMAGO_PROFILE this
#                      DOES perturb the code (call-count hooks, and it
#                      inhibits some inlining), so use it for call
#                      counts and the call graph, not for timings.
#
# Two options select the PARALLEL build (ARCHITECTURE 6.5-6.6, built
#   against the "cpgp" toolchain of dev/env/cpgp.yml).  Neither adds
#   compiler flags of its own: the MPI include and link lines come from
#   the compiler wrapper, which for a parallel build must be h5pfc (the
#   parallel HDF5 wrapper around mpifort), exactly as the serial build
#   relies on h5fc -- the rule that the Fortran compiler must be the one
#   HDF5 was built with applies unchanged.
#   IMAGO_MPI        define the IMAGO_MPI preprocessor symbol so that
#                      the MPI code paths compile in.  Requires FC to be
#                      an MPI-aware wrapper (h5pfc); configuration stops
#                      with a message if it is not.
#   IMAGO_ELPA       define IMAGO_ELPA and add the ELPA eigensolver
#                      (with ScaLAPACK/BLACS beneath it) to the include
#                      and link lines, located through pkg-config
#                      ("elpa" and "scalapack" .pc files, as the cpgp
#                      environment installs them).  Requires IMAGO_MPI.
# ----------------------------------------------------------------------
option (IMAGO_CHECKS     "Runtime checks (array bounds, etc.)"     OFF)
option (IMAGO_FPE_TRAP   "Trap FP exceptions (inv/zero/overflow)"  OFF)
option (IMAGO_INIT_SNAN  "Init reals to signaling NaN"             OFF)
option (IMAGO_WARN_EXTRA "Extra audit-grade warning set"           OFF)
option (IMAGO_WARN_PERF  "Performance warnings (array copies)"     OFF)
option (IMAGO_PROFILE    "Symbols + frame pointers for profilers"  OFF)
option (IMAGO_GPROF      "gprof instrumentation (-pg)"             OFF)
option (IMAGO_MPI        "MPI code paths (FC must be h5pfc)"       OFF)
option (IMAGO_ELPA       "ELPA distributed eigensolver (needs MPI)" OFF)
set (IMAGO_SANITIZE "none" CACHE STRING
   "Sanitizer: none, address, undefined, or leak")

# Accumulate the requested instrumentation for the detected compiler
#   into a single string, then append it once so that it composes with
#   whatever build type (Release / Debug) was chosen.  Every fragment
#   carries its own leading space, and the final append is guarded so
#   that an empty set leaves CMAKE_Fortran_FLAGS exactly as it was.
set (IMAGO_INSTRUMENT_FLAGS "")
if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
   if (IMAGO_CHECKS)
      set (IMAGO_INSTRUMENT_FLAGS "${IMAGO_INSTRUMENT_FLAGS} -fcheck=all")
   endif ()
   if (IMAGO_FPE_TRAP)
      set (IMAGO_INSTRUMENT_FLAGS
         "${IMAGO_INSTRUMENT_FLAGS} -ffpe-trap=invalid,zero,overflow")
      set (IMAGO_INSTRUMENT_FLAGS "${IMAGO_INSTRUMENT_FLAGS} -fbacktrace")
   endif ()
   if (IMAGO_INIT_SNAN)
      set (IMAGO_INSTRUMENT_FLAGS
         "${IMAGO_INSTRUMENT_FLAGS} -finit-real=snan -finit-integer=-99999")
   endif ()
   if (IMAGO_WARN_EXTRA)
      set (IMAGO_INSTRUMENT_FLAGS
         "${IMAGO_INSTRUMENT_FLAGS} -Wextra -Wuninitialized")
      set (IMAGO_INSTRUMENT_FLAGS
         "${IMAGO_INSTRUMENT_FLAGS} -Wrealloc-lhs-all")
      set (IMAGO_INSTRUMENT_FLAGS
         "${IMAGO_INSTRUMENT_FLAGS} -Wimplicit-interface")
   endif ()
   # Kept apart from the audit set above. An array temporary is a
   #   hidden copy, which is a COST rather than a defect, and there are
   #   two orders of magnitude more of them than there are correctness
   #   warnings -- so mixing them buries what the audit is looking for.
   #   -Wrealloc-lhs-all stays with the audit despite also implying a
   #   copy, because automatic reallocation on assignment silently
   #   changes an array's shape and that IS a correctness surprise.
   if (IMAGO_WARN_PERF)
      set (IMAGO_INSTRUMENT_FLAGS
         "${IMAGO_INSTRUMENT_FLAGS} -Warray-temporaries")
   endif ()
   if (NOT IMAGO_SANITIZE STREQUAL "none")
      set (IMAGO_INSTRUMENT_FLAGS
         "${IMAGO_INSTRUMENT_FLAGS} -fsanitize=${IMAGO_SANITIZE}")
      set (CMAKE_EXE_LINKER_FLAGS
         "${CMAKE_EXE_LINKER_FLAGS} -fsanitize=${IMAGO_SANITIZE}")
   endif ()
   # Performance-campaign options.  IMAGO_PROFILE only ADDS symbol
   #   information, so the optimizer's output is the release output;
   #   IMAGO_GPROF must reach the link step too, or the runtime that
   #   writes gmon.out is never pulled in.
   if (IMAGO_PROFILE)
      set (IMAGO_INSTRUMENT_FLAGS
         "${IMAGO_INSTRUMENT_FLAGS} -g -fno-omit-frame-pointer")
   endif ()
   if (IMAGO_GPROF)
      set (IMAGO_INSTRUMENT_FLAGS "${IMAGO_INSTRUMENT_FLAGS} -pg")
      set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")
   endif ()
endif (CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
# Intel-compiler equivalents are added in Phase 0c.

# Parallel build.  The wrapper check asks the compiler wrapper what it
#   expands to (`h5pfc -show` prints the mpifort command line, `h5fc
#   -show` the plain gfortran one) rather than trusting its name, so a
#   mis-set FC is caught at configure time instead of at the first
#   `use mpi_f08`.
if (IMAGO_MPI)
   execute_process (COMMAND ${CMAKE_Fortran_COMPILER} -show
      OUTPUT_VARIABLE IMAGO_FC_SHOW ERROR_QUIET
      OUTPUT_STRIP_TRAILING_WHITESPACE)
   if (NOT IMAGO_FC_SHOW MATCHES "mpi")
      message (FATAL_ERROR
         "IMAGO_MPI=ON but FC (${CMAKE_Fortran_COMPILER}) is not an "
         "MPI wrapper. Activate the cpgp environment and set FC=h5pfc "
         "(see BUILD.md, Parallel toolchain).")
   endif ()
   set (IMAGO_INSTRUMENT_FLAGS "${IMAGO_INSTRUMENT_FLAGS} -DIMAGO_MPI")
endif ()
if (IMAGO_ELPA)
   if (NOT IMAGO_MPI)
      message (FATAL_ERROR "IMAGO_ELPA=ON requires IMAGO_MPI=ON.")
   endif ()
   find_package (PkgConfig REQUIRED)
   # One query is enough: elpa.pc's Libs line already names ScaLAPACK
   #   (and LAPACK/BLAS) beneath it, and conda's scalapack.pc cannot be
   #   queried on its own because it Requires an mpi.pc that conda does
   #   not ship.  ELPA's Fortran module files live in the include dir
   #   pkg-config reports (…/include/elpa/modules); pass it as -I so
   #   `use elpa` resolves, and put the libraries on the link line.
   pkg_check_modules (ELPA REQUIRED elpa)
   foreach (dir ${ELPA_INCLUDE_DIRS})
      set (IMAGO_INSTRUMENT_FLAGS "${IMAGO_INSTRUMENT_FLAGS} -I${dir}")
   endforeach ()
   set (IMAGO_INSTRUMENT_FLAGS "${IMAGO_INSTRUMENT_FLAGS} -DIMAGO_ELPA")
   foreach (dir ${ELPA_LIBRARY_DIRS})
      set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -L${dir}")
   endforeach ()
   foreach (lib ${ELPA_LIBRARIES})
      set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -l${lib}")
   endforeach ()
   message ("ELPA ${ELPA_VERSION} from ${ELPA_LIBRARY_DIRS}")
endif ()

if (NOT IMAGO_INSTRUMENT_FLAGS STREQUAL "")
   set (CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}${IMAGO_INSTRUMENT_FLAGS}")
endif ()
message("IMAGO_INSTRUMENT_FLAGS=${IMAGO_INSTRUMENT_FLAGS}")

# Proceed to the source directory and its subdirectories.
add_subdirectory(src)
