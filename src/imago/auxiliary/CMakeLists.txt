## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

# CMake file for Imago application: auxiliary tools.

# Document the current location
message("At the auxiliary imago application level.")

add_executable(imagoKKc ../../kinds.f90 ../../constants.f90
   imagoKKc.f90)
add_executable(imagoRhoV ../../kinds.f90 ../../constants.f90
   imagoRhoV.f90)
add_executable(gaussIntgTest ../../kinds.f90 ../../constants.f90
   gaussIntgTest.f90)

# The mass-velocity kernel test calls massVel2CIntg, which lives in the
#   Gaussian integral library built in the complex (multi-k) directory. It
#   links that library and does not compile gaussIntegrals.f90 a second
#   time. The Fortran module files of the library (including those of
#   kinds.f90 and constants.f90, which the library already contains) are
#   written to the library's own build directory, so that directory is
#   added to the places this program looks for modules.
add_executable(massVelKernelTest massVelKernelTest.f90)
target_link_libraries(massVelKernelTest imagoGaussIntegrals)
target_include_directories(massVelKernelTest PRIVATE
   $<TARGET_PROPERTY:imagoGaussIntegrals,BINARY_DIR>)

# The Boys function test calls boys, a routine of the same Gaussian
#   integral library, and is built in the same way as the mass-velocity
#   kernel test above (src/tests/test_boys.py judges its output).
add_executable(boysKernelTest boysKernelTest.f90)
target_link_libraries(boysKernelTest imagoGaussIntegrals)
target_include_directories(boysKernelTest PRIVATE
   $<TARGET_PROPERTY:imagoGaussIntegrals,BINARY_DIR>)

# The Darwin module test drives O_Darwin (../darwin.f90) with no engine
#   around it. That module needs only the precision kinds, the physical
#   constants, the shared mathematical helpers (../../mathSubs.f90, for the
#   power 3/2) and the LAPACK solver wrapper that lives in
#   ../interfaces.F90. The LAPACK library itself is supplied by the
#   project-wide linker flags, exactly as it is for the engine. The solver
#   wrappers in that file end a failed solve through stopMPI, so ../mpi.F90
#   comes with it.
add_executable(darwinTest ../../kinds.f90 ../../constants.f90
   ../../mathSubs.f90 ../mpi.F90 ../interfaces.F90 ../darwin.f90
   darwinTest.f90)

# The overlap conditioning test drives the eigensolver wrappers of
#   ../interfaces.F90 with a matrix whose condition number is known in
#   closed form (src/tests/test_overlap_rcond.py judges the result). It
#   needs only the precision kinds, the wrappers, and ../mpi.F90 for
#   their abort.
add_executable(overlapRcondTest ../../kinds.f90 ../mpi.F90
   ../interfaces.F90 overlapRcondTest.f90)

# The functional test drives O_XCFunctionals (../../xcFunctionals.f90), the
#   module of exchange-correlation functionals that the engine and atomRSCF
#   both compile, with no engine around it. That module needs only the
#   precision kinds, the physical constants and the shared mathematical
#   helpers (../../mathSubs.f90, for the cube root)
#   (src/tests/test_xc_functionals.py judges the output).
add_executable(xcFunctionalTest ../../kinds.f90 ../../constants.f90
   ../../mathSubs.f90 ../../xcFunctionals.f90 xcFunctionalTest.f90)

# The mixing test drives O_SCFMixing (../scfMixing.F90), the module that
#   blends the potentials of successive iterations of the self-consistent
#   cycle, with no engine around it. That module needs only the precision
#   kinds; that this program builds from these three files alone is the
#   check that the module depends on no physics
#   (src/tests/test_scf_mixing.py judges the output).
add_executable(scfMixingTest ../../kinds.f90 ../scfMixing.F90
   scfMixingTest.f90)

# The convergence test drives O_SCFConvergence (../scfConvergence.F90), the
#   module that measures how far the self-consistent cycle is from its end,
#   with no engine around it. Like the mixing module it needs only the
#   precision kinds (src/tests/test_scf_convergence.py judges the output).
add_executable(scfConvergenceTest ../../kinds.f90 ../scfConvergence.F90
   scfConvergenceTest.f90)

# Give each program that compiles the shared sources its own directory for
#   Fortran module files. The programs above that list kinds.f90 (and most
#   of them constants.f90) among their sources each compile those files and
#   each write o_kinds.mod and o_constants.mod. Left alone, all of them
#   write them into this one build directory. Nothing orders these
#   programs with respect to one another, so a parallel build (make -j)
#   compiles them at the same moment, and two compilers then try to rename
#   their temporary file onto the same o_constants.mod; one of them fails
#   with "Cannot rename module file". A directory per program removes the
#   shared file. CMake passes the directory to the compiler both as the
#   place to write modules and as a place to look for them.
# The engine directories (../real and ../complex) do not need this even
#   though a library and a program there compile the same two files: the
#   program links the library, so the library is finished before the
#   program's first file is compiled. massVelKernelTest and boysKernelTest
#   are left out because each compiles only its own source file and
#   defines no module.
foreach(auxiliary_program imagoKKc imagoRhoV gaussIntgTest darwinTest
      overlapRcondTest xcFunctionalTest scfMixingTest scfConvergenceTest)
   set_target_properties(${auxiliary_program} PROPERTIES
      Fortran_MODULE_DIRECTORY
      ${CMAKE_CURRENT_BINARY_DIR}/${auxiliary_program}_modules)
endforeach()

install(TARGETS imagoKKc imagoRhoV gaussIntgTest massVelKernelTest
   boysKernelTest darwinTest overlapRcondTest xcFunctionalTest
   scfMixingTest scfConvergenceTest DESTINATION bin)
