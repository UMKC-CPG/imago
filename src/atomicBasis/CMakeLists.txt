## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

# CMake file for the Imago programs that make atomic basis functions by
#   solving the atom in a list of Gaussians (ARCHITECTURE 17).

# Document the current location
message("At the atomicBasis applications.")

# The source files that hold nothing specific to one program: the labels
#   of the orbitals of the Dirac equation, the names of the equations and
#   the speed of light that every program must agree on, the one integral
#   everything reduces to, and the term lists of the radial functions.
set(ATOMIC_BASIS_SHARED_SOURCES atomicLabels.f90 atomicPhysics.f90
   radialMoments.f90 radialTerms.f90)

# basisContract: solve the Schroedinger, scalar-relativistic or Dirac
#   equation of the atom in a fitted potential and write the solutions as
#   basis functions. The order of the files is the order in which their
#   modules depend on one another. LAPACK and BLAS come from the linker
#   flags that the top-level CMakeLists.txt sets for every program.
add_executable(basisContract ../kinds.f90 ../constants.f90
   ../readDataSerial.f90 ../writeData.f90 ${ATOMIC_BASIS_SHARED_SOURCES}
   contractData.f90 contractInput.f90 contractMatrices.f90
   contractResults.f90 contractSolve.f90 contractOutput.f90
   basisContract.f90)

# radialIntegralTest: compare the radial integrals of this directory with
#   numerical integration and with the engine's generated integral
#   routines (src/tests/test_basis_contract.py judges its output). It
#   calls the engine's routines, so it links the engine's Gaussian
#   integral library. The module files it needs from that library
#   (including those of kinds.f90 and constants.f90, which the library
#   already contains and which are therefore NOT compiled again here) are
#   written to the library's own build directory, so that directory is
#   added to the places this program looks for modules.
add_executable(radialIntegralTest ${ATOMIC_BASIS_SHARED_SOURCES}
   radialIntegralTest.f90)
target_link_libraries(radialIntegralTest imagoGaussIntegrals)
target_include_directories(radialIntegralTest PRIVATE
   $<TARGET_PROPERTY:imagoGaussIntegrals,BINARY_DIR>)

# atomRSCF: solve one atom self-consistently on a radial grid and write
#   its potential for gaussFit, with a record of the physics and of how
#   far each orbital reaches. It shares the radial grid (../radialGrid.f90)
#   with atomSCF and contract, the labelled-input reader with
#   basisContract, and the module of exchange-correlation functionals
#   (../xcFunctionals.f90) with the engine.
add_executable(atomRSCF ../kinds.f90 ../constants.f90 ../mathSubs.f90
   ../xcFunctionals.f90 ../readDataSerial.f90 ../radialGrid.f90
   atomicLabels.f90 atomicPhysics.f90 atomData.f90 atomXC.f90
   atomInput.f90 atomGrid.f90 atomRadialEq.f90 atomOrbital.f90
   atomPotential.f90 atomMeasures.f90 atomOutput.f90 atomRSCF.f90)

# atomXCTest: drive the exchange-correlation functionals of atomRSCF
#   (atomXC.f90) from standard input, with no atom around them
#   (src/tests/test_atom_rscf.py judges its output). atomXC.f90 takes the
#   Ceperley-Alder functional and the relativistic correction to exchange
#   from ../xcFunctionals.f90, the module of functionals that the engine
#   also compiles.
add_executable(atomXCTest ../kinds.f90 ../constants.f90 ../mathSubs.f90
   ../xcFunctionals.f90 atomXC.f90 atomXCTest.f90)

# The programs compile shared source files, and gfortran
#   writes a module file for each module it compiles. With one module
#   directory for the whole of this directory the programs would
#   write the same module files at the same time in a parallel build, and
#   one would now and then read a file another had half written. Giving
#   each program its own module directory removes the collision.
foreach(atomic_basis_program basisContract radialIntegralTest atomRSCF
      atomXCTest)
   set_target_properties(${atomic_basis_program} PROPERTIES
      Fortran_MODULE_DIRECTORY
      ${CMAKE_CURRENT_BINARY_DIR}/${atomic_basis_program}_modules)
endforeach()

install(TARGETS basisContract radialIntegralTest atomRSCF atomXCTest
   DESTINATION bin)
