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

# The Darwin module test drives O_Darwin (../darwin.f90) with no engine
#   around it. That module needs only the precision kinds, the physical
#   constants and the LAPACK solver wrapper that lives in ../interfaces.F90.
#   The LAPACK library itself is supplied by the project-wide linker flags,
#   exactly as it is for the engine.
add_executable(darwinTest ../../kinds.f90 ../../constants.f90
   ../interfaces.F90 ../darwin.f90 darwinTest.f90)

install(TARGETS imagoKKc imagoRhoV gaussIntgTest massVelKernelTest
   darwinTest DESTINATION bin)
