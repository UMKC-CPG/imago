## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

# CMake file for the Imago engine: gamma-point (real) build.

# Document the current location
message("At the real (gamma) imago application.")

# Library for gaussIntegrals.f90
add_library(imagoGGaussIntegrals STATIC ../../kinds.f90
   ../../constants.f90 ../gaussIntegrals.f90)

add_executable(imagoG ../../kinds.f90 ../../constants.f90
   ../../mathSubs.f90 ../../xcFunctionals.f90 ../../elementData.f90
   ../../readDataSerial.f90 ../../writeData.f90
   ../stringSubs.f90 ../sortSubs.f90 ../interfaces.F90
   ../verboseness.f90 ../banner.f90 ../mpi.F90
   ../timeStamps.f90 ../commandLine.f90 ../potSites.f90 ../potTypes.f90
   ../atomicTypes.f90 ../atomicSites.f90 ../potential.f90 ../lattice.f90
   ../kpoints.f90 ../methodCitations.f90 ../gaussRelations.f90
   ../hdf5Utils.f90 ../hdf5PSCFIntg.F90
   ../hdf5PSCFEigVal.f90 ../hdf5PSCFEigVec.F90 ../hdf5PSCFField.F90
   ../hdf5PSCF.F90 ../hdf5SCFIntg.F90 ../hdf5SCFElec.f90 ../hdf5SCFExco.f90
   ../hdf5SCFEigVal.f90 ../hdf5SCFEigVec.F90 ../hdf5SCFPotRho.f90
   ../hdf5Field.F90 ../hdf5SCF.F90 ../exchCorr.f90 ../input.f90 ../basis.f90
   ../elecStat.f90 ../intgOrtho.F90 ../matrixSubs.F90 ../elpaSolve.F90
   ../valenceDeal.F90
   ../secularEqn.F90
   ../populate.F90 ../intgSaving.F90 ../integrals.F90 ../integrals3Terms.F90
   ../coreCharge.f90 ../forces.F90 ../valeCharge.F90 ../darwin.f90
   ../scfMixing.F90 ../scfConvergence.F90 ../scfData.F90 ../scfRecords.F90
   ../scfEnergy.F90 ../scfDarwinPot.F90 ../scfElecStatPot.F90
   ../scfChargeFit.F90 ../scfExchCorrPot.F90
   ../potentialUpdate.F90
   ../stateProjection.F90
   ../dos.F90 ../bond.F90 ../bond3C.F90 ../optc.F90 ../optcSpectra.F90
   ../dimo.F90 ../loen.f90 ../openDX.f90 ../xdmf_vtk.f90 ../field.F90
   ../mtop.F90 ../imago.F90 ../imagoWrap.f90 )
target_link_libraries(imagoG imagoGGaussIntegrals)

# At this point we need to add the -DGAMMA preprocessor definition to the
#   compile command for these gamma k-point executables. This addition applies
#   only to the current directory.
add_definitions(-DGAMMA)

install(TARGETS imagoG DESTINATION bin)
