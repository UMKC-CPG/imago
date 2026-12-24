### 54.13 The build

In `src/atomicBasis/CMakeLists.txt`:

- `atomicPhysics.f90` is added to `ATOMIC_BASIS_SHARED_SOURCES`.
- a new program

      add_executable(atomRSCF ../kinds.f90 ../constants.f90
         ../xcFunctionals.f90
         ../readDataSerial.f90 ../radialGrid.f90
         atomicLabels.f90 atomicPhysics.f90 atomData.f90
         atomInput.f90 atomXC.f90 atomGrid.f90 atomRadialEq.f90
         atomOrbital.f90 atomPotential.f90 atomMeasures.f90
         atomOutput.f90 atomRSCF.f90)

  with a comment in the manner of the one above `basisContract`;
- a new program `atomXCTest` from `../kinds.f90`,
  `../constants.f90`, `../xcFunctionals.f90`, `atomXC.f90` and
  `atomXCTest.f90`;
- both names are added to the `foreach` that gives each program its
  own module directory, and to the `install` line.

Whether `readDataSerial.f90` needs `writeData.f90` beside it, as the
`basisContract` list has it, is read from that file before coding.

