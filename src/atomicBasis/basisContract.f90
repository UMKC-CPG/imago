!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! basisContract: make the atomic basis functions of one element by solving
!   the one-electron equation of the atom in a list of Gaussians.
!
! WHAT THE PROGRAM DOES. An atomic basis function in Imago is a radial
!   shape, written as a sum of Gaussians, attached to an angular momentum.
!   This program finds those shapes. It takes the potential of the neutral
!   atom (computed beforehand on a radial grid by an atom program and then
!   fitted with Gaussians), builds the matrix of the atom's one-electron
!   equation in a fixed list of Gaussian functions for each angular
!   momentum, and diagonalizes it. Each solution is a set of coefficients
!   on the Gaussians, which is exactly the form in which the engine holds
!   a basis function. The lowest solutions are the core orbitals; the next
!   ones are the valence orbitals of the minimal, full and extended basis.
!
!   This is what the older program contract does for the Schroedinger
!   equation. basisContract does the same and also solves the Dirac
!   equation, so that the basis can carry the effects of relativity, which
!   heavy elements cannot be described without.
!
! THE FOUR EQUATIONS, chosen by the input value EQUATION:
!   schroedinger   non-relativistic; one shape for each orbital (n, l).
!   scalar         relativistic, with the dependence on the direction of
!                  the spin averaged out; one shape for each (n, l).
!   dirac          the Dirac equation; separate shapes for the two values
!                  of the total angular momentum j of each (n, l), each
!                  with a large and a small component.
!   dirac_high_j   the Dirac equation for j = l + 1/2 only, written as one
!                  shape for each (n, l).
!
! INPUT (in the directory the program is started in):
!   basisContract.dat   the element, the equation, the orbital counts and
!                       the Gaussian list.
!   gauss.fit           the fitted potential of the atom.
!
! OUTPUT:
!   basisContract.out   a log: the input as read, and the energies.
!   basisContract.toml  the record of every solution.
!   waveFn.dat          the basis, in the engine's form. NOT written for
!                       "dirac" (the engine cannot read a function of two
!                       components) and NOT written when LIGHT_SPEED_FACTOR
!                       is not 1 (such a run is a test, and its result must
!                       not be mistaken for a basis).
!
! The program takes no command-line argument and refuses to write over an
!   output file that already exists.
!
! The design is DESIGN 25 and the specification PSEUDOCODE 51 of the
!   project's document chain; the sources of the method are listed in
!   DESIGN 25.13.
program basisContract

   ! Import the necessary modules.
   use O_Kinds
   use O_ContractData
   use O_ContractInput, only: readContractInput
   use O_ContractSolve, only: solveAllBlocks
   use O_ContractOutput, only: writeWaveFnFile, writeRecordFile

   implicit none

   ! Read and check basisContract.dat and gauss.fit.
   call readContractInput

   ! Build and solve every block of the chosen equation, and finish each
   !   kept solution (sign, mean radius, coefficients for the files).
   call solveAllBlocks

   ! Write the record of the solve.
   call writeRecordFile

   ! Write the basis file, when the result is a basis the engine can read.
   if ((trim(equation) /= equationDirac) .and. &
         & (lightSpeedFactor == 1.0_double)) then
      call writeWaveFnFile
      write (logUnit,fmt="(a)") "Wrote " // waveFnFileName
   else
      write (logUnit,fmt="(a)") "No basis file was written (see the " // &
            & "head of the program source for the two cases)."
   endif

   write (logUnit,fmt="(a)") "basisContract finished."
   close (logUnit)

end program basisContract
