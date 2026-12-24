!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! atomRSCF: solve one atom, alone and spherical, self-consistently on a
!   radial grid (DESIGN 28; PSEUDOCODE 54).
!
! WHAT IT IS FOR. The basis functions that Imago uses in a solid are made
!   from atoms. Making them takes three programs in a row:
!
!!   atomRSCF        solves the atom on a radial grid and writes its
!!                   potential as a table of numbers
!!   gaussFit        fits that potential with a sum of Gaussians
!!   basisContract   solves the atom again in that fitted potential, in
!!                   a list of Gaussian functions; its solutions are the
!!                   basis functions
!
!   This program is the first. The R in its name is for "relativistic":
!   it solves the Schroedinger equation, the scalar-relativistic equation
!   or the Dirac equation, as its input asks, and names its
!   exchange-correlation functional as the engine does, so that the atom,
!   the basis functions and the solid can all be held to the same
!   physics. The record it writes, atomRSCF.toml, states that physics for
!   the programs that follow, together with measures of how far each
!   orbital reaches.
!
! THE CALCULATION. The electrons of an atom move in the potential of the
!   nucleus and of one another. The potential of the electrons depends on
!   where they are, and where they are depends on the potential. The way
!   out is to go round in a cycle until nothing changes:
!
!!   1. start from a guessed density, and the potential it makes
!!   2. solve every occupied orbital in the present potential
!!   3. add up the density of those orbitals
!!   4. compute the potential that this density makes
!!   5. if it equals the potential of step 2 (to CONVG_TOLERANCE):
!!      finished
!!   6. otherwise move the potential of step 2 part of the way toward
!!      that of step 4, and go to step 2
!
!   Step 6 is "mixing". Taking the new potential whole makes the cycle
!   overshoot and swing ever more wildly; taking a fraction of the change
!   (the mixing factor) damps the swing. If a cycle is worse than the one
!   before, the factor is reduced, down to a floor.
!
!   When the cycle has converged a final pass solves every orbital of the
!   input, including those that hold no electrons, in the converged
!   potential; the energy and the measures are computed; and the files
!   are written.
!
! WHERE EACH PART IS:
!
!!   atomData.f90        every quantity that is shared
!!   atomInput.f90       the input file and its checks
!!   atomGrid.f90        the radial grid and integrals over it
!!   atomRadialEq.f90    the three equations
!!   atomOrbital.f90     solving one orbital
!!   atomXC.f90          the exchange-correlation functionals
!!   atomPotential.f90   density, potential, total energy
!!   atomMeasures.f90    how far the orbitals and the density reach
!!   atomOutput.f90      the files written
!
! The program takes no argument. It reads atomRSCF.dat in the directory it
!   is started in and writes its files there. It ends with a return code
!   that is not zero if anything went wrong, including a cycle that did
!   not converge.
!
!****************************************************************************
program atomRSCF

   ! Import necessary modules.
   use O_Kinds
   use O_AtomRSCFData
   use O_AtomInput,     only: readAtomInput
   use O_AtomGrid,      only: makeGrid
   use O_AtomRadialEq,  only: chooseEquation
   use O_AtomOrbital,   only: solveOrbital
   use O_AtomPotential
   use O_AtomMeasures,  only: measureEverything
   use O_AtomOutput

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: orbitalIndex
   integer, parameter :: onlySpin = 1 ! The one spin direction solved.

   ! ------------------------------------------------------------------
   ! Read the input, make the grid, and set up what never changes.
   ! ------------------------------------------------------------------
   call readAtomInput
   call chooseEquation
   call makeGrid
   call allocateGridArrays
   call fixedPotentials
   call writeTestNote

   ! Step 1: the starting density and its potential.
   call startingDensity
   call electronPotential (radialDensity, elecPotIn)
   mixingFactor  = mixingStart
   lastPotChange = huge(1.0_double)
   potChange     = huge(1.0_double)
   converged     = .false.

   ! ------------------------------------------------------------------
   ! The self-consistency cycle.
   ! ------------------------------------------------------------------
   call writeIterationHeader
   do iteration = 1, maxIteration

      ! Step 2: the occupied orbitals in the present potential.
      do orbitalIndex = 1, numOrbitals
         if (orbitals(orbitalIndex)%electrons <= 0.0_double) cycle
         call solveOrbital (orbitals(orbitalIndex), onlySpin)
         if (.not. orbitals(orbitalIndex)%isBound) then
            call stopForUnboundOrbital (orbitals(orbitalIndex))
         endif
      enddo

      ! Steps 3 and 4: their density, and the potential it makes.
      call densityFromOrbitals
      call electronPotential (radialDensity, elecPotOut)

      ! Step 5. Point 1 is the nucleus and holds a copy of point 2.
      potChange = maxval(abs(elecPotOut(2:,1) - elecPotIn(2:,1)))
      call writeIterationLine
      write (6,fmt="(a)",advance="no") "."
      call flush (6)

      ! With no repulsion between the electrons there is nothing to
      !   make consistent: the first pass is the answer.
      if ((bareNucleusTest == 1) .or. (potChange < convgTolerance)) then
         converged = .true.
         exit
      endif

      ! Step 6: mixing.
      if (potChange > lastPotChange) then
         mixingFactor = max(mixingFloor, mixingReduction * mixingFactor)
      endif
      elecPotIn(:,:) = elecPotIn(:,:) &
            & + mixingFactor * (elecPotOut(:,:) - elecPotIn(:,:))
      lastPotChange = potChange

   enddo
   write (6,fmt="(a)") ""

   ! A loop that runs out leaves its counter one past the last cycle.
   if (.not. converged) iteration = maxIteration

   ! ------------------------------------------------------------------
   ! The final pass: every orbital, in the potential that the converged
   !   density makes. An orbital that holds no electrons and is not
   !   bound is recorded as such; one that holds electrons must be bound.
   ! ------------------------------------------------------------------
   if (converged) then
      elecPotIn(:,:) = elecPotOut(:,:)
      do orbitalIndex = 1, numOrbitals
         call solveOrbital (orbitals(orbitalIndex), onlySpin)
         if ((.not. orbitals(orbitalIndex)%isBound) .and. &
               & (orbitals(orbitalIndex)%electrons > 0.0_double)) then
            call stopForUnboundOrbital (orbitals(orbitalIndex))
         endif
      enddo
      call densityFromOrbitals
      call electronPotential (radialDensity, elecPotOut)
      call totalEnergy
      call measureEverything
   endif

   ! ------------------------------------------------------------------
   ! The files. A run that did not converge writes its log and its
   !   record, which say so, and nothing that could be taken for a
   !   result.
   ! ------------------------------------------------------------------
   call writeLogTables (converged)
   call writeRecordFile (converged)
   if (converged) then
      call writeDensityFile
      call writeOrbitalsFile
      if (writePotential) call writePotentialFile
   endif

   if (.not. converged) then
      call abortRun ("the self-consistency cycle did not converge in " // &
            & "MAX_ITERATION cycles; no potential was written")
   endif

   close (logUnit)

contains

   ! An orbital that holds electrons has turned out not to be bound: the
   !   potential, as it stands, has no such orbital below zero energy.
   !   The program does not carry on with an invented energy. It writes
   !   what it has, so that the state of the atom can be seen, and stops.
   subroutine stopForUnboundOrbital (orb)

      implicit none

      type (orbital), intent (in) :: orb

      write (6,fmt="(a)") ""
      call writeLogTables (.false.)
      call writeRecordFile (.false.)
      call abortRun ("orbital " // trim(orbitalLabel(orb)) // " holds " // &
            & "electrons and is not bound: the atom as stated does not " // &
            & "hold that electron. A charged shell (SHELL_CHARGE and " // &
            & "SHELL_RADIUS) is the means provided for binding it")

   end subroutine stopForUnboundOrbital

end program atomRSCF
