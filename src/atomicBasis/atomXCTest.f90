!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the exchange-correlation functionals of atomRSCF, the module
!   O_AtomXC (PSEUDOCODE 54.14; DESIGN 28.14 check 6).
!
! Inside atomRSCF a functional is evaluated at every point of the radial
!   grid, in every iteration, from a density that exists only there. The
!   arithmetic of a functional needs nothing but the density at one point
!   (see the head of atomXC.f90). This program supplies densities from
!   standard input, so that the functionals can be checked with no atom
!   and no self-consistent cycle.
!
! This program judges nothing. It prints what the module returned, and the
!   companion test (test_atom_rscf.py in src/tests) decides whether that
!   is right.
!
! INPUT, read list-directed from standard input, in one of two forms. The
!   first word says which.
!
! Form 1, one of the three functionals coded in O_AtomXC, called directly.
!   The first word is its name: "wigner", "hedin-lundqvist" or
!   "vosko-wilk-nusair".
!
!!   functionalName
!!   numPoints
!!   totalRho  spinDiffRho          numPoints lines
!
!   OUTPUT: one line for each point,
!
!!   exchCorrEnergy  potUp  potDown
!
!   This is exactly the first form of ../imago/auxiliary/
!   xcFunctionalTest.f90, the test program of the functional module that
!   the engine shares. It is the same on purpose: on the day one of these
!   functionals is moved into that module, its tests go with it
!   unchanged. One difference: the three functionals here are coded for
!   equal spin populations only, so a spin difference that is not zero
!   stops the program with a message.
!
! Form 2, the one subroutine the rest of atomRSCF calls, evaluateXC, which
!   chooses the functional by name and adds the relativistic correction
!   to exchange when asked. The first word is "evaluate".
!
!!   evaluate
!!   functionalName                 any of the four names of O_AtomXC
!!   useExchangeRel                 0 or 1
!!   lightSpeed                     in atomic units
!!   numPoints
!!   totalRho                       numPoints lines
!
!   OUTPUT: one line for each point,
!
!!   exchCorrEnergy  exchCorrPot
!
! Every number is written with seventeen significant figures, which is
!   enough to recover a double precision number exactly. All quantities
!   are in Hartree atomic units.
!
! Any other first word, or a name in form 2 that is not a functional,
!   stops the program with a message that names the word and a status
!   that is not zero.
!
!****************************************************************************
program atomXCTest

   ! Import necessary modules.
   use O_Kinds
   use O_AtomXC

   ! Make sure that no funny variables are defined.
   implicit none

   ! The first word of the input, and in form 2 the functional's name.
   character (len=64) :: firstWord
   character (len=64) :: functionalName

   ! What is read for each point, and for the run.
   integer :: numPoints
   integer :: exchangeRelFlag        ! 0 or 1 (form 2 only).
   real (kind=double) :: totalRho    ! Density of all electrons.
   real (kind=double) :: spinDiffRho ! Spin up less spin down.
   real (kind=double) :: lightSpeed  ! In atomic units (form 2 only).

   ! What comes back.
   real (kind=double) :: exchCorrEnergy ! Energy for each electron.
   real (kind=double) :: potUp          ! Potential of a spin-up electron.
   real (kind=double) :: potDown        ! Potential of a spin-down electron.
   real (kind=double) :: exchCorrPot    ! Potential from evaluateXC.

   ! Loop index.
   integer :: point

   read (5,*) firstWord

   if (trim(firstWord) == "evaluate") then

      ! Form 2: the subroutine the program calls.
      read (5,*) functionalName
      if (.not. isKnownFunctional(functionalName)) then
         write (0,fmt="(3a)") "atomXCTest: '", trim(functionalName), &
               & "' is not a functional of O_AtomXC."
         stop 1
      endif
      read (5,*) exchangeRelFlag
      read (5,*) lightSpeed
      read (5,*) numPoints
      do point = 1, numPoints
         read (5,*) totalRho
         call evaluateXC (functionalName, exchangeRelFlag == 1, &
               & lightSpeed, totalRho, exchCorrEnergy, exchCorrPot)
         write (6,fmt="(2es26.16e3)") exchCorrEnergy, exchCorrPot
      enddo

   elseif ((trim(firstWord) == nameWigner) .or. &
         & (trim(firstWord) == nameHedinLundqvist) .or. &
         & (trim(firstWord) == nameVoskoWilkNusair)) then

      ! Form 1: one functional of this module, called directly.
      read (5,*) numPoints
      do point = 1, numPoints
         read (5,*) totalRho, spinDiffRho
         if (spinDiffRho /= 0.0_double) then
            write (0,fmt="(3a)") "atomXCTest: '", trim(firstWord), &
                  & "' is coded for a spin difference of zero only."
            stop 1
         endif
         if (trim(firstWord) == nameWigner) then
            call wigner (totalRho, spinDiffRho, exchCorrEnergy, potUp, &
                  & potDown)
         elseif (trim(firstWord) == nameHedinLundqvist) then
            call hedinLundqvist (totalRho, spinDiffRho, exchCorrEnergy, &
                  & potUp, potDown)
         else
            call voskoWilkNusair (totalRho, spinDiffRho, exchCorrEnergy, &
                  & potUp, potDown)
         endif
         write (6,fmt="(3es26.16e3)") exchCorrEnergy, potUp, potDown
      enddo

   else

      write (0,fmt="(3a)") "atomXCTest: '", trim(firstWord), &
            & "' is neither a functional coded in O_AtomXC nor the " &
            & // "word evaluate."
      stop 1

   endif

end program atomXCTest
