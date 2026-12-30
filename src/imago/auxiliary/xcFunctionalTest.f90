!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the module of exchange-correlation functionals, O_XCFunctionals
!   (PSEUDOCODE 53.5, 55.5, 64.5, 65.5, 66.5 and 67.6; DESIGN 29.9 checks
!   1 to 4 and 9; DESIGN 30.9 check 1; DESIGN 38.10 checks 1, 3 and 4;
!   DESIGN 39.10 check 2; DESIGN 40.10 checks 1 and 2; DESIGN 41.10
!   checks 1 to 3).
!
! Inside the engine a functional is evaluated in the middle of the
!   self-consistent cycle, at the points of a mesh, from densities that
!   exist only there. The arithmetic of a functional, however, needs
!   nothing but the density at one point (see the head of
!   ../../xcFunctionals.f90 for what a functional is and for the contract
!   each one keeps). This program supplies densities from standard input,
!   so that a functional can be checked against known answers with no
!   crystal, no files and no self-consistent cycle.
!
! This program judges nothing. It prints what the module returned, and the
!   companion test (test_xc_functionals.py in src/tests) decides whether
!   that is right.
!
! A FUNCTIONAL IS REACHED AS THE ENGINE REACHES IT: the name is turned
!   into the module's number for it with functionalIndex, all the points
!   are read, and evaluateFunctional is called once for all of them. So a
!   test of a functional made with this program also tests the routine
!   that chooses among the functionals, and a functional added to the
!   module needs no line here. Whether a functional's input lines carry
!   two numbers or five is asked of the module (functionalUsesGradient).
!
! INPUT, read list-directed from standard input, in one of three forms.
!   The first word says which.
!
! Form 1, a functional. The first word is the functional's name as
!   xc_code.dat writes it: "ceperley-alder", "wigner", "hedin-lundqvist"
!   or "von-barth-hedin". The first and the last use the spin difference
!   they are given. The middle two are defined for equal spin populations
!   only; they are given whatever spin difference the input holds all the
!   same, so that a test can see that they take no notice of it.
!
!!   functionalName
!!   numPoints
!!   totalRho  spinDiffRho          numPoints lines
!
!   OUTPUT: one line for each point,
!
!!   exchCorrEnergy  potUp  potDown
!
! Form 2, the relativistic correction to exchange. The first word is
!   "exchange-correction".
!
!!   exchange-correction
!!   lightSpeed
!!   numPoints
!!   totalRho                       numPoints lines
!
!   OUTPUT: one line for each point,
!
!!   addedEnergy  addedPot  exchEnergy  exchPot
!
!   The last two are the uncorrected exchange of the unpolarized gas at
!   the point, printed so that a test can form the two factors of the
!   correction by division without coding the exchange itself:
!
!!   energy factor    = 1 + addedEnergy / exchEnergy
!!   potential factor = 1 + addedPot / exchPot
!
! Form 3, the functional of the gradient (Perdew, Burke and Ernzerhof) or
!   one of its two parts. The first word is "pbe", "pbe-exchange" or
!   "pbe-correlation". Besides the two densities each point carries the
!   three numbers made from the gradients of the density and of the spin
!   difference (see the contract at the head of ../../xcFunctionals.f90):
!   the gradient of the density dotted with itself, that gradient dotted
!   with the gradient of the spin difference, and the gradient of the
!   spin difference dotted with itself.
!
!!   word
!!   numPoints
!!   totalRho  spinDiffRho  gradSqTotal  gradTotalDotSpin  gradSqSpin
!!                                  numPoints lines
!
!   OUTPUT: one line for each point. For "pbe", the energy for each
!   electron, the derivative of the energy in a unit volume with respect
!   to the density of each spin direction, and its derivative with
!   respect to each of the three numbers, in their order:
!
!!   exchCorrEnergy  potUp  potDown  energyByGradSqTotal
!!        energyByGradTotalDotSpin  energyByGradSqSpin      (one line)
!
!   and for either part, the energy and the two derivatives of that part
!   alone (the spin difference and the last two numbers on the line are
!   read and not used; a part has no spin argument):
!
!!   energy  potential  byGradSq
!
!   NO FINISHED POTENTIAL IS PRINTED, because the module returns none for
!   a functional of the gradient. A test that wants one builds it from
!   these, as a caller does.
!
!   "pbe" given a spin difference that is not zero at any point stops the
!   program from inside the module, with a message and a status that is
!   not zero, before a line is printed.
!
! Every number is written with seventeen significant figures, which is
!   enough to recover a double precision number exactly. All quantities
!   are in Hartree atomic units.
!
! Any other first word stops the program with a message that names the
!   word and a status that is not zero.
!
!****************************************************************************
program xcFunctionalTest

   ! Import necessary modules.
   use O_Kinds
   use O_XCFunctionals

   ! Make sure that no funny variables are defined.
   implicit none

   ! The first word of the input: a functional's name, or the word that
   !   selects the correction to exchange.
   character (len=64) :: firstWord

   ! What is read for each point, and for the run.
   integer :: numPoints
   real (kind=double) :: totalRho    ! Density of all electrons.
   real (kind=double) :: spinDiffRho ! Spin up less spin down.
   real (kind=double) :: lightSpeed  ! In atomic units (form 2 only).
   ! Form 3 only: the three numbers of the gradient (see above).
   real (kind=double) :: gradSqTotal      ! (grad rho) dot (grad rho).
   real (kind=double) :: gradTotalDotSpin ! (grad rho) dot (grad of the
         ! spin difference).
   real (kind=double) :: gradSqSpin       ! (grad of the spin difference)
         ! dot itself.

   ! What the correction to exchange returns, and the plain exchange.
   real (kind=double) :: addedEnergy
   real (kind=double) :: addedPot
   real (kind=double) :: exchEnergy
   real (kind=double) :: exchPot

   ! What one part of the functional of the gradient returns.
   real (kind=double) :: partEnergy
   real (kind=double) :: partPot
   real (kind=double) :: partByGradSq

   ! For a functional (forms 1 and 3 with "pbe"): the module's number for
   !   it, and what is read and returned for all the points at once,
   !   because the module's one routine takes the points of a mesh
   !   together. Read: the two densities and, for a functional of the
   !   gradient, its three numbers. Returned: the energy for each
   !   electron, the potential of an electron of each spin direction, and,
   !   for a functional of the gradient, the derivative of the energy in a
   !   unit volume with respect to each of the three numbers.
   integer :: functional
   real (kind=double), allocatable, dimension (:) :: meshTotalRho
   real (kind=double), allocatable, dimension (:) :: meshSpinDiffRho
   real (kind=double), allocatable, dimension (:) :: meshGradSqTotal
   real (kind=double), allocatable, dimension (:) :: meshGradTotalDotSpin
   real (kind=double), allocatable, dimension (:) :: meshGradSqSpin
   real (kind=double), allocatable, dimension (:) :: meshEnergy
   real (kind=double), allocatable, dimension (:) :: meshPotUp
   real (kind=double), allocatable, dimension (:) :: meshPotDown
   real (kind=double), allocatable, dimension (:) :: meshByGradSqTotal
   real (kind=double), allocatable, dimension (:) :: meshByGradTotalDotSpin
   real (kind=double), allocatable, dimension (:) :: meshByGradSqSpin

   ! Loop index.
   integer :: point

   read (5,*) firstWord

   ! Is the word the name of a functional of the module?
   functional = functionalIndex (firstWord)

   if (functional /= functionalUnknown) then

      read (5,*) numPoints
      allocate (meshTotalRho(numPoints))
      allocate (meshSpinDiffRho(numPoints))
      allocate (meshEnergy(numPoints))
      allocate (meshPotUp(numPoints))
      allocate (meshPotDown(numPoints))

      if (functionalUsesGradient (functional)) then

         ! Form 3 with the whole functional: five numbers a point in, six
         !   out.
         allocate (meshGradSqTotal(numPoints))
         allocate (meshGradTotalDotSpin(numPoints))
         allocate (meshGradSqSpin(numPoints))
         allocate (meshByGradSqTotal(numPoints))
         allocate (meshByGradTotalDotSpin(numPoints))
         allocate (meshByGradSqSpin(numPoints))
         do point = 1, numPoints
            read (5,*) meshTotalRho(point), meshSpinDiffRho(point), &
                  & meshGradSqTotal(point), meshGradTotalDotSpin(point), &
                  & meshGradSqSpin(point)
         enddo
         call evaluateFunctional (functional, numPoints, meshTotalRho, &
               & meshSpinDiffRho, meshEnergy, potUp=meshPotUp, &
               & potDown=meshPotDown, gradSqTotal=meshGradSqTotal, &
               & gradTotalDotSpin=meshGradTotalDotSpin, &
               & gradSqSpin=meshGradSqSpin, &
               & energyByGradSqTotal=meshByGradSqTotal, &
               & energyByGradTotalDotSpin=meshByGradTotalDotSpin, &
               & energyByGradSqSpin=meshByGradSqSpin)
         do point = 1, numPoints
            write (6,fmt="(6es26.16e3)") meshEnergy(point), &
                  & meshPotUp(point), meshPotDown(point), &
                  & meshByGradSqTotal(point), &
                  & meshByGradTotalDotSpin(point), meshByGradSqSpin(point)
         enddo

      else

         ! Form 1: two numbers a point in, three out.
         do point = 1, numPoints
            read (5,*) meshTotalRho(point), meshSpinDiffRho(point)
         enddo
         call evaluateFunctional (functional, numPoints, meshTotalRho, &
               & meshSpinDiffRho, meshEnergy, potUp=meshPotUp, &
               & potDown=meshPotDown)
         do point = 1, numPoints
            write (6,fmt="(3es26.16e3)") meshEnergy(point), &
                  & meshPotUp(point), meshPotDown(point)
         enddo

      endif

   elseif (trim(firstWord) == "exchange-correction") then

      read (5,*) lightSpeed
      read (5,*) numPoints
      do point = 1, numPoints
         read (5,*) totalRho
         call exchangeRelCorrection (totalRho, lightSpeed, addedEnergy, &
               & addedPot)
         call exchangeUnpol (totalRho, exchEnergy, exchPot)
         write (6,fmt="(4es26.16e3)") addedEnergy, addedPot, exchEnergy, &
               & exchPot
      enddo

   elseif ((trim(firstWord) == "pbe-exchange") .or. &
         & (trim(firstWord) == "pbe-correlation")) then

      ! Form 3 with one part. A part is not a functional of the module's
      !   list, so it is called by itself, one point at a time.
      read (5,*) numPoints
      do point = 1, numPoints
         read (5,*) totalRho, spinDiffRho, gradSqTotal, gradTotalDotSpin, &
               & gradSqSpin
         select case (trim(firstWord))
         case ("pbe-exchange")
            call pbeExchange (totalRho, gradSqTotal, partEnergy, partPot, &
                  & partByGradSq)
            write (6,fmt="(3es26.16e3)") partEnergy, partPot, partByGradSq
         case default
            call pbeCorrelation (totalRho, gradSqTotal, partEnergy, &
                  & partPot, partByGradSq)
            write (6,fmt="(3es26.16e3)") partEnergy, partPot, partByGradSq
         end select
      enddo

   else

      write (0,fmt="(3a)") "xcFunctionalTest: '", trim(firstWord), &
            & "' is neither a functional of O_XCFunctionals nor the " &
            & // "word exchange-correction."
      stop 1

   endif

end program xcFunctionalTest
