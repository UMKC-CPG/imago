!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! THE DARWIN CORRECTION TO THE POTENTIAL OF THE CELL.
!
! A scalar relativistic calculation adds two corrections to the ordinary
!   Hamiltonian. One, the mass-velocity term, corrects the kinetic energy
!   and is made with the integrals. The other, the Darwin term, is a
!   correction to the potential, and it has to be made again in every
!   iteration of the self-consistent (SCF) cycle because the potential
!   changes in every iteration. This module holds the step of makeSCFPot
!   (potentialUpdate.F90) that makes it:
!
!!    makeDarwinPot   Step 7. The Darwin correction of every potential
!!                    type, as coefficients of the potential's Gaussians.
!
! It is called from the list of calls of makeSCFPot once in every
!   iteration, after the exchange-correlation potential has been fitted
!   (step 6) and before the energies are added up (step 8). It does nothing
!   unless the calculation is scalar relativistic (rel == 1).
!
! HOW THIS MODULE STANDS TO O_Darwin (darwin.f90). That module holds the
!   mathematics: given the Gaussians of ONE potential type, it returns each
!   part of the correction for that type, and it explains where each
!   formula comes from. It knows nothing about the rest of the program, so
!   that it can be tested by itself (darwinTest). This module is the other
!   half: it knows the potential types of the calculation, hands each
!   type's stretch of the potential terms to O_Darwin, collects what comes
!   back, and reports on it in the main output.
!
! WHERE THE NUMBERS COME FROM. What this iteration computed is handed in
!   as arguments, in the types of the module O_SCFData: the charges and the
!   fitted potentials. The correction is handed back in one more argument
!   of the type scfDarwinPot. What does not change during the cycle (the
!   potential types, the exponents of the Gaussians) the routine takes from
!   the module that owns it with a "use" statement at its head.
module O_SCFDarwinPot

   ! Import the precision of a real number.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Only the step is for the use of other modules.
   private
   public :: makeDarwinPot

contains


! STEP 7. Compute the Darwin correction to the potential. This is one of the
!   two corrections of a scalar relativistic calculation (the other, the
!   mass-velocity correction, is a correction to the kinetic energy and is
!   made elsewhere). The whole body is skipped unless rel == 1.
!
! The comment at the start of the body gives the formula and explains the
!   four parts of the correction. Each part is a list of coefficients of the
!   potential's Gaussians, so that the correction can simply be added to the
!   potential (which formOutputPot does).
!
!! Arguments (in):
!!    charges             Its members valence and core: the valence and
!!                        the core charge.
!!    elecStat            Its members fittedRealSpace and fittedResidual.
!!                        Only for the "trace" output, which prints the
!!                        potential that is being corrected.
!!    exchCorr            Its member potential: the fitted exchange-
!!                        correlation potential of each spin direction.
!! Arguments (in and out):
!!    darwin              Every member is allocated here and set (when
!!                        rel == 1; otherwise nothing is done to it):
!!       nuclear          The part from the nuclei.
!!       core             The part from the core electrons.
!!       valence          The part from the valence electrons.
!!       exchCorr         The part from exchange-correlation, each spin.
!!       total            The sum of the four, each spin.
!!       projectionMismatch   A built-in check on the exchange-
!!                        correlation part, for each type and spin.
!!                        The five potentials are released by formOutputPot
!!                        and the mismatch by releaseUpdateArrays, both in
!!                        makeSCFPot.
!! Reads from other modules:
!!    potAlphas, potTypes Exponents of the Gaussians; the nuclear charge and
!!                        the range of potential terms of each type.
!!    rel, spin, potDim, numPotTypes, currIteration
subroutine makeDarwinPot (charges, elecStat, exchCorr, darwin)

   ! Import necessary modules.
   use O_Potential, only: rel, spin, potDim, potAlphas, currIteration
   use O_PotTypes, only: numPotTypes, potTypes
   use O_Darwin, only: darwinNuclearPart, darwinCoulombPart, &
         & darwinExchCorrPart, evaluateGaussianSum
   use O_Verboseness, only: isVerbose, VERB_TRACE
   use O_SCFData, only: scfCharges, scfElecStatPot, scfExchCorrPot, &
         & scfDarwinPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (in) :: charges
   type (scfElecStatPot), intent (in) :: elecStat
   type (scfExchCorrPot), intent (in) :: exchCorr
   type (scfDarwinPot), intent (inout) :: darwin

   ! Define the loop index variables of this routine.
   integer :: i, j
   integer :: radiusIndex ! Loop index over traceRadii.

   ! Define the other local variables of this routine.
   integer :: info ! Status that the linear solver inside O_Darwin returns.
   real (kind=double) :: largestMismatch ! The largest value found in
         ! darwin%projectionMismatch.
   integer :: mismatchType ! The potential type it was found in.
   integer :: mismatchSpin ! The spin direction it was found in.
   integer :: firstTerm ! First potential term of the current type.
   integer :: lastTerm  ! Last potential term of the current type.
   integer :: numTypeTerms ! Number of potential terms of the current type.
   real (kind=double), dimension (7) :: traceValues ! One row of the table
         ! that the "trace" output prints for each potential type.
   real (kind=double), dimension (11), parameter :: traceRadii = (/ &
         & 0.0_double, 1.0e-4_double, 1.0e-3_double, 3.0e-3_double, &
         & 1.0e-2_double, 3.0e-2_double, 0.1_double, 0.3_double, &
         & 1.0_double, 2.0_double, 4.0_double /) ! Distances from a site (in
         ! Bohr) at which the "trace" output evaluates the correction.

   ! At this point, the exchange correlation potential is known and if
   !   necessary, we can compute the Darwin correction associated with it.
   ! At the same time, we already know the fitted charge density and (of
   !   course) the Z number of each atom. Therefore, we have all the
   !   ingredients needed to compute the Darwin correction at this time.
   !
   ! The Darwin term of the scalar relativistic Hamiltonian is
   !
   !!   +(alpha^2/8) * Laplacian of (the potential energy of an electron)
   !
   !   and the potential energy has three sources: the nuclei, the
   !   electrostatic repulsion of all the electrons, and exchange-correlation.
   !   The O_Darwin module does the arithmetic for ONE potential type at a
   !   time and explains each part; here we only hand it each type's own
   !   stretch of the potential terms and collect what it returns.
   !
   ! Three things to notice (DESIGN 16.5 and 16.6):
   !   (1) The electrostatic part is built in two pieces, one from the core
   !       density (charges%core) and one from the valence density
   !       (charges%valence), only because the total energy below counts the
   !       two differently. The potential receives both in full.
   !   (2) Both of those densities are the densities of BOTH spin directions
   !       together, in a spin polarized calculation too. The electrostatic
   !       potential that an electron feels does not depend on its own spin,
   !       so each spin direction gets the whole nuclear part and the whole
   !       electrostatic part. Nothing is halved, and the spin difference
   !       (charges%spinDifference) is not used.
   !   (3) Only the exchange-correlation part differs between the two spin
   !       directions, and each is computed from its own potential:
   !       exchCorr%potential(:,1) for spin up and exchCorr%potential(:,2)
   !       for spin down.
   if (rel == 1) then

      ! Allocate space for the four parts of the correction, for their sum,
      !   and for the check on the exchange-correlation part.
      allocate (darwin%nuclear  (potDim))
      allocate (darwin%core     (potDim))
      allocate (darwin%valence  (potDim))
      allocate (darwin%exchCorr (potDim,spin))
      allocate (darwin%total    (potDim,spin))
      allocate (darwin%projectionMismatch (numPotTypes,spin))
      darwin%nuclear(:)    = 0.0_double
      darwin%core(:)       = 0.0_double
      darwin%valence(:)    = 0.0_double
      darwin%exchCorr(:,:) = 0.0_double
      darwin%total(:,:)    = 0.0_double
      darwin%projectionMismatch(:,:) = 0.0_double

      do i = 1, numPotTypes

         ! Locate the stretch of potential terms that belongs to this type.
         firstTerm    = potTypes(i)%cumulAlphaSum + 1
         lastTerm     = potTypes(i)%cumulAlphaSum + potTypes(i)%numAlphas
         numTypeTerms = potTypes(i)%numAlphas

         ! The nuclear part. The charge passed is that of ONE nucleus of this
         !   type, because the coefficients describe one site.
         call darwinNuclearPart (numTypeTerms, &
               & potAlphas(firstTerm:lastTerm), potTypes(i)%nucCharge, &
               & darwin%nuclear(firstTerm:lastTerm))

         ! The electrostatic part from the core electrons.
         call darwinCoulombPart (numTypeTerms, &
               & charges%core(firstTerm:lastTerm), &
               & darwin%core(firstTerm:lastTerm))

         ! The electrostatic part from the valence electrons.
         call darwinCoulombPart (numTypeTerms, &
               & charges%valence(firstTerm:lastTerm), &
               & darwin%valence(firstTerm:lastTerm))

         ! The exchange-correlation part of each spin direction.
         do j = 1, spin
            call darwinExchCorrPart (numTypeTerms, &
                  & potAlphas(firstTerm:lastTerm), &
                  & exchCorr%potential(firstTerm:lastTerm,j), &
                  & darwin%exchCorr(firstTerm:lastTerm,j), &
                  & darwin%projectionMismatch(i,j), info)

            if (info /= 0) then
               write (20,*) 'Darwin exchange-correlation dposvx failed.'
               write (20,*) 'Potential type = ', i, ' Spin = ', j
               write (20,*) 'Iteration = ', currIteration, ' INFO = ', info
               stop
            endif
         enddo
      enddo

      ! Add the four parts to make the complete correction for each spin.
      do j = 1, spin
         darwin%total(:,j) = darwin%nuclear(:) + darwin%core(:) &
               & + darwin%valence(:) + darwin%exchCorr(:,j)
      enddo

      ! Report the built-in check on the exchange-correlation part: the
      !   largest value over every potential type and spin direction, and
      !   where it occurred. This number is reported and not acted on. If a
      !   relativistic result is ever in doubt it is the first thing to look
      !   at (the head of darwinExchCorrPart in O_Darwin says how to read it).
      largestMismatch = -1.0_double
      mismatchType = 0
      mismatchSpin = 0
      do i = 1, numPotTypes
         do j = 1, spin
            if (darwin%projectionMismatch(i,j) > largestMismatch) then
               largestMismatch = darwin%projectionMismatch(i,j)
               mismatchType = i
               mismatchSpin = j
            endif
         enddo
      enddo
      write (20,fmt="(a38,e12.4,a7,i5,a7,i2,a1)") &
            & 'Darwin exch-corr projection mismatch: ', largestMismatch, &
            & '  (type', mismatchType, ', spin ', mismatchSpin, ')'

      ! On request ("trace"), tabulate for every potential type each part of
      !   the correction, their sum, and the potential that is being
      !   corrected, at a short list of distances from a site of that type.
      !   This is the view to use when an element is run for the first time:
      !   the correction should look like a small addition to the potential
      !   everywhere except right at the nucleus.
      if (isVerbose(VERB_TRACE)) then
         do i = 1, numPotTypes
            firstTerm    = potTypes(i)%cumulAlphaSum + 1
            lastTerm     = potTypes(i)%cumulAlphaSum + potTypes(i)%numAlphas
            numTypeTerms = potTypes(i)%numAlphas
            do j = 1, spin
               write (20,fmt="(a37,i5,a11,a3,a8,i2)") &
                     & 'Darwin correction for potential type ', i, &
                     & '  element: ', potTypes(i)%elementName, &
                     & '  spin: ', j
               write (20,fmt="(a12,6a15)") 'Radius(Bohr)', 'Nuclear', &
                     & 'CoreCoulomb', 'ValeCoulomb', 'ExchCorr', 'Sum', &
                     & 'Potential'
               do radiusIndex = 1, size(traceRadii)
                  traceValues(1) = traceRadii(radiusIndex)
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & darwin%nuclear(firstTerm:lastTerm), &
                        & traceRadii(radiusIndex), traceValues(2))
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & darwin%core(firstTerm:lastTerm), &
                        & traceRadii(radiusIndex), traceValues(3))
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & darwin%valence(firstTerm:lastTerm), &
                        & traceRadii(radiusIndex), traceValues(4))
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & darwin%exchCorr(firstTerm:lastTerm,j), &
                        & traceRadii(radiusIndex), traceValues(5))
                  traceValues(6) = sum(traceValues(2:5))
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & elecStat%fittedRealSpace(firstTerm:lastTerm) &
                        & + elecStat%fittedResidual(firstTerm:lastTerm) &
                        & + exchCorr%potential(firstTerm:lastTerm,j), &
                        & traceRadii(radiusIndex), traceValues(7))
                  write (20,fmt="(e12.4,6e15.6)") traceValues(:)
               enddo
            enddo
         enddo
      endif
   endif

end subroutine makeDarwinPot

end module O_SCFDarwinPot
