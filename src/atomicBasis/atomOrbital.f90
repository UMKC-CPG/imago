!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Solve one orbital of the atom in a given potential (PSEUDOCODE 54.8;
!   DESIGN 28.6).
!
! THE PROBLEM. The radial equation (atomRadialEq.f90) can be integrated
!   from the nucleus outward at ANY energy E, but the result dies away at
!   large r, as the wave function of a bound electron must, only at
!   certain energies. Those energies, and the solutions there, are the
!   orbitals. An orbital is named by n and l, and the name fixes how many
!   times its radial function P crosses zero between the nucleus and
!   infinity: n - l - 1 times. That count is what tells one orbital of a
!   given l from another.
!
! THE METHOD, for one orbital. It is the classical one of atomic
!   structure programs (D. R. Hartree, "The Calculation of Atomic
!   Structures", Wiley 1957; it is also what atomSCF does), in four
!   parts:
!
!   1. ONE TRIAL ENERGY (the subroutine trial). Find the "turning point":
!      the outermost grid point at which an electron of this energy is
!      classically allowed, that is, where the potential plus the
!      centrifugal term l(l+1)/(2 r^2) is still below E. Inside it the
!      solution oscillates; outside it must decay.
!        - Integrate OUTWARD from the nucleus to the turning point, and
!          count the zero crossings of P. Too many: the energy is too
!          high. Too few: too low.
!        - If the count is right, integrate INWARD from far out, where
!          the solution is a decaying exponential, to the turning point.
!          Outward integration cannot be continued past the turning
!          point, because there the unwanted, growing solution swamps
!          the wanted one within a few points; coming inward, the wanted
!          solution is the growing one, and the integration is stable.
!        - Scale the inward piece so that P is continuous at the turning
!          point. The second function then has a jump there, and the size
!          of the jump gives a correction to the energy (energyStep in
!          atomRadialEq.f90).
!
!   2. THE SEARCH (the subroutine solveOrbital). The node count gives a
!      bracket: an energy known to be too low and one known to be too
!      high. The correction of part 1 converges very fast near the
!      answer and can go astray far from it; so it is used whenever it
!      lands inside the bracket, and the middle of the bracket is used
!      whenever it does not. Every trial narrows the bracket.
!
!   3. THE FIRST GRID POINTS (the subroutine startAtNucleus). The
!      integration along the grid needs the solution at four points
!      before it can take a step, and the nucleus itself, where the
!      potential is infinite, cannot be one of them. The solution is
!      therefore started at a radius a million times smaller than that
!      of grid point 2, where its known behaviour at a point nucleus is
!      as good as exact, and carried to points 2, 3, 4 and 5 by a method
!      that needs no earlier points: the classical fourth-order
!      Runge-Kutta method, in steps of the logarithm of r.
!
!   4. THE STEP ALONG THE GRID (stepOutward and stepInward). The
!      four-step Adams-Moulton formula, of fifth order (E. Hairer, S. P.
!      Norsett and G. Wanner, "Solving Ordinary Differential Equations
!      I", 2nd edition, Springer 1993). With y = (P, second function) and
!      f(i) = dy/di at point i (the right-hand side of the pair times
!      dr/di, because the grid is evenly spaced in the point number i and
!      not in r):
!
!!        y(k+1) = y(k) + [ 251 f(k+1) + 646 f(k) - 264 f(k-1)
!!                          + 106 f(k-2) - 19 f(k-3) ] / 720
!
!      The new value y(k+1) appears on both sides, inside f(k+1). Such a
!      formula is usually solved by guessing y(k+1) with a second formula
!      (a "predictor") and correcting. Here the equations are LINEAR in
!      P and the second function, so f(k+1) is a known 2 by 2 matrix
!      times y(k+1), and the formula is solved for y(k+1) exactly, as two
!      equations in two unknowns. No predictor is needed.
!
! Every number of the method named above (how far in the start is made,
!   where the tail is taken to have died, the tolerance) is a named
!   parameter of atomData.f90.
!
!****************************************************************************
module O_AtomOrbital

   ! Import the precision variables.
   use O_Kinds

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: solveOrbital

   ! What one trial energy can turn out to be.
   integer, parameter :: statusTooLow    = 1 ! Too few zero crossings.
   integer, parameter :: statusTooHigh   = 2 ! Too many.
   integer, parameter :: statusCandidate = 3 ! The right number.

   ! The coefficients of the Adams-Moulton formula, over 720.
   real (kind=double), parameter :: amNew   = 251.0_double / 720.0_double
   real (kind=double), parameter :: amBack0 = 646.0_double / 720.0_double
   real (kind=double), parameter :: amBack1 = -264.0_double / 720.0_double
   real (kind=double), parameter :: amBack2 = 106.0_double / 720.0_double
   real (kind=double), parameter :: amBack3 = -19.0_double / 720.0_double

   ! Work arrays on the grid, kept between calls. slope* hold f, the
   !   derivative of each function with respect to the point number. The
   !   inward piece of a trial has arrays of its own because, until it is
   !   scaled, it is a different solution from the outward piece.
   real (kind=double), allocatable, dimension (:) :: slopeLarge
   real (kind=double), allocatable, dimension (:) :: slopeSecond
   real (kind=double), allocatable, dimension (:) :: inLarge
   real (kind=double), allocatable, dimension (:) :: inSecond
   real (kind=double), allocatable, dimension (:) :: inSlopeLarge
   real (kind=double), allocatable, dimension (:) :: inSlopeSecond

contains


! Find the energy and the two radial functions of one orbital, in the
!   potential that the data module holds now. On return either
!   orb%isBound is true and the orbital holds its energy, its functions
!   (normalized, with P positive close to the nucleus) and its
!   probability; or orb%isBound is false, which means that the potential
!   holds no such orbital. What is done about that is the caller's
!   business.
subroutine solveOrbital (orb, spin)

   use O_RadialGrid, only: numRadialPoints
   use O_AtomRSCFData
   use O_AtomGrid, only: gridIntegral
   use O_AtomRadialEq, only: startsAsPower, usesKoellingHarmonPair

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (inout) :: orb
   integer, intent (in) :: spin

   ! Define local variables.
   integer :: status
   integer :: trialCount
   integer :: infPoint               ! Practical infinity of the last trial.
   logical :: isConverged
   real (kind=double) :: energy      ! The trial energy.
   real (kind=double) :: energyLow   ! Known to be too low.
   real (kind=double) :: energyHigh  ! Known to be too high.
   real (kind=double) :: step        ! Correction a trial proposes.
   real (kind=double) :: joinNorm    ! Integral of the weight under the
                                     !   energy step (atomRadialEq.f90).
   real (kind=double) :: largeNorm   ! Integral of the trial's probability.
   real (kind=double) :: energyFloor ! No search goes below this.
   integer :: turnPoint              ! Where the last trial was joined.
   real (kind=double), allocatable, dimension (:) :: largeSquared

   call prepareArrays (orb)

   ! ------------------------------------------------------------------
   ! Is there such an orbital at all? Try an energy just below zero. If
   !   even there the solution has too few zero crossings, or has the
   !   right number and still wants to move UP, the orbital lies above
   !   zero: it is not bound.
   ! ------------------------------------------------------------------
   energyHigh = energyCeiling
   call trial (orb, energyHigh, spin, status, step, joinNorm, largeNorm, &
         & turnPoint, infPoint)
   if ((status == statusTooLow) .or. &
         & ((status == statusCandidate) .and. (step > 0.0_double))) then
      orb%isBound = .false.
      return
   endif

   ! ------------------------------------------------------------------
   ! The lower end of the bracket. No orbital of principal quantum number
   !   n lies far below the energy it would have with the whole charge of
   !   the nucleus (and of the shell) unscreened, -Z^2 / (2 n^2); a
   !   relativistic one lies a little below it. Start there and double
   !   until a trial says "too low".
   ! ------------------------------------------------------------------
   if (startsAsPower()) then
      energyFloor = -lightSpeed**2
   else
      energyFloor = -1.0e8_double
   endif
   energyLow = -(atomicNumber + abs(shellCharge))**2 &
         & / (2.0_double * real(orb%n,double)**2)
   do
      call trial (orb, energyLow, spin, status, step, joinNorm, &
            & largeNorm, turnPoint, infPoint)
      if ((status == statusTooLow) .or. &
            & ((status == statusCandidate) .and. (step > 0.0_double))) exit
      energyLow = 2.0_double * energyLow
      if (energyLow < energyFloor) then
         call abortRun ("no lower limit was found for the energy of " // &
               & "orbital " // trim(orbitalLabel(orb)))
      endif
   enddo

   ! ------------------------------------------------------------------
   ! The search. It begins from the energy of the self-consistency cycle
   !   before, when there is one inside the bracket: late in the cycle
   !   that is nearly the answer.
   ! ------------------------------------------------------------------
   if (orb%hasEnergy .and. (orb%energy > energyLow) .and. &
         & (orb%energy < energyHigh)) then
      energy = orb%energy
   else
      energy = 0.5_double * (energyLow + energyHigh)
   endif

   isConverged = .false.
   do trialCount = 1, maxOrbitalTrials
      call trial (orb, energy, spin, status, step, joinNorm, largeNorm, &
            & turnPoint, infPoint)
      if (status == statusTooLow) then
         energyLow = energy
         energy = 0.5_double * (energyLow + energyHigh)
      elseif (status == statusTooHigh) then
         energyHigh = energy
         energy = 0.5_double * (energyLow + energyHigh)
      else
         if (abs(step) <= energyTolerance &
               & * max(1.0_double, abs(energy))) then
            isConverged = .true.
            exit
         endif
         ! The sign of the correction says on which side of the answer
         !   this energy lies, so it narrows the bracket too.
         if (step > 0.0_double) then
            energyLow = energy
         else
            energyHigh = energy
         endif
         energy = energy + step
         if ((energy <= energyLow) .or. (energy >= energyHigh)) then
            energy = 0.5_double * (energyLow + energyHigh)
         endif
      endif
   enddo
   if (.not. isConverged) then
      call abortRun ("the energy of orbital " // &
            & trim(orbitalLabel(orb)) // " did not converge")
   endif

   ! ------------------------------------------------------------------
   ! The functions of the last trial are the orbital. Normalize them, and
   !   fix the overall sign (which the equation leaves free) so that P is
   !   positive close to the nucleus.
   ! ------------------------------------------------------------------
   orb%largeFn(:)     = orb%largeFn(:) / sqrt(largeNorm)
   orb%secondFn(:)    = orb%secondFn(:) / sqrt(largeNorm)
   orb%probability(:) = orb%probability(:) / largeNorm
   if (orb%largeFn(2) < 0.0_double) then
      orb%largeFn(:)  = -orb%largeFn(:)
      orb%secondFn(:) = -orb%secondFn(:)
   endif

   ! ------------------------------------------------------------------
   ! The share of the electron that is in the small component. For the
   !   Koelling-Harmon pair the whole electron is the integral of the
   !   weight under the energy step, of which the integral of P^2 is the
   !   large component's part. For "dirac" the probability holds both
   !   components and is normalized, so the share is 1 less the integral
   !   of P^2. For "schroedinger" there is no small component, and the
   !   zero that buildOrbitalList set stays.
   ! ------------------------------------------------------------------
   if (usesKoellingHarmonPair()) then
      orb%smallWeight = 1.0_double - largeNorm / joinNorm
   elseif (startsAsPower()) then
      allocate (largeSquared(numRadialPoints))
      largeSquared(:) = orb%largeFn(:)**2
      orb%smallWeight = 1.0_double - gridIntegral(largeSquared)
      deallocate (largeSquared)
   endif

   orb%energy    = energy
   orb%hasEnergy = .true.
   orb%isBound   = .true.
   orb%practicalInfinity = infPoint
   orb%cutByGrid = (infPoint == numRadialPoints)

end subroutine solveOrbital


! Make sure the arrays of the orbital and the work arrays of this module
!   exist.
subroutine prepareArrays (orb)

   use O_RadialGrid, only: numRadialPoints
   use O_AtomRSCFData, only: orbital

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (inout) :: orb

   if (.not. allocated(orb%largeFn)) then
      allocate (orb%largeFn(numRadialPoints))
      allocate (orb%secondFn(numRadialPoints))
      allocate (orb%probability(numRadialPoints))
      orb%largeFn(:)     = 0.0_double
      orb%secondFn(:)    = 0.0_double
      orb%probability(:) = 0.0_double
   endif
   if (.not. allocated(slopeLarge)) then
      allocate (slopeLarge(numRadialPoints))
      allocate (slopeSecond(numRadialPoints))
      allocate (inLarge(numRadialPoints))
      allocate (inSecond(numRadialPoints))
      allocate (inSlopeLarge(numRadialPoints))
      allocate (inSlopeSecond(numRadialPoints))
   endif

end subroutine prepareArrays


! One trial energy: part 1 of the method at the head of the module.
!
!!   out:  status     too low, too high, or a candidate
!!         step       for a candidate, the correction to the energy
!!         joinNorm   for a candidate, the integral of the weight under
!!                    the energy step (joinWeightAt of atomRadialEq.f90)
!!         largeNorm  for a candidate, the integral of its probability;
!!                    the caller normalizes the orbital by it
!!         turnPoint  the grid point at which the two pieces were joined
!!         infPoint   for a candidate, its practical infinity
!
!   joinNorm and largeNorm are the same number for "schroedinger" and
!   "dirac", and differ for the Koelling-Harmon pair, whose probability
!   is P^2 alone.
!
!   For a candidate, the functions and the probability of the orbital are
!   left in orb, NOT normalized.
subroutine trial (orb, energy, spin, status, step, joinNorm, largeNorm, &
      & turnPoint, infPoint)

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData
   use O_AtomGrid, only: gridIntegral
   use O_AtomRadialEq

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (inout) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin
   integer, intent (out) :: status
   real (kind=double), intent (out) :: step
   real (kind=double), intent (out) :: joinNorm
   real (kind=double), intent (out) :: largeNorm
   integer, intent (out) :: turnPoint ! The outermost classically allowed
                                      !   point.
   integer, intent (out) :: infPoint

   ! Define local variables.
   integer :: i
   integer :: k
   integer :: wantedNodes ! Zero crossings this orbital must have.
   integer :: numNodes    ! Zero crossings the outward piece has.
   real (kind=double) :: centrifugal ! l (l + 1) / 2.
   real (kind=double) :: rate        ! Decay rate of the tail.
   real (kind=double) :: scale       ! Makes P continuous at the join.
   real (kind=double) :: secondOut   ! Second function at the join, from
   real (kind=double) :: secondIn    !   the outward and the inward piece.

   step = 0.0_double
   joinNorm  = 1.0_double
   largeNorm = 1.0_double
   infPoint = numRadialPoints
   wantedNodes = orb%n - orb%l - 1
   centrifugal = 0.5_double * real(orb%l * (orb%l + 1),double)

   ! ------------------------------------------------------------------
   ! The turning point. Room is kept beyond it for the inward piece. If
   !   the energy is so low that the electron is allowed (almost) nowhere,
   !   it is certainly too low.
   ! ------------------------------------------------------------------
   turnPoint = 0
   do i = numRadialPoints - minTailPoints, 2, -1
      if (totalPotential(i,spin) + centrifugal / radialPoints(i)**2 &
            & < energy) then
         turnPoint = i
         exit
      endif
   enddo
   if (turnPoint < minTurnPoint) then
      status = statusTooLow
      return
   endif

   ! ------------------------------------------------------------------
   ! Outward, and the count of zero crossings.
   ! ------------------------------------------------------------------
   call startAtNucleus (orb, energy, spin)
   do k = 5, turnPoint - 1
      call stepOutward (orb, energy, spin, k)
   enddo

   numNodes = 0
   do k = 2, turnPoint - 1
      if ((orb%largeFn(k) > 0.0_double) .neqv. &
            & (orb%largeFn(k+1) > 0.0_double)) numNodes = numNodes + 1
   enddo
   if (numNodes > wantedNodes) then
      status = statusTooHigh
      return
   elseif (numNodes < wantedNodes) then
      status = statusTooLow
      return
   endif
   status = statusCandidate

   ! ------------------------------------------------------------------
   ! Practical infinity: the first point at which a tail that decays as
   !   exp(-rate r) has fallen by exp(-tailExponent) from the turning
   !   point, or the end of the grid if it never has.
   ! ------------------------------------------------------------------
   rate = decayRate(energy)
   infPoint = numRadialPoints
   do i = turnPoint + 1, numRadialPoints
      if (rate * (radialPoints(i) - radialPoints(turnPoint)) &
            & >= tailExponent) then
         infPoint = i
         exit
      endif
   enddo
   ! The inward piece needs points to start from and room to settle.
   !   This fails only if the tail dies within a handful of grid points
   !   of the turning point, which means the grid is far too coarse there.
   if (infPoint - turnPoint < minTailPoints) then
      call abortRun ("the tail of orbital " // trim(orbitalLabel(orb)) // &
            & " dies within a few grid points; the third value of " // &
            & "RADIAL_GRID (B) is too small")
   endif

   ! ------------------------------------------------------------------
   ! Inward. The four outermost points are set to the decaying
   !   exponential, with the second function in the ratio the equations
   !   give for that decay. The exponential ignores what is left of the
   !   potential out there; the error this makes is of the kind that
   !   dies away as the integration proceeds inward, and tailExponent is
   !   chosen so that nothing of it is left at the turning point.
   ! ------------------------------------------------------------------
   do i = infPoint, infPoint - 3, -1
      inLarge(i)  = exp(-rate * (radialPoints(i) - radialPoints(infPoint)))
      inSecond(i) = inLarge(i) * tailRatio(orb, energy, radialPoints(i), &
            & totalPotential(i,spin), rate)
      call slopesAt (orb, energy, spin, i, inLarge(i), inSecond(i), &
            & inSlopeLarge(i), inSlopeSecond(i))
   enddo
   do k = infPoint - 3, turnPoint + 1, -1
      call stepInward (orb, energy, spin, k)
   enddo

   ! ------------------------------------------------------------------
   ! The join. The inward piece is positive everywhere (a decaying
   !   solution has no zero crossing outside the turning point), so the
   !   division is safe; the test is there to stop a pathological
   !   potential from producing numbers that mean nothing.
   ! ------------------------------------------------------------------
   if (inLarge(turnPoint) <= 0.0_double) then
      call abortRun ("the inward solution of orbital " // &
            & trim(orbitalLabel(orb)) // " is not positive at the " // &
            & "turning point")
   endif
   scale     = orb%largeFn(turnPoint) / inLarge(turnPoint)
   secondOut = orb%secondFn(turnPoint)
   secondIn  = scale * inSecond(turnPoint)
   do i = turnPoint + 1, infPoint
      orb%largeFn(i)  = scale * inLarge(i)
      orb%secondFn(i) = scale * inSecond(i)
   enddo
   do i = infPoint + 1, numRadialPoints
      orb%largeFn(i)  = 0.0_double
      orb%secondFn(i) = 0.0_double
   enddo

   ! The weight under the energy step at every point, its integral, and
   !   the correction. (orb%probability is borrowed to hold the weight
   !   for the length of the integral.)
   orb%probability(1) = 0.0_double
   do i = 2, numRadialPoints
      orb%probability(i) = joinWeightAt(orb, energy, radialPoints(i), &
            & totalPotential(i,spin), orb%largeFn(i), orb%secondFn(i))
   enddo
   joinNorm = gridIntegral(orb%probability)
   step = energyStep(orb%largeFn(turnPoint), secondOut, secondIn, joinNorm)

   ! The probability at every point, which is what the density is made
   !   of, and its integral.
   do i = 2, numRadialPoints
      orb%probability(i) = probabilityAt(orb%largeFn(i), orb%secondFn(i))
   enddo
   largeNorm = gridIntegral(orb%probability)

end subroutine trial


! The derivatives of the two functions with respect to the POINT NUMBER at
!   a grid point: the right-hand sides of the pair, times dr/di.
subroutine slopesAt (orb, energy, spin, point, largeValue, secondValue, &
      & largeSlope, secondSlope)

   use O_RadialGrid, only: radialPoints, radialPoints2
   use O_AtomRSCFData, only: orbital
   use O_AtomRadialEq, only: pairCoefficients, totalPotential

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin
   integer, intent (in) :: point
   real (kind=double), intent (in)  :: largeValue
   real (kind=double), intent (in)  :: secondValue
   real (kind=double), intent (out) :: largeSlope
   real (kind=double), intent (out) :: secondSlope

   ! Define local variables.
   real (kind=double) :: coeffPP, coeffPS, coeffSP, coeffSS

   call pairCoefficients (orb, energy, radialPoints(point), &
         & totalPotential(point,spin), coeffPP, coeffPS, coeffSP, coeffSS)
   largeSlope  = radialPoints2(point) &
         & * (coeffPP * largeValue + coeffPS * secondValue)
   secondSlope = radialPoints2(point) &
         & * (coeffSP * largeValue + coeffSS * secondValue)

end subroutine slopesAt


! One step of the outward integration, from point k to point k + 1: part 4
!   of the method at the head of the module. With w = (251/720) dr/di at
!   the new point, and "known" the part of the formula that does not
!   contain the new values, the two equations are
!
!!   (1 - w a) P     - w b S     = known_P
!!     - w c P   + (1 - w d) S   = known_S
!
!   for the new P and the new second function S, with a, b, c, d the
!   coefficients of the pair at the new point.
subroutine stepOutward (orb, energy, spin, k)

   use O_RadialGrid, only: radialPoints, radialPoints2
   use O_AtomRSCFData, only: orbital
   use O_AtomRadialEq, only: pairCoefficients, totalPotential

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (inout) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin
   integer, intent (in) :: k

   ! Define local variables.
   real (kind=double) :: weight      ! w above.
   real (kind=double) :: knownLarge
   real (kind=double) :: knownSecond
   real (kind=double) :: determinant
   real (kind=double) :: coeffPP, coeffPS, coeffSP, coeffSS

   knownLarge  = orb%largeFn(k) + amBack0 * slopeLarge(k) &
         & + amBack1 * slopeLarge(k-1) + amBack2 * slopeLarge(k-2) &
         & + amBack3 * slopeLarge(k-3)
   knownSecond = orb%secondFn(k) + amBack0 * slopeSecond(k) &
         & + amBack1 * slopeSecond(k-1) + amBack2 * slopeSecond(k-2) &
         & + amBack3 * slopeSecond(k-3)

   call pairCoefficients (orb, energy, radialPoints(k+1), &
         & totalPotential(k+1,spin), coeffPP, coeffPS, coeffSP, coeffSS)
   weight = amNew * radialPoints2(k+1)
   determinant = (1.0_double - weight * coeffPP) &
         & * (1.0_double - weight * coeffSS) - weight**2 * coeffPS * coeffSP

   orb%largeFn(k+1)  = (knownLarge * (1.0_double - weight * coeffSS) &
         & + weight * coeffPS * knownSecond) / determinant
   orb%secondFn(k+1) = (knownSecond * (1.0_double - weight * coeffPP) &
         & + weight * coeffSP * knownLarge) / determinant

   slopeLarge(k+1)  = radialPoints2(k+1) * (coeffPP * orb%largeFn(k+1) &
         & + coeffPS * orb%secondFn(k+1))
   slopeSecond(k+1) = radialPoints2(k+1) * (coeffSP * orb%largeFn(k+1) &
         & + coeffSS * orb%secondFn(k+1))

end subroutine stepOutward


! One step of the inward integration, from point k to point k - 1. It is
!   the same formula run backward: the step in the point number is -1, so
!   every slope term changes sign, and the earlier points are k + 1,
!   k + 2 and k + 3. The two equations become
!
!!   (1 + w a) P     + w b S     = known_P
!!       w c P   + (1 + w d) S   = known_S
!
!   with w and the coefficients at point k - 1.
subroutine stepInward (orb, energy, spin, k)

   use O_RadialGrid, only: radialPoints, radialPoints2
   use O_AtomRSCFData, only: orbital
   use O_AtomRadialEq, only: pairCoefficients, totalPotential

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin
   integer, intent (in) :: k

   ! Define local variables.
   real (kind=double) :: weight
   real (kind=double) :: knownLarge
   real (kind=double) :: knownSecond
   real (kind=double) :: determinant
   real (kind=double) :: coeffPP, coeffPS, coeffSP, coeffSS

   knownLarge  = inLarge(k) - amBack0 * inSlopeLarge(k) &
         & - amBack1 * inSlopeLarge(k+1) - amBack2 * inSlopeLarge(k+2) &
         & - amBack3 * inSlopeLarge(k+3)
   knownSecond = inSecond(k) - amBack0 * inSlopeSecond(k) &
         & - amBack1 * inSlopeSecond(k+1) - amBack2 * inSlopeSecond(k+2) &
         & - amBack3 * inSlopeSecond(k+3)

   call pairCoefficients (orb, energy, radialPoints(k-1), &
         & totalPotential(k-1,spin), coeffPP, coeffPS, coeffSP, coeffSS)
   weight = amNew * radialPoints2(k-1)
   determinant = (1.0_double + weight * coeffPP) &
         & * (1.0_double + weight * coeffSS) - weight**2 * coeffPS * coeffSP

   inLarge(k-1)  = (knownLarge * (1.0_double + weight * coeffSS) &
         & - weight * coeffPS * knownSecond) / determinant
   inSecond(k-1) = (knownSecond * (1.0_double + weight * coeffPP) &
         & - weight * coeffSP * knownLarge) / determinant

   inSlopeLarge(k-1)  = radialPoints2(k-1) * (coeffPP * inLarge(k-1) &
         & + coeffPS * inSecond(k-1))
   inSlopeSecond(k-1) = radialPoints2(k-1) * (coeffSP * inLarge(k-1) &
         & + coeffSS * inSecond(k-1))

end subroutine stepInward


! The solution at grid points 2 to 5: part 3 of the method at the head of
!   the module. Point 1, the nucleus, is set to zero for both functions.
!
! THE START. At the inner radius P is set to 1 (the scale is fixed later,
!   by the normalization) and the second function to its known value
!   there:
!
!!   "schroedinger":  P behaves as r^(l+1), so P' = (l+1) P / r and
!!                    G = P' - P/r = l / r.
!!   the others:      the ratio that nucleusStart of atomRadialEq.f90
!!                    returns.
!
!   For the relativistic equations the inner radius is also kept well
!   inside Z / (2 c^2), the radius below which the potential energy of the
!   electron exceeds its rest energy and the behaviour r^g holds.
!
! THE STEPS are made in t = ln(r), in which the pair reads
!
!!   dP/dt = r (a P + b S)       dS/dt = r (c P + d S)
!
!   because the solution changes by a fixed factor over a fixed step of t
!   all the way in. Each step is one of the classical fourth-order
!   Runge-Kutta method: four evaluations of the right-hand side, combined
!   with the weights 1, 2, 2, 1 over 6.
!
!   With P = 1 at the inner radius the values at point 5 can be very
!   large (as large as 1e40 for an f orbital); that is far inside the
!   range of double precision, and the orbital is normalized later.
subroutine startAtNucleus (orb, energy, spin)

   use O_RadialGrid, only: radialPoints
   use O_AtomRSCFData
   use O_AtomRadialEq, only: nucleusStart, startsAsPower

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (inout) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin

   ! Define local variables.
   integer :: target       ! The grid point being stepped to: 2, 3, 4, 5.
   integer :: numSteps
   integer :: stepIndex
   real (kind=double) :: radius      ! Where the solution now stands.
   real (kind=double) :: logStep     ! Step in t = ln(r).
   real (kind=double) :: logSpan     ! ln(target radius / radius).
   real (kind=double) :: largeValue  ! P.
   real (kind=double) :: secondValue ! The second function.
   real (kind=double) :: radiusStart ! r at the start of one step.
   real (kind=double), dimension (2) :: slope1, slope2, slope3, slope4

   if (startsAsPower()) then
      radius = startShrink * min(radialPoints(2), &
            & atomicNumber / (2.0_double * lightSpeed**2))
      largeValue  = 1.0_double
      secondValue = nucleusStart(orb)
   else
      radius = startShrink * radialPoints(2)
      largeValue  = 1.0_double
      secondValue = real(orb%l,double) / radius
   endif

   orb%largeFn(1)  = 0.0_double
   orb%secondFn(1) = 0.0_double
   slopeLarge(1)   = 0.0_double
   slopeSecond(1)  = 0.0_double

   do target = 2, 5
      logSpan  = log(radialPoints(target) / radius)
      numSteps = max(1, ceiling(logSpan / startLogStep))
      logStep  = logSpan / real(numSteps,double)
      do stepIndex = 1, numSteps
         radiusStart = radius * exp(real(stepIndex-1,double) * logStep)
         call logSlopes (radiusStart, largeValue, secondValue, slope1)
         call logSlopes (radiusStart * exp(0.5_double * logStep), &
               & largeValue + 0.5_double * logStep * slope1(1), &
               & secondValue + 0.5_double * logStep * slope1(2), slope2)
         call logSlopes (radiusStart * exp(0.5_double * logStep), &
               & largeValue + 0.5_double * logStep * slope2(1), &
               & secondValue + 0.5_double * logStep * slope2(2), slope3)
         call logSlopes (radiusStart * exp(logStep), &
               & largeValue + logStep * slope3(1), &
               & secondValue + logStep * slope3(2), slope4)
         largeValue  = largeValue + logStep * (slope1(1) &
               & + 2.0_double * slope2(1) + 2.0_double * slope3(1) &
               & + slope4(1)) / 6.0_double
         secondValue = secondValue + logStep * (slope1(2) &
               & + 2.0_double * slope2(2) + 2.0_double * slope3(2) &
               & + slope4(2)) / 6.0_double
      enddo
      radius = radialPoints(target)
      orb%largeFn(target)  = largeValue
      orb%secondFn(target) = secondValue
      call slopesAt (orb, energy, spin, target, largeValue, secondValue, &
            & slopeLarge(target), slopeSecond(target))
   enddo

contains

   ! The right-hand sides of the pair in t = ln(r), at any radius inside
   !   grid point 5.
   subroutine logSlopes (atRadius, atLarge, atSecond, slopes)

      use O_AtomRadialEq, only: pairCoefficients

      implicit none

      real (kind=double), intent (in) :: atRadius
      real (kind=double), intent (in) :: atLarge
      real (kind=double), intent (in) :: atSecond
      real (kind=double), dimension (2), intent (out) :: slopes

      real (kind=double) :: coeffPP, coeffPS, coeffSP, coeffSS

      call pairCoefficients (orb, energy, atRadius, &
            & potentialInside(atRadius, spin), coeffPP, coeffPS, coeffSP, &
            & coeffSS)
      slopes(1) = atRadius * (coeffPP * atLarge + coeffPS * atSecond)
      slopes(2) = atRadius * (coeffSP * atLarge + coeffSS * atSecond)

   end subroutine logSlopes

end subroutine startAtNucleus


! The potential at a radius that is not a grid point, inside grid point 5.
!   The start of the solution needs it there. The nucleus and the shell
!   are known as formulas. The potential of the electrons is known only
!   on the grid; it is smooth and nearly constant this close to the
!   nucleus, so it is taken as constant inside point 2 and as a straight
!   line between neighbouring points beyond.
function potentialInside (radius, spin)

   use O_RadialGrid, only: radialPoints
   use O_AtomRSCFData

   implicit none

   ! Define the passed parameters and the result.
   real (kind=double), intent (in) :: radius
   integer, intent (in) :: spin
   real (kind=double) :: potentialInside

   ! Define local variables.
   integer :: lowerPoint ! The grid point at or just inside the radius.
   real (kind=double) :: fraction ! How far toward the next point.
   real (kind=double) :: elecPart

   if (radius <= radialPoints(2)) then
      elecPart = elecPotIn(2,spin)
   else
      lowerPoint = 2
      do while ((lowerPoint < 4) .and. &
            & (radius > radialPoints(lowerPoint+1)))
         lowerPoint = lowerPoint + 1
      enddo
      fraction = (radius - radialPoints(lowerPoint)) &
            & / (radialPoints(lowerPoint+1) - radialPoints(lowerPoint))
      elecPart = elecPotIn(lowerPoint,spin) + fraction &
            & * (elecPotIn(lowerPoint+1,spin) - elecPotIn(lowerPoint,spin))
   endif

   ! The nucleus is a point charge; the shell is felt as a constant
   !   inside its radius (atomPotential.f90).
   potentialInside = -atomicNumber / radius &
         & - shellCharge / max(radius, shellRadius) + elecPart

end function potentialInside


end module O_AtomOrbital
