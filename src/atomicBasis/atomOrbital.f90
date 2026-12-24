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
!   5. THE SECOND STAGE OF A "scalar" ORBITAL WITH l > 0 (refineScalar;
!      PSEUDOCODE 54.20.6 and 54.20.7). The four parts above find the
!      orbital of the Koelling-Harmon pair. The equation that "scalar"
!      means is a set of FOUR first-order equations (atomRadialEq.f90,
!      "THE FOUR EQUATIONS"), and its energy is close to that one but
!      not equal to it. The change from two equations to four changes
!      the method in one way that matters. Of the four independent
!      solutions, TWO are acceptable at the nucleus and TWO far out;
!      the orbital is a mixture of the first two inside the turning
!      point and of the second two outside it. So:
!        - two solutions are carried outward from the nucleus and two
!          inward from far out, to the turning point, by the same
!          formula as in part 4 (now four equations in four unknowns
!          at each step);
!        - an orbital exists at an energy if some mixture of the two
!          outward solutions equals some mixture of the two inward
!          ones there, in all four functions at once. That is four
!          linear equations for the four mixing numbers with nothing
!          on the right, and they have an answer other than zero only
!          where the determinant of their 4 by 4 matrix vanishes;
!        - the energy is found by following the SIGN of that
!          determinant: outward from the first stage's energy in
!          doubling steps until the sign changes, then by halving.
!      The turning point and the practical infinity of the first stage
!      are kept fixed throughout, so that the determinant is one smooth
!      function of the energy.
!
!      Two solutions carried side by side tend to become copies of one
!      another: whichever grows faster comes to dominate both, by
!      rounding. Coming inward this is severe, because one of the two
!      grows as an exponential and the other as a power. Every few
!      points, therefore, a multiple of the first solution is taken
!      away from the second (the subroutine separate). The equations
!      are linear, so the second is still a solution, and the
!      determinant, to which adding one column to another does nothing,
!      is unchanged.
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

   ! The work arrays of the second stage of a "scalar" orbital. The
   !   three indices are: the grid point; which of the four functions
   !   (P, F, G, U, in that order); and which of the two solutions that
   !   are carried side by side. "out" is from the nucleus, "in" from far
   !   out, and the slope arrays hold the derivatives with respect to the
   !   point number, as above.
   real (kind=double), allocatable, dimension (:,:,:) :: outFour
   real (kind=double), allocatable, dimension (:,:,:) :: outSlopeFour
   real (kind=double), allocatable, dimension (:,:,:) :: inFour
   real (kind=double), allocatable, dimension (:,:,:) :: inSlopeFour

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
   use O_AtomRadialEq, only: startsAsPower, usesKoellingHarmonPair, &
         & isScalarEquation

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

   ! ------------------------------------------------------------------
   ! A "scalar" orbital with l > 0 is not finished: what has been found
   !   is the orbital of the Koelling-Harmon pair, which is close to it.
   !   The second stage (part 5 at the head of the module) starts from
   !   this energy, with this turning point and practical infinity, and
   !   replaces the energy, the functions, the probability and the small
   !   weight. For l = 0 the pair is the "scalar" equation and this is
   !   the end.
   ! ------------------------------------------------------------------
   if (isScalarEquation() .and. (orb%l > 0)) then
      call refineScalar (orb, spin, turnPoint, infPoint)
   endif

end subroutine solveOrbital


! Make sure the arrays of the orbital and the work arrays of this module
!   exist.
subroutine prepareArrays (orb)

   use O_RadialGrid, only: numRadialPoints
   use O_AtomRSCFData, only: orbital
   use O_AtomRadialEq, only: isScalarEquation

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

   ! What only the "scalar" equation needs.
   if (isScalarEquation()) then
      if (.not. allocated(orb%pseudoFn)) then
         allocate (orb%pseudoFn(numRadialPoints))
         orb%pseudoFn(:) = 0.0_double
      endif
      if (.not. allocated(outFour)) then
         allocate (outFour(numRadialPoints,4,2))
         allocate (outSlopeFour(numRadialPoints,4,2))
         allocate (inFour(numRadialPoints,4,2))
         allocate (inSlopeFour(numRadialPoints,4,2))
      endif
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


! The second stage of a "scalar" orbital with l > 0: part 5 of the method
!   at the head of the module.
!
!!   in:   orb%energy   the energy the Koelling-Harmon pair found
!!         turnPoint    where that solution was joined
!!         infPoint     its practical infinity
!!   out:  orb          the energy, P (largeFn), F (pseudoFn),
!!                      G / (2c) (secondFn), the probability P^2 and the
!!                      small weight of the orbital of the averaged
!!                      equation, normalized so that P^2 integrates to 1
!
!   secondFn holds G / (2c) so that the column of the orbitals file means
!   one thing for every "scalar" orbital: for l = 0 the second function
!   of the pair, Q, is that same quantity.
subroutine refineScalar (orb, spin, turnPoint, infPoint)

   use O_RadialGrid, only: numRadialPoints
   use O_AtomRSCFData
   use O_AtomGrid, only: gridIntegral
   use O_AtomRadialEq, only: smallShare

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (inout) :: orb
   integer, intent (in) :: spin
   integer, intent (in) :: turnPoint
   integer, intent (in) :: infPoint

   ! Define local variables.
   integer :: i
   integer :: fn            ! Which of P, F, G, U.
   integer :: direction     ! -1: look below the start. +1: above.
   integer :: numNodes
   integer :: wantedNodes
   logical :: hasBracket
   logical :: lastIsPositive ! Sign of P at the last point that counted.
   logical :: hasLast        ! Whether there has been such a point yet.
   real (kind=double) :: energyStart ! The first stage's energy.
   real (kind=double) :: detStart    ! The determinant there.
   real (kind=double) :: energyTry
   real (kind=double) :: detTry
   real (kind=double) :: energyLow   ! The two ends of the bracket, and
   real (kind=double) :: energyHigh  !   the determinant at the lower.
   real (kind=double) :: detLow
   real (kind=double) :: energyMid
   real (kind=double) :: searchStep
   real (kind=double) :: energy      ! The answer.
   real (kind=double) :: largestTerm ! Size of the pieces at the join.
   real (kind=double) :: mismatch    ! How far they fail to meet.
   real (kind=double) :: largestLarge ! Largest |P| on the grid.
   real (kind=double) :: largeNorm   ! Integral of P^2.
   real (kind=double), dimension (4,4) :: joinMatrix  ! Scaled.
   real (kind=double), dimension (4)   :: columnScale ! What each column
                                                      !   was divided by.
   real (kind=double), dimension (4)   :: mixture
   real (kind=double), dimension (4)   :: fromInside, fromOutside
   real (kind=double), allocatable, dimension (:,:) :: joined ! (point, fn)
   real (kind=double), allocatable, dimension (:) :: largeSquared

   ! ------------------------------------------------------------------
   ! The bracket. Step away from the first stage's energy, to both sides,
   !   in steps that double, until the determinant has changed sign.
   ! ------------------------------------------------------------------
   energyStart = orb%energy
   call joinDeterminant (orb, energyStart, spin, turnPoint, infPoint, &
         & detStart, joinMatrix, columnScale)

   searchStep = refineFirstStep * abs(energyStart)
   hasBracket = .false.
   do while (.not. hasBracket)
      do direction = -1, 1, 2
         energyTry = energyStart + real(direction,double) * searchStep
         ! An orbital above zero is not bound; do not look there.
         if (energyTry >= energyCeiling) cycle
         call joinDeterminant (orb, energyTry, spin, turnPoint, infPoint, &
               & detTry, joinMatrix, columnScale)
         if (detTry * detStart <= 0.0_double) then
            hasBracket = .true.
            if (energyTry < energyStart) then
               energyLow  = energyTry
               energyHigh = energyStart
               detLow     = detTry
            else
               energyLow  = energyStart
               energyHigh = energyTry
               detLow     = detStart
            endif
            exit
         endif
      enddo
      if (hasBracket) exit
      searchStep = 2.0_double * searchStep
      if (searchStep > refineLimit * abs(energyStart)) then
         call abortRun ("no energy of the scalar equation was found " // &
               & "near that of the Koelling-Harmon equation for orbital " &
               & // trim(orbitalLabel(orb)))
      endif
   enddo

   ! ------------------------------------------------------------------
   ! Halve the bracket, keeping the half across which the determinant
   !   changes sign.
   ! ------------------------------------------------------------------
   do while (energyHigh - energyLow > energyTolerance &
         & * max(1.0_double, abs(energyLow)))
      energyMid = 0.5_double * (energyLow + energyHigh)
      ! Two numbers this close have no number between them.
      if ((energyMid <= energyLow) .or. (energyMid >= energyHigh)) exit
      call joinDeterminant (orb, energyMid, spin, turnPoint, infPoint, &
            & detTry, joinMatrix, columnScale)
      if (detTry * detLow <= 0.0_double) then
         energyHigh = energyMid
      else
         energyLow = energyMid
         detLow    = detTry
      endif
   enddo
   energy = 0.5_double * (energyLow + energyHigh)
   call joinDeterminant (orb, energy, spin, turnPoint, infPoint, detTry, &
         & joinMatrix, columnScale)

   ! ------------------------------------------------------------------
   ! The mixture: four numbers m, not all zero, with
   !
   !!   m(1) out1 + m(2) out2 = m(3) in1 + m(4) in2   at the turning point
   !
   !   in all four functions. They are the solution of joinMatrix m = 0;
   !   and because each column of joinMatrix is a column of values
   !   DIVIDED by its scale, each number found is divided by that scale
   !   too, to belong to the values themselves.
   ! ------------------------------------------------------------------
   call nullVector (joinMatrix, mixture)
   mixture(:) = mixture(:) / columnScale(:)

   allocate (joined(numRadialPoints,4))
   joined(:,:) = 0.0_double
   do i = 2, turnPoint
      joined(i,:) = mixture(1) * outFour(i,:,1) + mixture(2) * outFour(i,:,2)
   enddo
   do i = turnPoint + 1, infPoint
      joined(i,:) = mixture(3) * inFour(i,:,1) + mixture(4) * inFour(i,:,2)
   enddo

   ! Do the two pieces meet? At the right energy they do, in all four
   !   functions, to rounding. A mismatch means the search closed on
   !   something other than an orbital.
   fromInside(:)  = mixture(1) * outFour(turnPoint,:,1) &
         & + mixture(2) * outFour(turnPoint,:,2)
   fromOutside(:) = mixture(3) * inFour(turnPoint,:,1) &
         & + mixture(4) * inFour(turnPoint,:,2)
   mismatch    = 0.0_double
   largestTerm = 0.0_double
   do fn = 1, 4
      mismatch = max(mismatch, abs(fromInside(fn) - fromOutside(fn)))
      largestTerm = max(largestTerm, &
            & abs(mixture(1) * outFour(turnPoint,fn,1)), &
            & abs(mixture(2) * outFour(turnPoint,fn,2)), &
            & abs(mixture(3) * inFour(turnPoint,fn,1)), &
            & abs(mixture(4) * inFour(turnPoint,fn,2)))
   enddo
   if (mismatch > joinTolerance * largestTerm) then
      call abortRun ("the two pieces of the scalar orbital " // &
            & trim(orbitalLabel(orb)) // " do not meet at the turning " // &
            & "point")
   endif

   ! ------------------------------------------------------------------
   ! The guard against the wrong orbital. The search followed a sign and
   !   never counted zero crossings; count them now. Only points at
   !   which P is of a size that means something take part.
   ! ------------------------------------------------------------------
   wantedNodes  = orb%n - orb%l - 1
   largestLarge = maxval(abs(joined(2:infPoint,1)))
   numNodes = 0
   hasLast  = .false.
   lastIsPositive = .true.
   do i = 2, infPoint
      if (abs(joined(i,1)) <= nodeFloor * largestLarge) cycle
      if (hasLast) then
         if ((joined(i,1) > 0.0_double) .neqv. lastIsPositive) then
            numNodes = numNodes + 1
         endif
      else
         ! The first point that counts also fixes the overall sign,
         !   which the equations leave free: P is to be positive close
         !   to the nucleus.
         if (joined(i,1) < 0.0_double) joined(:,:) = -joined(:,:)
         hasLast = .true.
      endif
      lastIsPositive = (joined(i,1) > 0.0_double)
   enddo
   if (numNodes /= wantedNodes) then
      write (logUnit,fmt="(a,i0,a,i0,a)") "The scalar equation's " // &
            & "solution has ", numNodes, " zero crossings; ", &
            & wantedNodes, " are wanted."
      call abortRun ("the second stage of the scalar equation found " // &
            & "the wrong orbital in place of " // trim(orbitalLabel(orb)))
   endif

   ! ------------------------------------------------------------------
   ! Normalize so that P^2 integrates to one electron, and hand over.
   ! ------------------------------------------------------------------
   allocate (largeSquared(numRadialPoints))
   largeSquared(:) = joined(:,1)**2
   largeNorm = gridIntegral(largeSquared)
   joined(:,:) = joined(:,:) / sqrt(largeNorm)

   orb%largeFn(:)     = joined(:,1)
   orb%pseudoFn(:)    = joined(:,2)
   orb%secondFn(:)    = joined(:,3) / (2.0_double * lightSpeed)
   orb%probability(:) = joined(:,1)**2
   orb%energy         = energy
   orb%smallWeight    = smallShare(orb)

   deallocate (largeSquared)
   deallocate (joined)

end subroutine refineScalar


! The determinant whose zero marks an energy of the "scalar" equation,
!   for one trial energy.
!
!   Two solutions are carried outward from the nucleus to the turning
!   point and two inward from the practical infinity. The 4 by 4 matrix
!   has their values at the turning point as its columns (the two inward
!   ones with a minus sign, so that "matrix times mixture = 0" says that
!   the mixtures of the two sides are equal) and P, F, G, U as its rows.
!
!   The four columns differ in size by many powers of ten, and so do the
!   rows. Each column and then each row is divided by its largest entry;
!   dividing by positive numbers does not change the sign of the
!   determinant, which is all the search uses. The scaled matrix and the
!   column scales are returned for the caller that goes on to find the
!   mixture.
!
!   On return the work arrays outFour and inFour hold the four solutions.
subroutine joinDeterminant (orb, energy, spin, turnPoint, infPoint, &
      & determinant, scaledMatrix, columnScale)

   use O_RadialGrid, only: radialPoints
   use O_AtomRSCFData, only: orbital, separateEvery
   use O_AtomRadialEq, only: fourTail, totalPotential

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin
   integer, intent (in) :: turnPoint
   integer, intent (in) :: infPoint
   real (kind=double), intent (out) :: determinant
   real (kind=double), dimension (4,4), intent (out) :: scaledMatrix
   real (kind=double), dimension (4), intent (out) :: columnScale

   ! Define local variables.
   integer :: i
   integer :: k
   integer :: which   ! Which of the two solutions of one side.
   integer :: row
   integer :: column
   real (kind=double) :: rowScale

   ! Outward.
   call startFour (orb, energy, spin)
   do k = 5, turnPoint - 1
      call stepFourOutward (orb, energy, spin, k)
      if (mod(k + 1, separateEvery) == 0) then
         call separate (outFour, outSlopeFour, k + 1, 2, k + 1)
      endif
   enddo

   ! Inward. The four outermost points are set from the known form of
   !   the two solutions far out, with their slopes.
   do i = infPoint, infPoint - 3, -1
      do which = 1, 2
         call fourTail (orb, energy, which, radialPoints(i), &
               & radialPoints(infPoint), totalPotential(i,spin), &
               & inFour(i,:,which))
         call fourSlopes (orb, energy, spin, i, inFour(i,:,which), &
               & inSlopeFour(i,:,which))
      enddo
   enddo
   do k = infPoint - 3, turnPoint + 1, -1
      call stepFourInward (orb, energy, spin, k)
      if (mod(k - 1, separateEvery) == 0) then
         call separate (inFour, inSlopeFour, k - 1, k - 1, infPoint)
      endif
   enddo

   ! The matrix at the turning point, scaled.
   scaledMatrix(:,1) =  outFour(turnPoint,:,1)
   scaledMatrix(:,2) =  outFour(turnPoint,:,2)
   scaledMatrix(:,3) = -inFour(turnPoint,:,1)
   scaledMatrix(:,4) = -inFour(turnPoint,:,2)
   do column = 1, 4
      columnScale(column) = maxval(abs(scaledMatrix(:,column)))
      scaledMatrix(:,column) = scaledMatrix(:,column) / columnScale(column)
   enddo
   do row = 1, 4
      rowScale = maxval(abs(scaledMatrix(row,:)))
      scaledMatrix(row,:) = scaledMatrix(row,:) / rowScale
   enddo

   determinant = determinantFour(scaledMatrix)

end subroutine joinDeterminant


! The derivatives of the four functions with respect to the POINT NUMBER
!   at a grid point: the right-hand sides of the four equations, times
!   dr/di.
subroutine fourSlopes (orb, energy, spin, point, values, slopes)

   use O_RadialGrid, only: radialPoints, radialPoints2
   use O_AtomRSCFData, only: orbital
   use O_AtomRadialEq, only: fourCoefficients, totalPotential

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin
   integer, intent (in) :: point
   real (kind=double), dimension (4), intent (in)  :: values
   real (kind=double), dimension (4), intent (out) :: slopes

   ! Define local variables.
   real (kind=double), dimension (4,4) :: matrix

   call fourCoefficients (orb, energy, radialPoints(point), &
         & totalPotential(point,spin), matrix)
   slopes(:) = radialPoints2(point) * matmul(matrix, values)

end subroutine fourSlopes


! The two outward solutions at grid points 2 to 5 (point 1, the nucleus,
!   is zero). It is startAtNucleus for four equations: each solution is
!   set at a radius far inside grid point 2 from its known behaviour at a
!   point nucleus (fourStart of atomRadialEq.f90, one for each of the two
!   powers of r), and carried to the four points by the fourth-order
!   Runge-Kutta method in steps of t = ln(r), in which the equations read
!   dy/dt = r (matrix y).
subroutine startFour (orb, energy, spin)

   use O_RadialGrid, only: radialPoints
   use O_AtomRSCFData
   use O_AtomRadialEq, only: fourStartExponents, fourStart

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin

   ! Define local variables.
   integer :: which        ! Which of the two solutions.
   integer :: target       ! The grid point being stepped to: 2, 3, 4, 5.
   integer :: numSteps
   integer :: stepIndex
   real (kind=double) :: innerRadius ! Where the solutions are set.
   real (kind=double) :: radius      ! Where the solution now stands.
   real (kind=double) :: logStep     ! Step in t = ln(r).
   real (kind=double) :: logSpan     ! ln(target radius / radius).
   real (kind=double) :: radiusStart ! r at the start of one step.
   real (kind=double), dimension (2) :: exponents
   real (kind=double), dimension (4) :: values
   real (kind=double), dimension (4) :: slope1, slope2, slope3, slope4

   call fourStartExponents (orb, exponents)
   innerRadius = startShrink * min(radialPoints(2), &
         & atomicNumber / (2.0_double * lightSpeed**2))

   do which = 1, 2
      call fourStart (orb, exponents(which), innerRadius, values)
      radius = innerRadius
      outFour(1,:,which)      = 0.0_double
      outSlopeFour(1,:,which) = 0.0_double

      do target = 2, 5
         logSpan  = log(radialPoints(target) / radius)
         numSteps = max(1, ceiling(logSpan / startLogStep))
         logStep  = logSpan / real(numSteps,double)
         do stepIndex = 1, numSteps
            radiusStart = radius * exp(real(stepIndex-1,double) * logStep)
            call logSlopesFour (radiusStart, values, slope1)
            call logSlopesFour (radiusStart * exp(0.5_double * logStep), &
                  & values + 0.5_double * logStep * slope1, slope2)
            call logSlopesFour (radiusStart * exp(0.5_double * logStep), &
                  & values + 0.5_double * logStep * slope2, slope3)
            call logSlopesFour (radiusStart * exp(logStep), &
                  & values + logStep * slope3, slope4)
            values(:) = values(:) + logStep * (slope1(:) &
                  & + 2.0_double * slope2(:) + 2.0_double * slope3(:) &
                  & + slope4(:)) / 6.0_double
         enddo
         radius = radialPoints(target)
         outFour(target,:,which) = values(:)
         call fourSlopes (orb, energy, spin, target, values, &
               & outSlopeFour(target,:,which))
      enddo
   enddo

contains

   ! The right-hand sides of the four equations in t = ln(r), at any
   !   radius inside grid point 5.
   subroutine logSlopesFour (atRadius, atValues, slopes)

      use O_AtomRadialEq, only: fourCoefficients

      implicit none

      real (kind=double), intent (in) :: atRadius
      real (kind=double), dimension (4), intent (in)  :: atValues
      real (kind=double), dimension (4), intent (out) :: slopes

      real (kind=double), dimension (4,4) :: matrix

      call fourCoefficients (orb, energy, atRadius, &
            & potentialInside(atRadius, spin), matrix)
      slopes(:) = atRadius * matmul(matrix, atValues)

   end subroutine logSlopesFour

end subroutine startFour


! One step of the outward integration of both solutions of the four
!   equations, from point k to point k + 1. It is stepOutward with four
!   unknowns: with w = (251/720) dr/di at the new point, A the matrix of
!   the equations there and "known" the part of the Adams-Moulton formula
!   that does not contain the new values,
!
!!   (identity - w A) y(k+1) = known
!
!   which is four linear equations for the four new values.
subroutine stepFourOutward (orb, energy, spin, k)

   use O_RadialGrid, only: radialPoints, radialPoints2
   use O_AtomRSCFData, only: orbital
   use O_AtomRadialEq, only: fourCoefficients, totalPotential

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin
   integer, intent (in) :: k

   ! Define local variables.
   integer :: which
   integer :: fn
   real (kind=double) :: weight ! w above.
   real (kind=double), dimension (4,4) :: matrix ! A above.
   real (kind=double), dimension (4,4) :: system ! identity - w A.
   real (kind=double), dimension (4) :: known

   call fourCoefficients (orb, energy, radialPoints(k+1), &
         & totalPotential(k+1,spin), matrix)
   weight = amNew * radialPoints2(k+1)
   system(:,:) = -weight * matrix(:,:)
   do fn = 1, 4
      system(fn,fn) = system(fn,fn) + 1.0_double
   enddo

   do which = 1, 2
      known(:) = outFour(k,:,which) + amBack0 * outSlopeFour(k,:,which) &
            & + amBack1 * outSlopeFour(k-1,:,which) &
            & + amBack2 * outSlopeFour(k-2,:,which) &
            & + amBack3 * outSlopeFour(k-3,:,which)
      call solveFour (system, known, outFour(k+1,:,which))
      outSlopeFour(k+1,:,which) = radialPoints2(k+1) &
            & * matmul(matrix, outFour(k+1,:,which))
   enddo

end subroutine stepFourOutward


! One step of the inward integration of both solutions, from point k to
!   point k - 1: the same formula run backward, as in stepInward, so that
!
!!   (identity + w A) y(k-1) = known
!
!   with w and A at point k - 1.
subroutine stepFourInward (orb, energy, spin, k)

   use O_RadialGrid, only: radialPoints, radialPoints2
   use O_AtomRSCFData, only: orbital
   use O_AtomRadialEq, only: fourCoefficients, totalPotential

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: spin
   integer, intent (in) :: k

   ! Define local variables.
   integer :: which
   integer :: fn
   real (kind=double) :: weight
   real (kind=double), dimension (4,4) :: matrix
   real (kind=double), dimension (4,4) :: system ! identity + w A.
   real (kind=double), dimension (4) :: known

   call fourCoefficients (orb, energy, radialPoints(k-1), &
         & totalPotential(k-1,spin), matrix)
   weight = amNew * radialPoints2(k-1)
   system(:,:) = weight * matrix(:,:)
   do fn = 1, 4
      system(fn,fn) = system(fn,fn) + 1.0_double
   enddo

   do which = 1, 2
      known(:) = inFour(k,:,which) - amBack0 * inSlopeFour(k,:,which) &
            & - amBack1 * inSlopeFour(k+1,:,which) &
            & - amBack2 * inSlopeFour(k+2,:,which) &
            & - amBack3 * inSlopeFour(k+3,:,which)
      call solveFour (system, known, inFour(k-1,:,which))
      inSlopeFour(k-1,:,which) = radialPoints2(k-1) &
            & * matmul(matrix, inFour(k-1,:,which))
   enddo

end subroutine stepFourInward


! Keep two solutions that are carried side by side from growing alike.
!
!   The equations are linear, so if y1 and y2 are solutions, y2 - x y1 is
!   one for any number x. x is chosen to make y2 zero, at point k, in the
!   one of the four functions in which y1 is most dominant there; what is
!   left of y2 is then as unlike y1 as it can be made.
!
!   The subtraction is applied to the stored values AND slopes at every
!   point from first to last, the points integrated so far. The slopes
!   must go with the values: the next step of the integration uses the
!   slopes of the last four points, and they have to belong to the same
!   solution as the values do.
subroutine separate (values, slopes, k, first, last)

   implicit none

   ! Define the passed parameters.
   real (kind=double), dimension (:,:,:), intent (inout) :: values
   real (kind=double), dimension (:,:,:), intent (inout) :: slopes
   integer, intent (in) :: k
   integer, intent (in) :: first
   integer, intent (in) :: last

   ! Define local variables.
   integer :: fn
   integer :: chosenFn     ! The function in which y1 dominates most.
   real (kind=double) :: dominance
   real (kind=double) :: mostDominance
   real (kind=double) :: bothSizes
   real (kind=double) :: multiple ! x above.

   chosenFn = 0
   mostDominance = -1.0_double
   do fn = 1, 4
      bothSizes = abs(values(k,fn,1)) + abs(values(k,fn,2))
      if (bothSizes == 0.0_double) cycle
      dominance = abs(values(k,fn,1)) / bothSizes
      if (dominance > mostDominance) then
         mostDominance = dominance
         chosenFn = fn
      endif
   enddo
   ! Nothing to do if the first solution is zero at this point in every
   !   function (it never is, short of an error elsewhere).
   if (chosenFn == 0) return
   if (values(k,chosenFn,1) == 0.0_double) return

   multiple = values(k,chosenFn,2) / values(k,chosenFn,1)
   values(first:last,:,2) = values(first:last,:,2) &
         & - multiple * values(first:last,:,1)
   slopes(first:last,:,2) = slopes(first:last,:,2) &
         & - multiple * slopes(first:last,:,1)

end subroutine separate


! Solve four linear equations in four unknowns, matrix x = rightSide, by
!   elimination. At each stage the equation with the largest entry in the
!   column being eliminated is moved up and used ("exchange of rows"),
!   which keeps rounding from growing.
subroutine solveFour (matrix, rightSide, solution)

   use O_AtomRSCFData, only: abortRun

   implicit none

   ! Define the passed parameters.
   real (kind=double), dimension (4,4), intent (in) :: matrix
   real (kind=double), dimension (4), intent (in)  :: rightSide
   real (kind=double), dimension (4), intent (out) :: solution

   ! Define local variables.
   integer :: stage
   integer :: row
   integer :: pivotRow
   real (kind=double) :: factor
   real (kind=double), dimension (4,5) :: work ! The matrix with the
                                               !   right side beside it.
   real (kind=double), dimension (5) :: swap

   work(:,1:4) = matrix(:,:)
   work(:,5)   = rightSide(:)

   do stage = 1, 4
      pivotRow = stage
      do row = stage + 1, 4
         if (abs(work(row,stage)) > abs(work(pivotRow,stage))) pivotRow = row
      enddo
      if (work(pivotRow,stage) == 0.0_double) then
         call abortRun ("four equations of the scalar orbital solver " // &
               & "have no solution (a zero pivot)")
      endif
      if (pivotRow /= stage) then
         swap(:) = work(stage,:)
         work(stage,:) = work(pivotRow,:)
         work(pivotRow,:) = swap(:)
      endif
      do row = stage + 1, 4
         factor = work(row,stage) / work(stage,stage)
         work(row,stage:5) = work(row,stage:5) - factor * work(stage,stage:5)
      enddo
   enddo

   ! Back substitution.
   do row = 4, 1, -1
      solution(row) = (work(row,5) &
            & - sum(work(row,row+1:4) * solution(row+1:4))) / work(row,row)
   enddo

end subroutine solveFour


! The determinant of a 4 by 4 matrix, by the same elimination: it is the
!   product of the pivots, with its sign reversed once for every exchange
!   of rows.
function determinantFour (matrix)

   implicit none

   ! Define the passed parameters and the result.
   real (kind=double), dimension (4,4), intent (in) :: matrix
   real (kind=double) :: determinantFour

   ! Define local variables.
   integer :: stage
   integer :: row
   integer :: pivotRow
   real (kind=double) :: factor
   real (kind=double), dimension (4,4) :: work
   real (kind=double), dimension (4) :: swap

   work(:,:) = matrix(:,:)
   determinantFour = 1.0_double

   do stage = 1, 4
      pivotRow = stage
      do row = stage + 1, 4
         if (abs(work(row,stage)) > abs(work(pivotRow,stage))) pivotRow = row
      enddo
      if (work(pivotRow,stage) == 0.0_double) then
         determinantFour = 0.0_double
         return
      endif
      if (pivotRow /= stage) then
         swap(:) = work(stage,:)
         work(stage,:) = work(pivotRow,:)
         work(pivotRow,:) = swap(:)
         determinantFour = -determinantFour
      endif
      determinantFour = determinantFour * work(stage,stage)
      do row = stage + 1, 4
         factor = work(row,stage) / work(stage,stage)
         work(row,stage:4) = work(row,stage:4) - factor * work(stage,stage:4)
      enddo
   enddo

end function determinantFour


! A vector, not zero, that a 4 by 4 matrix whose determinant is zero (to
!   rounding) turns into zero: matrix vector = 0.
!
!   Elimination again, but here the largest entry of the WHOLE remaining
!   block is used at each stage, with an exchange of rows and of columns
!   to bring it up. After three stages the last equation has nothing
!   left in it but rounding (that is what a zero determinant means), and
!   so says nothing. The last unknown is therefore free: it is set to 1,
!   the other three follow by back substitution, and the exchanges of
!   columns, which re-ordered the unknowns, are undone.
subroutine nullVector (matrix, vector)

   use O_AtomRSCFData, only: abortRun

   implicit none

   ! Define the passed parameters.
   real (kind=double), dimension (4,4), intent (in) :: matrix
   real (kind=double), dimension (4), intent (out) :: vector

   ! Define local variables.
   integer :: stage
   integer :: row
   integer :: column
   integer :: pivotRow
   integer :: pivotColumn
   integer :: swapIndex
   integer, dimension (4) :: unknownAt ! Which unknown each column now
                                       !   holds, after the exchanges.
   real (kind=double) :: factor
   real (kind=double), dimension (4,4) :: work
   real (kind=double), dimension (4) :: swap
   real (kind=double), dimension (4) :: ordered ! The answer, in the order
                                                !   of the columns of work.

   work(:,:) = matrix(:,:)
   do column = 1, 4
      unknownAt(column) = column
   enddo

   do stage = 1, 3
      pivotRow = stage
      pivotColumn = stage
      do column = stage, 4
         do row = stage, 4
            if (abs(work(row,column)) &
                  & > abs(work(pivotRow,pivotColumn))) then
               pivotRow = row
               pivotColumn = column
            endif
         enddo
      enddo
      if (work(pivotRow,pivotColumn) == 0.0_double) then
         call abortRun ("the join of a scalar orbital leaves more than " // &
               & "one mixture free; the search has failed")
      endif
      if (pivotRow /= stage) then
         swap(:) = work(stage,:)
         work(stage,:) = work(pivotRow,:)
         work(pivotRow,:) = swap(:)
      endif
      if (pivotColumn /= stage) then
         swap(:) = work(:,stage)
         work(:,stage) = work(:,pivotColumn)
         work(:,pivotColumn) = swap(:)
         swapIndex = unknownAt(stage)
         unknownAt(stage) = unknownAt(pivotColumn)
         unknownAt(pivotColumn) = swapIndex
      endif
      do row = stage + 1, 4
         factor = work(row,stage) / work(stage,stage)
         work(row,stage:4) = work(row,stage:4) - factor * work(stage,stage:4)
      enddo
   enddo

   ordered(4) = 1.0_double
   do row = 3, 1, -1
      ordered(row) = -sum(work(row,row+1:4) * ordered(row+1:4)) &
            & / work(row,row)
   enddo
   do column = 1, 4
      vector(unknownAt(column)) = ordered(column)
   enddo

end subroutine nullVector


end module O_AtomOrbital
