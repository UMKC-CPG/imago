!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The three radial equations of atomRSCF, written as one pair of
!   first-order equations (PSEUDOCODE 54.7; DESIGN 28.2 and 28.6).
!
! WHY ONE PAIR. In a spherical potential V(r) the wave function of an
!   electron is a function of the radius times a function of the angles,
!   and only the radial function has to be found. atomRSCF offers three
!   equations for it. Each can be written as two coupled equations of
!   first order for two functions of r, P and a second function:
!
!!   dP/dr      = a P + b (second)
!!   d(second)/dr = c P + d (second)
!
!   with four coefficients a, b, c, d that depend on r, on the potential
!   there and on the trial energy E. The method of solution
!   (atomOrbital.f90) needs nothing but those four numbers, so ONE solver
!   serves all three equations, and everything that differs between the
!   equations is in this module.
!
! In all three, P is r times the radial part of the wave function (of its
!   large component, for the Dirac equation), l is the orbital angular
!   momentum and c is the speed of light (137.036 in these units).
!
! "schroedinger": the non-relativistic equation,
!!   -(1/2) P'' + [ l(l+1)/(2 r^2) + V ] P = E P.
!   The second function is G = P' - P/r. With it,
!!   P' = P/r + G
!!   G' = [ l(l+1)/r^2 + 2 (V - E) ] P - G/r
!   G is used, and not simply P', because G has the same form as the
!   second function of the other two equations in the limit of an
!   infinite speed of light (there, the second function is G / (2c)).
!
! "dirac": the Dirac equation. The wave function has a large and a small
!   component with radial parts P/r and Q/r. An orbital is labelled by n
!   and by kappa, a whole number that holds both l and the total angular
!   momentum j (see atomicLabels.f90). With
!!   M = 1 + (E - V) / (2 c^2)
!   (the factor by which the electron's mass is raised where it moves
!   fast, which is where V is deep),
!!   P' = -(kappa/r) P + 2 c M Q
!!   Q' =  (kappa/r) Q - [(E - V)/c] P
!   E here does not include the rest energy of the electron, so that it
!   compares directly with a Schroedinger energy.
!
! "koelling_harmon": the scalar-relativistic equation of Koelling and
!   Harmon (D. D. Koelling and B. N. Harmon, J. Phys. C 10, 3107 (1977)).
!   It keeps the two relativistic effects that do not depend on the
!   direction of the spin (the rise of the mass with speed, and the
!   Darwin term) and leaves out the coupling of spin and orbit, so that
!   an orbital is labelled by n and l as in the Schroedinger equation:
!!   P' = P/r + 2 c M Q
!!   Q' = -Q/r + [ l(l+1) / (2 M c r^2) - (E - V)/c ] P
!
! "scalar": the equation that basisContract solves under the same name,
!   the Dirac problem with its matrices averaged over the two j of each
!   l. For l = 0 there is one j only, and the pair above (which for
!   l = 0 IS the Dirac pair with kappa = -1) is that equation. For l > 0
!   the two differ in the fourth order of Z/c. A "scalar" orbital with
!   l > 0 is therefore solved in two stages: first with the
!   Koelling-Harmon pair, whose energy is close; then, starting from
!   that energy, with the averaged equation itself, which is the
!   subject of "THE FOUR EQUATIONS" below.
!
! THE FOUR EQUATIONS of "scalar" for l > 0 (PSEUDOCODE 54.20.5; DESIGN
!   28.20). The averaged problem has two unknown functions for each
!   orbital: P, the large part, as above; and F, the function from
!   which the small part is made (basisContract makes the small part
!   of each of its basis functions from the function itself by one
!   fixed rule; F is what that rule is applied to). With L = l(l+1)
!   they obey two equations of second order,
!
!!   F'' = L F / r^2 - 2 (E - V) P
!!   P'' = L P / r^2 - 2 (E - V) P - (E - V)^2 P / c^2
!!             - V' (F' - F/r) / (2 c^2)
!
!   As c grows the second becomes the Schroedinger equation for P, and
!   the first then only defines F. The second contains V', the
!   derivative of the potential, which is awkward on a grid. It is
!   avoided by solving for four functions of first order instead: P, F
!   and
!
!!   G = F' - F/r
!!   U = P' - P/r - M G            M = 1 + (E - V) / (2 c^2)
!
!   for which
!
!!   P' =  P/r + M G + U
!!   F' =  F/r + G
!!   G' = -G/r + L F / r^2 - 2 (E - V) P
!!   U' = -U/r + L (P - M F) / r^2
!
!   The last line is the P'' equation: differentiate the definition of
!   U, put in P'' and F'', and every term with V' cancels. With L = 0
!   it says that U, if it is regular, is zero, and the first three
!   lines are then the Dirac pair for kappa = -1 with Q = G / (2c).
!
!   Four equations of first order have four independent solutions. Two
!   of them are regular at the nucleus and two die away far out, where
!   the pair has one of each; that is why the method of solution for
!   these equations (atomOrbital.f90) carries two solutions from each
!   side.
!
! THE PROBABILITY of finding the electron at radius r, per Bohr of radius,
!   from which the density of the atom is made, is P^2 + Q^2 for "dirac"
!   and P^2 for the other three. For the two scalar equations that is a
!   choice (DESIGN 28.20): the small component is left out of the
!   density, as it is in the published scalar-relativistic tables of
!   atoms and in the basis that basisContract makes.
!
! THE WEIGHT UNDER THE ENERGY STEP is a different thing for the
!   Koelling-Harmon pair. The search for an orbital's energy
!   (energyStep, below) divides by an integral over the trial solution,
!   and its step is right to first order only if that integral is of
!   the weight that belongs to the pair:
!!   P^2 + Q^2 + l(l+1) P^2 / (2 M c r)^2.
!   (The small component of the pair is not Q alone: it has a second
!   part that comes with the angular momentum.) For "schroedinger" and
!   "dirac" the weight and the probability are the same function.
!
!****************************************************************************
module O_AtomRadialEq

   ! Import the precision variables.
   use O_Kinds

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: chooseEquation
   public :: totalPotential
   public :: pairCoefficients
   public :: joinWeightAt
   public :: probabilityAt
   public :: usesKoellingHarmonPair
   public :: isScalarEquation
   public :: nucleusStart
   public :: decayRate
   public :: tailRatio
   public :: energyStep
   public :: startsAsPower
   public :: fourCoefficients
   public :: fourStartExponents
   public :: fourStart
   public :: fourTail
   public :: smallShare

   ! Which equation is in use, as a whole number, so that the routines
   !   below (called millions of times) compare numbers and not words. It
   !   is set once, by chooseEquation.
   integer, parameter :: kindSchroedinger   = 1
   integer, parameter :: kindKoellingHarmon = 2
   integer, parameter :: kindDirac          = 3
   integer, parameter :: kindScalar         = 4
   integer :: equationKind = 0

contains


! Record which equation the input named. Called once, after the input is
!   read and before any orbital is solved.
subroutine chooseEquation

   use O_AtomRSCFData

   implicit none

   if (trim(equation) == equationSchroedinger) then
      equationKind = kindSchroedinger
   elseif (trim(equation) == equationScalar) then
      equationKind = kindScalar
   elseif (trim(equation) == equationKoellingHarmon) then
      equationKind = kindKoellingHarmon
   elseif (trim(equation) == equationDirac) then
      equationKind = kindDirac
   else
      call abortRun ("O_AtomRadialEq: no such equation: " // trim(equation))
   endif

end subroutine chooseEquation


! Is the pair of this module, for the equation in use, the pair of
!   Koelling and Harmon? It is for "koelling_harmon", and for "scalar"
!   too (see the head of the module).
function usesKoellingHarmonPair ()

   implicit none

   logical :: usesKoellingHarmonPair

   usesKoellingHarmonPair = ((equationKind == kindKoellingHarmon) .or. &
         & (equationKind == kindScalar))

end function usesKoellingHarmonPair


! Is the equation in use "scalar", the averaged equation that
!   basisContract solves too?
function isScalarEquation ()

   implicit none

   logical :: isScalarEquation

   isScalarEquation = (equationKind == kindScalar)

end function isScalarEquation


! Is the equation one whose solution is started at the nucleus from the
!   ratio that nucleusStart returns (the two relativistic ones)? For
!   "schroedinger" the start is the simpler one of atomOrbital.f90.
function startsAsPower ()

   implicit none

   logical :: startsAsPower

   startsAsPower = (equationKind /= kindSchroedinger)

end function startsAsPower


! The whole potential an electron of one spin direction feels at a grid
!   point: the nucleus, the charged shell, and the other electrons.
function totalPotential (point, spin)

   use O_AtomRSCFData, only: nucleusPot, shellPot, elecPotIn

   implicit none

   ! Define the passed parameters and the result.
   integer, intent (in) :: point
   integer, intent (in) :: spin
   real (kind=double) :: totalPotential

   totalPotential = nucleusPot(point) + shellPot(point) &
         & + elecPotIn(point,spin)

end function totalPotential


! The four coefficients of the pair at one radius, for one orbital and one
!   trial energy. The formulas are at the head of the module.
subroutine pairCoefficients (orb, energy, radius, pot, coeffPP, coeffPS, &
      & coeffSP, coeffSS)

   use O_AtomRSCFData, only: orbital, lightSpeed, abortRun

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in)  :: energy  ! The trial energy, E.
   real (kind=double), intent (in)  :: radius  ! r.
   real (kind=double), intent (in)  :: pot     ! V at r.
   real (kind=double), intent (out) :: coeffPP ! a: P in P'.
   real (kind=double), intent (out) :: coeffPS ! b: the second fn in P'.
   real (kind=double), intent (out) :: coeffSP ! c: P in the second's.
   real (kind=double), intent (out) :: coeffSS ! d: the second in its own.

   ! Define local variables.
   real (kind=double) :: massFactor   ! M at the head of the module.
   real (kind=double) :: angMomSquare ! l (l + 1).

   angMomSquare = real(orb%l * (orb%l + 1),double)

   if (equationKind == kindSchroedinger) then
      coeffPP = 1.0_double / radius
      coeffPS = 1.0_double
      coeffSP = angMomSquare / radius**2 + 2.0_double * (pot - energy)
      coeffSS = -1.0_double / radius
      return
   endif

   ! The two relativistic equations. M falls to zero only where the
   !   electron's energy is 2 c^2 BELOW the potential, deep in the range
   !   of the negative-energy solutions of the Dirac equation. A search
   !   for a bound orbital that arrives there has gone wrong.
   massFactor = 1.0_double + (energy - pot) / (2.0_double * lightSpeed**2)
   if (massFactor <= 0.0_double) then
      call abortRun ("a trial energy lies more than twice the rest " // &
            & "energy of the electron below the potential; the search " // &
            & "for an orbital has failed")
   endif

   if (equationKind == kindDirac) then
      coeffPP = -real(orb%kappa,double) / radius
      coeffPS = 2.0_double * lightSpeed * massFactor
      coeffSP = -(energy - pot) / lightSpeed
      coeffSS = real(orb%kappa,double) / radius
   else
      coeffPP = 1.0_double / radius
      coeffPS = 2.0_double * lightSpeed * massFactor
      coeffSP = angMomSquare / (2.0_double * massFactor * lightSpeed &
            & * radius**2) - (energy - pot) / lightSpeed
      coeffSS = -1.0_double / radius
   endif

end subroutine pairCoefficients


! The probability per Bohr of radius at one point, from the values of the
!   two functions there: what the density of the atom is made of. See
!   "THE PROBABILITY" at the head of the module.
function probabilityAt (largeValue, secondValue)

   implicit none

   ! Define the passed parameters and the result.
   real (kind=double), intent (in) :: largeValue  ! P at the point.
   real (kind=double), intent (in) :: secondValue ! Q or G at the point.
   real (kind=double) :: probabilityAt

   if (equationKind == kindDirac) then
      probabilityAt = largeValue**2 + secondValue**2
   else
      probabilityAt = largeValue**2
   endif

end function probabilityAt


! What the integral under the energy step is taken of, at one point. See
!   "THE WEIGHT UNDER THE ENERGY STEP" at the head of the module.
function joinWeightAt (orb, energy, radius, pot, largeValue, secondValue)

   use O_AtomRSCFData, only: orbital, lightSpeed

   implicit none

   ! Define the passed parameters and the result.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   real (kind=double), intent (in) :: radius
   real (kind=double), intent (in) :: pot
   real (kind=double), intent (in) :: largeValue  ! P at the point.
   real (kind=double), intent (in) :: secondValue ! Q or G at the point.
   real (kind=double) :: joinWeightAt

   ! Define local variables.
   real (kind=double) :: massFactor

   if (equationKind == kindSchroedinger) then
      joinWeightAt = largeValue**2
   elseif (equationKind == kindDirac) then
      joinWeightAt = largeValue**2 + secondValue**2
   else
      massFactor = 1.0_double + (energy - pot) &
            & / (2.0_double * lightSpeed**2)
      joinWeightAt = largeValue**2 + secondValue**2 &
            & + real(orb%l * (orb%l + 1),double) * largeValue**2 &
            & / (2.0_double * massFactor * lightSpeed * radius)**2
   endif

end function joinWeightAt


! The ratio of the second function to P in the limit r -> 0, for the two
!   relativistic equations and a point nucleus.
!
! Close to a point nucleus the potential is -Z/r and overwhelms the
!   energy, and both functions behave as the same power of r: P = r^g and
!   Q = q r^g. Putting that into the pair gives two equations for g and
!   q. With z = Z/c:
!
!!   "dirac":   g = sqrt(kappa^2 - z^2)
!!              q = (g + kappa) / z   and equally   q = z / (kappa - g)
!!   the Koelling-Harmon pair:
!!              g = sqrt(l(l+1) + 1 - z^2)
!!              q = (g - 1) / z       and equally   q = (l(l+1) - z^2)
!!                                                      / (z (g + 1))
!
!   The two forms of q are equal, but for a light atom one of them is a
!   difference of two nearly equal numbers (for kappa = -1, g + kappa is
!   about -z^2 / 2). The form used in each case below is the one with no
!   such difference.
!
!   Note that g is less than the l + 1 of the Schroedinger equation: a
!   relativistic s orbital is (mildly) singular at a point nucleus.
function nucleusStart (orb)

   use O_AtomRSCFData, only: orbital, atomicNumber, lightSpeed

   implicit none

   ! Define the passed parameters and the result.
   type (orbital), intent (in) :: orb
   real (kind=double) :: nucleusStart

   ! Define local variables.
   real (kind=double) :: zOverC   ! z above.
   real (kind=double) :: power    ! g above.
   real (kind=double) :: kappaReal

   zOverC = atomicNumber / lightSpeed

   if (equationKind == kindDirac) then
      kappaReal = real(orb%kappa,double)
      power = sqrt(kappaReal**2 - zOverC**2)
      if (orb%kappa < 0) then
         nucleusStart = zOverC / (kappaReal - power)
      else
         nucleusStart = (kappaReal + power) / zOverC
      endif
   elseif (usesKoellingHarmonPair()) then
      power = sqrt(real(orb%l * (orb%l + 1),double) + 1.0_double &
            & - zOverC**2)
      if (orb%l > 0) then
         nucleusStart = (power - 1.0_double) / zOverC
      else
         nucleusStart = -zOverC / (1.0_double + power)
      endif
   else
      ! Not used for "schroedinger" (see startsAsPower).
      nucleusStart = 0.0_double
   endif

end function nucleusStart


! The rate at which a bound orbital of energy E (negative) decays far from
!   the atom, where the potential has gone to zero: P = exp(-rate r).
!   For "schroedinger" the rate is sqrt(-2E). For the relativistic
!   equations the relation between energy and momentum has a second term,
!   and the rate is sqrt(-2E - E^2/c^2).
function decayRate (energy)

   use O_AtomRSCFData, only: lightSpeed

   implicit none

   ! Define the passed parameters and the result.
   real (kind=double), intent (in) :: energy
   real (kind=double) :: decayRate

   if (equationKind == kindSchroedinger) then
      decayRate = sqrt(-2.0_double * energy)
   else
      decayRate = sqrt(-2.0_double * energy - energy**2 / lightSpeed**2)
   endif

end function decayRate


! The ratio of the second function to P where P decays as exp(-rate r).
!   It follows from the first equation of the pair with P' = -rate P:
!
!!   -rate P = a P + b (second)   so   second / P = (-rate - a) / b
function tailRatio (orb, energy, radius, pot, rate)

   use O_AtomRSCFData, only: orbital

   implicit none

   ! Define the passed parameters and the result.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   real (kind=double), intent (in) :: radius
   real (kind=double), intent (in) :: pot
   real (kind=double), intent (in) :: rate
   real (kind=double) :: tailRatio

   ! Define local variables.
   real (kind=double) :: coeffPP, coeffPS, coeffSP, coeffSS

   call pairCoefficients (orb, energy, radius, pot, coeffPP, coeffPS, &
         & coeffSP, coeffSS)
   tailRatio = (-rate - coeffPP) / coeffPS

end function tailRatio


! The correction to a trial energy, from the mismatch of the two pieces of
!   a trial solution where they are joined.
!
! A trial solution is made of an outward piece (from the nucleus) and an
!   inward piece (from far away), scaled so that P is continuous where
!   they meet, at the turning point. At a wrong energy the second
!   function then has a jump there. A function with such a jump satisfies
!   the equation everywhere except at the join, and its average energy
!   differs from the trial energy by exactly the contribution of the
!   jump. For "schroedinger" the kinetic energy -(1/2) P'' of a P with a
!   kink is a spike at the kink, and the contribution is
!
!!   (1/2) P (P'_out - P'_in) / norm  =  (1/2) P (G_out - G_in) / norm
!
!   (P' and G differ by P/r, which has no jump). In the Dirac equation the
!   kinetic term that acts on P is -c Q', and the same argument gives
!
!!   c P (Q_out - Q_in) / norm
!
!   The Koelling-Harmon pair has the same first equation as "dirac" in
!   the term that matters, and the same result. norm is the integral of
!   joinWeightAt over the (unnormalized) trial solution.
!
!   Adding this number to the trial energy is the classical step of
!   atomic-structure programs (D. R. Hartree, "The Calculation of Atomic
!   Structures", Wiley 1957); near the right energy each step roughly
!   squares the error.
function energyStep (largeAtTurn, secondOut, secondIn, norm)

   use O_AtomRSCFData, only: lightSpeed

   implicit none

   ! Define the passed parameters and the result.
   real (kind=double), intent (in) :: largeAtTurn ! P at the join.
   real (kind=double), intent (in) :: secondOut   ! Second fn, outward piece.
   real (kind=double), intent (in) :: secondIn    ! Second fn, inward piece.
   real (kind=double), intent (in) :: norm
   real (kind=double) :: energyStep

   if (equationKind == kindSchroedinger) then
      energyStep = 0.5_double * largeAtTurn * (secondOut - secondIn) / norm
   else
      energyStep = lightSpeed * largeAtTurn * (secondOut - secondIn) / norm
   endif

end function energyStep


! The right-hand sides of the four equations at one radius, as a matrix:
!   with y = (P, F, G, U), dy/dr = matrix y. The formulas are at the head
!   of the module, under "THE FOUR EQUATIONS".
subroutine fourCoefficients (orb, energy, radius, pot, matrix)

   use O_AtomRSCFData, only: orbital, lightSpeed, abortRun

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy ! The trial energy, E.
   real (kind=double), intent (in) :: radius ! r.
   real (kind=double), intent (in) :: pot    ! V at r.
   real (kind=double), dimension (4,4), intent (out) :: matrix

   ! Define local variables.
   real (kind=double) :: massFactor   ! M at the head of the module.
   real (kind=double) :: angMomSquare ! L = l (l + 1).

   angMomSquare = real(orb%l * (orb%l + 1),double)
   massFactor = 1.0_double + (energy - pot) / (2.0_double * lightSpeed**2)
   if (massFactor <= 0.0_double) then
      call abortRun ("a trial energy lies more than twice the rest " // &
            & "energy of the electron below the potential; the search " // &
            & "for a scalar orbital has failed")
   endif

   matrix(:,:) = 0.0_double

   !! P' = P/r + M G + U
   matrix(1,1) = 1.0_double / radius
   matrix(1,3) = massFactor
   matrix(1,4) = 1.0_double

   !! F' = F/r + G
   matrix(2,2) = 1.0_double / radius
   matrix(2,3) = 1.0_double

   !! G' = -2 (E - V) P + L F / r^2 - G/r
   matrix(3,1) = -2.0_double * (energy - pot)
   matrix(3,2) = angMomSquare / radius**2
   matrix(3,3) = -1.0_double / radius

   !! U' = L P / r^2 - L M F / r^2 - U/r
   matrix(4,1) = angMomSquare / radius**2
   matrix(4,2) = -angMomSquare * massFactor / radius**2
   matrix(4,4) = -1.0_double / radius

end subroutine fourCoefficients


! The two powers of r with which the large part of a "scalar" orbital
!   with l > 0 can rise at a point nucleus.
!
! Close to the nucleus the potential is -Z/r and overwhelms the energy.
!   Putting P = (a number) r^s and F = (a number) r^(s+1) into the two
!   second-order equations at the head of the module gives a condition
!   on s. With L = l (l + 1) and g = (Z/c)^2:
!
!!   q(s) = [ s (s - 1) - L + g ] [ s (s + 1) - L ] - g s = 0
!
!   This has four roots, close to l + 1, l, -l and -(l + 1). The two
!   negative ones belong to solutions that are infinite at the nucleus.
!   The two positive ones both belong to acceptable solutions, and the
!   orbital is a mixture of them that only the join with the outer
!   solutions fixes. (The Schroedinger equation has the one power l + 1.
!   The second is new: it is the regular solution of the equation for F,
!   which the term in V' ties to P.)
!
!   Each root is found by Newton's method from its neighbour l + 1 or l,
!   which takes four or five steps for every Z up to 130.
subroutine fourStartExponents (orb, exponents)

   use O_AtomRSCFData, only: orbital, atomicNumber, lightSpeed, &
         & abortRun, orbitalLabel

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), dimension (2), intent (out) :: exponents

   ! Define local variables.
   integer :: which       ! 1: the root near l + 1. 2: the one near l.
   integer :: newtonStep
   logical :: hasSettled
   real (kind=double) :: angMomSquare  ! L.
   real (kind=double) :: chargeSquared ! g.
   real (kind=double) :: power         ! s.
   real (kind=double) :: firstFactor   ! s (s - 1) - L + g.
   real (kind=double) :: secondFactor  ! s (s + 1) - L.
   real (kind=double) :: change        ! One Newton step: q / q'.

   angMomSquare  = real(orb%l * (orb%l + 1),double)
   chargeSquared = (atomicNumber / lightSpeed)**2

   do which = 1, 2
      power = real(orb%l + 2 - which,double)
      hasSettled = .false.
      do newtonStep = 1, 50
         firstFactor  = power * (power - 1.0_double) - angMomSquare &
               & + chargeSquared
         secondFactor = power * (power + 1.0_double) - angMomSquare
         !! q' = (2s - 1) [s(s+1) - L] + [s(s-1) - L + g] (2s + 1) - g
         change = (firstFactor * secondFactor - chargeSquared * power) &
               & / ((2.0_double * power - 1.0_double) * secondFactor &
               & + firstFactor * (2.0_double * power + 1.0_double) &
               & - chargeSquared)
         power = power - change
         if (abs(change) < 1.0e-14_double) then
            hasSettled = .true.
            exit
         endif
      enddo
      if (.not. hasSettled) then
         call abortRun ("the behaviour of orbital " // &
               & trim(orbitalLabel(orb)) // " at the nucleus was not " // &
               & "found (scalar equation)")
      endif
      exponents(which) = power
   enddo

end subroutine fourStartExponents


! The four functions of the solution that rises as r^s at the nucleus, at
!   the small radius where the integration is started, all divided by
!   that radius to the power s so that none is a very large or a very
!   small number.
!
!   F is given the fixed size, F = r^(s+1), and P = a r^s follows from the
!   equation for F close to the nucleus, where E - V is Z/r:
!
!!   [ s (s + 1) - L ] r^(s-1) = -2 Z a r^(s-1)
!!   a = -[ s (s + 1) - L ] / (2 Z)
!
!   (It is F and not P that is fixed because, for the power close to l,
!   a is small: that solution is nearly all F.) Then G = F' - F/r
!   = s r^s; and U = P' - P/r - M G with M = Z / (2 c^2 r), which is all
!   of M this close to the nucleus, is
!
!!   U = [ a (s - 1) - Z s / (2 c^2) ] r^(s-1)
subroutine fourStart (orb, power, innerRadius, values)

   use O_AtomRSCFData, only: orbital, atomicNumber, lightSpeed

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: power       ! s.
   real (kind=double), intent (in) :: innerRadius ! Where it is wanted.
   real (kind=double), dimension (4), intent (out) :: values ! P, F, G, U.

   ! Define local variables.
   real (kind=double) :: largeSize ! a above.

   largeSize = -(power * (power + 1.0_double) &
         & - real(orb%l * (orb%l + 1),double)) / (2.0_double * atomicNumber)

   values(1) = largeSize
   values(2) = innerRadius
   values(3) = power
   values(4) = (largeSize * (power - 1.0_double) &
         & - atomicNumber * power / (2.0_double * lightSpeed**2)) &
         & / innerRadius

end subroutine fourStart


! One of the two solutions of the four equations that die away far from
!   the atom, where the potential has gone to zero, at one radius.
!
!!   which = 1   The orbital's own tail: P = exp(-k r) with k the decay
!!               rate, and F in step with it. From F'' = -2 E P far out,
!!               F = -2 E P / k^2.
!!   which = 2   P = 0 and F = r^(-l): the solution of F'' = L F / r^2
!!               that falls, which the equations allow beside the first.
!
!   G and U follow from their definitions. Both solutions are scaled to 1
!   at the outer radius, where the inward integration starts.
subroutine fourTail (orb, energy, which, radius, outerRadius, pot, values)

   use O_AtomRSCFData, only: orbital, lightSpeed

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: which
   real (kind=double), intent (in) :: radius
   real (kind=double), intent (in) :: outerRadius ! Practical infinity.
   real (kind=double), intent (in) :: pot         ! V at radius.
   real (kind=double), dimension (4), intent (out) :: values ! P, F, G, U.

   ! Define local variables.
   real (kind=double) :: rate       ! k.
   real (kind=double) :: massFactor ! M.

   massFactor = 1.0_double + (energy - pot) / (2.0_double * lightSpeed**2)

   if (which == 1) then
      rate = decayRate(energy)
      values(1) = exp(-rate * (radius - outerRadius))
      values(2) = -2.0_double * energy * values(1) / rate**2
      values(3) = -rate * values(2) - values(2) / radius
      values(4) = -rate * values(1) - values(1) / radius &
            & - massFactor * values(3)
   else
      values(1) = 0.0_double
      values(2) = (radius / outerRadius)**(-orb%l)
      values(3) = -real(orb%l + 1,double) * values(2) / radius
      values(4) = -massFactor * values(3)
   endif

end subroutine fourTail


! The share of a "scalar" orbital that is in its small part, as a
!   fraction of the whole electron, for an orbital whose P^2 integrates to
!   one.
!
!   The small part is made from F, and the integral of its square is
!
!!   S = (1 / 4c^2) integral of [ G^2 + L F^2 / r^2 ] dr
!
!   (the kinetic energy of F, over 2 c^2). The whole electron is then
!   1 + S, of which the small part is S / (1 + S). basisContract records
!   the same quantity as small_weight. It is reported and not counted:
!   the density of a scalar atom is made from P^2 alone.
!
!   The orbital holds G as secondFn = G / (2c), so the first term is the
!   integral of secondFn^2.
function smallShare (orb)

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData, only: orbital, lightSpeed
   use O_AtomGrid, only: gridIntegral

   implicit none

   ! Define the passed parameters and the result.
   type (orbital), intent (in) :: orb
   real (kind=double) :: smallShare

   ! Define local variables.
   integer :: i
   real (kind=double) :: smallNorm ! S above.
   real (kind=double), allocatable, dimension (:) :: integrand

   allocate (integrand(numRadialPoints))
   integrand(1) = 0.0_double
   do i = 2, numRadialPoints
      integrand(i) = orb%secondFn(i)**2 &
            & + real(orb%l * (orb%l + 1),double) * orb%pseudoFn(i)**2 &
            & / (2.0_double * lightSpeed * radialPoints(i))**2
   enddo
   smallNorm = gridIntegral(integrand)
   deallocate (integrand)

   smallShare = smallNorm / (1.0_double + smallNorm)

end function smallShare


end module O_AtomRadialEq
