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
!   the two differ in the fourth order of Z/c; in this file "scalar" is
!   then served by the Koelling-Harmon pair as well. (PSEUDOCODE 54.20
!   gives the l > 0 orbitals of "scalar" a second stage that solves the
!   averaged equation itself; it is not coded yet.)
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


end module O_AtomRadialEq
