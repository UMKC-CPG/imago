!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! Radial functions held as short lists of terms, and their integrals.
!
! A radial function is written P(r) = r R(r), so that P(r)^2 dr is the
!   probability of finding the electron between r and r + dr. Every
!   function in this module has the form
!
!!    (sum over terms of  coeff * r^power)  *  exp(-alpha r^2)
!
!   and is stored as the list of its (coeff, power) pairs together with
!   the one exponent alpha. No function here has more than two terms.
!
! Two kinds of function are built (DESIGN 25.3), both from one Gaussian
!   exponent alpha and one orbital angular momentum l:
!
!   The LARGE-component function, used by the Schroedinger equation and for
!     the large component of the Dirac equation:
!
!!      P(r) = r^(l+1) exp(-alpha r^2)                          (one term)
!
!   The SMALL-component function, used for the small component of the
!     Dirac equation. It is not chosen freely. The Dirac equation itself
!     says that, for a slowly moving electron, the small component is
!     proportional to dP/dr + (kappa/r) P, where kappa is the quantum
!     number that carries l and j together (module O_AtomicLabels). A set
!     of small-component functions that cannot represent that derivative
!     lets a calculation fall to energies far below the true ones. So each
!     small-component function is DERIVED from one large-component
!     function by exactly that rule, which is called kinetic balance:
!
!!      F(r) = dP/dr + (kappa/r) P
!!           = [ (l + 1 + kappa) r^l  -  2 alpha r^(l+2) ] exp(-alpha r^2)
!
!     For j = l + 1/2, kappa = -(l+1) and the first term vanishes, leaving
!     one term. For j = l - 1/2, kappa = l and both terms are present.
!
! An integral between two such functions with a "weight" between them,
!
!!    integral of  f1(r) * [ weightCoeff r^weightPower
!!                           exp(-weightAlpha r^2) ] * f2(r)  dr
!
!   is the sum, over every pair of terms, of the product of the numbers
!   times one Gaussian moment (module O_RadialMoments): the powers of r add
!   and the exponents add. That single loop, termIntegral, produces every
!   matrix element of the atom. The weights the programs use are:
!
!!    purpose                    weightCoeff   weightPower   weightAlpha
!!    overlap, kinetic energy    1             0             0
!!    one Gaussian of V          its coeff     0             its exponent
!!    nuclear term of V          -Z            -1            alpha_nuc
!!    mean radius                1             +1            0
!
! DESIGN 25.6 gives the reasoning; PSEUDOCODE 51.4 specifies the routines.
module O_RadialTerms

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: maxNumTerms, largeTerms, smallTerms, termIntegral, &
         & evaluateTerms

   ! The largest number of terms any function of this module has.
   integer, parameter :: maxNumTerms = 2

contains


! Return the term list of the large-component function for orbital angular
!   momentum l:  P(r) = r^(l+1) exp(-alpha r^2).  The exponent is not
!   needed to build the list, because it appears only in the Gaussian.
subroutine largeTerms (orbitalAngMom, numTerms, termCoeffs, termPowers)

   ! Import the necessary modules.
   use O_Kinds

   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: orbitalAngMom
   integer, intent (out) :: numTerms
   real (kind=double), dimension (maxNumTerms), intent (out) :: termCoeffs
   integer, dimension (maxNumTerms), intent (out) :: termPowers

   termCoeffs(:) = 0.0_double
   termPowers(:) = 0

   numTerms = 1
   termCoeffs(1) = 1.0_double
   termPowers(1) = orbitalAngMom + 1

end subroutine largeTerms


! Return the term list of the small-component function that kinetic
!   balance derives from the large-component function of the same l and
!   exponent:
!
!!    F(r) = (l + 1 + kappa) r^l  -  2 alpha r^(l+2),  times the Gaussian.
!
! The first term is left out when its coefficient is zero (j = l + 1/2), so
!   that no integral is ever asked for a term that contributes nothing.
!   That matters for an s orbital with the nuclear weight: the term would
!   carry the power r^0, and r^0 * r^0 / r has no integral.
subroutine smallTerms (orbitalAngMom, kappa, alpha, numTerms, termCoeffs, &
      & termPowers)

   ! Import the necessary modules.
   use O_Kinds

   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: orbitalAngMom
   integer, intent (in) :: kappa
   real (kind=double), intent (in) :: alpha
   integer, intent (out) :: numTerms
   real (kind=double), dimension (maxNumTerms), intent (out) :: termCoeffs
   integer, dimension (maxNumTerms), intent (out) :: termPowers

   termCoeffs(:) = 0.0_double
   termPowers(:) = 0
   numTerms = 0

   ! The term (l + 1 + kappa) r^l, present only for j = l - 1/2.
   if (orbitalAngMom + 1 + kappa /= 0) then
      numTerms = numTerms + 1
      termCoeffs(numTerms) = real(orbitalAngMom + 1 + kappa,double)
      termPowers(numTerms) = orbitalAngMom
   endif

   ! The term -2 alpha r^(l+2), always present. It comes from the
   !   derivative of the Gaussian.
   numTerms = numTerms + 1
   termCoeffs(numTerms) = -2.0_double * alpha
   termPowers(numTerms) = orbitalAngMom + 2

end subroutine smallTerms


! Return the integral over r, from zero to infinity, of
!
!!    f1(r) * weightCoeff * r^weightPower * exp(-weightAlpha r^2) * f2(r)
!
!   where f1 and f2 are given by their term lists and exponents.
function termIntegral (numTerms1, termCoeffs1, termPowers1, alpha1, &
      & numTerms2, termCoeffs2, termPowers2, alpha2, &
      & weightCoeff, weightPower, weightAlpha)

   ! Import the necessary modules.
   use O_Kinds
   use O_RadialMoments, only: gaussMoment

   implicit none

   ! Define the passed parameters and the result.
   integer, intent (in) :: numTerms1, numTerms2
   real (kind=double), dimension (maxNumTerms), intent (in) :: termCoeffs1
   real (kind=double), dimension (maxNumTerms), intent (in) :: termCoeffs2
   integer, dimension (maxNumTerms), intent (in) :: termPowers1
   integer, dimension (maxNumTerms), intent (in) :: termPowers2
   real (kind=double), intent (in) :: alpha1, alpha2
   real (kind=double), intent (in) :: weightCoeff
   integer, intent (in) :: weightPower
   real (kind=double), intent (in) :: weightAlpha
   real (kind=double) :: termIntegral

   ! Define local variables.
   integer :: term1, term2 ! Loop indices over the terms of f1 and f2.

   termIntegral = 0.0_double

   ! Each pair of terms gives one Gaussian moment: the three numbers in
   !   front multiply, the three powers of r add, and the three exponents
   !   add.
   do term1 = 1, numTerms1
      do term2 = 1, numTerms2
         termIntegral = termIntegral + &
               & termCoeffs1(term1) * termCoeffs2(term2) * weightCoeff * &
               & gaussMoment(termPowers1(term1) + termPowers2(term2) + &
               & weightPower, alpha1 + alpha2 + weightAlpha)
      enddo
   enddo

end function termIntegral


! Return the value at one radius of a function given by its term list and
!   exponent. The programs that build matrices never need this; it exists
!   so that a test can integrate the same functions numerically and
!   compare with termIntegral.
function evaluateTerms (numTerms, termCoeffs, termPowers, alpha, radius)

   ! Import the necessary modules.
   use O_Kinds

   implicit none

   ! Define the passed parameters and the result.
   integer, intent (in) :: numTerms
   real (kind=double), dimension (maxNumTerms), intent (in) :: termCoeffs
   integer, dimension (maxNumTerms), intent (in) :: termPowers
   real (kind=double), intent (in) :: alpha
   real (kind=double), intent (in) :: radius
   real (kind=double) :: evaluateTerms

   ! Define local variables.
   integer :: term

   evaluateTerms = 0.0_double
   do term = 1, numTerms
      evaluateTerms = evaluateTerms + &
            & termCoeffs(term) * radius**termPowers(term)
   enddo
   evaluateTerms = evaluateTerms * exp(-alpha * radius * radius)

end function evaluateTerms


end module O_RadialTerms
