!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! The matrices of one block of the atom's equation (PSEUDOCODE 51.7).
!
! A block is one orbital angular momentum l together with one value of the
!   Dirac quantum number kappa (which fixes j). The functions of the block
!   are built from the N Gaussian exponents that the element's list assigns
!   to this l: for each exponent a_m one large-component function P_m and
!   one small-component function F_m derived from it (module
!   O_RadialTerms; DESIGN 25.3).
!
! Six N x N matrices are returned, each an integral over r from zero to
!   infinity (DESIGN 25.4):
!
!!    S(m,n)  = integral of  P_m P_n                  overlap
!!    T(m,n)  = (1/2) integral of  F_m F_n            kinetic energy
!!    V(m,n)  = integral of  P_m V(r) P_n             potential
!!    W(m,n)  = integral of  F_m V(r) F_n             potential between
!!                                                    small functions
!!    RL(m,n) = integral of  P_m r P_n                r between large
!!    RS(m,n) = integral of  F_m r F_n                r between small
!
!   with the potential of the atom (DESIGN 25.5)
!
!!    V(r) = -Z exp(-alpha_nuc r^2) / r  +  sum over k of
!!           potCoeffs(k) exp(-potAlphas(k) r^2)
!
! That T is the kinetic energy may not be obvious. With P = r R, the
!   kinetic energy of the Schroedinger equation between two functions of
!   angular momentum l is
!
!!    (1/2) integral of [ dP_m/dr dP_n/dr + l(l+1) P_m P_n / r^2 ] dr
!
!   and multiplying out F_m F_n = (dP_m/dr + kappa P_m/r)(dP_n/dr + kappa
!   P_n/r) and integrating the cross term by parts gives exactly that,
!   with kappa (kappa + 1) in place of l (l + 1). The two are equal for
!   both values of kappa that belong to l, so T is the Schroedinger
!   kinetic energy and is the same for both j. W is the only matrix that
!   differs between the two j of one l.
!
! Every function is scaled by norm(m), chosen so that each large-component
!   function holds exactly one electron (S has ones on its diagonal). An
!   exponent list runs over six orders of magnitude, and without this the
!   matrix entries would too. The small-component function of m is scaled
!   by the same norm(m), so that it remains the function kinetic balance
!   derives from the scaled P_m.
module O_ContractMatrices

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: blockMatrices

contains


! Build the six matrices of the block (orbitalAngMom, kappa).
!
! Inputs:
!   orbitalAngMom  l of the block, 0 to 3.
!   kappa          The Dirac quantum number of the block.
!   numGaussians   N, the number of exponents this l uses.
!   blockAlphas    Those N exponents, in increasing order.
! Outputs:
!   norm           The scale factor of each exponent's functions.
!   overlap, kinetic, potential, smallPotential, largeRadius, smallRadius
!                  S, T, V, W, RL, RS as defined at the head of the module.
subroutine blockMatrices (orbitalAngMom, kappa, numGaussians, blockAlphas, &
      & norm, overlap, kinetic, potential, smallPotential, largeRadius, &
      & smallRadius)

   ! Import the necessary modules.
   use O_Kinds
   use O_RadialTerms, only: maxNumTerms, largeTerms, smallTerms, &
         & termIntegral
   use O_ContractData, only: atomicNumber, nuclearAlpha, numPotGaussians, &
         & potCoeffs, potAlphas

   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: orbitalAngMom
   integer, intent (in) :: kappa
   integer, intent (in) :: numGaussians
   real (kind=double), dimension (numGaussians), intent (in) :: blockAlphas
   real (kind=double), dimension (numGaussians), intent (out) :: norm
   real (kind=double), dimension (numGaussians,numGaussians), &
         & intent (out) :: overlap, kinetic, potential, smallPotential, &
         & largeRadius, smallRadius

   ! Define local variables.
   integer :: row, column    ! m and n of the formulas above.
   integer :: potTerm        ! k, a Gaussian of the fitted potential.
   real (kind=double) :: scale ! norm(m) * norm(n).

   ! The term lists of every function of the block. The large-component
   !   list is the same for every exponent (the exponent appears only in
   !   the Gaussian); the small-component list is not.
   integer :: numLarge
   real (kind=double), dimension (maxNumTerms) :: largeCoeffs
   integer, dimension (maxNumTerms) :: largePowers
   integer, dimension (numGaussians) :: numSmall
   real (kind=double), dimension (maxNumTerms,numGaussians) :: smallCoeffs
   integer, dimension (maxNumTerms,numGaussians) :: smallPowers

   ! Build the term lists and the scale factor of each exponent.
   call largeTerms (orbitalAngMom, numLarge, largeCoeffs, largePowers)
   do row = 1, numGaussians
      call smallTerms (orbitalAngMom, kappa, blockAlphas(row), &
            & numSmall(row), smallCoeffs(:,row), smallPowers(:,row))

      ! One over the square root of the integral of P_m squared.
      norm(row) = 1.0_double / sqrt(termIntegral(numLarge, largeCoeffs, &
            & largePowers, blockAlphas(row), numLarge, largeCoeffs, &
            & largePowers, blockAlphas(row), 1.0_double, 0, 0.0_double))
   enddo

   ! Fill the matrices. Each is symmetric, and both halves are filled so
   !   that later routines need not know which half holds the numbers.
   do column = 1, numGaussians
      do row = 1, numGaussians

         scale = norm(row) * norm(column)

         ! Overlap: weight 1.
         overlap(row,column) = scale * termIntegral(numLarge, &
               & largeCoeffs, largePowers, blockAlphas(row), numLarge, &
               & largeCoeffs, largePowers, blockAlphas(column), &
               & 1.0_double, 0, 0.0_double)

         ! Kinetic energy: half the plain integral of F_m F_n.
         kinetic(row,column) = scale * 0.5_double * termIntegral( &
               & numSmall(row), smallCoeffs(:,row), smallPowers(:,row), &
               & blockAlphas(row), numSmall(column), &
               & smallCoeffs(:,column), smallPowers(:,column), &
               & blockAlphas(column), 1.0_double, 0, 0.0_double)

         ! The mean radius: weight r.
         largeRadius(row,column) = scale * termIntegral(numLarge, &
               & largeCoeffs, largePowers, blockAlphas(row), numLarge, &
               & largeCoeffs, largePowers, blockAlphas(column), &
               & 1.0_double, 1, 0.0_double)
         smallRadius(row,column) = scale * termIntegral( &
               & numSmall(row), smallCoeffs(:,row), smallPowers(:,row), &
               & blockAlphas(row), numSmall(column), &
               & smallCoeffs(:,column), smallPowers(:,column), &
               & blockAlphas(column), 1.0_double, 1, 0.0_double)

         ! The nuclear term of the potential: weight -Z exp(-alpha_nuc
         !   r^2) / r, that is, a coefficient of -Z and a power of -1.
         potential(row,column) = scale * termIntegral(numLarge, &
               & largeCoeffs, largePowers, blockAlphas(row), numLarge, &
               & largeCoeffs, largePowers, blockAlphas(column), &
               & -atomicNumber, -1, nuclearAlpha)
         smallPotential(row,column) = scale * termIntegral( &
               & numSmall(row), smallCoeffs(:,row), smallPowers(:,row), &
               & blockAlphas(row), numSmall(column), &
               & smallCoeffs(:,column), smallPowers(:,column), &
               & blockAlphas(column), -atomicNumber, -1, nuclearAlpha)

         ! The Gaussians of the fitted potential, one weight each.
         do potTerm = 1, numPotGaussians
            potential(row,column) = potential(row,column) + scale * &
                  & termIntegral(numLarge, largeCoeffs, largePowers, &
                  & blockAlphas(row), numLarge, largeCoeffs, largePowers, &
                  & blockAlphas(column), potCoeffs(potTerm), 0, &
                  & potAlphas(potTerm))
            smallPotential(row,column) = smallPotential(row,column) + &
                  & scale * termIntegral(numSmall(row), &
                  & smallCoeffs(:,row), smallPowers(:,row), &
                  & blockAlphas(row), numSmall(column), &
                  & smallCoeffs(:,column), smallPowers(:,column), &
                  & blockAlphas(column), potCoeffs(potTerm), 0, &
                  & potAlphas(potTerm))
         enddo
      enddo
   enddo

end subroutine blockMatrices


end module O_ContractMatrices
