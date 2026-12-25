!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! Finishing one solution of a block (PSEUDOCODE 51.9).
!
! The solver returns, for each orbital, the coefficients A of the large
!   component and B of the small component on the scaled functions of the
!   block. This module turns those into the record that the rest of the
!   program uses: it fixes the sign, computes the mean radius and the share
!   of the electron held by the small component, and converts the
!   coefficients to the forms that are written to the output files.
module O_ContractResults

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: finishSolution

contains


! Fill one solution record.
!
! Inputs:
!   orbitalAngMom   l of the block, 0 to 3.
!   kappaLabel      kappa of the block, or 0 if the equation has no j.
!   orbitalIndex    Place of this solution among the kept solutions of its
!                   block, in order of energy, starting at 1.
!   energy          Its energy in Hartree.
!   numGaussians    N, the number of exponents the block uses.
!   largePart       A, the N large-component coefficients.
!   smallPart       B, the N small-component coefficients (all zero for
!                   the Schroedinger equation).
!   norm            The scale factor of each exponent's functions.
!   overlap, kinetic, largeRadius, smallRadius
!                   S, T, RL and RS of the block (O_ContractMatrices).
! Output:
!   solution        The finished record.
subroutine finishSolution (orbitalAngMom, kappaLabel, orbitalIndex, energy, &
      & numGaussians, largePart, smallPart, norm, overlap, kinetic, &
      & largeRadius, smallRadius, solution)

   ! Import the necessary modules.
   use O_Kinds
   use O_ContractData

   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: orbitalAngMom
   integer, intent (in) :: kappaLabel
   integer, intent (in) :: orbitalIndex
   real (kind=double), intent (in) :: energy
   integer, intent (in) :: numGaussians
   real (kind=double), dimension (numGaussians), intent (in) :: largePart
   real (kind=double), dimension (numGaussians), intent (in) :: smallPart
   real (kind=double), dimension (numGaussians), intent (in) :: norm
   real (kind=double), dimension (numGaussians,numGaussians), &
         & intent (in) :: overlap, kinetic, largeRadius, smallRadius
   type (solutionType), intent (out) :: solution

   ! Define local variables.
   integer :: angMomIndex   ! orbitalAngMom + 1, the index into the arrays.
   integer :: gaussian      ! Index into the full exponent list.
   integer :: blockPosition ! Index into the exponents this l uses.
   real (kind=double) :: lightSpeedSquared
   real (kind=double) :: largeNorm ! Share of the electron in the large part.
   real (kind=double) :: signFactor
   real (kind=double), dimension (numGaussians) :: largeSigned, smallSigned

   angMomIndex = orbitalAngMom + 1
   lightSpeedSquared = lightSpeed * lightSpeed

   ! ------------------------------------------------------------------
   ! Labels.
   ! ------------------------------------------------------------------
   solution%orbitalAngMom = orbitalAngMom
   solution%kappa = kappaLabel
   solution%energy = energy

   ! The lowest solution of angular momentum l is the 1s, 2p, 3d or 4f
   !   orbital, so the principal quantum number is the place in the order
   !   of energy plus l.
   solution%principalQN = orbitalIndex + orbitalAngMom

   ! The first numCoreOrbitals solutions of an l are core orbitals; the
   !   rest are valence orbitals, each tagged with the smallest basis that
   !   contains it.
   if (orbitalIndex <= numCoreOrbitals(angMomIndex)) then
      solution%role = 0
   else
      solution%role = &
            & basisID(orbitalIndex - numCoreOrbitals(angMomIndex), &
            & angMomIndex)
   endif

   ! ------------------------------------------------------------------
   ! The sign. An eigenvalue routine returns each solution with an
   !   arbitrary overall sign. Here it is fixed so that the function is
   !   positive next to the nucleus. As r goes to zero every Gaussian
   !   goes to 1, so P(r) / r^(l+1) goes to the plain sum of the
   !   coefficients on the unscaled functions, and that sum is made
   !   positive. It is never small for a solution of the atom, so the
   !   choice does not hang on rounding. (The coefficient of the smallest
   !   exponent would not do: for a core orbital, which has died away long
   !   before that Gaussian matters, it is a number near 1e-6 whose sign
   !   is noise.) The small component takes the same sign change, because
   !   the two components belong to one solution.
   ! ------------------------------------------------------------------
   if (dot_product(largePart, norm) < 0.0_double) then
      signFactor = -1.0_double
   else
      signFactor = 1.0_double
   endif
   largeSigned(:) = signFactor * largePart(:)
   smallSigned(:) = signFactor * smallPart(:)

   ! ------------------------------------------------------------------
   ! Norm, small-component weight and mean radius (DESIGN 25.4). The
   !   small component is (1/2c) times the sum of B_m F_m, so an integral
   !   of its square carries 1/(4 c^2); and the integral of F_m F_n is
   !   2 T(m,n), which is why the weight has 2 c^2 below it and not 4 c^2.
   ! ------------------------------------------------------------------
   largeNorm = dot_product(largeSigned, matmul(overlap, largeSigned))
   solution%smallWeight = &
         & dot_product(smallSigned, matmul(kinetic, smallSigned)) / &
         & (2.0_double * lightSpeedSquared)
   solution%meanRadius = &
         & dot_product(largeSigned, matmul(largeRadius, largeSigned)) + &
         & dot_product(smallSigned, matmul(smallRadius, smallSigned)) / &
         & (4.0_double * lightSpeedSquared)

   ! The mean radius of the large component alone. largeNorm is the
   !   large component's share of the one electron, and dividing by it
   !   makes this the mean of r over a distribution of one electron,
   !   which is what a mean radius is.
   solution%meanRadiusLarge = &
         & dot_product(largeSigned, matmul(largeRadius, largeSigned)) / &
         & largeNorm

   ! ------------------------------------------------------------------
   ! Coefficients for the output files. Each is spread onto the positions
   !   of the full exponent list, with a zero wherever this l does not use
   !   an exponent, so that coefficient number i always belongs to
   !   exponent number i.
   !
   !   Multiplying by norm(m) converts a coefficient on the scaled
   !   function into a coefficient on the plain function of DESIGN 25.3.
   !   For the basis file the large component is, in addition, scaled up
   !   to hold one whole electron by itself: the engine has no small
   !   component, and a basis function must be normalized.
   ! ------------------------------------------------------------------
   allocate (solution%largeCoeffs(maxNumBasisGaussians))
   allocate (solution%smallCoeffs(maxNumBasisGaussians))
   allocate (solution%fileCoeffs(maxNumBasisGaussians))
   solution%largeCoeffs(:) = 0.0_double
   solution%smallCoeffs(:) = 0.0_double
   solution%fileCoeffs(:) = 0.0_double

   blockPosition = 0
   do gaussian = 1, maxNumBasisGaussians
      if (selectGaussians(gaussian,angMomIndex) == 1) then
         blockPosition = blockPosition + 1
         solution%largeCoeffs(gaussian) = &
               & largeSigned(blockPosition) * norm(blockPosition)
         solution%smallCoeffs(gaussian) = &
               & smallSigned(blockPosition) * norm(blockPosition)
         solution%fileCoeffs(gaussian) = &
               & largeSigned(blockPosition) * norm(blockPosition) / &
               & sqrt(largeNorm)
      endif
   enddo

end subroutine finishSolution


end module O_ContractResults
