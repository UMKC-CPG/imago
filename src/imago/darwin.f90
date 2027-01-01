!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The Darwin correction of the scalar-relativistic (Pauli) Hamiltonian, for
!   one potential type (DESIGN 16.4 to 16.6; PSEUDOCODE 42.5).
!
! WHAT THE DARWIN TERM IS
!
! Expanding the Dirac equation to first order in 1/c^2 and discarding the
!   spin-orbit term leaves the ordinary Hamiltonian plus two corrections. In
!   Hartree atomic units, with pf = alpha^2/8 (the constant pauliPrefactor):
!
!!    H = -(1/2) del^2 + V  -  pf * del^4  +  pf * del^2 V
!
!   The third term is the mass-velocity term, an integral computed elsewhere
!   (massVel2CIntg). The fourth is the Darwin term. It arises because a
!   relativistic electron samples the potential over a small neighbourhood
!   and not at a point. It is a function of position, not an operator that
!   differentiates the wave function, so it is simply an addition to the
!   potential. This module computes that addition.
!
! THREE THINGS THAT ARE EASY TO GET WRONG
!
! 1. THE SIGN IS PLUS, AND V IS THE POTENTIAL *ENERGY* OF THE ELECTRON.
!    The paper this follows (Zhong XF, Xu YN, Ching WY, "Orthogonalized
!    linear combinations of atomic orbitals. IV. Inclusion of relativistic
!    corrections", Phys. Rev. B 41, 10545 (1990)) writes the term in its
!    Eq. 3 as  -(e hbar^2 / 8 m^2 c^2) del.del(phi)  for the scalar
!    potential phi. The potential energy of an electron is -e*phi, which
!    turns that minus into a plus. The paper then changes to the potential
!    energy without saying so, and its Eq. 15 keeps the minus while also
!    writing -Z/r; as printed that equation is false. Eq. 2.43 of the
!    dissertation that documents the OLCAO implementation (Alsharef, UMKC,
!    2024) applies the minus to the potential energy. NEITHER EQUATION IS
!    TO BE FOLLOWED LITERALLY. See DESIGN 16.4.
!
! 2. THE OPERATOR IS THE LAPLACIAN, not the second derivative with respect
!    to r. For a function of r alone they differ by (2/r) d/dr. For one
!    Gaussian C*exp(-a r^2):
!
!!      Laplacian:                 2 C a (2 a r^2 - 3) exp(-a r^2)
!!      radial second derivative:  2 C a (2 a r^2 - 1) exp(-a r^2)
!
! 3. THE ELECTRON DENSITY IN THE COULOMB PART IS THE TOTAL DENSITY: core
!    plus valence, both spin directions. The electrostatic potential that
!    an electron feels does not depend on that electron's own spin.
!
! THE THREE PARTS
!
! The potential energy is separated into three parts and the Laplacian is
!   taken of each (Zhong et al., Eqs. 13 to 15, with the signs corrected):
!
!!    V = V_nuclear + V_Coulomb + V_exchange-correlation
!!
!!    del^2 V_nuclear  = del^2 (-Z/r) = +4 pi Z delta(r)
!!    del^2 V_Coulomb                 = -4 pi rho(r)       (Poisson)
!!    del^2 V_exchange-correlation    =  no closed form
!
! The reason for the separation is that the first two parts need no
!   differentiation of a fitted function at all: the nuclear part is known
!   exactly and the Coulomb part follows from the charge density through
!   Poisson's equation. Only the exchange-correlation part, which is the
!   smallest of the three, has to be obtained from the fitted potential.
!
! HOW THE RESULT IS REPRESENTED
!
! In this program the potential about each site of a potential type is a
!   sum of Gaussians with fixed exponents, sum_j C_j exp(-a_j r^2), and the
!   fitted electron density is a sum over the same Gaussians. Each routine
!   below returns its part of the Darwin term as coefficients on those same
!   Gaussians, so that the caller can add them to the potential coefficients
!   and the integrals the program already holds carry the term into the
!   Hamiltonian. No new integrals over the basis functions are needed.
!
! Every routine here works on ONE potential type and is handed everything
!   it needs as arguments. The module holds no data and reads nothing from
!   the rest of the program. That is deliberate: it lets a test program
!   (darwinTest, in the auxiliary directory) exercise this arithmetic with
!   no crystal, no files and no self-consistent cycle.
!
!****************************************************************************
module O_Darwin

   ! Import necessary modules.
   use O_Kinds
   use O_MathSubs, only: threeHalvesPower

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access.
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


! The nuclear part of the Darwin correction for one potential type.
!
! The Laplacian of the nuclear potential energy -Z/r is 4 pi Z times a delta
!   function at the nucleus, so this part is positive and is felt only by
!   states that are nonzero at the nucleus (s-like states). It is the
!   largest part by far and competes directly with the mass-velocity term,
!   which is always negative.
!
! A delta function cannot be written as a sum of the type's Gaussians. It is
!   replaced by the sharpest Gaussian the type owns, scaled to have unit
!   volume: (aMax/pi)^(3/2) * exp(-aMax r^2), with aMax the largest exponent
!   of the type. Every other coefficient is zero.
!
! THIS GAUSSIAN IS A STAND-IN FOR THE DELTA FUNCTION, NOT THE DELTA FUNCTION
!   ITSELF, AND THE DIFFERENCE IS NOT ZERO. Between two s-type primitive
!   Gaussians with exponents a and b on this site the stand-in gives
!   (aMax / (aMax + a + b))**1.5 where the delta function gives 1. The exact
!   alternative is to add Z * phi_i(R) * phi_j(R) to the Hamiltonian for
!   every nucleus R, which needs an integral stage of its own. The stand-in
!   is used by deliberate choice (DESIGN 16.5 and 16.15), and its error is
!   to be measured element by element (DESIGN 16.13, check 3) before the
!   exact form is considered.
subroutine darwinNuclearPart (numTerms, alphas, nucCharge, darwinNuc)

   ! Import necessary modules.
   use O_Constants, only: pi, pauliPrefactor

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: numTerms ! Number of Gaussians of this type.
   real (kind=double), dimension (numTerms), intent (in) :: alphas ! The
         !   exponents of the type's Gaussians in increasing order, so that
         !   alphas(numTerms) is the largest (the sharpest Gaussian).
   real (kind=double), intent (in) :: nucCharge ! The charge Z of ONE
         !   nucleus of this type. It is not multiplied by the number of
         !   sites of the type, because the coefficients returned describe
         !   one site.
   real (kind=double), dimension (numTerms), intent (out) :: darwinNuc
         !   The nuclear part of the Darwin correction, as coefficients on
         !   the type's Gaussians.

   ! Every term is zero except the one for the sharpest Gaussian.
   darwinNuc(:) = 0.0_double

   ! The factor (aMax/pi)^(3/2) gives the Gaussian unit volume, which is the
   !   one property of the delta function that the stand-in keeps exactly.
   darwinNuc(numTerms) = pauliPrefactor * 4.0_double * pi * nucCharge &
         & * threeHalvesPower(alphas(numTerms) / pi)

end subroutine darwinNuclearPart


! The Coulomb part of the Darwin correction for one potential type.
!
! The potential energy of an electron in the field of an electron density
!   rho obeys Poisson's equation, del^2 V_Coulomb = -4 pi rho, so this part
!   is simply -pauliPrefactor * 4 pi times the density. The fitted density
!   is a sum over the same Gaussians as the potential, so the result is
!   exact in that representation: each coefficient of the density gives one
!   coefficient of the correction, with no fit and no grid.
!
! The sign is negative for a positive density: electrons near the nucleus
!   partly cancel the positive nuclear part, as their charge partly screens
!   the nucleus.
!
! The caller uses this routine twice, once for the core density and once for
!   the valence density, because the total energy counts the two differently
!   (DESIGN 16.7): the valence electrons did not produce the core's part, so
!   it is counted in full, but they did produce their own, so it is counted
!   by half. Both enter the potential at full weight.
subroutine darwinCoulombPart (numTerms, rhoCoeffs, darwinCoul)

   ! Import necessary modules.
   use O_Constants, only: pi, pauliPrefactor

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: numTerms ! Number of Gaussians of this type.
   real (kind=double), dimension (numTerms), intent (in) :: rhoCoeffs
         !   Coefficients of the fitted electron NUMBER density about one
         !   site of the type (positive where there are electrons).
   real (kind=double), dimension (numTerms), intent (out) :: darwinCoul
         !   This density's part of the Darwin correction, as coefficients
         !   on the type's Gaussians.

   darwinCoul(:) = - pauliPrefactor * 4.0_double * pi * rhoCoeffs(:)

end subroutine darwinCoulombPart


! The exchange-correlation part of the Darwin correction for one potential
!   type and one spin direction, with a measure of how faithfully it was
!   obtained.
!
! THE PROBLEM. The exchange-correlation potential about a site is stored as
!   sum_j C_j exp(-a_j r^2). Its Laplacian is known term by term,
!
!!    sum_j  2 C_j a_j (2 a_j r^2 - 3) exp(-a_j r^2)
!
!   but a Gaussian multiplied by r^2 is not one of the type's Gaussians, so
!   the Laplacian cannot be written into the coefficient list directly. We
!   need the coefficients d_i whose sum of Gaussians comes closest to it.
!
! THE METHOD. "Closest" is defined as the smallest squared difference
!   integrated over all space. Setting the derivative of that integral with
!   respect to each d_i to zero gives one linear equation per Gaussian:
!
!!    sum_j S_ij d_j  =  sum_j L_ij C_j
!!
!!    S_ij = integral of exp(-a_i r^2) * exp(-a_j r^2)
!!         = (pi / (a_i + a_j))^(3/2)
!!
!!    L_ij = integral of exp(-a_i r^2) * Laplacian of exp(-a_j r^2)
!!         = -6 a_i a_j / (a_i + a_j) * S_ij
!
!   Both integrals are standard results for Gaussians, so every number in
!   the equations is computed directly from the exponents. Nothing is
!   evaluated on a grid of points.
!
! WHY THE OSCILLATIONS NEAR THE NUCLEUS DO NOT MISLEAD THIS. The fitted
!   potential has very small oscillations close to the nucleus, an artifact
!   of building a smooth function from narrow Gaussians. Two derivatives
!   magnify them enormously, so the Laplacian evaluated point by point near
!   the nucleus is dominated by them. A method that fitted those point
!   values would be worse than no correction at all. This method cannot
!   chase them, for an exact reason. Each equation above demands that the
!   correction and the Laplacian of the fit have the same integral against
!   one Gaussian g_i, and two integrations by parts give
!
!!    integral of g_i * Laplacian(V)  =  integral of V * Laplacian(g_i)
!
!   The right side contains the fitted potential itself, never its
!   derivatives, so the oscillations enter at their small size. The
!   Hamiltonian needs integrals of this same kind (the correction against a
!   product of two orbitals), so it is the integrals, not the point values,
!   that have to be right. DESIGN 16.5 records the numerical experiment
!   that confirmed this.
!
! THE BUILT-IN CHECK. The equations make the two sides agree exactly when
!   the test function is one of the type's own Gaussians. As a safeguard
!   the routine compares the same two integrals for test Gaussians whose
!   exponents lie BETWEEN neighbouring exponents of the type, where
!   agreement is not automatic, and returns the largest disagreement as
!   projectionMismatch (a fraction of the largest value compared). A
!   correction that had been pulled toward the oscillating region at the
!   expense of the rest of space would show a large value. The routine only
!   reports the number; judging it is left to the reader of the output.
!
! A KNOWN LIMIT: THIS PART IS ONLY AS GOOD AS THE FITTED POTENTIAL NEAR THE
!   NUCLEUS. The integration by parts above is exact for the FITTED
!   potential. Whether it is right for the TRUE potential depends on how
!   closely the fit follows the true potential close to the nucleus, and
!   that depends on how many Gaussians the potential type has and how
!   closely their exponents are spaced. Measured for the exchange potential
!   of isolated atoms (DESIGN 16.5, which holds the full record):
!
!!    element  Gaussians  ratio of neighbouring  projectionMismatch  error*
!!                        exponents
!!    Pb          42          1.64                   0.017           0.00009
!!    O           16          2.72                   0.21            0.007
!!    C           16          2.80                   0.31            0.029
!!    H            6          5.49                   0.53            0.083
!!
!!    * largest error of this part, as a fraction of the nuclear part
!
!   For a finely spaced potential (lead) this part is accurate to a small
!   fraction of a percent. For a coarsely spaced one (the light elements)
!   it is not: the Laplacian of the fit is itself wrong against narrow test
!   functions, and no change to the projection can repair that. The part is
!   computed for every potential type regardless, by a deliberate decision
!   (DESIGN 16.15), because for the light elements the whole Darwin term is
!   negligible and for the heavy ones the potentials are fine.
!   projectionMismatch rises with the error and ranks the four elements in
!   the same order, which is why it is printed every iteration.
!
!   IF A RELATIVISTIC RESULT IS IN DOUBT, look first at that printed number
!   for each potential type (a few hundredths is what a fine potential
!   gives; a few tenths marks an inaccurate type), and then at the Darwin
!   energy split into its parts, where this part should be small beside the
!   nuclear part. The same numbers are a measure of the potential
!   representation itself and can guide an improvement of it: the test
!   test_darwin.py tabulates, exponent by exponent, where the fit stops
!   being good enough.
!
! ON FAILURE of the linear solve the routine returns zeros, a mismatch of
!   -1 and the solver's code in info. It does not stop the program: stopping
!   and what to print belong to the caller, which knows which type and which
!   iteration it was working on.
subroutine darwinExchCorrPart (numTerms, alphas, exchCorrCoeffs, &
      & darwinExch, projectionMismatch, info)

   ! Import necessary modules.
   use O_Constants, only: pi, pauliPrefactor
   use O_LAPACKDPOSVX

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: numTerms ! Number of Gaussians of this type.
   real (kind=double), dimension (numTerms), intent (in) :: alphas ! The
         !   exponents of the type's Gaussians in increasing order.
   real (kind=double), dimension (numTerms), intent (in) :: exchCorrCoeffs
         !   Coefficients of the exchange-correlation potential energy of
         !   ONE spin direction about one site of the type.
   real (kind=double), dimension (numTerms), intent (out) :: darwinExch
         !   The exchange-correlation part of the Darwin correction for that
         !   spin direction, as coefficients on the type's Gaussians.
   real (kind=double), intent (out) :: projectionMismatch ! The built-in
         !   check described above: zero or more on success, -1 on failure.
   integer, intent (out) :: info ! The linear solver's return code: zero
         !   on success; from 1 to numTerms if the overlap matrix was found
         !   not to be positive definite; numTerms+1 if a solution was
         !   returned but the matrix is singular to working precision.

   ! Define the local variables.
   integer :: rowTerm, colTerm ! Indices of the two Gaussians of a pair.
   integer :: lowerTerm ! The lower of two neighbouring exponents.
   real (kind=double) :: pairOverlap ! Overlap integral of two Gaussians.
   real (kind=double) :: testAlpha ! Exponent of a test Gaussian that lies
         !   between two neighbouring exponents of the type.
   real (kind=double) :: fromFit ! The integral of the test Gaussian against
         !   the Laplacian of the fitted potential.
   real (kind=double) :: fromProjection ! The same integral against the
         !   projected coefficients.
   real (kind=double) :: largestDifference ! Largest |fromProjection -
         !   fromFit| over the test exponents.
   real (kind=double) :: largestReference ! Largest |fromFit| over them.
   real (kind=double), allocatable, dimension (:,:) :: overlap ! The matrix
         !   S of the equations above.
   real (kind=double), allocatable, dimension (:,:) :: laplacianOfFit
         !   On the way in to the solver, the right-hand side (L times the
         !   potential coefficients); on the way out, the solution d. It has
         !   a second dimension of one because the solver expects a matrix
         !   of right-hand sides.

   ! Allocate space for the linear equations.
   allocate (overlap (numTerms,numTerms))
   allocate (laplacianOfFit (numTerms,1))

   ! Build the overlap of every pair of the type's Gaussians and, in the
   !   same pass, the integral of each Gaussian against the Laplacian of the
   !   fitted potential. The whole matrix is filled even though the solver
   !   reads only its upper triangle: the matrix is small, and a full fill
   !   cannot be made wrong by a later change of which triangle is used.
   laplacianOfFit(:,1) = 0.0_double
   do rowTerm = 1, numTerms
      do colTerm = 1, numTerms
         pairOverlap = threeHalvesPower(pi &
               & / (alphas(rowTerm) + alphas(colTerm)))
         overlap(rowTerm,colTerm) = pairOverlap
         laplacianOfFit(rowTerm,1) = laplacianOfFit(rowTerm,1) &
               & - 6.0_double * alphas(rowTerm) * alphas(colTerm) &
               & / (alphas(rowTerm) + alphas(colTerm)) * pairOverlap &
               & * exchCorrCoeffs(colTerm)
      enddo
   enddo

   ! Solve the equations. The solver rescales the matrix before factoring
   !   it, which matters here: neighbouring Gaussians look alike, so the
   !   unscaled matrix is very badly conditioned while the rescaled one is
   !   not. The matrix is not altered by the call; the solution replaces the
   !   right-hand side.
   call solveDPOSVX (numTerms, 1, overlap, numTerms, laplacianOfFit, info)

   if (info /= 0) then
      darwinExch(:) = 0.0_double
      projectionMismatch = -1.0_double
      deallocate (overlap)
      deallocate (laplacianOfFit)
      return
   endif

   ! The solution is the projected Laplacian. The Darwin correction is the
   !   prefactor times it, with a plus sign (see the head of this module).
   darwinExch(:) = pauliPrefactor * laplacianOfFit(:,1)

   ! The built-in check. For a test Gaussian exp(-b r^2), form its integral
   !   against the Laplacian of the fit and against the projected
   !   coefficients. Both are closed-form sums over the type's terms:
   !
   !!   fromFit        = sum_j -6 a_j b / (a_j + b) * (pi/(a_j + b))^1.5 * C_j
   !!   fromProjection = sum_j                        (pi/(a_j + b))^1.5 * d_j
   !
   !   The test exponent b is the geometric mean of two neighbouring
   !   exponents, which keeps it inside the range the type can represent.
   !   The disagreement is measured against the largest reference value of
   !   the type, not term by term, because the reference passes through
   !   zero where the Laplacian changes sign and a ratio taken there would
   !   be meaningless.
   largestDifference = 0.0_double
   largestReference = 0.0_double
   do lowerTerm = 1, numTerms - 1
      testAlpha = sqrt(alphas(lowerTerm) * alphas(lowerTerm+1))
      fromFit = 0.0_double
      fromProjection = 0.0_double
      do colTerm = 1, numTerms
         pairOverlap = threeHalvesPower(pi / (alphas(colTerm) + testAlpha))
         fromFit = fromFit - 6.0_double * alphas(colTerm) * testAlpha &
               & / (alphas(colTerm) + testAlpha) * pairOverlap &
               & * exchCorrCoeffs(colTerm)
         fromProjection = fromProjection &
               & + laplacianOfFit(colTerm,1) * pairOverlap
      enddo
      largestDifference = max(largestDifference, abs(fromProjection-fromFit))
      largestReference = max(largestReference, abs(fromFit))
   enddo

   if (largestReference > 0.0_double) then
      projectionMismatch = largestDifference / largestReference
   else
      projectionMismatch = 0.0_double
   endif

   ! Release the space for the linear equations.
   deallocate (overlap)
   deallocate (laplacianOfFit)

end subroutine darwinExchCorrPart


! Evaluate a sum of the type's Gaussians, sum_j coeffs(j) exp(-alphas(j)
!   r^2), at one distance r from the site. This is used only to print a part
!   of the Darwin correction, or the potential it corrects, as a function of
!   r when a run asks for that level of output.
subroutine evaluateGaussianSum (numTerms, alphas, coeffs, radius, sumValue)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: numTerms ! Number of Gaussians of this type.
   real (kind=double), dimension (numTerms), intent (in) :: alphas ! The
         !   exponents of the type's Gaussians.
   real (kind=double), dimension (numTerms), intent (in) :: coeffs ! The
         !   coefficient of each Gaussian.
   real (kind=double), intent (in) :: radius ! Distance from the site.
   real (kind=double), intent (out) :: sumValue ! The value of the sum.

   ! Define the local variables.
   integer :: term
   real (kind=double) :: gaussExponent ! alphas(term) * radius^2.

   sumValue = 0.0_double
   do term = 1, numTerms
      gaussExponent = alphas(term) * radius**2

      ! A Gaussian whose exponent has passed 50 has decayed below 2e-22 of
      !   its central value and contributes nothing that can be printed.
      if (gaussExponent <= 50.0_double) then
         sumValue = sumValue + coeffs(term) * exp(-gaussExponent)
      endif
   enddo

end subroutine evaluateGaussianSum


end module O_Darwin
