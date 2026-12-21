!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! Test of the one-centre radial integrals of src/atomicBasis.
!
! The programs of src/atomicBasis obtain every matrix element of the atom
!   from one routine, termIntegral of module O_RadialTerms, which multiplies
!   out two short lists of terms and sums Gaussian moments. This program
!   tests that routine in two independent ways (DESIGN 25.9, checks A and
!   B; PSEUDOCODE 51.12).
!
! CHECK A, quadrature. Every kind of integral that the matrix builder
!   asks for is also done numerically, by Simpson's rule, for every orbital
!   angular momentum, both values of j, and a set of Gaussian exponents
!   that spans the range of a real basis. The numerical integrand is built
!   by evaluating each function at each radius; it shares the term lists
!   with termIntegral and nothing else, so an error in the multiplication,
!   in the powers, or in the moment formula shows as a disagreement.
!
! CHECK B, the engine's kernels. The overlap, kinetic energy, Gaussian
!   potential and nuclear potential integrals between large-component
!   functions are also computed by the engine's own generated routines
!   (module O_GaussianIntegrals), called with every centre at the origin.
!   Those routines work with functions of x, y and z, so each returns a
!   table over angular functions; one diagonal entry of the table, divided
!   by the integral of the square of its angular function over all
!   directions, is the radial integral. Agreement shows that the atom
!   programs and the engine compute the same numbers.
!
! The program reads nothing. It prints one line for each comparison:
!
!!    check  kind  l  kappa  exponent1  exponent2  value  reference  diff
!
!   where diff is the relative difference, and a last line with the
!   largest relative difference of each check. The test script
!   src/tests/test_basis_contract.py judges those numbers.
program radialIntegralTest

   ! Import the necessary modules.
   use O_Kinds
   use O_Constants, only: pi
   use O_AtomicLabels, only: kappaList
   use O_RadialTerms, only: maxNumTerms, largeTerms, smallTerms, &
         & termIntegral
   use O_GaussianIntegrals, only: overlap2CIntg, kinetic2CIntg, &
         & electron3CIntg, nuclear3CIntg

   implicit none

   ! The Gaussian exponents of the test. They run from the smallest
   !   exponent of the present basis lists to their largest.
   integer, parameter :: numTestAlphas = 5
   real (kind=double), dimension (numTestAlphas), parameter :: &
         & testAlphas = (/ 0.12_double, 1.0_double, 30.0_double, &
         & 1000.0_double, 200000.0_double /)

   ! The two weights that stand for a piece of the potential: one Gaussian
   !   of exponent 0.5, and the nuclear term with a cut-off exponent of 20
   !   (the value the present database uses for silicon). Both are given a
   !   coefficient of one.
   real (kind=double), parameter :: testPotAlpha = 0.5_double
   real (kind=double), parameter :: testNucAlpha = 20.0_double

   ! Define local variables.
   integer :: orbitalAngMom ! l of the functions under test.
   integer :: kappaIndex    ! Index over the values of kappa of one l.
   integer :: numKappa
   integer, dimension (2) :: kappaValues
   integer :: kappa
   integer :: alphaIndex1, alphaIndex2
   real (kind=double) :: alpha1, alpha2
   real (kind=double) :: maxDiffA ! Largest relative difference, check A.
   real (kind=double) :: maxDiffAOneTerm ! The same, one-term functions.
   real (kind=double) :: maxDiffKinetic  ! Kinetic energy, two kappa.
   real (kind=double) :: maxDiffB ! Largest relative difference, check B.
   real (kind=double) :: kineticLowJ, kineticHighJ, relativeDiffKinetic

   ! Term lists of the two functions of the current integral.
   integer :: numLarge1, numLarge2, numSmall1, numSmall2
   real (kind=double), dimension (maxNumTerms) :: largeCoeffs1, largeCoeffs2
   real (kind=double), dimension (maxNumTerms) :: smallCoeffs1, smallCoeffs2
   integer, dimension (maxNumTerms) :: largePowers1, largePowers2
   integer, dimension (maxNumTerms) :: smallPowers1, smallPowers2

   maxDiffA = 0.0_double
   maxDiffAOneTerm = 0.0_double
   maxDiffKinetic = 0.0_double
   maxDiffB = 0.0_double

   ! ---------------------------------------------------------------------
   ! CHECK A: termIntegral against numerical integration.
   ! ---------------------------------------------------------------------
   do orbitalAngMom = 0, 3
      call kappaList (orbitalAngMom, numKappa, kappaValues)
      do kappaIndex = 1, numKappa
         kappa = kappaValues(kappaIndex)
         do alphaIndex1 = 1, numTestAlphas
            do alphaIndex2 = 1, numTestAlphas
               alpha1 = testAlphas(alphaIndex1)
               alpha2 = testAlphas(alphaIndex2)

               ! Build the term lists of the four functions involved.
               call largeTerms (orbitalAngMom, numLarge1, largeCoeffs1, &
                     & largePowers1)
               call largeTerms (orbitalAngMom, numLarge2, largeCoeffs2, &
                     & largePowers2)
               call smallTerms (orbitalAngMom, kappa, alpha1, numSmall1, &
                     & smallCoeffs1, smallPowers1)
               call smallTerms (orbitalAngMom, kappa, alpha2, numSmall2, &
                     & smallCoeffs2, smallPowers2)

               ! Large with large: overlap, mean radius, Gaussian
               !   potential, nuclear potential.
               call compareWithQuadrature ("overlap    large", &
                     & numLarge1, largeCoeffs1, largePowers1, &
                     & numLarge2, largeCoeffs2, largePowers2, &
                     & 1.0_double, 0, 0.0_double)
               call compareWithQuadrature ("radius     large", &
                     & numLarge1, largeCoeffs1, largePowers1, &
                     & numLarge2, largeCoeffs2, largePowers2, &
                     & 1.0_double, 1, 0.0_double)
               call compareWithQuadrature ("gaussPot   large", &
                     & numLarge1, largeCoeffs1, largePowers1, &
                     & numLarge2, largeCoeffs2, largePowers2, &
                     & 1.0_double, 0, testPotAlpha)
               call compareWithQuadrature ("nuclearPot large", &
                     & numLarge1, largeCoeffs1, largePowers1, &
                     & numLarge2, largeCoeffs2, largePowers2, &
                     & 1.0_double, -1, testNucAlpha)

               ! Small with small: twice the kinetic energy, mean radius,
               !   Gaussian potential, nuclear potential.
               call compareWithQuadrature ("kinetic    small", &
                     & numSmall1, smallCoeffs1, smallPowers1, &
                     & numSmall2, smallCoeffs2, smallPowers2, &
                     & 1.0_double, 0, 0.0_double)
               call compareWithQuadrature ("radius     small", &
                     & numSmall1, smallCoeffs1, smallPowers1, &
                     & numSmall2, smallCoeffs2, smallPowers2, &
                     & 1.0_double, 1, 0.0_double)
               call compareWithQuadrature ("gaussPot   small", &
                     & numSmall1, smallCoeffs1, smallPowers1, &
                     & numSmall2, smallCoeffs2, smallPowers2, &
                     & 1.0_double, 0, testPotAlpha)
               call compareWithQuadrature ("nuclearPot small", &
                     & numSmall1, smallCoeffs1, smallPowers1, &
                     & numSmall2, smallCoeffs2, smallPowers2, &
                     & 1.0_double, -1, testNucAlpha)
            enddo
         enddo
      enddo
   enddo

   ! ---------------------------------------------------------------------
   ! CHECK A, second part: the kinetic energy is the same for the two
   !   values of j of one l (DESIGN 25.4). The integral between two
   !   small-component functions contains kappa only as kappa (kappa + 1),
   !   which is l (l + 1) for both. For j = l + 1/2 the functions have one
   !   term each and for j = l - 1/2 two, so this compares the two-term
   !   arithmetic with the one-term arithmetic and involves no numerical
   !   integration at all.
   ! ---------------------------------------------------------------------
   do orbitalAngMom = 1, 3
      do alphaIndex1 = 1, numTestAlphas
         do alphaIndex2 = 1, numTestAlphas
            alpha1 = testAlphas(alphaIndex1)
            alpha2 = testAlphas(alphaIndex2)

            ! j = l - 1/2, kappa = l.
            call smallTerms (orbitalAngMom, orbitalAngMom, alpha1, &
                  & numSmall1, smallCoeffs1, smallPowers1)
            call smallTerms (orbitalAngMom, orbitalAngMom, alpha2, &
                  & numSmall2, smallCoeffs2, smallPowers2)
            kineticLowJ = 0.5_double * termIntegral(numSmall1, &
                  & smallCoeffs1, smallPowers1, alpha1, numSmall2, &
                  & smallCoeffs2, smallPowers2, alpha2, 1.0_double, 0, &
                  & 0.0_double)

            ! j = l + 1/2, kappa = -(l + 1).
            call smallTerms (orbitalAngMom, -(orbitalAngMom + 1), alpha1, &
                  & numSmall1, smallCoeffs1, smallPowers1)
            call smallTerms (orbitalAngMom, -(orbitalAngMom + 1), alpha2, &
                  & numSmall2, smallCoeffs2, smallPowers2)
            kineticHighJ = 0.5_double * termIntegral(numSmall1, &
                  & smallCoeffs1, smallPowers1, alpha1, numSmall2, &
                  & smallCoeffs2, smallPowers2, alpha2, 1.0_double, 0, &
                  & 0.0_double)

            relativeDiffKinetic = relativeDifference(kineticLowJ, &
                  & kineticHighJ)
            maxDiffKinetic = max(maxDiffKinetic, relativeDiffKinetic)

            write (6,fmt="(a,1x,a,2i4,2es12.4,2es24.15,es11.3)") "K", &
                  & "kinetic lowJ/highJ", orbitalAngMom, 0, alpha1, &
                  & alpha2, kineticLowJ, kineticHighJ, relativeDiffKinetic
         enddo
      enddo
   enddo

   ! ---------------------------------------------------------------------
   ! CHECK B: termIntegral against the engine's generated kernels.
   ! ---------------------------------------------------------------------
   do orbitalAngMom = 0, 3
      do alphaIndex1 = 1, numTestAlphas
         do alphaIndex2 = 1, numTestAlphas
            alpha1 = testAlphas(alphaIndex1)
            alpha2 = testAlphas(alphaIndex2)
            call compareWithEngine
         enddo
      enddo
   enddo

   ! The summary lines that the test script reads.
   write (6,fmt="(a,es12.4)") "MAX_RELATIVE_DIFFERENCE_A ",maxDiffA
   write (6,fmt="(a,es12.4)") "MAX_RELATIVE_DIFFERENCE_A_ONE_TERM ", &
         & maxDiffAOneTerm
   write (6,fmt="(a,es12.4)") "MAX_RELATIVE_DIFFERENCE_KINETIC_KAPPA ", &
         & maxDiffKinetic
   write (6,fmt="(a,es12.4)") "MAX_RELATIVE_DIFFERENCE_B ",maxDiffB

contains


! Compare one termIntegral with the same integral done by Simpson's rule,
!   print the comparison, and keep the largest relative difference.
!
! The product of the two Gaussians and the weight's Gaussian is a single
!   Gaussian exp(-p r^2), with p the sum of the three exponents. The
!   substitution r = t / sqrt(p) turns that into exp(-t^2) whatever the
!   exponents are, so one fixed grid in t serves every case: from t = 0 to
!   t = 12, beyond which exp(-t^2) is below 1e-62.
subroutine compareWithQuadrature (kindLabel, numTerms1, termCoeffs1, &
      & termPowers1, numTerms2, termCoeffs2, termPowers2, weightCoeff, &
      & weightPower, weightAlpha)

   use O_RadialTerms, only: evaluateTerms

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: kindLabel
   integer, intent (in) :: numTerms1, numTerms2
   real (kind=double), dimension (maxNumTerms), intent (in) :: termCoeffs1
   real (kind=double), dimension (maxNumTerms), intent (in) :: termCoeffs2
   integer, dimension (maxNumTerms), intent (in) :: termPowers1
   integer, dimension (maxNumTerms), intent (in) :: termPowers2
   real (kind=double), intent (in) :: weightCoeff
   integer, intent (in) :: weightPower
   real (kind=double), intent (in) :: weightAlpha

   ! Define local variables.
   integer, parameter :: numSteps = 24000 ! Must be even for Simpson's rule.
   real (kind=double), parameter :: lastT = 12.0_double
   integer :: step
   real (kind=double) :: expSum       ! p, the sum of the three exponents.
   real (kind=double) :: stepSize     ! Spacing of the grid in t.
   real (kind=double) :: radius
   real (kind=double) :: integrand
   real (kind=double) :: simpsonWeight
   real (kind=double) :: numericalValue
   real (kind=double) :: analyticValue
   real (kind=double) :: relativeDiff

   analyticValue = termIntegral(numTerms1, termCoeffs1, termPowers1, &
         & alpha1, numTerms2, termCoeffs2, termPowers2, alpha2, &
         & weightCoeff, weightPower, weightAlpha)

   expSum = alpha1 + alpha2 + weightAlpha
   stepSize = lastT / real(numSteps,double)

   numericalValue = 0.0_double
   do step = 0, numSteps

      radius = real(step,double) * stepSize / sqrt(expSum)

      ! The integrand at this radius. At r = 0 it is zero in every case
      !   tested: the two functions together carry at least the power r^1
      !   more than the weight removes. The weight with a negative power
      !   cannot be evaluated at r = 0, so that point is set by hand.
      if (step == 0) then
         integrand = 0.0_double
      else
         integrand = &
               & evaluateTerms(numTerms1, termCoeffs1, termPowers1, &
               & alpha1, radius) * &
               & weightCoeff * radius**weightPower * &
               & exp(-weightAlpha * radius * radius) * &
               & evaluateTerms(numTerms2, termCoeffs2, termPowers2, &
               & alpha2, radius)
      endif

      ! Simpson's rule: weights 1, 4, 2, 4, ..., 2, 4, 1.
      if ((step == 0) .or. (step == numSteps)) then
         simpsonWeight = 1.0_double
      elseif (mod(step,2) == 1) then
         simpsonWeight = 4.0_double
      else
         simpsonWeight = 2.0_double
      endif

      numericalValue = numericalValue + simpsonWeight * integrand
   enddo

   ! The factor 1/sqrt(p) is dr/dt from the substitution.
   numericalValue = numericalValue * stepSize / 3.0_double / sqrt(expSum)

   relativeDiff = relativeDifference(analyticValue, numericalValue)
   maxDiffA = max(maxDiffA, relativeDiff)

   ! Keep a separate record for the integrals in which each function has
   !   a single term. A function of two terms changes sign, and when its
   !   two exponents are very different the positive and negative parts of
   !   the integral nearly cancel. Both ways of doing the integral then
   !   lose digits, Simpson's rule more than the sum of moments, so the
   !   agreement that can be asked of those cases is looser.
   if ((numTerms1 == 1) .and. (numTerms2 == 1)) then
      maxDiffAOneTerm = max(maxDiffAOneTerm, relativeDiff)
   endif

   write (6,fmt="(a,1x,a,2i4,2es12.4,2es24.15,es11.3)") "A", kindLabel, &
         & orbitalAngMom, kappa, alpha1, alpha2, analyticValue, &
         & numericalValue, relativeDiff

end subroutine compareWithQuadrature


! Compare the four integrals between two large-component functions of the
!   current l and exponents with the engine's kernels, every centre at the
!   origin.
!
! The engine's routines return a table sh(16,16) over the angular
!   functions 1 (s); x, y, z (p); xy, xz, yz, xx-yy, 2zz-xx-yy (d); xyz and
!   six more (f). Each function of the table is its angular polynomial
!   times exp(-alpha r^2), with no normalization. The diagonal entry for
!   one angular function is therefore
!
!!    (radial integral) * (integral over all directions of the square of
!!                         the angular polynomial divided by r^(2l))
!
!   The second factor is 4 pi for s, 4 pi/3 for x, 4 pi/15 for xy and
!   4 pi/105 for xyz; one entry of each l is used.
!
! The routines are told which angular momenta to compute by a switch: bit
!   l of the low four bits for the first function, bit l of the next four
!   for the second (integrals.F90 forms it the same way).
subroutine compareWithEngine

   implicit none

   ! Define local variables.
   real (kind=double), dimension (3) :: origin
   real (kind=double), dimension (16,16) :: engineTable
   integer, dimension (0:3), parameter :: tableEntry = (/ 1, 2, 5, 10 /)
   real (kind=double), dimension (0:3) :: angularFactor
   integer :: angMomSwitch
   integer :: entry
   integer :: numSmallA, numSmallB
   real (kind=double), dimension (maxNumTerms) :: smallCoeffsA, smallCoeffsB
   integer, dimension (maxNumTerms) :: smallPowersA, smallPowersB
   real (kind=double) :: programValue, engineValue

   origin(:) = 0.0_double
   angularFactor(0) = 4.0_double * pi
   angularFactor(1) = 4.0_double * pi / 3.0_double
   angularFactor(2) = 4.0_double * pi / 15.0_double
   angularFactor(3) = 4.0_double * pi / 105.0_double

   angMomSwitch = ishft(1,orbitalAngMom) + ishft(16,orbitalAngMom)
   entry = tableEntry(orbitalAngMom)

   call largeTerms (orbitalAngMom, numLarge1, largeCoeffs1, largePowers1)
   call largeTerms (orbitalAngMom, numLarge2, largeCoeffs2, largePowers2)

   ! The kinetic energy is half the integral between the two
   !   small-component functions. It is the same for both values of
   !   kappa; the j = l + 1/2 value is used.
   call smallTerms (orbitalAngMom, -(orbitalAngMom + 1), alpha1, &
         & numSmallA, smallCoeffsA, smallPowersA)
   call smallTerms (orbitalAngMom, -(orbitalAngMom + 1), alpha2, &
         & numSmallB, smallCoeffsB, smallPowersB)

   ! Overlap.
   programValue = termIntegral(numLarge1, largeCoeffs1, largePowers1, &
         & alpha1, numLarge2, largeCoeffs2, largePowers2, alpha2, &
         & 1.0_double, 0, 0.0_double)
   call overlap2CIntg (alpha1, alpha2, origin, origin, angMomSwitch, &
         & engineTable)
   engineValue = engineTable(entry,entry) / angularFactor(orbitalAngMom)
   call reportEngine ("overlap   ", programValue, engineValue)

   ! Kinetic energy.
   programValue = 0.5_double * termIntegral(numSmallA, smallCoeffsA, &
         & smallPowersA, alpha1, numSmallB, smallCoeffsB, smallPowersB, &
         & alpha2, 1.0_double, 0, 0.0_double)
   call kinetic2CIntg (alpha1, alpha2, origin, origin, angMomSwitch, &
         & engineTable)
   engineValue = engineTable(entry,entry) / angularFactor(orbitalAngMom)
   call reportEngine ("kinetic   ", programValue, engineValue)

   ! One Gaussian of the potential.
   programValue = termIntegral(numLarge1, largeCoeffs1, largePowers1, &
         & alpha1, numLarge2, largeCoeffs2, largePowers2, alpha2, &
         & 1.0_double, 0, testPotAlpha)
   call electron3CIntg (alpha1, alpha2, testPotAlpha, origin, origin, &
         & origin, angMomSwitch, engineTable)
   engineValue = engineTable(entry,entry) / angularFactor(orbitalAngMom)
   call reportEngine ("gaussPot  ", programValue, engineValue)

   ! The nuclear term, with a coefficient of one.
   programValue = termIntegral(numLarge1, largeCoeffs1, largePowers1, &
         & alpha1, numLarge2, largeCoeffs2, largePowers2, alpha2, &
         & 1.0_double, -1, testNucAlpha)
   call nuclear3CIntg (alpha1, alpha2, testNucAlpha, origin, origin, &
         & origin, angMomSwitch, engineTable)
   engineValue = engineTable(entry,entry) / angularFactor(orbitalAngMom)
   call reportEngine ("nuclearPot", programValue, engineValue)

end subroutine compareWithEngine


! Print one comparison of check B and keep the largest difference.
subroutine reportEngine (kindLabel, programValue, engineValue)

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: kindLabel
   real (kind=double), intent (in) :: programValue, engineValue

   ! Define local variables.
   real (kind=double) :: relativeDiff

   relativeDiff = relativeDifference(programValue, engineValue)
   maxDiffB = max(maxDiffB, relativeDiff)

   write (6,fmt="(a,1x,a,7x,2i4,2es12.4,2es24.15,es11.3)") "B", &
         & kindLabel, orbitalAngMom, 0, alpha1, alpha2, programValue, &
         & engineValue, relativeDiff

end subroutine reportEngine


! The difference of two numbers relative to the larger of them in size,
!   and zero when both are zero.
function relativeDifference (value1, value2)

   implicit none

   ! Define the passed parameters and the result.
   real (kind=double), intent (in) :: value1, value2
   real (kind=double) :: relativeDifference

   ! Define local variables.
   real (kind=double) :: scale

   scale = max(abs(value1), abs(value2))
   if (scale == 0.0_double) then
      relativeDifference = 0.0_double
   else
      relativeDifference = abs(value1 - value2) / scale
   endif

end function relativeDifference


end program radialIntegralTest
