!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! The radial grid on which an atom is solved.
!
! An atom is spherical, so its orbitals, density and potential are
!   functions of one variable, the distance r from the nucleus. They are
!   stored as values at a list of radii, the grid. Close to the nucleus
!   these functions change over distances of a thousandth of a Bohr or
!   less; far from it they change over distances of a Bohr. A grid of
!   evenly spaced points fine enough for the first would waste nearly all
!   of its points on the second. This grid is therefore fine near the
!   nucleus and grows coarser outward.
!
! THE FORMULA. Three numbers set the grid: the largest radius R_max
!   (radialMaxDist), and two numbers called here A (aaWhatever) and B
!   (bbWhatever). With Z the charge of the nucleus and
!
!!   a = exp(-A) / Z
!
!   point number i, counted from 1, is at the radius
!
!!   r_i = a [ exp((i - 1) / B) - 1 ]
!
!   and the number of points is the largest N for which r_N is not beyond
!   R_max. The first point is the nucleus itself, r_1 = 0.
!
! WHAT THE FORMULA PRODUCES.
!   - Near the nucleus, where r is much less than a, the exponential is
!     nearly a straight line and the points are evenly spaced, a / B
!     apart.
!   - Far from the nucleus, where r is much more than a, each point is a
!     fixed percentage farther out than the one before it: the ratio of
!     neighbouring radii is exp(1 / B). There are B points in every
!     stretch over which r grows by the factor e = 2.718, wherever that
!     stretch is.
!   - The change-over from the one behaviour to the other is near r = a.
!
!   At any radius the spacing between neighbouring points is (r + a) / B.
!
! WHAT EACH NUMBER CHANGES.
!   - R_max cuts the grid off. Raising it adds points at the outer end
!     only, B of them for each factor of e in radius. It must lie beyond
!     the place where the outermost orbital has died away.
!   - A sets where even spacing gives way to proportional spacing, and so
!     how close to the nucleus the first points lie. Raising A by 1 moves
!     the change-over radius inward by the factor e and adds B points,
!     all of them inside the old change-over radius. Nothing outside it
!     changes.
!   - B sets the fineness everywhere. Doubling it halves the spacing at
!     every radius and doubles the number of points.
!   - Z enters through a only: the inner part of the grid shrinks in
!     proportion to 1 / Z, as the innermost orbital of the atom does.
!
! AN EXAMPLE. With R_max = 80, A = 5 and B = 50, the values the shipped
!   atoms were made with, the spacing far from the nucleus is 2 % of the
!   radius (0.02 Bohr at r = 1, 0.10 Bohr at r = 5) for every element, and
!
!!   element    Z   points   a (Bohr)   first step (Bohr)
!!   H          1    470     6.7e-3     1.4e-4
!!   Si        14    602     4.8e-4     9.7e-6
!!   Fe        26    633     2.6e-4     5.2e-6
!!   U         92    696     7.3e-5     1.5e-6
!
! INTEGRALS OVER THE GRID. Because the points are not evenly spaced in r,
!   an integral over r is done as an integral over the point number i,
!   in which the points ARE evenly spaced (one apart):
!
!!   integral of f(r) dr  =  integral of f(r_i) (dr/di) di
!
!   The factor dr/di, the rate at which the radius changes with the point
!   number, is (r_i + a) / B. It is the same expression as the spacing
!   above, and it is what the array radialPoints2 holds.
!
! The names aaWhatever and bbWhatever are historical. They are kept
!   because three programs (atomSCF, contract and atomRSCF) set them by
!   those names.
module O_RadialGrid

   ! Import the necessary modules.
   use O_Kinds

   public

   integer :: numRadialPoints
   real (kind=double) :: radialMaxDist ! R_max: the largest radius of the
         ! grid, in Bohr. Nothing (charge, waveFn, etc.) is computed beyond it.
   real (kind=double) :: aaWhatever    ! A: the inner fineness. It sets the
         ! radius a = exp(-A)/Z inside which the points are evenly spaced.
         ! Raising it by 1 adds bbWhatever points, all of them near the
         ! nucleus, and changes nothing farther out.
   real (kind=double) :: bbWhatever    ! B: the number of points in every
         ! stretch over which the radius grows by the factor e. It sets the
         ! fineness everywhere: doubling it doubles the number of points.

   ! radialPoints(i) is the radius r_i of point i, in Bohr. The points are
   !   many near the nucleus (r=0) and few far from it; see the head of the
   !   module.
   ! radialPoints2(i) is dr/di at point i: the rate at which the radius
   !   changes with the point number, which is also the spacing of the grid
   !   at that point. It is the weight that every integral over the point
   !   number needs (see "INTEGRALS OVER THE GRID" above). It is NOT the
   !   square of the radius, whatever the 2 in its name may suggest.
   real (kind=double), allocatable, dimension (:) :: radialPoints
   real (kind=double), allocatable, dimension (:) :: radialPoints2

   ! Factors for numerical integration over the point number by Simpson's
   !   rule: for evenly spaced points the integral is one third of the sum
   !   of the values weighted 1, 4, 2, 4, 2, ..., 4, 1. This array holds the
   !   alternating 2 and 4. The caller multiplies by radialPoints2 and
   !   divides the sum by 3. The pattern here is not adjusted at the two
   !   ends (where Simpson's rule has 1, not 2 or 4); that is harmless only
   !   when the function being integrated vanishes at both ends.
   real (kind=double), allocatable, dimension (:) :: radialIntFactors

contains

subroutine setupRadialGrid (atomicNumber)

   ! Import necessary definitions.
   use O_Kinds

   implicit none

   ! Define passed parameters.
   real (kind=double) :: atomicNumber

   ! Define local variables.
   integer :: i ! Loop index variable.
   real (kind=double) :: expDistFactor
   real (kind=double) :: expDistFactor2

   ! Compute the exponential distance factors.
   expDistFactor  = exp(-aaWhatever)/atomicNumber
   expDistFactor2 = 1.0_double/bbWhatever

   ! Find the number of points that are needed to make the grid with the
   !   requested maxRadialDist.  In the old program the limit for the number
   !   of points was reached when a distance (r) was calculated past the max
   !   distance limit according to r = a*(exp(b*(i-1))-1) where:
   !   a = exp(-aaWhatever)/atomicNumber = expDistFactor
   !   b = 1/bbWhatever = expDistFactor2
   !   i = integers from 1 to large integer (e.g. 1000).
   !   This number is calculated by solving for i.
   numRadialPoints = floor(log(radialMaxDist/expDistFactor+1.0_double) / &
         & expDistFactor2 + 1.0_double)

   ! Allocate space for the storage of the radial distances.
   allocate (radialPoints  (numRadialPoints))
   allocate (radialPoints2 (numRadialPoints))

   ! Compute the radius of each point and dr/di at each point. The head of
   !   the module says what the two arrays are and why both are needed.
   do i = 1, numRadialPoints
      radialPoints(i) = expDistFactor * (exp(expDistFactor2 * (i-1)) - 1)
      radialPoints2(i) = (radialPoints(i) + expDistFactor) * expDistFactor2
   enddo

   ! Allocate and fill the array of Simpson's rule factors (see its
   !   declaration at the head of the module).
   allocate (radialIntFactors(numRadialPoints))
   radialIntFactors(1:numRadialPoints:2) = 2.0_double
   radialIntFactors(2:numRadialPoints:2) = 4.0_double

end subroutine setupRadialGrid

end module O_RadialGrid
