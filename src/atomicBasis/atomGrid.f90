!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The radial grid of atomRSCF and the integrals over it (PSEUDOCODE 54.6;
!   DESIGN 28.4).
!
! The grid itself is that of ../radialGrid.f90, which atomSCF and
!   contract also use; the head of that file explains its formula and
!   what the three input numbers R_max, A and B change. This module sets
!   those numbers from the input, has the grid made, and adds the two
!   integration routines that everything else in atomRSCF uses.
!
! HOW AN INTEGRAL OVER THE RADIUS IS DONE. The points of the grid are not
!   evenly spaced in r, but they are evenly spaced, one apart, in the
!   point number i. So the integral is done over i:
!
!!   integral of f(r) dr  =  integral of f(r_i) (dr/di) di
!
!   and dr/di at each point is the array radialPoints2 of O_RadialGrid.
!   Over evenly spaced points Simpson's rule applies: the integral over
!   two neighbouring intervals is
!
!!   ( g(i-2) + 4 g(i-1) + g(i) ) / 3       with g = f * dr/di
!
!   which is exact for any cubic. Simpson's rule covers two intervals at
!   a time, so a running integral made with it alone would exist at every
!   other point only. The integral over the single interval from point 1
!   to point 2 is therefore made with the rule for one interval that
!   uses the same three points,
!
!!   ( 5 g(1) + 8 g(2) - g(3) ) / 12
!
!   and Simpson's rule then steps from 1 to the odd points and from 2 to
!   the even points. Both rules are standard (E. Hairer, S. P. Norsett
!   and G. Wanner, "Solving Ordinary Differential Equations I", 2nd
!   edition, Springer 1993, or any text on numerical analysis).
!
! EVERY integral of the program, the norm of an orbital included, goes
!   through these two routines. The integrated charge of the atom is
!   then consistent with the norms of its orbitals to rounding, and a
!   difference between the charge and the number of electrons means
!   something.
!
!****************************************************************************
module O_AtomGrid

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: makeGrid
   public :: runningIntegral
   public :: gridIntegral

   ! A grid of fewer points than this cannot hold an orbital and the
   !   pieces of the solver; such an input is a mistake.
   integer, parameter :: minGridPoints = 50

contains


! Make the grid from the three numbers of RADIAL_GRID. Afterwards
!   radialPoints(i) is the radius of point i and radialPoints2(i) is
!   dr/di there; point 1 is r = 0.
subroutine makeGrid

   ! Import the necessary modules.
   use O_Kinds
   use O_RadialGrid
   use O_AtomRSCFData

   implicit none

   ! The grid module takes its three numbers from its own variables. Their
   !   names there are historical; see the head of ../radialGrid.f90.
   radialMaxDist = gridMaxRadius
   aaWhatever    = gridInnerFineness
   bbWhatever    = gridPointsPerEfold
   call setupRadialGrid (atomicNumber)

   if (numRadialPoints < minGridPoints) then
      call abortRun ("RADIAL_GRID gives a grid of fewer than 50 " // &
            & "points; raise R_max, A or B")
   endif

end subroutine makeGrid


! The running integral of a function given at every grid point:
!   running(i) is the integral from the nucleus (point 1) to point i.
subroutine runningIntegral (values, running)

   ! Import the necessary modules.
   use O_Kinds
   use O_RadialGrid, only: numRadialPoints, radialPoints2

   implicit none

   ! Define the passed parameters.
   real (kind=double), dimension (:), intent (in)  :: values
   real (kind=double), dimension (:), intent (out) :: running

   ! Define local variables.
   integer :: i
   real (kind=double), allocatable, dimension (:) :: integrand ! g above.

   ! The integrand in the point number.
   allocate (integrand(numRadialPoints))
   integrand(:) = values(1:numRadialPoints) * radialPoints2(:)

   running(1) = 0.0_double
   running(2) = (5.0_double * integrand(1) + 8.0_double * integrand(2) &
         & - integrand(3)) / 12.0_double
   do i = 3, numRadialPoints
      running(i) = running(i-2) + (integrand(i-2) &
            & + 4.0_double * integrand(i-1) + integrand(i)) / 3.0_double
   enddo

   deallocate (integrand)

end subroutine runningIntegral


! The integral of a function over the whole grid: the last entry of its
!   running integral.
function gridIntegral (values)

   ! Import the necessary modules.
   use O_Kinds
   use O_RadialGrid, only: numRadialPoints

   implicit none

   ! Define the passed parameters and the result.
   real (kind=double), dimension (:), intent (in) :: values
   real (kind=double) :: gridIntegral

   ! Define local variables.
   real (kind=double), allocatable, dimension (:) :: running

   allocate (running(numRadialPoints))
   call runningIntegral (values, running)
   gridIntegral = running(numRadialPoints)
   deallocate (running)

end function gridIntegral


end module O_AtomGrid
