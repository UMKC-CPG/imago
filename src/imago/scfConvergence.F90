!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! HOW FAR THE SELF-CONSISTENT CYCLE IS FROM ITS END.
!
! One iteration of the self-consistent (SCF) cycle starts from a potential
!   (the "used" potential) and ends with the potential that the resulting
!   electrons produce (the "output" potential). The calculation is
!   self-consistent when the two are the same. This module turns the
!   difference between them into one number, the measure of convergence,
!   and compares that number with the limit that the input sets.
!
! The module knows no physics and reads no file. It is handed lists of
!   numbers and hands numbers back, and it uses no other module of the
!   program but the one that defines the precision of a real number. That
!   is on purpose: it lets the measure be tested by itself (see
!   auxiliary/scfConvergenceTest.f90). The part of the work that does need
!   to know what a potential site is, and to read each site's mesh from the
!   setup file, stays with the caller (measureConvergence in
!   potentialUpdate.F90), which goes through the sites and hands each one's
!   mesh to this module.
!
! THE WORDS USED HERE.
!
!!   potChange      The output potential less the used potential, as the
!!                  coefficients of the potential's Gaussian functions: one
!!                  list of coefficients for each spin direction (each
!!                  "channel"). All zeros at self-consistency.
!!   mesh           The points in real space, around one potential site, at
!!                  which functions are looked at. Each point has a weight
!!                  (the volume of space that it stands for).
!!   mesh operator  A matrix, (number of coefficients) by (number of mesh
!!                  points). Column p holds the value of every Gaussian at
!!                  mesh point p, so that the sum over the coefficients of
!!                  (operator(:,p) times coefficients) is the value at
!!                  point p of the function that the coefficients stand for.
!
! THE MEASURE. For one site and one channel, with c the coefficients of
!   potChange, O the mesh operator, w the weights, and the sums over p
!   running over the mesh points in use at the site:
!
!!   d(p)       = sum over k of O(k,p) c(k)          potChange at point p
!!   siteChange = sqrt ( sum_p w(p) d(p)^2  /  sum_p w(p) )
!
!   which is the weighted root-mean-square of the change of the potential
!   over the site's mesh, in Hartree. The measure of the iteration is the
!   LARGEST siteChange over all sites and all channels. So it answers the
!   question "where in the cell is the potential still changing the most,
!   and by how much?"
!
! HOW IT IS CALLED, once in every SCF iteration:
!
!!   call startMeasure
!!   for each site:  call addSiteToMeasure (operator, weights, numPoints,
!!                                          potChange)
!!   call finishMeasure (record)
!!   ... later ...   if (isConverged (record, limits)) then ...
module O_SCFConvergence

   ! Import the precision of a real number. No other module is used.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access. Everything is hidden except what is named here.
   private
   public :: convergenceRecord, convergenceLimits
   public :: startMeasure, addSiteToMeasure, finishMeasure, isConverged

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module derived types.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! What was measured in one SCF iteration. It is a derived type, and not
   !   a bare number, so that further measures can join the one that exists
   !   without any call that passes the record having to change.
   type convergenceRecord
      real (kind=double) :: potentialChange ! The measure defined at the
            ! head of this file: the largest root-mean-square change of
            ! the potential over a site's mesh. Hartree.
   end type convergenceRecord

   ! The limits that the measures are compared with: one for each measure
   !   of the record.
   type convergenceLimits
      real (kind=double) :: potential ! The cycle has converged when the
            ! record's potentialChange is BELOW this. Hartree.
   end type convergenceLimits

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! The largest siteChange met so far in the measurement that is under
   !   way. startMeasure sets it to zero, each addSiteToMeasure may raise
   !   it, and finishMeasure hands it out. It carries nothing from one SCF
   !   iteration to the next.
   real (kind=double) :: largestPotentialChange = 0.0_double

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


! Begin the measurement of one SCF iteration: nothing has been seen yet.
subroutine startMeasure

   ! Make sure that no funny variables are defined.
   implicit none

   ! Initialize the value of the convergence delta that will be tested to see
   !   if the potentials have converged.
   largestPotentialChange = 0.0_double

end subroutine startMeasure


! Take one site into the measurement: form the change of the potential at
!   the points of the site's mesh, for each channel, and keep the site's
!   root-mean-square change if it is the largest met so far.
!
!! Arguments (in):
!!    meshOperator   (number of coefficients, mesh points held) The mesh
!!                   operator of this site (see the head of this file).
!!    meshWeights    (mesh points held) The weight of each mesh point.
!!    numMeshPoints  The number of mesh points in use at this site. The
!!                   arrays are sized for the site with the most points, so
!!                   they may hold more places than this; places beyond it
!!                   hold nothing meaningful and are not looked at.
!!    potChange      (number of coefficients, channels) Output potential
!!                   less used potential.
subroutine addSiteToMeasure (meshOperator, meshWeights, numMeshPoints, &
      & potChange)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   real (kind=double), dimension (:,:), intent (in) :: meshOperator
   real (kind=double), dimension (:),   intent (in) :: meshWeights
   integer, intent (in) :: numMeshPoints
   real (kind=double), dimension (:,:), intent (in) :: potChange

   ! Define the local variables used in this subroutine.
   integer :: channel ! Loop index over the channels (spin directions).
   integer :: point   ! Loop index over the mesh points in use.
   real (kind=double) :: weightSum      ! Sum of the weights in use.
   real (kind=double) :: weightedSquare ! Sum of weight times change^2.
   real (kind=double) :: siteChange     ! Root-mean-square change here.
   real (kind=double), allocatable, dimension (:) :: meshChange ! The
         ! change of the potential at each mesh point in use: d(p).

   allocate (meshChange (numMeshPoints))

   ! Calculate the exchange-correlation rho matrix operator times the
   !   potential vector difference to get the difference in real space.
   do channel = 1, size (potChange, 2)
      do point = 1, numMeshPoints
         meshChange(point) = sum(meshOperator(:,point) * &
               & potChange(:,channel))
      enddo

      ! Determine the delta to be tested.
      weightSum      = sum (meshWeights(:numMeshPoints))
      weightedSquare = sum (meshWeights(:numMeshPoints) * &
            & meshChange(:numMeshPoints)**2)
      siteChange     = sqrt(weightedSquare / weightSum)
      largestPotentialChange = max (siteChange,largestPotentialChange)
   enddo

   deallocate (meshChange)

end subroutine addSiteToMeasure


! End the measurement of one SCF iteration: hand out what was found.
!
!! Arguments (out):
!!    record         The measures of this iteration.
subroutine finishMeasure (record)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (convergenceRecord), intent (out) :: record

   record%potentialChange = largestPotentialChange

end subroutine finishMeasure


! Say whether an iteration with these measures has converged: true when
!   the measure is BELOW its limit. A measure exactly equal to the limit
!   has not converged.
!
!! Arguments (in):
!!    record         The measures of the iteration, from finishMeasure.
!!    limits         The limits from the input.
function isConverged (record, limits)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this function.
   type (convergenceRecord), intent (in) :: record
   type (convergenceLimits), intent (in) :: limits

   ! Define the result of this function.
   logical :: isConverged

   isConverged = (record%potentialChange < limits%potential)

end function isConverged


end module O_SCFConvergence
