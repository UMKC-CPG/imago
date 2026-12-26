!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the module that measures the convergence of the self-consistent
!   cycle, O_SCFConvergence (../scfConvergence.F90).
!
! Inside the engine the measure is taken in the middle of the cycle, from
!   a change of the potential and from meshes that exist only there. The
!   arithmetic of the measure, however, needs nothing but lists of numbers
!   (see the head of ../scfConvergence.F90 for the measure and for the
!   words used). This program hands it lists of numbers read from standard
!   input, so that the measure can be checked against known answers with no
!   crystal, no files and no self-consistent cycle. That this program can
!   be built from the precision kinds and the module alone is itself a
!   check: the module depends on no physics.
!
! This program judges nothing. It prints what the module returned, and the
!   companion test (test_scf_convergence.py in src/tests) decides whether
!   that is right.
!
! INPUT, read list-directed from standard input: the number of blocks, and
!   then for each block
!
!!   vectorLength  numChannels  numSites
!!   potChange of channel 1          one line (vectorLength numbers)
!!   potChange of channel 2          (and so on for every channel)
!!   then, for each site:
!!      numPointsHeld  numPointsInUse
!!      the weights                  one line (numPointsHeld numbers)
!!      the mesh operator            numPointsHeld lines; line p holds the
!!                                   value of every Gaussian at mesh point
!!                                   p (vectorLength numbers)
!!   numLimits
!!   the limits                      one line (numLimits numbers)
!
!   numPointsHeld is the size the arrays are given and numPointsInUse the
!   number of points the module is told to look at, so that a test can put
!   numbers in the places beyond the last point in use and see that they
!   are left alone.
!
! OUTPUT, for each block:
!
!!   measure  potentialChange
!!   limit  theLimit  T or F         one line for each limit
!
!   where T means that isConverged called the measure converged against
!   that limit. Every real number is written with seventeen significant
!   figures, which is enough to recover a double precision number exactly.
!
!****************************************************************************
program scfConvergenceTest

   ! Import the precision kinds and the module under test.
   use O_Kinds
   use O_SCFConvergence, only: convergenceRecord, convergenceLimits, &
         & startMeasure, addSiteToMeasure, finishMeasure, isConverged

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the variables of the program.
   integer :: numBlocks      ! Number of blocks in the input.
   integer :: block          ! Loop index over the blocks.
   integer :: vectorLength   ! Number of coefficients of the potential.
   integer :: numChannels    ! Number of spin directions.
   integer :: numSites       ! Number of sites in this block.
   integer :: site           ! Loop index over the sites.
   integer :: channel        ! Loop index over the channels.
   integer :: point          ! Loop index over the mesh points.
   integer :: numPointsHeld  ! Size of this site's mesh arrays.
   integer :: numPointsInUse ! Points the module is told to look at.
   integer :: numLimits      ! Number of limits to try.
   integer :: limitIndex     ! Loop index over them.
   type (convergenceRecord) :: record ! What the module measured.
   type (convergenceLimits) :: limits ! One limit at a time.
   real (kind=double), allocatable, dimension (:,:) :: potChange
   real (kind=double), allocatable, dimension (:)   :: meshWeights
   real (kind=double), allocatable, dimension (:,:) :: meshOperator
   real (kind=double), allocatable, dimension (:)   :: limitValues

   read (*,*) numBlocks

   do block = 1, numBlocks

      read (*,*) vectorLength, numChannels, numSites

      allocate (potChange (vectorLength, numChannels))
      do channel = 1, numChannels
         read (*,*) potChange(:,channel)
      enddo

      call startMeasure

      do site = 1, numSites

         read (*,*) numPointsHeld, numPointsInUse

         allocate (meshWeights  (numPointsHeld))
         allocate (meshOperator (vectorLength, numPointsHeld))

         read (*,*) meshWeights(:)
         do point = 1, numPointsHeld
            read (*,*) meshOperator(:,point)
         enddo

         call addSiteToMeasure (meshOperator, meshWeights, &
               & numPointsInUse, potChange)

         deallocate (meshWeights, meshOperator)
      enddo

      call finishMeasure (record)

      write (*,fmt="(a,1x,es25.17e3)") 'measure', record%potentialChange

      read (*,*) numLimits
      allocate (limitValues (numLimits))
      read (*,*) limitValues(:)
      do limitIndex = 1, numLimits
         limits%potential = limitValues(limitIndex)
         write (*,fmt="(a,1x,es25.17e3,1x,l1)") 'limit', &
               & limits%potential, isConverged (record, limits)
      enddo

      deallocate (potChange, limitValues)
   enddo

end program scfConvergenceTest
