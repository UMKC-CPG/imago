!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the module that measures the convergence of the self-consistent
!   cycle, O_SCFConvergence (../scfConvergence.F90).
!
! Inside the engine the measures are taken in the middle of the cycle, from
!   a change of the potential, a valence charge, an energy and meshes that
!   exist only there. The arithmetic of the measures, however, needs
!   nothing but lists of numbers (see the head of ../scfConvergence.F90 for
!   the measures and for the words used). This program hands it lists of
!   numbers read from standard input, so that the measures can be checked
!   against known answers with no crystal, no files and no self-consistent
!   cycle. That this program can be built from the precision kinds and the
!   module alone is itself a check: the module depends on no physics.
!
! This program judges nothing. It prints what the module returned, and the
!   companion test (test_scf_convergence.py in src/tests) decides whether
!   that is right.
!
! INPUT, read list-directed from standard input: the number of blocks, and
!   then for each block a SEQUENCE OF ITERATIONS on one set of meshes, as
!   the engine makes one measurement in each iteration of its cycle:
!
!!   vectorLength  numChannels  numSites  numTypes  spinFlag
!!   numIterations
!!   then, for each site:
!!      numPointsHeld  numPointsInUse
!!      the weights                  one line (numPointsHeld numbers)
!!      the mesh operator            numPointsHeld lines; line p holds the
!!                                   value of every Gaussian at mesh point
!!                                   p (vectorLength numbers)
!!   then, for each iteration:
!!      potChange of channel 1       one line (vectorLength numbers)
!!      potChange of channel 2       (and so on for every channel)
!!      the valence charge           one line (vectorLength numbers)
!!      totalEnergy
!!      the charge of each type      one line (numTypes numbers)
!!      the moment of each type      one line; ONLY IF spinFlag is 1
!!      the moment of the cell       ONLY IF spinFlag is 1
!!      numLimits
!!      the limits                   numLimits lines, each: potential,
!!                                   energy, density, spin
!!   cleanUpFlag                     1: call cleanUpSCFConvergence after
!!                                   this block; 0: do not, so that the
!!                                   next block continues this sequence
!
!   numPointsHeld is the size the arrays are given and numPointsInUse the
!   number of points the module is told to look at, so that a test can put
!   numbers in the places beyond the last point in use and see that they
!   are left alone. spinFlag 1 stands for a spin polarized calculation: the
!   moments are then read and handed to the module.
!
! OUTPUT, for each iteration of each block:
!
!!   record  potentialChange  energyChange  densityChange
!!           siteChargeChange  momentChange  typeMomentChange   (one line)
!!   verdict  T or F                 one line for each set of limits
!
!   where T means that isConverged called the record converged against
!   that set of limits. Every real number is written with seventeen
!   significant figures, which is enough to recover a double precision
!   number exactly.
!
!****************************************************************************
program scfConvergenceTest

   ! Import the precision kinds and the module under test.
   use O_Kinds
   use O_SCFConvergence, only: convergenceRecord, convergenceLimits, &
         & startMeasure, addSiteToMeasure, finishMeasure, isConverged, &
         & cleanUpSCFConvergence

   ! Make sure that no funny variables are defined.
   implicit none

   ! The mesh of one site, kept for all the iterations of a block.
   type siteMesh
      integer :: numPointsInUse ! Points the module is told to look at.
      real (kind=double), allocatable, dimension (:)   :: weights
      real (kind=double), allocatable, dimension (:,:) :: operator
   end type siteMesh

   ! Define the variables of the program.
   integer :: numBlocks      ! Number of blocks in the input.
   integer :: block          ! Loop index over the blocks.
   integer :: vectorLength   ! Number of coefficients of the potential.
   integer :: numChannels    ! Number of spin directions.
   integer :: numSites       ! Number of sites in this block.
   integer :: numTypes       ! Number of types in this block.
   integer :: spinFlag       ! 1: spin polarized (moments are given).
   integer :: numIterations  ! Number of iterations in this block.
   integer :: iteration      ! Loop index over the iterations.
   integer :: site           ! Loop index over the sites.
   integer :: channel        ! Loop index over the channels.
   integer :: point          ! Loop index over the mesh points.
   integer :: numPointsHeld  ! Size of one site's mesh arrays.
   integer :: numLimits      ! Number of sets of limits to try.
   integer :: limitIndex     ! Loop index over them.
   integer :: cleanUpFlag    ! 1: clean up after this block.
   type (convergenceRecord) :: record ! What the module measured.
   type (convergenceLimits) :: limits ! One set of limits at a time.
   type (siteMesh), allocatable, dimension (:) :: meshes
   real (kind=double) :: totalEnergy
   real (kind=double) :: cellMoment
   real (kind=double), dimension (4) :: limitValues
   real (kind=double), allocatable, dimension (:,:) :: potChange
   real (kind=double), allocatable, dimension (:)   :: valenceRho
   real (kind=double), allocatable, dimension (:)   :: typeCharges
   real (kind=double), allocatable, dimension (:)   :: typeMoments

   read (*,*) numBlocks

   do block = 1, numBlocks

      read (*,*) vectorLength, numChannels, numSites, numTypes, spinFlag
      read (*,*) numIterations

      ! Read and keep the mesh of every site.
      allocate (meshes (numSites))
      do site = 1, numSites
         read (*,*) numPointsHeld, meshes(site)%numPointsInUse
         allocate (meshes(site)%weights  (numPointsHeld))
         allocate (meshes(site)%operator (vectorLength, numPointsHeld))
         read (*,*) meshes(site)%weights(:)
         do point = 1, numPointsHeld
            read (*,*) meshes(site)%operator(:,point)
         enddo
      enddo

      allocate (potChange   (vectorLength, numChannels))
      allocate (valenceRho  (vectorLength))
      allocate (typeCharges (numTypes))
      allocate (typeMoments (numTypes))

      do iteration = 1, numIterations

         ! Read what this iteration produced.
         do channel = 1, numChannels
            read (*,*) potChange(:,channel)
         enddo
         read (*,*) valenceRho(:)
         read (*,*) totalEnergy
         read (*,*) typeCharges(:)
         if (spinFlag == 1) then
            read (*,*) typeMoments(:)
            read (*,*) cellMoment
         endif

         ! Measure it, in the order in which the engine calls the module.
         call startMeasure (valenceRho)
         do site = 1, numSites
            call addSiteToMeasure (meshes(site)%operator, &
                  & meshes(site)%weights, meshes(site)%numPointsInUse, &
                  & potChange)
         enddo
         if (spinFlag == 1) then
            call finishMeasure (totalEnergy, typeCharges, record, &
                  & typeMoments, cellMoment)
         else
            call finishMeasure (totalEnergy, typeCharges, record)
         endif

         write (*,fmt="(a,6(1x,es25.17e3))") 'record', &
               & record%potentialChange, record%energyChange, &
               & record%densityChange, record%siteChargeChange, &
               & record%momentChange, record%typeMomentChange

         ! Try the record against each set of limits.
         read (*,*) numLimits
         do limitIndex = 1, numLimits
            read (*,*) limitValues(:)
            limits%potential = limitValues(1)
            limits%energy    = limitValues(2)
            limits%density   = limitValues(3)
            limits%spin      = limitValues(4)
            write (*,fmt="(a,1x,l1)") 'verdict', &
                  & isConverged (record, limits)
         enddo
      enddo

      deallocate (meshes, potChange, valenceRho, typeCharges, typeMoments)

      read (*,*) cleanUpFlag
      if (cleanUpFlag == 1) call cleanUpSCFConvergence
   enddo

end program scfConvergenceTest
