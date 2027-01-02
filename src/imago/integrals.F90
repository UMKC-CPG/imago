!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_Integrals

   ! Import necessary modules.
   use O_Kinds
   use O_Constants
   use HDF5

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Define matrices for the interaction integrals in terms of the core and
   !   valence sections and their interaction.  It is necessary to retain the
   !   overlap valeVale and coreVale separately for the purpose of
   !   orthogonalization of the other matrices, NP, EP, KE, MV, MM, DP, etc.
   !   matrices.
   ! The different matrices have different numbers of dimensions (indices)
   !   and (worse) the dimensions get used for different reasons in different
   !   cases. That is documented here. Big picture, every matrix needs a
   !   dimension for each of the names components (core and vale), some
   !   matrices need a dimension of kpoints, and a dimension for spin. The
   !   details are tricky.
   ! The Gamma matrices do not need a kpoint dimension at all. The spin
   !   dimension is needed only by the combined Hamiltonian matric because of
   !   the contribution of the EP to the Hamiltonian for an defined set of
   !   potential coefficients (spin up and down). When the EP is computed
   !   separately (outside of the combined Hamiltonian) the coefficients are
   !   not yet determined and so that matrix (EP) does not need a spin term.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:)   :: coreCore
   complex (kind=double), allocatable, dimension (:,:,:,:) :: coreCoreHam
   complex (kind=double), allocatable, dimension (:,:,:)   :: coreVale
   complex (kind=double), allocatable, dimension (:,:,:,:) :: coreValeHam
   complex (kind=double), allocatable, dimension (:,:,:)   :: coreValeOL
   complex (kind=double), allocatable, dimension (:,:)     :: valeCore
   complex (kind=double), allocatable, dimension (:,:,:)   :: valeCoreHam
   complex (kind=double), allocatable, dimension (:,:,:)   :: valeVale
   complex (kind=double), allocatable, dimension (:,:,:,:) :: valeValeHam
   complex (kind=double), allocatable, dimension (:,:,:)   :: valeValeOL
#else
   real    (kind=double), allocatable, dimension (:,:)     :: coreCoreGamma
   real    (kind=double), allocatable, dimension (:,:,:)   :: coreCoreHamGamma
   real    (kind=double), allocatable, dimension (:,:)     :: coreValeGamma
   real    (kind=double), allocatable, dimension (:,:,:)   :: coreValeHamGamma
   real    (kind=double), allocatable, dimension (:,:)     :: coreValeOLGamma
   real    (kind=double), allocatable, dimension (:,:)     :: valeCoreGamma
   real    (kind=double), allocatable, dimension (:,:,:)   :: valeCoreHamGamma
   real    (kind=double), allocatable, dimension (:,:)     :: valeValeGamma
   real    (kind=double), allocatable, dimension (:,:,:)   :: valeValeHamGamma
   real    (kind=double), allocatable, dimension (:,:,:)   :: valeValeOLGamma
#endif

   ! Define the parameters that are necessary to control the computation of
   !   each term in the total electronic potential.
   integer :: elecPotInteraction
   integer :: currPotTypeNumber
   integer :: currPotNumber
   integer :: currPotElement
   integer :: currAlphaNumber
   integer :: currMultiplicity
   real (kind=double) :: currPotAlpha
   integer (hsize_t), allocatable, dimension (:,:,:) :: anyElecPotInteraction
   integer :: hsize_t_bitsize ! Used to access any bit in the above array.
   integer :: matrixIndex
   integer :: cellIndex

   
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains

! The allocation routines below come in variant-specific pairs, one
!   member per build, following the same convention as readMatrix and
!   readMatrixGamma. The multi-k arrays carry a k-point axis that the
!   gamma-point arrays do not have, so the two forms take honestly
!   different argument lists: the gamma form has no use for numKPoints
!   and therefore does not accept it. Callers select the correct name
!   under the same preprocessor guard that selects everything else
!   variant-specific.
#ifndef GAMMA
subroutine allocateIntegralsSCF(coreDim,valeDim,numKPoints)

   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: coreDim
   integer, intent(in) :: valeDim
   integer, intent(in) :: numKPoints

   allocate (coreCore   (coreDim,coreDim,numKPoints))
   allocate (coreValeOL (coreDim,valeDim,numKPoints)) ! Used for all ortho
   allocate (valeVale   (valeDim,valeDim,numKPoints))

end subroutine allocateIntegralsSCF
#else
subroutine allocateIntegralsSCFGamma(coreDim,valeDim)

   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: coreDim
   integer, intent(in) :: valeDim

   allocate (coreCoreGamma   (coreDim,coreDim))
   allocate (coreValeOLGamma (coreDim,valeDim)) ! Used for all ortho
   allocate (valeValeGamma   (valeDim,valeDim))

end subroutine allocateIntegralsSCFGamma
#endif


#ifndef GAMMA
subroutine allocateIntegralsPSCF(coreDim,valeDim,numKPoints)

   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: coreDim
   integer, intent(in) :: valeDim
   integer, intent(in) :: numKPoints

   allocate (coreCore   (coreDim,coreDim,numKPoints))
   allocate (coreValeOL (coreDim,valeDim,numKPoints))
   allocate (valeVale   (valeDim,valeDim,numKPoints))

end subroutine allocateIntegralsPSCF
#else
subroutine allocateIntegralsPSCFGamma(coreDim,valeDim)

   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: coreDim
   integer, intent(in) :: valeDim

   allocate (coreCoreGamma   (coreDim,coreDim))
   allocate (coreValeOLGamma (coreDim,valeDim))
   allocate (valeValeGamma   (valeDim,valeDim))

end subroutine allocateIntegralsPSCFGamma
#endif


#ifndef GAMMA
subroutine reallocateIntegralsPSCF(coreDim,valeDim,numKPoints,spin)

   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: coreDim
   integer, intent(in) :: valeDim
   integer, intent(in) :: numKPoints
   integer, intent(in) :: spin

   deallocate(coreCore)
   deallocate(valeVale)
   allocate (coreCoreHam (coreDim,coreDim,numKPoints,spin))
   allocate (coreValeHam (coreDim,valeDim,numKPoints,spin))
   allocate (valeValeHam (valeDim,valeDim,numKPoints,spin))

end subroutine reallocateIntegralsPSCF
#else
subroutine reallocateIntegralsPSCFGamma(coreDim,valeDim,spin)

   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: coreDim
   integer, intent(in) :: valeDim
   integer, intent(in) :: spin

   deallocate(coreCoreGamma)
   deallocate(valeValeGamma)
   allocate (coreCoreHamGamma (coreDim,coreDim,spin))
   allocate (coreValeHamGamma (coreDim,valeDim,spin))
   allocate (valeValeHamGamma (valeDim,valeDim,spin))

end subroutine reallocateIntegralsPSCFGamma
#endif


! Standard two center overlap integral.
! Deal this rank its share of the atom pairs (PSEUDOCODE 32.3).  The
!   two-centre stages below walk every pair (i, j) with j >= i, row by
!   row, adding each pair's block into the full accumulator matrices.
!   Nothing is carried from one pair to the next, so any partition of
!   the pairs across ranks is exact: each rank's partial matrices
!   summed onto root are the serial matrices.  The pairs are numbered
!   in the order the loops visit them -- row i holds the
!   numAtomSites - i + 1 pairs (i, i..numAtomSites) -- and loadBalMPI
!   deals a contiguous range of that numbering to each rank.  This
!   routine converts the rank's range into loop bounds: the first and
!   last row it owns and, within those two rows, the first and last
!   column; the rows in between are whole.  At one rank the range is
!   every pair and the bounds are (1, 1) to (numAtomSites,
!   numAtomSites), which is the serial loop exactly.  The deal is by
!   pair COUNT; DESIGN 9.9 records the row-cost measurement that says
!   count balances the work within a factor of two, and the per-rank
!   seconds every stage logs are what confirm it.
!
! A rank with more ranks than pairs receives an empty range (last
!   before first); the bounds then make the outer loop or the inner
!   loop empty and the rank contributes zeros to the sum.
subroutine dealPairRange (iFirst, jFirst, iLast, jLast)

   ! Import necessary modules.
   use O_AtomicSites, only: numAtomSites
   use O_MPI, only: loadBalMPI

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.
   integer, intent(out) :: iFirst ! First row this rank walks.
   integer, intent(out) :: jFirst ! First column within that first row.
   integer, intent(out) :: iLast  ! Last row this rank walks.
   integer, intent(out) :: jLast  ! Last column within that last row.

   ! Define local variables.
   integer :: numPairs    ! numAtomSites * (numAtomSites + 1) / 2
   integer :: firstPair   ! This rank's range in the pair numbering.
   integer :: lastPair
   integer :: pairsBefore ! Pairs in the rows above the current row.
   integer :: rowLength   ! Pairs in the current row.
   integer :: i

   numPairs = numAtomSites * (numAtomSites + 1) / 2
   call loadBalMPI (numPairs, firstPair, lastPair)

   ! Walk the rows once (numAtomSites steps, nothing against the loop
   !   itself) to find the rows holding the first and the last pair.
   pairsBefore = 0
   iFirst = 0
   jFirst = 0
   iLast  = 0
   jLast  = 0
   do i = 1, numAtomSites
      rowLength = numAtomSites - i + 1
      if ((iFirst == 0) .and. (pairsBefore + rowLength >= firstPair)) then
         iFirst = i
         jFirst = i + (firstPair - pairsBefore - 1)
      endif
      if (pairsBefore + rowLength >= lastPair) then
         iLast = i
         jLast = i + (lastPair - pairsBefore - 1)
         exit
      endif
      pairsBefore = pairsBefore + rowLength
   enddo

end subroutine dealPairRange


! Combine the partial accumulators of a dealt two-centre stage onto
!   root and record the per-rank costs (PSEUDOCODE 32.4, 32.6 and
!   40.8).  Every rank calls this after its share of the pair loop: the
!   three accumulator matrices are summed onto root in place (a no-op
!   in the serial build), the reduce is timed, and two dealt phases go
!   to the stage timing report -- each rank's loop seconds, which are
!   the balance record DESIGN 9.9 asks for, and each rank's reduce
!   seconds, which are the price of every rank holding a full copy of
!   the matrices (the form accepted for today's cell sizes and expected
!   to be replaced; the number that decides when is kept on the record
!   from the first run).  The report itself is written by the stage's
!   end stamp.  The core-valence accumulator is passed in because the
!   overlap stage fills coreValeOL while the other three fill
!   coreVale; the valence-valence and core-core accumulators are the
!   module's own in every stage.
subroutine reducePairStage (opCode, coreValeTarget, loopSeconds)

   ! Import necessary modules.
   use O_Kinds
   use O_MPI, only: reduceSumMPI
   use O_TimeStamps, only: recordDealtPhase
   use, intrinsic :: iso_fortran_env, only: int64

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.
   integer, intent(in) :: opCode ! The calling stage's O_TimeStamps
         !   operation code, which its timing report is filed under.
#ifndef GAMMA
   complex (kind=double), dimension (:,:,:), intent(inout) :: coreValeTarget
#else
   real    (kind=double), dimension (:,:),   intent(inout) :: coreValeTarget
#endif
   real (kind=double), intent(in) :: loopSeconds ! This rank's loop time.

   ! Define local variables.
   integer (kind=int64) :: ticksBefore, ticksAfter, ticksPerSecond
   real (kind=double) :: reduceSeconds ! This rank's time in the reduce.

   ! Sum the three accumulators onto root, timing the whole exchange.
   call system_clock (ticksBefore, ticksPerSecond)
#ifndef GAMMA
   call reduceSumMPI (valeVale)
   call reduceSumMPI (coreValeTarget)
   call reduceSumMPI (coreCore)
#else
   call reduceSumMPI (valeValeGamma)
   call reduceSumMPI (coreValeTarget)
   call reduceSumMPI (coreCoreGamma)
#endif
   call system_clock (ticksAfter)

   ! Hand this rank's two times to the stage timing report.  Both calls
   !   are collective: every rank makes them, in this order.  Note that
   !   a rank's reduce time includes any wait for slower ranks to
   !   arrive, so the rank that finishes its loop last shows the
   !   shortest reduce.
   reduceSeconds = real (ticksAfter - ticksBefore, double) &
         & / real (ticksPerSecond, double)
   call recordDealtPhase (opCode, 'pair loop', loopSeconds)
   call recordDealtPhase (opCode, 'reduce', reduceSeconds)

end subroutine reducePairStage


subroutine gaussOverlapOL(numComponents,fullCVDims,packedVVDims,did,CVdid,aid)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
#ifndef GAMMA
   use O_KPoints, only: numKPoints ! Gamma build: no k-point slabs.
#endif
   use O_GaussianRelations, only: alphaDist
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector
   use O_GaussianIntegrals, only: overlap2CIntg
   use O_Basis, only: initializeAtomSite
   use O_IntgSaving
   use O_MPI, only: mpiRank, bcastIntVecMPI
   use, intrinsic :: iso_fortran_env, only: int64
#ifndef GAMMA
   use O_MatrixSubs, only: readMatrix
#else
   use O_MatrixSubs, only: readMatrixGamma
#endif

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.  The HDF5 handles are declared
   !   allocatable (PSEUDOCODE 32.2) because only root allocates them:
   !   every rank calls this routine, and an unallocated worker copy is
   !   a conforming actual argument for an allocatable dummy where it
   !   would not be for an explicit-shape one.  Only root dereferences
   !   them, at the attribute read below and in orthoOL.
   integer, intent(in) :: numComponents
   integer(hsize_t), dimension(2), intent(in) :: fullCVDims
   integer(hsize_t), dimension(2), intent(in) :: packedVVDims
   integer(hid_t), allocatable, dimension(:), intent(in) :: did
   integer(hid_t), allocatable, dimension(:,:), intent(in) :: CVdid
   integer(hid_t), intent(in) :: aid

   ! Define local variables for logging and loop control
   integer :: i,j,k,l,m ! Loop index variables

   ! The dealt pair range of this rank and the loop clock (PSEUDOCODE
   !   32.3, 32.6): the first and last row this rank walks, the first
   !   and last column within those rows, the inner-loop bounds of the
   !   current row, and the loop's wall time for the per-rank log.
   integer :: iFirst, jFirst, iLast, jLast
   integer :: jStart, jStop
   integer (kind=int64) :: loopTicksBefore, loopTicksAfter, ticksPerSecond
   real (kind=double) :: loopSeconds
   integer (kind=int64) :: orthoTicksBefore, orthoTicksAfter ! Clock
         !   readings around root's orthogonalize-and-write step.
   integer, dimension (1) :: stageDoneVerdict ! Root's attribute read
   integer :: hdf5Status
   integer :: hdferr
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Atom specific variables that change with each atom pair loop iteration.
   integer,              dimension (2)    :: currentAtomType
   integer,              dimension (2)    :: currentElements
   integer,              dimension (2)    :: currentNumAlphas
   integer,              dimension (2)    :: currentNumCoreStates
   integer,              dimension (2)    :: currentNumValeStates
   integer,              dimension (2)    :: currentNumTotalStates
   integer, allocatable, dimension (:,:)  :: currentlmIndex
   integer, allocatable, dimension (:,:)  :: currentlmAlphaIndex
   real (kind=double), dimension (dim3,2) :: currentPosition
   real (kind=double), allocatable, dimension (:,:)   :: currentAlphas
   real (kind=double), allocatable, dimension (:,:,:) :: currentBasisFns

   ! Alpha loop variables.  Once an overlap has been determined to exist for
   !   two atoms (including lattice shifting) a loop is initiated that goes
   !   over the alphas of those two atoms.  These variables are used there.
   integer :: currentMode ! A simple flag indicating weather (1) the alphas from
         ! from atom 1 are being compared to the smallest untested alpha of
         !  atom 2, or (2) the other way around.  Case (0) is just the initial
         !  state.
   integer :: maxAlpha1Used ! Simply the largest alpha used from the current
         ! atom pair.
   integer, dimension (2) :: alphaIndex ! This tracks which alphas of the
         ! current atom pair are being tested for overlap.
   real (kind=double), dimension (16,16) :: oneAlphaPair ! The overlap from
         ! one alpha pair.
   real (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn2 ! The
         ! above overlap times the basis function from atom 2.  This is
         ! accumulated with each iteration of the alpha loop.
   logical :: contrib  ! At least one alpha pair contributes.  For the nuc and
         ! elec calculations this also requires that the pot term contribute.


   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:) :: currentPair
#else
   real (kind=double), allocatable, dimension (:,:) :: currentPairGamma
#endif
   real (kind=double), allocatable, dimension (:,:) :: pairXBasisFn12


   ! Local position and direction vectors and radii
   real (kind=double), dimension (dim3) :: latticeVector ! Vector to lattice
         ! point closest to the difference between the unit cell positions for
         ! atom 1 and atom 2.
   real (kind=double), dimension (dim3) :: shiftedAtomPos ! The position of
         ! atom 2 shifted to each relevant lattice point.
   real (kind=double) :: atomSiteSepSqrd ! The square of the minimum distance
         ! seperating atom 1 and atom 2 according to their unit cell positions
         ! shifted by the lattice point closest to their difference.
   real (kind=double) :: shiftedAtomSiteSep ! The seperation distance between
         ! atom 1 and the shifted position of atom 2.
   real (kind=double) :: currentNegligLimit ! The distance beyond which all
         ! alpha pairs are considered to have no overlap.
   real (kind=double) :: maxLatticeRadius ! Maximum radius beyond which no
         ! lattice points will be considered for integration.

   ! Define variables used only if the overlap was already done and now we
   !   just need to read in the coreValeOL result to help with
   !   orthogonalization of other integral matrices in the future.
#ifndef GAMMA
   ! These staging buffers exist only in the multi-k build: readMatrix
   !   fills separate real and imaginary parts before combining them
   !   into the complex coreValeOL, while the gamma build's
   !   readMatrixGamma reads its purely real matrix directly.
   real (kind=double), allocatable, dimension(:,:) :: tempRealCoreVale
   real (kind=double), allocatable, dimension(:,:) :: tempImagCoreVale
#endif

   ! Define variables for gauss integrals
   integer :: l1l2Switch
   integer, dimension(16) :: powerOfTwo = (/0,1,1,1,2,2,2,2,2,3,3,3,3,3,3,3/)
!integer, dimension (2) :: coreStateNum
!integer :: q,r

   ! Record the beginning of this phase of the setup calculation.
   call timeStampStart(8)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.  Only root holds the attribute handle
   !   (PSEUDOCODE 32.2), so root reads the verdict and every rank
   !   receives it: all ranks then take the same branch, and a finished
   !   stage is skipped by everyone together.
   hdf5Status = 0
   if (mpiRank == 0) then
      attribIntDims(1) = 1
      call h5aread_f(aid,H5T_NATIVE_INTEGER,hdf5Status,attribIntDims,hdferr)
      if (hdferr /= 0) stop 'Failed to read atom overlap status.'
   endif
   stageDoneVerdict(1) = hdf5Status
   call bcastIntVecMPI (stageDoneVerdict)
   hdf5Status = stageDoneVerdict(1)
   if (hdf5Status == 1) then
      write(20,*) "Two-center overlap already exists. Skipping."
      call timeStampEnd(8)
      ! The file work of the skip branch is root's: closing the
      !   attribute and reading the core-valence overlap back.  The
      !   workers receive that matrix by the broadcast that follows
      !   this stage in setupSCF (PSEUDOCODE 25.1).
      if (mpiRank == 0) then
         call h5aclose_f(aid,hdferr)
         if (hdferr /= 0) stop 'Failed to close atom overlap status.'

         write(20,*) "Reading in overlap CV results."
#ifndef GAMMA
         if (coreDim > 0) then
            allocate(tempRealCoreVale(coreDim,valeDim))
            allocate(tempImagCoreVale(coreDim,valeDim))
            do i = 1, numKPoints
               call readMatrix (CVdid(:,i),coreValeOL(:,:,i),&
                     & tempRealCoreVale,tempImagCoreVale,fullCVDims,&
                     & coreDim,valeDim)
            enddo
            deallocate(tempRealCoreVale)
            deallocate(tempImagCoreVale)
         endif
#else
         if (coreDim > 0) then
            call readMatrixGamma (CVdid(1,1),coreValeOLGamma(:,:),&
                  & fullCVDims,coreDim,valeDim)
         endif
#endif
      endif
      return
   endif


   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2       (16,maxNumAtomAlphas,maxNumStates))
   allocate (pairXBasisFn12      (maxNumStates,maxNumStates))
#ifndef GAMMA
   allocate (currentPair         (maxNumStates,maxNumStates,numKPoints))
#else
   allocate (currentPairGamma    (maxNumStates,maxNumStates))
#endif


   ! Initialize key matrices
#ifndef GAMMA
   coreValeOL (:,:,:) = 0.0_double
   valeVale   (:,:,:) = 0.0_double
   coreCore   (:,:,:) = 0.0_double
#else
   coreValeOLGamma (:,:) = 0.0_double
   valeValeGamma   (:,:) = 0.0_double
   coreCoreGamma   (:,:) = 0.0_double
#endif

   ! Take this rank's share of the atom pairs (PSEUDOCODE 32.3) and
   !   start the loop clock.  At one rank the share is every pair and
   !   the loops below are the serial loops exactly.
   call dealPairRange (iFirst, jFirst, iLast, jLast)
   call system_clock (loopTicksBefore, ticksPerSecond)

   ! Begin atom-atom overlap loops over this rank's rows.
   do i = iFirst, iLast

      ! Obtain local copies of key data from larger global data structures for
      !   the first looped atom.
      call initializeAtomSite(i,1,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)

      ! Begin a loop over the other atoms in the system: the whole row
      !   j = i .. numAtomSites, except that this rank's first and last
      !   rows may begin or end part way along.
      jStart = i
      jStop  = numAtomSites
      if (i == iFirst) jStart = jFirst
      if (i == iLast)  jStop  = jLast
      do j = jStart, jStop

         ! Obtain local copies of key data from larger global data structures
         !   for the second looped atom.
         call initializeAtomSite(j,2,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)


         ! At this point all the data that defines the nature of the two atoms
         !   in this pair have been copied and defined.

         ! Find the lattice point closest to the difference between the two
         !   atom sites.
         call findLatticeVector((currentPosition(:,1)-currentPosition(:,2)),&
               & latticeVector)
!latticeVector(:) = 0.0_double

         ! Determine the square of the minimum seperation distance between the
         !   two atoms.
         atomSiteSepSqrd = sum((currentPosition(:,1) - currentPosition(:,2) - &
               & latticeVector(:))**2)

         ! Obtain the maximum distance from either atom where the overlap
         !   is considered to be non-negligable.
         currentNegligLimit = alphaDist(1,1,currentElements(1),&
               & currentElements(2))
!write(20,*) "aSSS,cNL", atomSiteSepSqrd, currentNegligLimit

         ! Determine if there are no alpha terms for this atom pair that fall
         !   within the current negligability limit.  Cycle if there are none.
         if (atomSiteSepSqrd > currentNegligLimit) cycle

         ! Determine the maximum radius beyond which no lattice point will be
         !   considered to contribute to the overlap integral for this atom
         !   pair.  (This is the law of cosines c^2 = a^2 + b^2 + 2ab*cos(g)
         !   with g = gamma = angle between a and b.  Here atomSiteSepSqrd=a^2,
         !   currentNegligLimit = b^2,g=0.)
         maxLatticeRadius = atomSiteSepSqrd + currentNegligLimit + 2.0_double*&
                          & sqrt(atomSiteSepSqrd * currentNegligLimit)

         ! Check if we have to check more lattice points than were determined
         !   to be needed by comparing the maxlatticeRadius to the maximum
         !   radius of the lattice points defined earlier.
         if (maxLatticeRadius > cellSizesReal(numCellsReal)) then
            write (20,*) 'More lattice points needed for this atom overlap pair'
            write (20,*) 'maxLatticeRadius requested=',maxLatticeRadius
            write (20,*) 'max available=',cellSizesReal(numCellsReal)
            stop
         endif

         ! Initialize the matrix for this atom pair that will record the
         !   overlap integrals with bloch vector (kpoint) phase factors.
#ifndef GAMMA
         currentPair(:,:,:) = 0.0_double
#else
         currentPairGamma(:,:) = 0.0_double
#endif

         ! Begin a loop over all the lattice points to shift the position of
         !   atom number 2 to all the replicated cells.
         do k = 1, numCellsReal

            ! Exit the loop when we have exceeded the necessary number of
            !   lattice points based on distance.
!write (20,*) "ijk,cSR,mLR",i,j,k, cellSizesReal(k),maxLatticeRadius
            if (cellSizesReal(k) > maxLatticeRadius) exit
!if ((i==1) .and. (j==2)) then
!write (20,*) "Got here 1 k", k
!endif
            ! Obtain the position of atom #2 shifted by the current lattice.
            shiftedAtomPos(:) = currentPosition(:,2) + latticeVector(:) + &
                  & cellDimsReal(:,k)

            ! Obtain the square of the magnitude of the seperation vector
            !   between atom 1 and the shifted position of atom 2.
            shiftedAtomSiteSep = sum ((currentPosition(:,1) - &
                  & shiftedAtomPos(:))**2)
!if ((i==1) .and. (j==2)) then
!write (20,*) "cP1", currentPosition(:,1)
!write (20,*) "cP2", currentPosition(:,2)
!write (20,*) "lV", latticeVector(:)
!write (20,*) "cDR", cellDimsReal(:,k)
!write (20,*) "sAP", shiftedAtomPos(:)
!write (20,*) "Got here 1b sASS cNL", k, shiftedAtomSiteSep, currentNegligLimit
!endif

            ! Determine if this shifted atom position puts it outside of the
            !   above determined negligability limit for this atom pair.
            if (shiftedAtomSiteSep > currentNegligLimit) cycle
!if ((i==1) .and. (j==2)) then
!write (20,*) "Got here 2 k", k
!endif

            ! Initialize a matrix to hold the product of the overlap integrals
            ! times the atom2 basis functions.
            pairXBasisFn2(:,:currentNumAlphas(1),&
                  &:currentNumTotalStates(2)) = 0.0_double

            ! Initialize a variable to track the largest atomic alpha used
            !   from atom 1.
            maxAlpha1Used = 0

            ! Now we start loops over the alphas of each atomic type.  For each
            !   alpha pair the overlap is tested to determine if it is
            !   negligable or not.  The alphas for atom 1 are tested in turn
            !   with the first alpha of atom 2.  After all the atom 1 alphas
            !   have been tested or the test fails we test all the alphas
            !   of atom 2 with the first alpha of atom 1 until all the alphas
            !   of atom 2 have been used or the test fails.  Then we increment
            !   the loop counter by 1.  The second iteration of the loop
            !   obviously works just like the first except that the only
            !   difference is that instead of starting with the first alphas
            !   of atom 1 and atom 2, we always start with the second alphas
            !   of both atoms.

            ! The loop must be up to the smaller number of alphas.
            do l = 1, min(currentNumAlphas(1),currentNumAlphas(2))
!if ((i==1) .and. (j==2)) then
!write (20,*) "Got here 3 k,l", k,l
!endif

               ! Set the mode to zero to say that we are incrementing through
               !   neither the atom 1 alpha array nor the atom 2 alpha array.
               currentMode = 0

               ! Initialize the matrix index values for the two alphas.
               alphaIndex(:) = l

               ! Check if this alpha pair has any non-negligable contribution.
               if (alphaDist(l,l,currentElements(1),currentElements(2)) < &
                     & shiftedAtomSiteSep) exit
!if ((i==1) .and. (j==2)) then
!write (20,*) "Got here 4 k,l,aD sASS", k,l,alphaDist(l,l,currentElements(1),currentElements(2)),shiftedAtomSiteSep
!endif

               ! Start looping over atomic alphas looking for a negligable
               !   contribution for each alpha pair.
               do while (.true.)

                  ! Check if we are going through atom 1 alphas.
                  if (currentMode == 1) then

                     ! Go to the next atom 1 alpha
                     alphaIndex(1) = alphaIndex(1) + 1

                     ! Check if there are no alphas left to do for atom 1
                     if (alphaIndex(1) > currentNumAlphas(1)) then

                        ! Switch mode to go through atom 2 alphas on the
                        !   current diagonal alpha of atom 1.
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     endif

                  ! Check if we are going through atom 2 alphas.
                  elseif (currentMode == 2) then

                     ! Go to the next atom 2 alpha
                     alphaIndex(2) = alphaIndex(2) + 1

                     ! Check if there are no alphas left to do for atom 2
                     if (alphaIndex(2) > currentNumAlphas(2)) exit
                  endif

                  ! Check if this atom alpha pair has any non negligable
                  !   overlap. If it does not, then cycle or exit as needed.
                  if (alphaDist(alphaIndex(1),alphaIndex(2),&
                        & currentElements(1),currentElements(2)) < &
                        & shiftedAtomSiteSep) then

                     ! Switch mode to go through atom 2 alphas on the current
                     !   diagonal alpha of atom 1.
                     if (currentMode == 1) then
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     else
                        exit
                     endif
                  endif

                  ! If we are in the initial state of "no searching" then
                  !   switch the mode from that state to the state of
                  !   searching along alphas from atom 1 while keeping the
                  !   atom 2 alpha fixed.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif

                  ! At this point a sufficient overlap between atomic Gaussians
                  !   has been shown to exist. FIX: This appears to be a
                  !   useless term. Similarly, the .eqv. test below becomes
                  !   useless.
                  contrib = .true.

                  ! Calculate the opcode to do the correct set of integrals
                  !   for the current alpha pair
                  l1l2Switch = ishft(1,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
                        &+ ishft(16,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

                  ! We can proceed with the next step of the calculation.
                  !   This is the actual integral.             
                  call overlap2CIntg (currentAlphas(alphaIndex(1),1),&
                        & currentAlphas(alphaIndex(2),2), &
                        & currentPosition(:,1), shiftedAtomPos(:),&
                        & l1l2Switch, oneAlphaPair)
!if ((i==1) .and. (j<=2) .and. (k==1)) then
!do q = 1,9
!do r = 1,9
!write(20,*) "r,q,oAP",r,q,l1l2Switch,oneAlphaPair(r,q)
!enddo
!enddo
!endif

                  ! Collect the results of the overlap of the current alpha
                  !   times the basis functions of atom 2.
                  if (contrib .eqv. .true.) then
                     do m = 1, currentNumTotalStates(2)

                        ! Only the states of atom 2 that the current atom 2
                        !   alpha actually contributes to are accumulated.
                        !   Every alpha serves the lowest orbital types of
                        !   its atom, and the alphas that also serve higher
                        !   l come first in the alpha list, so each alpha
                        !   has an lm coverage (1, 4, 9 or 16, held in
                        !   currentlmAlphaIndex) that never increases along
                        !   the list.  A state whose lm slot lies above that
                        !   coverage has a basis coefficient of exactly zero
                        !   for this alpha by construction, and the kernel
                        !   wrote nothing valid in that column of
                        !   oneAlphaPair, so the term is skipped: it would
                        !   cost a row of multiplies to add nothing (or,
                        !   with an undefined column, to add garbage).
                        if (currentlmIndex(m,2) > &
                              & currentlmAlphaIndex(alphaIndex(2),2)) cycle

                        pairXBasisFn2(:currentlmAlphaIndex(alphaIndex(1),1),&
                              & alphaIndex(1),m) = &
                              & pairXBasisFn2(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m) + &
                              & oneAlphaPair(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2)) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                     enddo

                     ! Update the maximum alpha used from atom 1.
                     maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l

            ! As long as at least *some* alpha from atom 1 was used then the
            !   pairXBasisFn2 will be non-zero and we should process it.
            if (maxAlpha1Used > 0) then

               ! At this point all the alpha loops are complete and we can form
               !   a product with the atom 1 basis function to give the overlap
               !   integral in a complete basis representation.
               call multWithBasisFn1 (currentBasisFns,pairXBasisFn2, &
                     & pairXBasisFn12,currentlmIndex,currentNumTotalStates, &
                     & maxAlpha1Used)

               ! Collect this atom 1, atom 2 basis function overlap matrix for
               !   all bloch vectors (kpoints) with phase factors appropriate
               !   to the current atom 2 lattice vector.  NOTE that the k
               !   index is over the number of cells in the superlattice.
#ifndef GAMMA
               call applyPhaseFactors (currentPair,pairXBasisFn12(1:&
                     & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                     & currentNumTotalStates(1),currentNumTotalStates(2),k,0)
#else
               call applyPhaseFactorsGamma (currentPairGamma,pairXBasisFn12(1:&
                     & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                     & currentNumTotalStates(1),currentNumTotalStates(2),0)
#endif
            endif
         enddo !(k superlattice)

         ! At this point all the lattice sums for the current atom pair are
         !   complete.

         ! So now we can arrange the data from this atom into a set of three
         !   large matrices.  A valence-valence matrix, a core-valence matrix,
         !   and a core-core matrix.

#ifndef GAMMA
         ! First we must make a correction for the atom 2 lattice origin shift.
!write(20,*) "i,j,lV=",i,j,latticeVector(:)
!if ((i==1) .and. (j==2)) then
!write(20,*) "cP(5-6,1,2)", currentPair(5,1,2),currentPair(6,1,2)
!write(20,*) "cP(5-6,1,26)", currentPair(5,1,26),currentPair(6,1,26)
!endif
         call kPointLatticeOriginShift (currentNumTotalStates,currentPair,&
               & latticeVector)
!if ((i==1) .and. (j==2)) then
!write(20,*) "cP(5-6,1,2)", currentPair(5,1,2),currentPair(6,1,2)
!write(20,*) "cP(5-6,1,26)", currentPair(5,1,26),currentPair(6,1,26)
!endif
         call saveCurrentPair(i,j,numKPoints,currentPair,valeVale,&
               & coreValeOL,coreCore)
!if ((i==1) .and. (j==2)) then
!write(20,*) "vV(5-6,10,2)", valeVale(5,10,2), valeVale(6,10,2)
!write(20,*) "vV(5-6,10,26)", valeVale(5,10,26), valeVale(6,10,26)
!endif
#else
         call saveCurrentPairGamma(i,j,currentPairGamma,&
               & valeValeGamma,coreValeOLGamma,coreCoreGamma)
#endif
      enddo ! (Atom loop #2)
   enddo    ! (Atom loop #1)

   ! At this point all atom pairs have been computed.  Now, we compute the
   !   valeVale with the effects of the core orthogonalization.  We can also
   !   deallocate a bunch of arrays and matrices that are no longer needed.
   deallocate (currentBasisFns)
   deallocate (currentAlphas)
   deallocate (currentlmAlphaIndex)
   deallocate (currentlmIndex)
   deallocate (pairXBasisFn2)
   deallocate (pairXBasisFn12)
#ifndef GAMMA
   deallocate (currentPair)
#else
   deallocate (currentPairGamma)
#endif

   ! Stop the loop clock and combine every rank's partial matrices onto
   !   root (PSEUDOCODE 32.4); the per-rank loop and reduce seconds go
   !   to the stage timing report under this stage's operation code, 8.
   !   In the serial build the reduce is a no-op.
   call system_clock (loopTicksAfter)
   loopSeconds = real (loopTicksAfter - loopTicksBefore, double) &
         & / real (ticksPerSecond, double)
#ifndef GAMMA
   call reducePairStage (8, coreValeOL, loopSeconds)
#else
   call reducePairStage (8, coreValeOLGamma, loopSeconds)
#endif

   ! Perform orthogonalization and save the results to disk.  Root
   !   only: it holds the file handles and the summed matrices.  The
   !   core-valence overlap stays allocated on every rank because the
   !   term stage's orthogonalization needs it there (PSEUDOCODE 25.1).
   !   The step is timed and reported as a rank-0-only phase: it is the
   !   part of this stage that more ranks cannot shorten (PSEUDOCODE
   !   40.8).
   if (mpiRank == 0) then
      call system_clock (orthoTicksBefore)
      call orthoOL(numComponents,fullCVDims,packedVVDims,did,CVdid,aid)
      call system_clock (orthoTicksAfter)
      call recordRootPhase (8, 'orthogonalize + write', &
            & real (orthoTicksAfter - orthoTicksBefore, double) &
            & / real (ticksPerSecond, double))
   endif

   ! Record the completion of this gaussian integration set.
   call timeStampEnd (8)

end subroutine gaussOverlapOL


! Two center Kinetic Energy overlap integrals.
subroutine gaussOverlapKE(packedVVDims,did,aid)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
#ifndef GAMMA
   use O_KPoints, only: numKPoints ! Gamma build: no k-point slabs.
#endif
   use O_GaussianRelations, only: alphaDist
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector
   use O_GaussianIntegrals, only: kinetic2CIntg
   use O_Basis, only: initializeAtomSite
   use O_IntgSaving
   use O_MPI, only: mpiRank, bcastIntVecMPI
   use, intrinsic :: iso_fortran_env, only: int64

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.  The dataset handles are allocatable
   !   because only root allocates them (PSEUDOCODE 32.2; see the note
   !   in gaussOverlapOL).
   integer(hsize_t), dimension(2), intent(in) :: packedVVDims
   integer(hid_t), allocatable, dimension(:), intent(in) :: did
   integer(hid_t), intent(in) :: aid

   ! Define local variables for logging and loop control
   integer :: i,j,k,l,m ! Loop index variables

   ! The dealt pair range of this rank and the loop clock (PSEUDOCODE
   !   32.3, 32.6); see gaussOverlapOL.
   integer :: iFirst, jFirst, iLast, jLast
   integer :: jStart, jStop
   integer (kind=int64) :: loopTicksBefore, loopTicksAfter, ticksPerSecond
   real (kind=double) :: loopSeconds
   integer (kind=int64) :: orthoTicksBefore, orthoTicksAfter ! Clock
         !   readings around root's orthogonalize-and-write step.
   integer, dimension (1) :: stageDoneVerdict ! Root's attribute read
   integer :: hdf5Status
   integer :: hdferr
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Atom specific variables that change with each atom pair loop iteration.
   integer,              dimension (2)    :: currentAtomType
   integer,              dimension (2)    :: currentElements
   integer,              dimension (2)    :: currentNumAlphas
   integer,              dimension (2)    :: currentNumCoreStates
   integer,              dimension (2)    :: currentNumValeStates
   integer,              dimension (2)    :: currentNumTotalStates
   integer, allocatable, dimension (:,:)  :: currentlmIndex
   integer, allocatable, dimension (:,:)  :: currentlmAlphaIndex
   real (kind=double), dimension (dim3,2) :: currentPosition
   real (kind=double), allocatable, dimension (:,:)   :: currentAlphas
   real (kind=double), allocatable, dimension (:,:,:) :: currentBasisFns

   ! Alpha loop variables.  Once an overlap has been determined to exist for
   !   two atoms (including lattice shifting) a loop is initiated that goes
   !   over the alphas of those two atoms.  These variables are used there.
   integer :: currentMode ! A simple flag indicating weather (1) the alphas
         ! from atom 1 are being compared to the smallest untested alpha of
         ! atom 2, or (2) the other way around.  Case (0) is just the initial
         ! state.
   integer :: maxAlpha1Used ! Simply the largest alpha used from the current
         ! atom pair.
   integer, dimension (2) :: alphaIndex ! This tracks which alphas of the
         ! current atom pair are being tested for overlap.
   real (kind=double), dimension (16,16) :: oneAlphaPair ! The overlap from
         ! one alpha pair.
   real (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn2 ! The
         ! above overlap times the basis function from atom 2.  This is
         ! accumulated with each iteration of the alpha loop.
   logical :: contrib  ! At least one alpha pair contributes.  For the nuc and
         ! elec calculations this also requires that the pot term contribute.


   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:) :: currentPair
#else
   real (kind=double), allocatable, dimension (:,:) :: currentPairGamma
#endif
   real (kind=double), allocatable, dimension (:,:) :: pairXBasisFn12


   ! Local position and direction vectors and radii
   real (kind=double), dimension (dim3) :: latticeVector ! Vector to lattice
         ! point closest to the difference between the unit cell positions for
         ! atom 1 and atom 2.
   real (kind=double), dimension (dim3) :: shiftedAtomPos ! The position of
         ! atom 2 shifted to each relevant lattice point.
   real (kind=double) :: atomSiteSepSqrd ! The square of the minimum distance
         ! seperating atom 1 and atom 2 according to their unit cell positions
         ! shifted by the lattice point closest to their difference.
   real (kind=double) :: shiftedAtomSiteSep ! The seperation distance between
         ! atom 1 and the shifted position of atom 2.
   real (kind=double) :: currentNegligLimit ! The distance beyond which all
         ! alpha pairs are considered to have no overlap.
   real (kind=double) :: maxLatticeRadius ! Maximum radius beyond which no
         ! lattice points will be considered for integration.

   ! Define variables for gauss integrals
   integer :: l1l2Switch
   integer, dimension(16) :: powerOfTwo = (/0,1,1,1,2,2,2,2,2,3,3,3,3,3,3,3/)

   ! Record the beginning of this phase of the setup calculation.
   call timeStampStart (9)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.
   ! Root reads the completion attribute and every rank receives the
   !   verdict (PSEUDOCODE 32.2; see gaussOverlapOL).
   hdf5Status = 0
   if (mpiRank == 0) then
      attribIntDims(1) = 1
      call h5aread_f(aid,H5T_NATIVE_INTEGER,hdf5Status,&
            & attribIntDims,hdferr)
      if (hdferr /= 0) stop 'Failed to read atom KE overlap status.'
   endif
   stageDoneVerdict(1) = hdf5Status
   call bcastIntVecMPI (stageDoneVerdict)
   hdf5Status = stageDoneVerdict(1)
   if (hdf5Status == 1) then
      write(20,*) "Two-center KE overlap already exists. Skipping."
      call timeStampEnd(9)
      if (mpiRank == 0) then
         call h5aclose_f(aid,hdferr)
         if (hdferr /= 0) stop 'Failed to close atom KE overlap status.'
      endif
      return
   endif

   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2       (16,maxNumAtomAlphas,maxNumStates))
   allocate (pairXBasisFn12      (maxNumStates,maxNumStates))
#ifndef GAMMA
   allocate (coreVale            (coreDim,valeDim,numKPoints))
   allocate (currentPair         (maxNumStates,maxNumStates,numKPoints))
#else
   allocate (coreValeGamma       (coreDim,valeDim))
   allocate (currentPairGamma    (maxNumStates,maxNumStates))
#endif


   ! Initialize key matrices
#ifndef GAMMA
   coreVale (:,:,:) = 0.0_double
   valeVale (:,:,:) = 0.0_double
   coreCore (:,:,:) = 0.0_double
#else
   coreValeGamma (:,:) = 0.0_double
   valeValeGamma (:,:) = 0.0_double
   coreCoreGamma (:,:) = 0.0_double
#endif

   ! Take this rank's share of the atom pairs (PSEUDOCODE 32.3) and
   !   start the loop clock; see gaussOverlapOL.
   call dealPairRange (iFirst, jFirst, iLast, jLast)
   call system_clock (loopTicksBefore, ticksPerSecond)

   ! Begin atom-atom overlap loops over this rank's rows.
   do i = iFirst, iLast

      ! Obtain local copies of key data from larger global data structures for
      !   the first looped atom.
      call initializeAtomSite(i,1,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)

      ! Begin a loop over the other atoms in the system: the whole row
      !   except in this rank's first and last rows (see gaussOverlapOL).
      jStart = i
      jStop  = numAtomSites
      if (i == iFirst) jStart = jFirst
      if (i == iLast)  jStop  = jLast
      do j = jStart, jStop

         ! Obtain local copies of key data from larger global data structures
         !   for the second looped atom.
         call initializeAtomSite(j,2,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)


         ! At this point all the data that defines the nature of the two atoms
         !   in this pair have been copied and defined.

         ! Find the lattice point closest to the difference between the two
         !   atom sites.
         call findLatticeVector((currentPosition(:,1)-currentPosition(:,2)),&
               & latticeVector)

         ! Determine the square of the minimum seperation distance between the
         !   two atoms.
         atomSiteSepSqrd = sum((currentPosition(:,1) - currentPosition(:,2) - &
               & latticeVector(:))**2)

         ! Obtain the maximum distance from either atom where the overlap
         !   is considered to be non-negligable.
         currentNegligLimit = alphaDist(1,1,currentElements(1),&
               & currentElements(2))

         ! Determine if there are no alpha terms for this atom pair that fall
         !   within the current negligability limit.  Cycle if there are none.
         if (atomSiteSepSqrd > currentNegligLimit) cycle

         ! Determine the maximum radius beyond which no lattice point will be
         !   considered to contribute to the overlap integral for this atom
         !   pair.  (This is the law of cosines c^2 = a^2 + b^2 + 2ab*cos(g)
         !   with g = gamma = angle between a and b.  Here atomSiteSepSqrd=a^2,
         !   currentNegligLimit = b^2,g=0.)
         maxLatticeRadius = atomSiteSepSqrd + currentNegligLimit + 2.0_double*&
                          & sqrt(atomSiteSepSqrd * currentNegligLimit)

         ! Check if we have to check more lattice points than were determined
         !   to be needed by comparing the maxlatticeRadius to the maximum
         !   radius of the lattice points defined earlier.
         if (maxLatticeRadius > cellSizesReal(numCellsReal)) then
            write (20,*) 'More lattice points needed for this atom overlap pair'
            write (20,*) 'maxLatticeRadius requested=',maxLatticeRadius
            write (20,*) 'max available=',cellSizesReal(numCellsReal)
            stop
         endif

         ! Initialize the matrix for this atom pair that will record the
         !   overlap integrals with bloch vector (kpoint) phase factors.
#ifndef GAMMA
         currentPair(:,:,:) = 0.0_double
#else
         currentPairGamma(:,:) = 0.0_double
#endif

         ! Begin a loop over all the lattice points to shift the position of
         !   atom number 2 to all the replicated cells.
         do k = 1, numCellsReal

            ! Exit the loop when we have exceeded the necessary number of
            !   lattice points based on distance.
            if (cellSizesReal(k) > maxLatticeRadius) exit

            ! Obtain the position of atom #2 shifted by the current lattice.
            shiftedAtomPos(:) = currentPosition(:,2) + latticeVector(:) + &
                  & cellDimsReal(:,k)

            ! Obtain the square of the magnitude of the seperation vector
            !   between atom 1 and the shifted position of atom 2.
            shiftedAtomSiteSep = sum ((currentPosition(:,1) - &
                  & shiftedAtomPos(:))**2)

            ! Determine if this shifted atom position puts it outside of the
            !   above determined negligability limit for this atom pair.
            if (shiftedAtomSiteSep > currentNegligLimit) cycle


            ! Initialize a matrix to hold the product of the overlap integrals
            ! times the atom2 basis functions.
            pairXBasisFn2(:,:currentNumAlphas(1),&
                  &:currentNumTotalStates(2)) = 0.0_double

            ! Initialize a variable to track the largest atomic alpha used
            !   from atom 1.
            maxAlpha1Used = 0

            ! Now we start loops over the alphas of each atomic type.  For each
            !   alpha pair the overlap is tested to determine if it is
            !   negligable or not.  The alphas for atom 1 are tested in turn
            !   with the first alpha of atom 2.  After all the atom 1 alphas
            !   have been tested or the test fails we test all the alphas
            !   of atom 2 with the first alpha of atom 1 until all the alphas
            !   of atom 2 have been used or the test fails.  Then we increment
            !   the loop counter by 1.  The second iteration of the loop
            !   obviously works just like the first except that the only
            !   difference is that instead of starting with the first alphas
            !   of atom 1 and atom 2, we always start with the second alphas
            !   of both atoms.

            ! The loop must be up to the smaller number of alphas.
            do l = 1, min(currentNumAlphas(1),currentNumAlphas(2))

               ! Set the mode to zero to say that we are incrementing through
               !   neither the atom 1 alpha array nor the atom 2 alpha array.
               currentMode = 0

               ! Initialize the matrix index values for the two alphas.
               alphaIndex(:) = l

               ! Check if this alpha pair has any non-negligable contribution.
               if (alphaDist(l,l,currentElements(1),currentElements(2)) < &
                     & shiftedAtomSiteSep) exit

               ! Start looping over atomic alphas looking for a negligable
               !   contribution for each alpha pair.
               do while (.true.)

                  ! Check if we are going through atom 1 alphas.
                  if (currentMode == 1) then

                     ! Go to the next atom 1 alpha
                     alphaIndex(1) = alphaIndex(1) + 1

                     ! Check if there are no alphas left to do for atom 1
                     if (alphaIndex(1) > currentNumAlphas(1)) then

                        ! Switch mode to go through atom 2 alphas on the
                        !   current diagonal alpha of atom 1.
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     endif

                  ! Check if we are going through atom 2 alphas.
                  elseif (currentMode == 2) then

                     ! Go to the next atom 2 alpha
                     alphaIndex(2) = alphaIndex(2) + 1

                     ! Check if there are no alphas left to do for atom 2
                     if (alphaIndex(2) > currentNumAlphas(2)) exit
                  endif

                  ! Check if this atom alpha pair has any non negligable
                  !   overlap.
                  if (alphaDist(alphaIndex(1),alphaIndex(2),currentElements(1),&
                        & currentElements(2)) < shiftedAtomSiteSep) then

                     ! Switch mode to go through atom 2 alphas on the current
                     !   diagonal alpha of atom 1.
                     if (currentMode == 1) then
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     else
                        exit
                     endif
                  endif

                  ! At this point a sufficient overlap between atomic Gaussians
                  !   has been shown to exist. FIX: This appears to be a
                  !   useless term. Similarly, the .eqv. test below becomes
                  !   useless.
                  contrib = .true.

                  ! Calculate the opcode to do the correct set of integrals
                  ! for the current alpha pair
                  l1l2Switch = ishft(1,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
                        &+ ishft(16,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

                  ! We can proceed with the next step of the calculation. This
                  ! is the actual integral.
                  call kinetic2CIntg (currentAlphas(alphaIndex(1),1),&
                        & currentAlphas(alphaIndex(2),2), &
                        & currentPosition(:,1), shiftedAtomPos(:),&
                        & l1l2Switch, oneAlphaPair)

                  ! We can proceed with the next step of the calculation. This
                  !   is the actual integral.
                  !call KEInteg (oneAlphaPair,&
                  !      & currentlmAlphaIndex (alphaIndex(1),1),&
                  !      & currentlmAlphaIndex (alphaIndex(2),2),&
                  !      & currentAlphas(alphaIndex(1),1),&
                  !      & currentAlphas(alphaIndex(2),2),&
                  !      & currentPosition(:,1),shiftedAtomPos(:))

                  ! Collect the results of the overlap of the current alpha
                  !   times the basis functions of atom 2.
                  if (contrib .eqv. .true.) then
                     do m = 1, currentNumTotalStates(2)

                        ! Skip the states of atom 2 that lie above the lm
                        !   coverage of the current atom 2 alpha: their basis
                        !   coefficient is zero for this alpha and the kernel
                        !   left that column of oneAlphaPair unwritten.  See
                        !   the same test in gaussOverlapOL for the reasoning.
                        if (currentlmIndex(m,2) > &
                              & currentlmAlphaIndex(alphaIndex(2),2)) cycle

                        pairXBasisFn2(:currentlmAlphaIndex(alphaIndex(1),1),&
                              & alphaIndex(1),m) = &
                              & pairXBasisFn2(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m) + &
                              & oneAlphaPair(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2)) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                     enddo

                     ! Update the maximum alpha used from atom 1.
                     maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)
                  endif

                  ! Switch mode from the initial state of no searching to the
                  !   state of searching along alphas from atom 1.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l

            ! At this point all the alpha loops are complete and we can form a
            !   product with the atom 1 basis function to give the overlap
            !   integral in a complete basis representation.
            call multWithBasisFn1 (currentBasisFns,pairXBasisFn2, &
                  & pairXBasisFn12,currentlmIndex,currentNumTotalStates, &
                  & maxAlpha1Used)

            ! Collect this atom 1, atom 2 basis function overlap matrix for all
            !   bloch vectors (kpoints) with phase factors appropriate to the
            !   current atom 2 lattice vector.  NOTE that the k index is over
            !   the number of cells in the superlattice.
#ifndef GAMMA
            call applyPhaseFactors (currentPair,pairXBasisFn12(1:&
                  & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                  & currentNumTotalStates(1),currentNumTotalStates(2),k,0)
#else
            call applyPhaseFactorsGamma (currentPairGamma,pairXBasisFn12(1:&
                  & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                  & currentNumTotalStates(1),currentNumTotalStates(2),0)
#endif
         enddo !(k superlattice)

         ! At this point all the lattice sums for the current atom pair are
         !   complete.

         ! So now we can arrange the data from this atom into a set of three
         !   large matrices.  A valence-valence matrix, a core-valence matrix,
         !   and a core-core matrix.

#ifndef GAMMA
         ! First we must make a correction for the atom 2 lattice origin shift.
         call kPointLatticeOriginShift (currentNumTotalStates,currentPair,&
               & latticeVector)
         call saveCurrentPair(i,j,numKPoints,currentPair,valeVale,&
               & coreVale,coreCore)
#else
         call saveCurrentPairGamma(i,j,currentPairGamma,&
               & valeValeGamma,coreValeGamma,coreCoreGamma)
#endif
      enddo ! (Atom loop #2)
   enddo    ! (Atom loop #1)

   ! At this point all atom pairs have been computed.  Now, we compute the
   !   valeVale with the effects of the core orthogonalization.  We can also
   !   deallocate a bunch of arrays and matrices that are no longer needed.
   deallocate (currentBasisFns)
   deallocate (currentAlphas)
   deallocate (currentlmAlphaIndex)
   deallocate (currentlmIndex)
   deallocate (pairXBasisFn2)
   deallocate (pairXBasisFn12)
#ifndef GAMMA
   deallocate (currentPair)
#else
   deallocate (currentPairGamma)
#endif

   ! Stop the loop clock and combine every rank's partial matrices onto
   !   root (PSEUDOCODE 32.4); see gaussOverlapOL.
   call system_clock (loopTicksAfter)
   loopSeconds = real (loopTicksAfter - loopTicksBefore, double) &
         & / real (ticksPerSecond, double)
#ifndef GAMMA
   call reducePairStage (9, coreVale, loopSeconds)
#else
   call reducePairStage (9, coreValeGamma, loopSeconds)
#endif

   ! Perform orthogonalization and save the results to disk.  The 2 is an
   !   operation code signifying that a non-overlap orthogonalization should be
   !   done, and specifically that the result is for kinetic energy and that
   !   it should be written to the KE portion of the hdf5 file.  Root
   !   only; ortho frees the core-valence accumulator on its way out, so
   !   a worker, which never enters it, frees its own copy here.  The
   !   step is timed and reported as a rank-0-only phase of this stage
   !   (operation code 9): the part more ranks cannot shorten.
   if (mpiRank == 0) then
      call system_clock (orthoTicksBefore)
      call ortho(2,packedVVDims,did,aid)
      call system_clock (orthoTicksAfter)
      call recordRootPhase (9, 'orthogonalize + write', &
            & real (orthoTicksAfter - orthoTicksBefore, double) &
            & / real (ticksPerSecond, double))
   else
#ifndef GAMMA
      deallocate (coreVale)
#else
      deallocate (coreValeGamma)
#endif
   endif

   ! Record the completion of this gaussian integration set.
   call timeStampEnd (9)

end subroutine gaussOverlapKE


! Two center mass velocity overlap integrals.
subroutine gaussOverlapMV(packedVVDims,did,aid)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
#ifndef GAMMA
   use O_KPoints, only: numKPoints ! Gamma build: no k-point slabs.
#endif
   use O_GaussianRelations, only: alphaDist
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector
   use O_GaussianIntegrals, only: massVel2CIntg
   use O_Basis, only: initializeAtomSite
   use O_IntgSaving
   use O_MPI, only: mpiRank, bcastIntVecMPI
   use, intrinsic :: iso_fortran_env, only: int64

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.  The dataset handles are allocatable
   !   because only root allocates them (PSEUDOCODE 32.2; see the note
   !   in gaussOverlapOL).
   integer(hsize_t), dimension(2), intent(in) :: packedVVDims
   integer(hid_t), allocatable, dimension(:), intent(in) :: did
   integer(hid_t), intent(in) :: aid

   ! Define local variables for logging and loop control
   integer :: i,j,k,l,m ! Loop index variables

   ! The dealt pair range of this rank and the loop clock (PSEUDOCODE
   !   32.3, 32.6); see gaussOverlapOL.
   integer :: iFirst, jFirst, iLast, jLast
   integer :: jStart, jStop
   integer (kind=int64) :: loopTicksBefore, loopTicksAfter, ticksPerSecond
   real (kind=double) :: loopSeconds
   integer (kind=int64) :: orthoTicksBefore, orthoTicksAfter ! Clock
         !   readings around root's orthogonalize-and-write step.
   integer, dimension (1) :: stageDoneVerdict ! Root's attribute read
   integer :: hdf5Status
   integer :: hdferr
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Atom specific variables that change with each atom pair loop iteration.
   integer,              dimension (2)    :: currentAtomType
   integer,              dimension (2)    :: currentElements
   integer,              dimension (2)    :: currentNumAlphas
   integer,              dimension (2)    :: currentNumCoreStates
   integer,              dimension (2)    :: currentNumValeStates
   integer,              dimension (2)    :: currentNumTotalStates
   integer, allocatable, dimension (:,:)  :: currentlmIndex
   integer, allocatable, dimension (:,:)  :: currentlmAlphaIndex
   real (kind=double), dimension (dim3,2) :: currentPosition
   real (kind=double), allocatable, dimension (:,:)   :: currentAlphas
   real (kind=double), allocatable, dimension (:,:,:) :: currentBasisFns

   ! Alpha loop variables.  Once an overlap has been determined to exist for
   !   two atoms (including lattice shifting) a loop is initiated that goes
   !   over the alphas of those two atoms.  These variables are used there.
   integer :: currentMode ! A simple flag indicating weather (1) the alphas from
         ! atom 1 are being compared to the smallest untested alpha of atom 2,
         ! or (2) the other way around.  Case (0) is just the initial state.
   integer :: maxAlpha1Used ! Simply the largest alpha used from the current
         ! atom pair.
   integer, dimension (2) :: alphaIndex ! This tracks which alphas of the
         ! current atom pair are being tested for overlap.
   real (kind=double), dimension (16,16) :: oneAlphaPair ! The overlap from
         ! one alpha pair.
   real (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn2 ! The
         ! above overlap times the basis function from atom 2.  This is
         ! accumulated with each iteration of the alpha loop.
   logical :: contrib  ! At least one alpha pair contributes.  For the nuc and
         ! elec calculations this also requires that the pot term contribute.


   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:) :: currentPair
#else
   real (kind=double), allocatable, dimension (:,:) :: currentPairGamma
#endif
   real (kind=double), allocatable, dimension (:,:) :: pairXBasisFn12


   ! Local position and direction vectors and radii
   real (kind=double), dimension (dim3) :: latticeVector ! Vector to lattice
         ! point closest to the difference between the unit cell positions for
         ! atom 1 and atom 2.
   real (kind=double), dimension (dim3) :: shiftedAtomPos ! The position of
         ! atom 2 shifted to each relevant lattice point.
   real (kind=double) :: atomSiteSepSqrd ! The square of the minimum distance
         ! seperating atom 1 and atom 2 according to their unit cell positions
         ! shifted by the lattice point closest to their difference.
   real (kind=double) :: shiftedAtomSiteSep ! The seperation distance between
         ! atom 1 and the shifted position of atom 2.
   real (kind=double) :: currentNegligLimit ! The distance beyond which all
         ! alpha pairs are considered to have no overlap.
   real (kind=double) :: maxLatticeRadius ! Maximum radius beyond which no
         ! lattice points will be considered for integration.

   ! Define variables for gauss integrals
   integer :: l1l2Switch
   integer, dimension(16) :: powerOfTwo = (/0,1,1,1,2,2,2,2,2,3,3,3,3,3,3,3/)

   ! Record the beginning of this phase of the setup calculation.
   call timeStampStart (30)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.
   ! Root reads the completion attribute and every rank receives the
   !   verdict (PSEUDOCODE 32.2; see gaussOverlapOL).
   hdf5Status = 0
   if (mpiRank == 0) then
      attribIntDims(1) = 1
      call h5aread_f(aid,H5T_NATIVE_INTEGER,hdf5Status,&
            & attribIntDims,hdferr)
      if (hdferr /= 0) stop 'Failed to read atom MV overlap status.'
   endif
   stageDoneVerdict(1) = hdf5Status
   call bcastIntVecMPI (stageDoneVerdict)
   hdf5Status = stageDoneVerdict(1)
   if (hdf5Status == 1) then
      write(20,*) "Two-center MV overlap already exists. Skipping."
      call timeStampEnd(30)
      if (mpiRank == 0) then
         call h5aclose_f(aid,hdferr)
         if (hdferr /= 0) stop 'Failed to close atom MV overlap status.'
      endif
      return
   endif

   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2       (16,maxNumAtomAlphas,maxNumStates))
   allocate (pairXBasisFn12      (maxNumStates,maxNumStates))
#ifndef GAMMA
   allocate (coreVale            (coreDim,valeDim,numKPoints))
   allocate (currentPair         (maxNumStates,maxNumStates,numKPoints))
#else
   allocate (coreValeGamma       (coreDim,valeDim))
   allocate (currentPairGamma    (maxNumStates,maxNumStates))
#endif


   ! Initialize key matrices
#ifndef GAMMA
   coreVale (:,:,:) = 0.0_double
   valeVale (:,:,:) = 0.0_double
   coreCore (:,:,:) = 0.0_double
#else
   coreValeGamma (:,:) = 0.0_double
   valeValeGamma (:,:) = 0.0_double
   coreCoreGamma (:,:) = 0.0_double
#endif

   ! Take this rank's share of the atom pairs (PSEUDOCODE 32.3) and
   !   start the loop clock; see gaussOverlapOL.
   call dealPairRange (iFirst, jFirst, iLast, jLast)
   call system_clock (loopTicksBefore, ticksPerSecond)

   ! Begin atom-atom overlap loops over this rank's rows.
   do i = iFirst, iLast

      ! Obtain local copies of key data from larger global data structures for
      !   the first looped atom.
      call initializeAtomSite(i,1,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)

      ! Begin a loop over the other atoms in the system: the whole row
      !   except in this rank's first and last rows (see gaussOverlapOL).
      jStart = i
      jStop  = numAtomSites
      if (i == iFirst) jStart = jFirst
      if (i == iLast)  jStop  = jLast
      do j = jStart, jStop

         ! Obtain local copies of key data from larger global data structures
         !   for the second looped atom.
         call initializeAtomSite(j,2,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)


         ! At this point all the data that defines the nature of the two atoms
         !   in this pair have been copied and defined.

         ! Find the lattice point closest to the difference between the two
         !   atom sites.
         call findLatticeVector((currentPosition(:,1)-currentPosition(:,2)),&
               & latticeVector)

         ! Determine the square of the minimum seperation distance between the
         !   two atoms.
         atomSiteSepSqrd = sum((currentPosition(:,1) - currentPosition(:,2) - &
               & latticeVector(:))**2)

         ! Obtain the maximum distance from either atom where the overlap
         !   is considered to be non-negligable.
         currentNegligLimit = alphaDist(1,1,currentElements(1),&
               & currentElements(2))

         ! Determine if there are no alpha terms for this atom pair that fall
         !   within the current negligability limit.  Cycle if there are none.
         if (atomSiteSepSqrd > currentNegligLimit) cycle

         ! Determine the maximum radius beyond which no lattice point will be
         !   considered to contribute to the overlap integral for this atom
         !   pair.  (This is the law of cosines c^2 = a^2 + b^2 + 2ab*cos(g)
         !   with g = gamma = angle between a and b.  Here atomSiteSepSqrd=a^2,
         !   currentNegligLimit = b^2,g=0.)
         maxLatticeRadius = atomSiteSepSqrd + currentNegligLimit + 2.0_double*&
                          & sqrt(atomSiteSepSqrd * currentNegligLimit)

         ! Check if we have to check more lattice points than were determined
         !   to be needed by comparing the maxlatticeRadius to the maximum
         !   radius of the lattice points defined earlier.
         if (maxLatticeRadius > cellSizesReal(numCellsReal)) then
            write (20,*) 'More lattice points needed for this atom overlap pair'
            write (20,*) 'maxLatticeRadius requested=',maxLatticeRadius
            write (20,*) 'max available=',cellSizesReal(numCellsReal)
            stop
         endif

         ! Initialize the matrix for this atom pair that will record the
         !   overlap integrals with bloch vector (kpoint) phase factors.
#ifndef GAMMA
         currentPair(:,:,:) = 0.0_double
#else
         currentPairGamma(:,:) = 0.0_double
#endif

         ! Begin a loop over all the lattice points to shift the position of
         !   atom number 2 to all the replicated cells.
         do k = 1, numCellsReal

            ! Exit the loop when we have exceeded the necessary number of
            !   lattice points based on distance.
            if (cellSizesReal(k) > maxLatticeRadius) exit

            ! Obtain the position of atom #2 shifted by the current lattice.
            shiftedAtomPos(:) = currentPosition(:,2) + latticeVector(:) + &
                  & cellDimsReal(:,k)

            ! Obtain the square of the magnitude of the seperation vector
            !   between atom 1 and the shifted position of atom 2.
            shiftedAtomSiteSep = sum ((currentPosition(:,1) - &
                  & shiftedAtomPos(:))**2)

            ! Determine if this shifted atom position puts it outside of the
            !   above determined negligability limit for this atom pair.
            if (shiftedAtomSiteSep > currentNegligLimit) cycle


            ! Initialize a matrix to hold the product of the overlap integrals
            ! times the atom2 basis functions.
            pairXBasisFn2(:,:currentNumAlphas(1),&
                  &:currentNumTotalStates(2)) = 0.0_double

            ! Initialize a variable to track the largest atomic alpha used
            !   from atom 1.
            maxAlpha1Used = 0

            ! Now we start loops over the alphas of each atomic type.  For each
            !   alpha pair the overlap is tested to determine if it is
            !   negligable or not.  The alphas for atom 1 are tested in turn
            !   with the first alpha of atom 2.  After all the atom 1 alphas
            !   have been tested or the test fails we test all the alphas
            !   of atom 2 with the first alpha of atom 1 until all the alphas
            !   of atom 2 have been used or the test fails.  Then we increment
            !   the loop counter by 1.  The second iteration of the loop
            !   obviously works just like the first except that the only
            !   difference is that instead of starting with the first alphas
            !   of atom 1 and atom 2, we always start with the second alphas
            !   of both atoms.

            ! The loop must be up to the smaller number of alphas.
            do l = 1, min(currentNumAlphas(1),currentNumAlphas(2))

               ! Set the mode to zero to say that we are incrementing through
               !   neither the atom 1 alpha array nor the atom 2 alpha array.
               currentMode = 0

               ! Initialize the matrix index values for the two alphas.
               alphaIndex(:) = l

               ! Check if this alpha pair has any non-negligable contribution.
               if (alphaDist(l,l,currentElements(1),currentElements(2)) < &
                     & shiftedAtomSiteSep) exit

               ! Start looping over atomic alphas looking for a negligable
               !   contribution for each alpha pair.
               do while (.true.)

                  ! Check if we are going through atom 1 alphas. NOTE: when
                  !   this while-loop starts currentMode==0 so that both the
                  !   if and elseif conditions will be false.
                  if (currentMode == 1) then

                     ! Go to the next atom 1 alpha
                     alphaIndex(1) = alphaIndex(1) + 1

                     ! Check if there are no alphas left to do for atom 1
                     if (alphaIndex(1) > currentNumAlphas(1)) then

                        ! Switch mode to go through atom 2 alphas on the
                        !   current diagonal alpha of atom 1.
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     endif

                  ! Check if we are going through atom 2 alphas.
                  elseif (currentMode == 2) then

                     ! Go to the next atom 2 alpha
                     alphaIndex(2) = alphaIndex(2) + 1

                     ! Check if there are no alphas left to do for atom 2
                     if (alphaIndex(2) > currentNumAlphas(2)) exit
                  endif

                  ! Check if this atom alpha pair has any non negligable
                  !   overlap. If it does not, then cycle or exit as needed.
                  if (alphaDist(alphaIndex(1),alphaIndex(2),currentElements(1),&
                        & currentElements(2)) < shiftedAtomSiteSep) then

                     ! If we are (were) iterating through atom 1 alphas, then
                     !   switch mode to go through atom 2 alphas on the current
                     !   diagonal alpha of atom 1. Otherwise, if we must have
                     !   already been going through the atom 2 alphas and so
                     !   we can exit.
                     if (currentMode == 1) then
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     else
                        exit
                     endif
                  endif

                  ! If we are in the initial state of "no searching" then
                  !   switch the mode from that state to the state of
                  !   searching along alphas from atom 1 while keeping the
                  !   atom 2 alpha fixed.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif

                  ! At this point a sufficient overlap between atomic Gaussians
                  !   has been shown to exist. FIX: This appears to be a
                  !   useless term. Similarly, the .eqv. test below becomes
                  !   useless.
                  contrib = .true.

                  ! Calculate the opcode to do the correct set of integrals
                  ! for the current alpha pair
                  l1l2Switch = ishft(1,&
                        & (powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
                        & + ishft(16,&
                        & (powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

                  ! We can proceed with the next step of the calculation. This
                  ! is the actual integral.
                  call massVel2CIntg (currentAlphas(alphaIndex(1),1),&
                        & currentAlphas(alphaIndex(2),2),&
                        & currentPosition(:,1), shiftedAtomPos(:),&
                        & l1l2Switch, oneAlphaPair)

                  ! Collect the results of the overlap of the current alpha
                  !   times the basis functions of atom 2. Note that a minus
                  !   sign is used in the accumulation because the mass
                  !   velocity term has an overall negative contribution to
                  !   the Hamiltonian.
                  if (contrib .eqv. .true.) then
                     do m = 1, currentNumTotalStates(2)

                        ! Skip the states of atom 2 that lie above the lm
                        !   coverage of the current atom 2 alpha: their basis
                        !   coefficient is zero for this alpha and the kernel
                        !   left that column of oneAlphaPair unwritten.  See
                        !   the same test in gaussOverlapOL for the reasoning.
                        if (currentlmIndex(m,2) > &
                              & currentlmAlphaIndex(alphaIndex(2),2)) cycle

                        pairXBasisFn2(:currentlmAlphaIndex(alphaIndex(1),1),&
                              & alphaIndex(1),m) = &
                              & pairXBasisFn2(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m) - &
                              & oneAlphaPair(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2)) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                     enddo

                     ! Update the maximum alpha used from atom 1.
                     maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l

            ! As long as at least *some* alpha from atom 1 was used then the
            !   pairXBasisFn2 will be non-zero and we should process it.
            if (maxAlpha1Used > 0) then

               ! At this point all the alpha loops are complete and we can
               !   form a product with the atom 1 basis function to give
               !   the overlap integral in a complete basis representation.
               call multWithBasisFn1 (currentBasisFns,pairXBasisFn2, &
                     & pairXBasisFn12,currentlmIndex,currentNumTotalStates, &
                     & maxAlpha1Used)

            ! Collect this atom 1, atom 2 basis function overlap matrix for
            !   all bloch vectors (kpoints) with phase factors appropriate to
            !   the current atom 2 lattice vector.  NOTE that the k index is
            !   over the number of cells in the superlattice.
#ifndef GAMMA
               call applyPhaseFactors (currentPair,pairXBasisFn12(1:&
                     & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                     & currentNumTotalStates(1),currentNumTotalStates(2),k,0)
#else
               call applyPhaseFactorsGamma (currentPairGamma,pairXBasisFn12(1:&
                     & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                     & currentNumTotalStates(1),currentNumTotalStates(2),0)
#endif
            endif
         enddo !(k superlattice)

         ! At this point all the lattice sums for the current atom pair are
         !   complete.

         ! So now we can arrange the data from this atom into a set of three
         !   large matrices.  A valence-valence matrix, a core-valence matrix,
         !   and a core-core matrix.

#ifndef GAMMA
         ! First we must make a correction for the atom 2 lattice origin shift.
         call kPointLatticeOriginShift (currentNumTotalStates,currentPair,&
               & latticeVector)
         call saveCurrentPair(i,j,numKPoints,currentPair,valeVale,&
               & coreVale,coreCore)
#else
         call saveCurrentPairGamma(i,j,currentPairGamma,&
               & valeValeGamma,coreValeGamma,coreCoreGamma)
#endif
      enddo ! (Atom loop #2)
   enddo    ! (Atom loop #1)

   ! At this point all atom pairs have been computed.  Now, we compute the
   !   valeVale with the effects of the core orthogonalization.  We can also
   !   deallocate a bunch of arrays and matrices that are no longer needed.
   deallocate (currentBasisFns)
   deallocate (currentAlphas)
   deallocate (currentlmAlphaIndex)
   deallocate (currentlmIndex)
   deallocate (pairXBasisFn2)
   deallocate (pairXBasisFn12)
#ifndef GAMMA
   deallocate (currentPair)
#else
   deallocate (currentPairGamma)
#endif

   ! Stop the loop clock and combine every rank's partial matrices onto
   !   root (PSEUDOCODE 32.4); see gaussOverlapOL.
   call system_clock (loopTicksAfter)
   loopSeconds = real (loopTicksAfter - loopTicksBefore, double) &
         & / real (ticksPerSecond, double)
#ifndef GAMMA
   call reducePairStage (30, coreVale, loopSeconds)
#else
   call reducePairStage (30, coreValeGamma, loopSeconds)
#endif

   ! Perform orthogonalization and save the results to disk.  The 5 is an
   !   operation code signifying that a non-overlap orthogonalization should be
   !   done, and specifically that the result is for mass velocity and that
   !   it should be written to the MV portion of the hdf5 file.  Root
   !   only; a worker frees the core-valence accumulator itself (see
   !   gaussOverlapKE).  The step is timed and reported as a rank-0-only
   !   phase of this stage (time stamp operation code 30).
   if (mpiRank == 0) then
      call system_clock (orthoTicksBefore)
      call ortho(5,packedVVDims,did,aid)
      call system_clock (orthoTicksAfter)
      call recordRootPhase (30, 'orthogonalize + write', &
            & real (orthoTicksAfter - orthoTicksBefore, double) &
            & / real (ticksPerSecond, double))
   else
#ifndef GAMMA
      deallocate (coreVale)
#else
      deallocate (coreValeGamma)
#endif
   endif

   ! Record the completion of this gaussian integration set.
   call timeStampEnd (30)

end subroutine gaussOverlapMV


! Nuclear potential three center with 1/r overlap integrals.
subroutine gaussOverlapNP(packedVVDims,did,aid)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3, smallThresh
#ifndef GAMMA
   use O_KPoints, only: numKPoints ! Gamma build: no k-point slabs.
#endif
   use O_GaussianRelations, only: alphaDist, alphaNucDist
   use O_PotTypes, only: potTypes, numPotTypes
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector
   use O_Basis, only: initializeAtomSite
   use O_IntgSaving
   use O_MPI, only: mpiRank, bcastIntVecMPI
   use, intrinsic :: iso_fortran_env, only: int64

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.  The dataset handles are allocatable
   !   because only root allocates them (PSEUDOCODE 32.2; see the note
   !   in gaussOverlapOL).
   integer(hsize_t), dimension(2), intent(in) :: packedVVDims
   integer(hid_t), allocatable, dimension(:), intent(in) :: did
   integer(hid_t), intent(in) :: aid

   ! Define local variables for logging and loop control
   integer :: i,j,k,l,m ! Loop index variables

   ! The dealt pair range of this rank and the loop clock (PSEUDOCODE
   !   32.3, 32.6); see gaussOverlapOL.
   integer :: iFirst, jFirst, iLast, jLast
   integer :: jStart, jStop
   integer (kind=int64) :: loopTicksBefore, loopTicksAfter, ticksPerSecond
   real (kind=double) :: loopSeconds
   integer (kind=int64) :: orthoTicksBefore, orthoTicksAfter ! Clock
         !   readings around root's orthogonalize-and-write step.
   integer, dimension (1) :: stageDoneVerdict ! Root's attribute read
   integer :: hdf5Status
   integer :: hdferr
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Atom specific variables that change with each atom pair loop iteration.
   integer,              dimension (2)    :: currentAtomType
   integer,              dimension (2)    :: currentElements
   integer,              dimension (2)    :: currentNumAlphas
   integer,              dimension (2)    :: currentNumCoreStates
   integer,              dimension (2)    :: currentNumValeStates
   integer,              dimension (2)    :: currentNumTotalStates
   integer, allocatable, dimension (:,:)  :: currentlmIndex
   integer, allocatable, dimension (:,:)  :: currentlmAlphaIndex
   real (kind=double), dimension (dim3,2) :: currentPosition
   real (kind=double), allocatable, dimension (:,:)   :: currentAlphas
   real (kind=double), allocatable, dimension (:,:,:) :: currentBasisFns

   ! Alpha loop variables.  Once an overlap has been determined to exist for
   !   two atoms (including lattice shifting) a loop is initiated that goes
   !   over the alphas of those two atoms.  These variables are used there.
   integer :: currentMode ! A simple flag indicating weather (1) the alphas from
         ! atom 1 are being compared to the smallest untested alpha of atom 2,
         ! or (2) the other way around.  Case (0) is just the initial state.
   integer :: maxAlpha1Used ! Simply the largest alpha used from the current
         ! atom pair.
   integer, dimension (2) :: alphaIndex ! This tracks which alphas of the
         ! current atom pair are being tested for overlap.
   real (kind=double), dimension (16,16) :: oneAlphaPair ! The overlap from
         ! one alpha pair.
   real (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn2 ! The
         ! above overlap times the basis function from atom 2.  This is
         ! accumulated with each iteration of the alpha loop.
   logical :: contrib  ! At least one alpha pair contributes.  For the nuc and
         ! elec calculations this also requires that the pot term contribute.


   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:) :: currentPair
#else
   real (kind=double), allocatable, dimension (:,:) :: currentPairGamma
#endif
   real (kind=double), allocatable, dimension (:,:) :: pairXBasisFn12


   ! Local position and direction vectors and radii
   real (kind=double), dimension (dim3) :: latticeVector ! Vector to lattice
         ! point closest to the difference between the unit cell positions for
         ! atom 1 and atom 2.
   real (kind=double), dimension (dim3) :: shiftedAtomPos ! The position of
         ! atom 2 shifted to each relevant lattice point.
   real (kind=double) :: atomSiteSepSqrd ! The square of the minimum distance
         ! seperating atom 1 and atom 2 according to their unit cell positions
         ! shifted by the lattice point closest to their difference.
   real (kind=double) :: shiftedAtomSiteSep ! The seperation distance between
         ! atom 1 and the shifted position of atom 2.
   real (kind=double) :: currentNegligLimit ! The distance beyond which all
         ! alpha pairs are considered to have no overlap.
   real (kind=double) :: maxLatticeRadius ! Maximum radius beyond which no
         ! lattice points will be considered for integration.

   ! The lists of the nuclei in reach of a pair of atoms, one list for
   !   each potential type (DESIGN 50.6, PSEUDOCODE 82). They are made once
   !   for each image of atom 2 by makeTypeSiteLists (which explains the
   !   three tables whose names begin "reach"), and are read by nuclearPE
   !   for every pair of alphas.
   real (kind=double), allocatable, dimension (:,:) :: listedSites ! The
         ! position of every entry of every list, the lists end to end.
   real (kind=double), allocatable, dimension (:) :: listedSepSqrd ! For
         ! each entry, a lower bound of its squared distance from
         ! listCentre, by which a reader knows where to stop.
   real (kind=double), allocatable, dimension (:) :: typeMaxReach ! For
         ! each potential type, the square of the widest reach of its
         ! nuclei for the pair of atoms in hand.
   integer, allocatable, dimension (:) :: reachFirstSite
   integer, allocatable, dimension (:) :: reachFirstEntry
   integer, allocatable, dimension (:) :: reachLastEntry
   integer :: numTypesInReach ! The number of types that have a list.
   real (kind=double) :: pairFactor ! One minus the squared separation of
         ! the two atoms over the largest at which their most diffuse
         ! Gaussians still overlap: the part of the reach that depends on
         ! the pair of atoms and not on the nucleus.
   real (kind=double), dimension (dim3) :: listCentre ! The point midway
         ! between atom 1 and the image of atom 2.

   ! Record the beginning of this phase of the setup calculation.
   call timeStampStart (10)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.
   ! Root reads the completion attribute and every rank receives the
   !   verdict (PSEUDOCODE 32.2; see gaussOverlapOL).
   hdf5Status = 0
   if (mpiRank == 0) then
      attribIntDims(1) = 1
      call h5aread_f(aid,H5T_NATIVE_INTEGER,hdf5Status,&
            & attribIntDims,hdferr)
      if (hdferr /= 0) stop 'Failed to read atom nuclear overlap status.'
   endif
   stageDoneVerdict(1) = hdf5Status
   call bcastIntVecMPI (stageDoneVerdict)
   hdf5Status = stageDoneVerdict(1)
   if (hdf5Status == 1) then
      write(20,*) "Three-center nuclear overlap already exists. Skipping."
      call timeStampEnd(10)
      if (mpiRank == 0) then
         call h5aclose_f(aid,hdferr)
         if (hdferr /= 0) stop 'Failed to close atom Nuc overlap status.'
      endif
      return
   endif

   ! Allocate the lists of nuclei in reach. The two arrays of entries are
   !   made longer by makePotSiteList if a pair of atoms ever needs more,
   !   so 1024 is a starting size and not a limit. The tables have one
   !   element for each potential type, which is the most they can need.
   allocate (listedSites     (dim3,1024))
   allocate (listedSepSqrd   (1024))
   allocate (typeMaxReach    (numPotTypes))
   allocate (reachFirstSite  (numPotTypes))
   allocate (reachFirstEntry (numPotTypes))
   allocate (reachLastEntry  (numPotTypes))

   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2       (16,maxNumAtomAlphas,maxNumStates))
   allocate (pairXBasisFn12      (maxNumStates,maxNumStates))
#ifndef GAMMA
   allocate (coreVale            (coreDim,valeDim,numKPoints))
   allocate (currentPair         (maxNumStates,maxNumStates,numKPoints))
#else
   allocate (coreValeGamma       (coreDim,valeDim))
   allocate (currentPairGamma    (maxNumStates,maxNumStates))
#endif


   ! Initialize key matrices
#ifndef GAMMA
   coreVale (:,:,:) = 0.0_double
   valeVale (:,:,:) = 0.0_double
   coreCore (:,:,:) = 0.0_double
#else
   coreValeGamma (:,:) = 0.0_double
   valeValeGamma (:,:) = 0.0_double
   coreCoreGamma (:,:) = 0.0_double
#endif

   ! Take this rank's share of the atom pairs (PSEUDOCODE 32.3) and
   !   start the loop clock; see gaussOverlapOL.
   call dealPairRange (iFirst, jFirst, iLast, jLast)
   call system_clock (loopTicksBefore, ticksPerSecond)

   ! Begin atom-atom overlap loops over this rank's rows.
   do i = iFirst, iLast

      ! Obtain local copies of key data from larger global data structures for
      !   the first looped atom.
      call initializeAtomSite(i,1,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)

      ! Begin a loop over the other atoms in the system: the whole row
      !   except in this rank's first and last rows (see gaussOverlapOL).
      jStart = i
      jStop  = numAtomSites
      if (i == iFirst) jStart = jFirst
      if (i == iLast)  jStop  = jLast
      do j = jStart, jStop

         ! Obtain local copies of key data from larger global data structures
         !   for the second looped atom.
         call initializeAtomSite(j,2,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)


         ! At this point all the data that defines the nature of the two atoms
         !   in this pair have been copied and defined.

         ! Find the lattice point closest to the difference between the two
         !   atom sites.
         call findLatticeVector((currentPosition(:,1)-currentPosition(:,2)),&
               & latticeVector)

         ! Determine the square of the minimum seperation distance between the
         !   two atoms.
         atomSiteSepSqrd = sum((currentPosition(:,1) - currentPosition(:,2) - &
               & latticeVector(:))**2)

         ! Obtain the maximum distance from either atom where the overlap
         !   is considered to be non-negligable.
         currentNegligLimit = alphaDist(1,1,currentElements(1),&
               & currentElements(2))

         ! Determine if there are no alpha terms for this atom pair that fall
         !   within the current negligability limit.  Cycle if there are none.
         if (atomSiteSepSqrd > currentNegligLimit) cycle

         ! Determine the maximum radius beyond which no lattice point will be
         !   considered to contribute to the overlap integral for this atom
         !   pair.  (This is the law of cosines c^2 = a^2 + b^2 + 2ab*cos(g)
         !   with g = gamma = angle between a and b.  Here atomSiteSepSqrd=a^2,
         !   currentNegligLimit = b^2,g=0.)
         maxLatticeRadius = atomSiteSepSqrd + currentNegligLimit + 2.0_double*&
                          & sqrt(atomSiteSepSqrd * currentNegligLimit)

         ! Check if we have to check more lattice points than were determined
         !   to be needed by comparing the maxlatticeRadius to the maximum
         !   radius of the lattice points defined earlier.
         if (maxLatticeRadius > cellSizesReal(numCellsReal)) then
            write (20,*) 'More lattice points needed for this atom overlap pair'
            write (20,*) 'maxLatticeRadius requested=',maxLatticeRadius
            write (20,*) 'max available=',cellSizesReal(numCellsReal)
            stop
         endif

         ! Initialize the matrix for this atom pair that will record the
         !   overlap integrals with bloch vector (kpoint) phase factors.
#ifndef GAMMA
         currentPair(:,:,:) = 0.0_double
#else
         currentPairGamma(:,:) = 0.0_double
#endif

         ! Begin a loop over all the lattice points to shift the position of
         !   atom number 2 to all the replicated cells.
         do k = 1, numCellsReal

            ! Exit the loop when we have exceeded the necessary number of
            !   lattice points based on distance.
            if (cellSizesReal(k) > maxLatticeRadius) exit

            ! Obtain the position of atom #2 shifted by the current lattice.
            shiftedAtomPos(:) = currentPosition(:,2) + latticeVector(:) + &
                  & cellDimsReal(:,k)

            ! Obtain the square of the magnitude of the seperation vector
            !   between atom 1 and the shifted position of atom 2.
            shiftedAtomSiteSep = sum ((currentPosition(:,1) - &
                  & shiftedAtomPos(:))**2)

            ! Determine if this shifted atom position puts it outside of the
            !   above determined negligability limit for this atom pair.
            if (shiftedAtomSiteSep > currentNegligLimit) cycle

            ! Make the lists of the nuclei in reach of this pair of atoms,
            !   one list for each potential type (PSEUDOCODE 82.5).
            !
            ! A nucleus matters to a pair of Gaussians only if it lies
            !   within a certain distance of the centre of their overlap,
            !   and that distance is largest for the most diffuse Gaussian
            !   of each atom, which is the first. So the reach at alpha
            !   indices (1,1) bounds the reach of every pair of alphas of
            !   the two atoms. It is the product of two factors: pairFactor,
            !   which falls from one to zero as the two atoms move apart,
            !   and a tabulated distance (alphaNucDist) that depends on the
            !   element of the nucleus through the exponent of its model
            !   charge.
            pairFactor = 1.0_double - shiftedAtomSiteSep / &
                  & alphaDist(1,1,currentElements(1),currentElements(2))
            do m = 1, numPotTypes

               ! A type with (nearly) no nuclear charge contributes nothing
               !   and is left out of the lists altogether.
               if (potTypes(m)%nucCharge < smallThresh) then
                  typeMaxReach(m) = 0.0_double
               else
                  typeMaxReach(m) = pairFactor * alphaNucDist(1,1,&
                        & potTypes(m)%elementID,currentElements(1),&
                        & currentElements(2))
               endif
            enddo

            ! The lists are made about the point midway between the two
            !   atoms. nuclearPE reads them for every pair of alphas.
            listCentre(:) = 0.5_double * (currentPosition(:,1) + &
                  & shiftedAtomPos(:))
            call makeTypeSiteLists (listCentre,&
                  & 0.5_double*sqrt(shiftedAtomSiteSep),typeMaxReach,&
                  & numTypesInReach,reachFirstSite,reachFirstEntry,&
                  & reachLastEntry,listedSites,listedSepSqrd)

            ! Initialize a matrix to hold the product of the overlap integrals
            ! times the atom2 basis functions.
            pairXBasisFn2(:,:currentNumAlphas(1),&
                  &:currentNumTotalStates(2)) = 0.0_double

            ! Initialize a variable to track the largest atomic alpha used
            !   from atom 1.
            maxAlpha1Used = 0

            ! Now we start loops over the alphas of each atomic type.  For each
            !   alpha pair the overlap is tested to determine if it is
            !   negligable or not.  The alphas for atom 1 are tested in turn
            !   with the first alpha of atom 2.  After all the atom 1 alphas
            !   have been tested or the test fails we test all the alphas
            !   of atom 2 with the first alpha of atom 1 until all the alphas
            !   of atom 2 have been used or the test fails.  Then we increment
            !   the loop counter by 1.  The second iteration of the loop
            !   obviously works just like the first except that the only
            !   difference is that instead of starting with the first alphas
            !   of atom 1 and atom 2, we always start with the second alphas
            !   of both atoms.

            ! The loop must be up to the smaller number of alphas.
            do l = 1, min(currentNumAlphas(1),currentNumAlphas(2))

               ! Set the mode to zero to say that we are incrementing through
               !   neither the atom 1 alpha array nor the atom 2 alpha array.
               currentMode = 0

               ! Initialize the matrix index values for the two alphas.
               alphaIndex(:) = l

               ! Check if this alpha pair has any non-negligable contribution.
               if (alphaDist(l,l,currentElements(1),currentElements(2)) < &
                     & shiftedAtomSiteSep) exit

               ! Start looping over atomic alphas looking for a negligable
               !   contribution for each alpha pair.
               do while (.true.)

                  ! Check if we are going through atom 1 alphas.
                  if (currentMode == 1) then

                     ! Go to the next atom 1 alpha
                     alphaIndex(1) = alphaIndex(1) + 1

                     ! Check if there are no alphas left to do for atom 1
                     if (alphaIndex(1) > currentNumAlphas(1)) then

                        ! Switch mode to go through atom 2 alphas on the
                        !   current diagonal alpha of atom 1.
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     endif

                  ! Check if we are going through atom 2 alphas.
                  elseif (currentMode == 2) then

                     ! Go to the next atom 2 alpha
                     alphaIndex(2) = alphaIndex(2) + 1

                     ! Check if there are no alphas left to do for atom 2
                     if (alphaIndex(2) > currentNumAlphas(2)) exit
                  endif

                  ! Check if this atom alpha pair has any non negligable
                  !   overlap.
                  if (alphaDist(alphaIndex(1),alphaIndex(2),currentElements(1),&
                        & currentElements(2)) < shiftedAtomSiteSep) then

                     ! Switch mode to go through atom 2 alphas on the current
                     !   diagonal alpha of atom 1.
                     if (currentMode == 1) then
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     else
                        exit
                     endif
                  endif

                  ! At this point a sufficient overlap between atomic Gaussians
                  !   has been shown to exist. FIX: Setting to .true. here is
                  !   useless because it is reset to .false. in nuclearPE.
                  !   Unlike in earlier subroutines, the .eqv. test below is
                  !   not useless.
                  contrib = .true.

                  ! We can proceed with the next step of the calculation. In
                  !   this case there will be a further loop over the nuclear
                  !   potential sites.
                  call nuclearPE (contrib,alphaIndex,currentElements,&
                        & currentlmAlphaIndex,shiftedAtomSiteSep,&
                        & currentPosition,shiftedAtomPos,oneAlphaPair,&
                        & currentAlphas,numTypesInReach,reachFirstSite,&
                        & reachFirstEntry,reachLastEntry,listedSites,&
                        & listedSepSqrd,listCentre)

                  ! Collect the results of the overlap of the current alpha
                  !   times the basis functions of atom 2.
                  if (contrib .eqv. .true.) then
                     do m = 1, currentNumTotalStates(2)

                        ! Skip the states of atom 2 that lie above the lm
                        !   coverage of the current atom 2 alpha: their basis
                        !   coefficient is zero for this alpha, and nuclearPE
                        !   defines oneAlphaPair only within that coverage,
                        !   so the column would be read undefined.  See the
                        !   same test in gaussOverlapOL for the reasoning.
                        if (currentlmIndex(m,2) > &
                              & currentlmAlphaIndex(alphaIndex(2),2)) cycle

                        pairXBasisFn2(:currentlmAlphaIndex(alphaIndex(1),1),&
                              & alphaIndex(1),m) = &
                              & pairXBasisFn2(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m) + &
                              & oneAlphaPair(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2)) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                     enddo

                     ! Update the maximum alpha used from atom 1.
                     maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)
                  endif

                  ! Switch mode from the initial state of no searching to the
                  !   state of searching along alphas from atom 1.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l

            ! At this point all the alpha loops are complete and we can form a
            !   product with the atom 1 basis function to give the overlap
            !   integral in a complete basis representation.
            call multWithBasisFn1 (currentBasisFns,pairXBasisFn2, &
                  & pairXBasisFn12,currentlmIndex,currentNumTotalStates, &
                  & maxAlpha1Used)

            ! Collect this atom 1, atom 2 basis function overlap matrix for all
            !   bloch vectors (kpoints) with phase factors appropriate to the
            !   current atom 2 lattice vector.  NOTE that the k index is over
            !   the number of cells in the superlattice.
#ifndef GAMMA
            call applyPhaseFactors (currentPair,pairXBasisFn12(1:&
                  & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                  & currentNumTotalStates(1),currentNumTotalStates(2),k,0)
#else
            call applyPhaseFactorsGamma (currentPairGamma,pairXBasisFn12(1:&
                  & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                  & currentNumTotalStates(1),currentNumTotalStates(2),0)
#endif
         enddo !(k superlattice)

         ! At this point all the lattice sums for the current atom pair are
         !   complete.

         ! So now we can arrange the data from this atom into a set of three
         !   large matrices.  A valence-valence matrix, a core-valence matrix,
         !   and a core-core matrix.

#ifndef GAMMA
         ! First we must make a correction for the atom 2 lattice origin shift.
         call kPointLatticeOriginShift (currentNumTotalStates,currentPair,&
               & latticeVector)
         call saveCurrentPair(i,j,numKPoints,currentPair,valeVale,&
               & coreVale,coreCore)
#else
         call saveCurrentPairGamma(i,j,currentPairGamma,&
               & valeValeGamma,coreValeGamma,coreCoreGamma)
#endif
      enddo ! (Atom loop #2)
   enddo    ! (Atom loop #1)

   ! At this point all atom pairs have been computed.  Now, we compute the
   !   valeVale with the effects of the core orthogonalization.  We can also
   !   deallocate a bunch of arrays and matrices that are no longer needed.
   deallocate (currentBasisFns)
   deallocate (currentAlphas)
   deallocate (currentlmAlphaIndex)
   deallocate (currentlmIndex)
   deallocate (pairXBasisFn2)
   deallocate (pairXBasisFn12)
#ifndef GAMMA
   deallocate (currentPair)
#else
   deallocate (currentPairGamma)
#endif

   ! Stop the loop clock and combine every rank's partial matrices onto
   !   root (PSEUDOCODE 32.4); see gaussOverlapOL.
   call system_clock (loopTicksAfter)
   loopSeconds = real (loopTicksAfter - loopTicksBefore, double) &
         & / real (ticksPerSecond, double)
#ifndef GAMMA
   call reducePairStage (10, coreVale, loopSeconds)
#else
   call reducePairStage (10, coreValeGamma, loopSeconds)
#endif

   ! The lists of nuclei in reach are no longer needed.
   deallocate (listedSites)
   deallocate (listedSepSqrd)
   deallocate (typeMaxReach)
   deallocate (reachFirstSite)
   deallocate (reachFirstEntry)
   deallocate (reachLastEntry)

   ! Perform orthogonalization and save the results to disk.  The 3 is an
   !   operation code signifying that a non-overlap orthogonalization should be
   !   done, and specifically that the result is for the nuclear potential and
   !   that it should be written to the NP portion of the hdf5 file.  Root
   !   only; a worker frees the core-valence accumulator itself (see
   !   gaussOverlapKE).  The step is timed and reported as a rank-0-only
   !   phase of this stage (time stamp operation code 10).
   if (mpiRank == 0) then
      call system_clock (orthoTicksBefore)
      call ortho (3,packedVVDims,did,aid)
      call system_clock (orthoTicksAfter)
      call recordRootPhase (10, 'orthogonalize + write', &
            & real (orthoTicksAfter - orthoTicksBefore, double) &
            & / real (ticksPerSecond, double))
   else
#ifndef GAMMA
      deallocate (coreVale)
#else
      deallocate (coreValeGamma)
#endif
   endif

   ! Record the completion of this gaussian integration set.
   call timeStampEnd (10)

end subroutine gaussOverlapNP


! Electronic Potential three center overlap integrals.
subroutine gaussOverlapEP(packedVVDims,packedBuffer)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
   use O_KPoints, only: numKPoints
   use O_GaussianRelations, only: alphaDist
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector
   use O_GaussianRelations, only: alphaPotDist
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Basis, only: initializeAtomSite
   use O_IntgSaving
   use O_GaussianIntegrals

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters. The term's orthogonalized, packed
   !   result lands in packedBuffer -- one k-point per slab -- and
   !   the CALLER writes it to the HDF5 file under the file-lock
   !   discipline of the distributed term stage (DESIGN 9.5). This
   !   routine touches no HDF5 handle: the file is closed while the
   !   stage runs.
   integer(hsize_t), dimension(2), intent(in) :: packedVVDims
   real (kind=double), dimension (:,:,:), intent(out) :: packedBuffer

   ! Define local variables for logging and loop control
   integer :: i,j,k,l,m ! Loop index variables

   ! Placeholder handles for ortho's argument list in buffered mode;
   !   never referenced (see the ortho call at the end).
   integer(hid_t), dimension (numKPoints) :: dummyDid
   integer(hid_t) :: dummyAid

   ! Atom specific variables that change with each atom pair loop iteration.
   integer,              dimension (2)    :: currentAtomType
   integer,              dimension (2)    :: currentElements
   integer,              dimension (2)    :: currentNumAlphas
   integer,              dimension (2)    :: currentNumCoreStates
   integer,              dimension (2)    :: currentNumValeStates
   integer,              dimension (2)    :: currentNumTotalStates
   integer, allocatable, dimension (:,:)  :: currentlmIndex
   integer, allocatable, dimension (:,:)  :: currentlmAlphaIndex
   real (kind=double), dimension (dim3,2) :: currentPosition
   real (kind=double), allocatable, dimension (:,:)   :: currentAlphas
   real (kind=double), allocatable, dimension (:,:,:) :: currentBasisFns

   ! Alpha loop variables.  Once an overlap has been determined to exist for
   !   two atoms (including lattice shifting) a loop is initiated that goes
   !   over the alphas of those two atoms.  These variables are used there.
   integer :: currentMode ! A simple flag indicating weather (1) the alphas from
         ! atom 1 are being compared to the smallest untested alpha of atom 2,
         ! or (2) the other way around.  Case (0) is just the initial state.
   integer :: maxAlpha1Used ! Simply the largest alpha used from the current
         ! atom pair.
   integer, dimension (2) :: alphaIndex ! This tracks which alphas of the
         ! current atom pair are being tested for overlap.
   real (kind=double), dimension (16,16) :: oneAlphaPair ! The overlap from
         ! one alpha pair.
   real (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn2 ! The
         ! above overlap times the basis function from atom 2.  This is
         ! accumulated with each iteration of the alpha loop.
   logical :: contrib  ! At least one alpha pair contributes.  For the nuc and
         ! elec calculations this also requires that the pot term contribute.


   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:) :: currentPair
#else
   real (kind=double), allocatable, dimension (:,:) :: currentPairGamma
#endif
   real (kind=double), allocatable, dimension (:,:) :: pairXBasisFn12


   ! Local position and direction vectors and radii
   real (kind=double), dimension (dim3) :: latticeVector ! Vector to lattice
         ! point closest to the difference between the unit cell positions for
         ! atom 1 and atom 2.
   real (kind=double), dimension (dim3) :: shiftedAtomPos ! The position of
         ! atom 2 shifted to each relevant lattice point.
   real (kind=double) :: atomSiteSepSqrd ! The square of the minimum distance
         ! seperating atom 1 and atom 2 according to their unit cell positions
         ! shifted by the lattice point closest to their difference.
   real (kind=double) :: shiftedAtomSiteSep ! The seperation distance between
         ! atom 1 and the shifted position of atom 2.
   real (kind=double) :: currentNegligLimit ! The distance beyond which all
         ! alpha pairs are considered to have no overlap.
   real (kind=double) :: maxLatticeRadius ! Maximum radius beyond which no
         ! lattice points will be considered for integration.

   ! The list of potential sites in reach of the current pair of atoms
   !   (DESIGN 50, PSEUDOCODE 81). The question "which potential sites are
   !   close enough to matter?" has almost the same answer for every pair
   !   of exponents (alphas) of two atoms: a tighter pair only reaches
   !   fewer of them. So the question is asked ONCE for the pair of atoms,
   !   at its most diffuse exponents, and the answer is kept here as a
   !   list of points in space. Each pair of exponents then walks the list
   !   (in electronicPE) in place of testing every site of the cell. In a
   !   cell of 72 atoms those tests were 63% of this stage, and 92% of
   !   them found the site out of reach.
   real (kind=double), allocatable, dimension (:,:) :: listedSites ! The
         ! Cartesian position of each image of a potential site that may be
         ! in reach. Index 1 is x,y,z; index 2 counts the entries. A site in
         ! reach through two of its periodic images is listed twice.
   integer :: numListedSites ! The number of entries of listedSites in use.
   real (kind=double), allocatable, dimension (:) :: listedSepSqrd ! For
         ! each entry, a lower bound of its squared distance from
         ! listCentre. It never falls along the list, so that a pair of
         ! exponents can stop reading at the first entry beyond its reach.
   real (kind=double) :: maxReach ! The square of the largest distance from
         ! the centre of the overlap of two orbital Gaussians at which a
         ! potential site still matters, over all pairs of exponents of the
         ! two atoms. It is the reach of the most diffuse pair.
   real (kind=double) :: listRadius ! The radius (not squared) of the sphere
         ! about listCentre that holds every point in reach.
   real (kind=double), dimension (dim3) :: listCentre ! The point midway
         ! between atom 1 and the shifted atom 2.

   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2       (16,maxNumAtomAlphas,maxNumStates))
   allocate (pairXBasisFn12      (maxNumStates,maxNumStates))
#ifndef GAMMA
   allocate (coreVale            (coreDim,valeDim,numKPoints))
   allocate (currentPair         (maxNumStates,maxNumStates,numKPoints))
#else
   allocate (coreValeGamma       (coreDim,valeDim))
   allocate (currentPairGamma    (maxNumStates,maxNumStates))
#endif

   ! The list starts with room for 1024 entries. makePotSiteList enlarges
   !   it if a pair of atoms ever needs more, so this number is a starting
   !   size and not a limit.
   allocate (listedSites         (dim3,1024))
   allocate (listedSepSqrd       (1024))


   ! Initialize key matrices
#ifndef GAMMA
   coreVale (:,:,:) = 0.0_double
   valeVale (:,:,:) = 0.0_double
   coreCore (:,:,:) = 0.0_double
#else
   coreValeGamma (:,:) = 0.0_double
   valeValeGamma (:,:) = 0.0_double
   coreCoreGamma (:,:) = 0.0_double
#endif

   ! Begin atom-atom overlap loops.
   do i = 1, numAtomSites

      ! Obtain local copies of key data from larger global data structures for
      !   the first looped atom.
      call initializeAtomSite(i,1,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)

      ! Begin a loop over the other atoms in the system
      do j = i, numAtomSites

         ! Obtain local copies of key data from larger global data structures
         !   for the second looped atom.
         call initializeAtomSite(j,2,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)


         ! At this point all the data that defines the nature of the two atoms
         !   in this pair have been copied and defined.

         ! Find the lattice point closest to the difference between the two
         !   atom sites.
         call findLatticeVector((currentPosition(:,1)-currentPosition(:,2)),&
               & latticeVector)

         ! Determine the square of the minimum seperation distance between the
         !   two atoms.
         atomSiteSepSqrd = sum((currentPosition(:,1) - currentPosition(:,2) - &
               & latticeVector(:))**2)

         ! Obtain the maximum distance from either atom where the overlap
         !   is considered to be non-negligable.
         currentNegligLimit = alphaDist(1,1,currentElements(1),&
               & currentElements(2))

         ! Determine if there are no alpha terms for this atom pair that fall
         !   within the current negligability limit.  Cycle if there are none.
         if (atomSiteSepSqrd > currentNegligLimit) cycle

         ! Determine the maximum radius beyond which no lattice point will be
         !   considered to contribute to the overlap integral for this atom
         !   pair.  (This is the law of cosines c^2 = a^2 + b^2 + 2ab*cos(g)
         !   with g = gamma = angle between a and b.  Here atomSiteSepSqrd=a^2,
         !   currentNegligLimit = b^2,g=0.)
         maxLatticeRadius = atomSiteSepSqrd + currentNegligLimit + 2.0_double*&
                          & sqrt(atomSiteSepSqrd * currentNegligLimit)

         ! Check if we have to check more lattice points than were determined
         !   to be needed by comparing the maxlatticeRadius to the maximum
         !   radius of the lattice points defined earlier.
         if (maxLatticeRadius > cellSizesReal(numCellsReal)) then
            write (20,*) 'More lattice points needed for this atom overlap pair'
            write (20,*) 'maxLatticeRadius requested=',maxLatticeRadius
            write (20,*) 'max available=',cellSizesReal(numCellsReal)
            stop
         endif

         ! Initialize the matrix for this atom pair that will record the
         !   overlap integrals with bloch vector (kpoint) phase factors.
#ifndef GAMMA
         currentPair(:,:,:) = 0.0_double
#else
         currentPairGamma(:,:) = 0.0_double
#endif

         ! Begin a loop over all the lattice points to shift the position of
         !   atom number 2 to all the replicated cells.
         do k = 1, numCellsReal

            ! Exit the loop when we have exceeded the necessary number of
            !   lattice points based on distance.
            if (cellSizesReal(k) > maxLatticeRadius) exit

            ! For the electronic potential we have one more test to prevent
            !   other potential terms of the current potential type from
            !   passing this point.
            if (checkElecPotInteraction(i,j,k) == 1) then
               cycle
            else
               ! Assume now that this alpha will not have any interactions
               !   with this cell/atom/atom set.
               elecPotInteraction = 0
            endif

            ! Obtain the position of atom #2 shifted by the current lattice.
            shiftedAtomPos(:) = currentPosition(:,2) + latticeVector(:) + &
                  & cellDimsReal(:,k)

            ! Obtain the square of the magnitude of the seperation vector
            !   between atom 1 and the shifted position of atom 2.
            shiftedAtomSiteSep = sum ((currentPosition(:,1) - &
                  & shiftedAtomPos(:))**2)

            ! Determine if this shifted atom position puts it outside of the
            !   above determined negligability limit for this atom pair.
            if (shiftedAtomSiteSep > currentNegligLimit) cycle

            ! Make the list of potential sites in reach of this pair of
            !   atoms (PSEUDOCODE 81.3 and 81.5).
            !
            ! The reach. For one pair of exponents electronicPE computes a
            !   squared distance, threeAlphaDist, beyond which a potential
            !   site gives a negligible integral. It is largest for the
            !   smallest exponents, and the first exponent of an atom is
            !   always its smallest. So the value for the pair (1,1) is the
            !   reach of every pair of exponents of these two atoms.
            !
            !! maxReach = (1 - separation^2 / alphaDist(1,1))
            !!            * alphaPotDist(1,1,potential alpha)
            maxReach = (1.0_double - shiftedAtomSiteSep / &
                  & alphaDist(1,1,currentElements(1),currentElements(2))) * &
                  & alphaPotDist(1,1,currAlphaNumber,currentElements(1),&
                  & currentElements(2),currPotElement)

            if (maxReach <= 0.0_double) then

               ! Not even the most diffuse pair of exponents reaches anything.
               numListedSites = 0
            else

               ! The sphere. The centre of the overlap of two orbital
               !   Gaussians lies on the straight line between the two atoms,
               !   nearer to the atom with the larger exponent. A point in
               !   reach of any such centre is therefore within the reach
               !   plus half the length of that line of the midpoint of the
               !   line. The sphere holds a little more than is needed (the
               !   true region is a rod with rounded ends); an entry that is
               !   not needed costs one comparison in electronicPE and no
               !   integral.
               listCentre(:) = 0.5_double * (currentPosition(:,1) + &
                     & shiftedAtomPos(:))
               listRadius = sqrt(maxReach) + 0.5_double * &
                     & sqrt(shiftedAtomSiteSep)

               ! The sites of the current term are the currMultiplicity
               !   sites of one potential type, which are stored one after
               !   another starting at currPotNumber.
               call makePotSiteList (listCentre,listRadius*listRadius,&
                     & currPotNumber,currMultiplicity,1,numListedSites,&
                     & listedSites,listedSepSqrd)
            endif

            ! If no site is in reach then no pair of exponents can contribute
            !   for this atom pair and cell. Say so to the later (tighter)
            !   terms of this potential type, exactly as the statement at the
            !   foot of this loop does when the alpha loops find nothing, and
            !   go to the next cell. (That statement is not reached by a
            !   cycle, so the bit is cleared here. matrixIndex and cellIndex
            !   were set by checkElecPotInteraction above.) What is skipped
            !   would have added only zeros to currentPair.
            if (numListedSites == 0) then
               anyElecPotInteraction(i,j,matrixIndex) = &
                     & ibclr(anyElecPotInteraction(i,j,matrixIndex),cellIndex)
               cycle
            endif


            ! Initialize a matrix to hold the product of the overlap integrals
            ! times the atom2 basis functions.
            pairXBasisFn2(:,:currentNumAlphas(1),&
                  &:currentNumTotalStates(2)) = 0.0_double

            ! Initialize a variable to track the largest atomic alpha used
            !   from atom 1.
            maxAlpha1Used = 0

            ! Now we start loops over the alphas of each atomic type.  For each
            !   alpha pair the overlap is tested to determine if it is
            !   negligable or not.  The alphas for atom 1 are tested in turn
            !   with the first alpha of atom 2.  After all the atom 1 alphas
            !   have been tested or the test fails we test all the alphas
            !   of atom 2 with the first alpha of atom 1 until all the alphas
            !   of atom 2 have been used or the test fails.  Then we increment
            !   the loop counter by 1.  The second iteration of the loop
            !   obviously works just like the first except that the only
            !   difference is that instead of starting with the first alphas
            !   of atom 1 and atom 2, we always start with the second alphas
            !   of both atoms.

            ! The loop must be up to the smaller number of alphas.
            do l = 1, min(currentNumAlphas(1),currentNumAlphas(2))

               ! Set the mode to zero to say that we are incrementing through
               !   neither the atom 1 alpha array nor the atom 2 alpha array.
               currentMode = 0

               ! Initialize the matrix index values for the two alphas.
               alphaIndex(:) = l

               ! Check if this alpha pair has any non-negligable contribution.
               if (alphaDist(l,l,currentElements(1),currentElements(2)) < &
                     & shiftedAtomSiteSep) exit

               ! Start looping over atomic alphas looking for a negligable
               !   contribution for each alpha pair.
               do while (.true.)

                  ! Check if we are going through atom 1 alphas.
                  if (currentMode == 1) then

                     ! Go to the next atom 1 alpha
                     alphaIndex(1) = alphaIndex(1) + 1

                     ! Check if there are no alphas left to do for atom 1
                     if (alphaIndex(1) > currentNumAlphas(1)) then

                        ! Switch mode to go through atom 2 alphas on the
                        !   current diagonal alpha of atom 1.
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     endif

                  ! Check if we are going through atom 2 alphas.
                  elseif (currentMode == 2) then

                     ! Go to the next atom 2 alpha
                     alphaIndex(2) = alphaIndex(2) + 1

                     ! Check if there are no alphas left to do for atom 2
                     if (alphaIndex(2) > currentNumAlphas(2)) exit
                  endif

                  ! Check if this atom alpha pair has any non negligable
                  !   overlap.
                  if (alphaDist(alphaIndex(1),alphaIndex(2),currentElements(1),&
                        & currentElements(2)) < shiftedAtomSiteSep) then

                     ! Switch mode to go through atom 2 alphas on the current
                     !   diagonal alpha of atom 1.
                     if (currentMode == 1) then
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     else
                        exit
                     endif
                  endif

                  ! At this point a sufficient overlap between atomic Gaussians
                  !   has been shown to exist. FIX: Setting to .true. here is
                  !   useless because it is reset to .false. in electronicPE.
                  !   Unlike in earlier subroutines, the .eqv. test below is
                  !   not useless.
                  contrib = .true.

                  ! We can proceed with the next step of the calculation. In
                  !   this case a further loop over all the sites for the
                  !   current term of the electronic potential will be computed.
                  call electronicPE (contrib,alphaIndex,currentElements,&
                        & currentlmAlphaIndex,shiftedAtomSiteSep,&
                        & currentPosition,shiftedAtomPos,oneAlphaPair,&
                        & currentAlphas,numListedSites,listedSites,&
                        & listCentre,listedSepSqrd)

                  ! Collect the results of the overlap of the current alpha
                  !   times the basis functions of atom 2.
                  if (contrib .eqv. .true.) then
                     do m = 1, currentNumTotalStates(2)

                        ! Skip the states of atom 2 that lie above the lm
                        !   coverage of the current atom 2 alpha: their basis
                        !   coefficient is zero for this alpha, and
                        !   electronicPE defines oneAlphaPair only within
                        !   that coverage, so the column would be read
                        !   undefined.  See the same test in gaussOverlapOL
                        !   for the reasoning.
                        if (currentlmIndex(m,2) > &
                              & currentlmAlphaIndex(alphaIndex(2),2)) cycle

                        pairXBasisFn2(:currentlmAlphaIndex(alphaIndex(1),1),&
                              & alphaIndex(1),m) = &
                              & pairXBasisFn2(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m) + &
                              & oneAlphaPair(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2)) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                     enddo

                     ! Update the maximum alpha used from atom 1.
                     maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)
                  endif

                  ! Switch mode from the initial state of no searching to the
                  !   state of searching along alphas from atom 1.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l

            ! At this point all the alpha loops are complete and we can form a
            !   product with the atom 1 basis function to give the overlap
            !   integral in a complete basis representation.
            call multWithBasisFn1 (currentBasisFns,pairXBasisFn2, &
                  & pairXBasisFn12,currentlmIndex,currentNumTotalStates, &
                  & maxAlpha1Used)

            ! Collect this atom 1, atom 2 basis function overlap matrix for all
            !   bloch vectors (kpoints) with phase factors appropriate to the
            !   current atom 2 lattice vector.  NOTE that the k index is over
            !   the number of cells in the superlattice.
#ifndef GAMMA
            call applyPhaseFactors (currentPair,pairXBasisFn12(1:&
                  & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                  & currentNumTotalStates(1),currentNumTotalStates(2),k,0)
#else
            call applyPhaseFactorsGamma (currentPairGamma,pairXBasisFn12(1:&
                  & currentNumTotalStates(1),1:currentNumTotalStates(2)),&
                  & currentNumTotalStates(1),currentNumTotalStates(2),0)
#endif
            ! If there were no interactions for this cell then mark the
            !   appropriate bit to make sure that the next atomic alpha does
            !   not try to compute anything for this cell-atom pair.
            if (elecPotInteraction == 0) then
               anyElecPotInteraction(i,j,matrixIndex) = &
                     & ibclr(anyElecPotInteraction(i,j,matrixIndex),cellIndex)
            endif

         enddo !(k superlattice)

         ! At this point all the lattice sums for the current atom pair are
         !   complete.

         ! So now we can arrange the data from this atom into a set of three
         !   large matrices.  A valence-valence matrix, a core-valence matrix,
         !   and a core-core matrix.

#ifndef GAMMA
         ! First we must make a correction for the atom 2 lattice origin shift.
         call kPointLatticeOriginShift (currentNumTotalStates,currentPair,&
               & latticeVector)
         call saveCurrentPair(i,j,numKPoints,currentPair,valeVale,&
               & coreVale,coreCore)
#else
         call saveCurrentPairGamma(i,j,currentPairGamma,&
               & valeValeGamma,coreValeGamma,coreCoreGamma)
#endif

      enddo ! (Atom loop #2)
   enddo    ! (Atom loop #1)

   ! At this point all atom pairs have been computed.  Now, we compute the
   !   valeVale with the effects of the core orthogonalization.  We can also
   !   deallocate a bunch of arrays and matrices that are no longer needed.
   deallocate (currentBasisFns)
   deallocate (currentAlphas)
   deallocate (currentlmAlphaIndex)
   deallocate (currentlmIndex)
   deallocate (pairXBasisFn2)
   deallocate (pairXBasisFn12)
   deallocate (listedSites)
   deallocate (listedSepSqrd)
#ifndef GAMMA
   deallocate (currentPair)
#else
   deallocate (currentPairGamma)
#endif

   ! Perform the orthogonalization.  The 4 is an operation code
   !   signifying that a non-overlap orthogonalization should be done,
   !   and specifically that the result is for the electronic
   !   potential.  With packedBuffer present, ortho deposits every
   !   k-point's packed result there instead of writing the hdf5 file;
   !   the dummy handles below are never referenced in that mode (no
   !   valid handle exists -- the file is closed during the term
   !   stage) and only satisfy ortho's argument list.
   dummyDid(:) = 0
   dummyAid = 0
   call ortho(4,packedVVDims,dummyDid,dummyAid,packedBuffer)

end subroutine gaussOverlapEP


subroutine elecPotGaussOverlap(packedVVDims,doneMask)

   ! Import the necessary modules
   use O_Kinds
   use O_TimeStamps
   use HDF5
   use O_KPoints, only: numKPoints
   use O_Lattice, only: numCellsReal
   use O_AtomicSites, only: numAtomSites
   use O_Potential, only: potDim
   use O_PotTypes, only: potTypes
   use O_PotSites, only: potSites, numPotSites
   use O_MPI, only: mpiRank, mpiSize, barrierMPI, stopMPI
   use O_SCFHDF5, only: writePotTermHDF5

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters. The done-mask replaces the per-term
   !   attribute check of the serial loop: root read every term's
   !   completion attribute before the file was suspended, the mask
   !   was broadcast, and this stage runs with the file CLOSED --
   !   each finished term is written under the file-lock discipline
   !   through writePotTermHDF5 (DESIGN 9.5, PSEUDOCODE 25).
   integer(hsize_t), dimension(2), intent(in) :: packedVVDims
   integer, dimension(potDim), intent(in) :: doneMask

   ! Define local variables for logging and loop control
   integer :: i,j,n,m ! Loop index variables
   integer :: term
   integer :: currentIterCount
   integer (hsize_t) :: matrixSize ! Used to define the size of the
         ! anyElecPotInteraction matrix and the number of bits in hsize_t.

   ! The term table (PSEUDOCODE 25.2): one entry per potential term,
   !   recording the identity the serial loop used to carry in its
   !   loop variables. A term is one (potential type, alpha) pair.
   integer, dimension (potDim) :: termSite     ! Potential site index.
   integer, dimension (potDim) :: termType     ! Potential type index.
   integer, dimension (potDim) :: termAlphaNum ! Alpha index in type.
   real (kind=double), dimension (potDim) :: termAlpha ! The exponent.

   ! The deal (PSEUDOCODE 25.2): the undone terms sorted most-diffuse
   !   first, snake-dealt to ranks, and this rank's share re-sorted
   !   into original term order for the walk.
   integer, dimension (potDim) :: undoneList
   integer, dimension (potDim) :: myTerms
   integer :: numUndone
   integer :: numOwned
   integer :: dealRound   ! Which snake round a sorted position is in.
   integer :: posInRound  ! Position within that round.
   integer :: owner       ! The rank that round position lands on.
   integer :: holdTerm    ! Insertion-sort carrier.
   integer :: previousType ! Drives the mask reset on type change.

   ! One term in flight: every k-point's packed, orthogonalized
   !   matrix, filled by ortho through gaussOverlapEP and written by
   !   writePotTermHDF5 under the lock.
   real (kind=double), allocatable, dimension (:,:,:) :: packedBuffer

   ! The per-rank stage accounting of PSEUDOCODE 25.6: compute, lock
   !   wait, write, and the owned-term count.  Each is handed to the
   !   stage timing report as a dealt phase when the stage ends.
   real (kind=double), dimension (4) :: myStageTimes
   integer :: clockBefore, clockAfter, clockRate

   ! Make a time stamp.
   call timeStampStart (11)

   ! Initialize the number of bits in the hsize_t variable.
   hsize_t_bitsize = bit_size(matrixSize)

   ! Allocate space to track whether or not an atom pair has any potential
   !   interactions.  The last index must be sufficiently large so that the
   !   sum of the bits from each numAtom X numAtom block is >= the number of
   !   real lattice cells.  (We need one bit for each cell for each atom pair.)
   if (mod(numCellsReal,bit_size(matrixSize)) == 0) then
      allocate (anyElecPotInteraction (numAtomSites,numAtomSites,numCellsReal/&
            & bit_size(matrixSize)))
   else
      allocate (anyElecPotInteraction (numAtomSites,numAtomSites,numCellsReal/&
            & bit_size(matrixSize)+1))
   endif

   ! Build the term table by running the same doubly nested loop the
   !   serial stage iterated, with no compute: each potential site
   !   that is the FIRST of its type (firstPotType == 1) contributes
   !   one term per alpha of that type, and the running count is the
   !   term index -- the same index that names the term's HDF5 group.
   currentIterCount = 0
   do i = 1, numPotSites
      if (potSites(i)%firstPotType == 0) cycle
      do j = 1, potTypes(potSites(i)%potTypeAssn)%numAlphas
         currentIterCount = currentIterCount + 1
         termSite(currentIterCount)     = i
         termType(currentIterCount)     = potSites(i)%potTypeAssn
         termAlphaNum(currentIterCount) = j
         termAlpha(currentIterCount)    = &
               & potTypes(potSites(i)%potTypeAssn)%alphas(j)
      enddo
   enddo
   if (currentIterCount /= potDim) then
      call stopMPI ('Term table count disagrees with potDim.')
   endif

   ! Collect the undone terms and sort them most-diffuse-first
   !   (ascending alpha exponent -- the cost proxy the PA1
   !   measurement licensed: diffuse alphas reach more atom pairs and
   !   cost more). The insertion sort is stable, so equal exponents
   !   keep their term order.
   numUndone = 0
   do n = 1, potDim
      if (doneMask(n) == 0) then
         numUndone = numUndone + 1
         undoneList(numUndone) = n
      endif
   enddo
   do n = 2, numUndone
      holdTerm = undoneList(n)
      m = n - 1
      do
         if (m < 1) exit
         if (termAlpha(undoneList(m)) <= termAlpha(holdTerm)) exit
         undoneList(m+1) = undoneList(m)
         m = m - 1
      enddo
      undoneList(m+1) = holdTerm
   enddo

   ! The snake deal (DESIGN 9.5): boustrophedon rounds over the
   !   cost-sorted list -- ranks 0..N-1, then N-1..0, alternating --
   !   which equalizes rank loads under any cost monotone in the
   !   exponent. A term's owner is a pure function of its sorted
   !   position and the rank count, so every rank computes the same
   !   deal without communicating.
   numOwned = 0
   do n = 1, numUndone
      dealRound  = (n - 1) / mpiSize
      posInRound = mod (n - 1, mpiSize)
      if (mod (dealRound, 2) == 0) then
         owner = posInRound
      else
         owner = mpiSize - 1 - posInRound
      endif
      if (owner == mpiRank) then
         numOwned = numOwned + 1
         myTerms(numOwned) = undoneList(n)
      endif
   enddo

   ! Walk the owned terms in ORIGINAL term order, not deal order: the
   !   original order is type-major and most-diffuse-first within a
   !   type, which is what the anyElecPotInteraction inheritance
   !   below assumes (a bit cleared by a more diffuse alpha is validly
   !   cleared for every tighter alpha of its type, ownership gaps
   !   included).
   do n = 2, numOwned
      holdTerm = myTerms(n)
      m = n - 1
      do
         if (m < 1) exit
         if (myTerms(m) <= holdTerm) exit
         myTerms(m+1) = myTerms(m)
         m = m - 1
      enddo
      myTerms(m+1) = holdTerm
   enddo

   ! One term's write payload stays in flight at a time.
   allocate (packedBuffer (int(packedVVDims(1)),&
         & int(packedVVDims(2)), numKPoints))
   myStageTimes(:) = 0.0_double

   ! The stage loop: this rank's terms only. The mask is reset
   !   whenever the walk crosses into a new potential type; within a
   !   type it accumulates prunings exactly as the serial loop did.
   previousType = 0
   do n = 1, numOwned
      term = myTerms(n)
      if (termType(term) /= previousType) then
         ! Initialize the anyElecPotInteraction matrix for this type's
         !   alphas.  The assumption is that every atom pair will have
         !   some potential interaction in every cell.  When a
         !   cell/atom/atom set is found to not have an interaction,
         !   then that bit is set to zero.  (Note that the value of -1
         !   will have every bit set to TRUE (1).)
         anyElecPotInteraction(:,:,:) = -1
         previousType = termType(term)
      endif

      ! Record the current parameters for this term.
      currPotTypeNumber = termType(term)
      currPotAlpha      = termAlpha(term)
      currPotNumber     = termSite(term)
      currPotElement    = potTypes(currPotTypeNumber)%elementID
      currAlphaNumber   = termAlphaNum(term)
      currMultiplicity  = potTypes(currPotTypeNumber)%multiplicity

      ! Calculate the overlap for the current alpha of the current
      !   type with all the alphas of every pair of atoms, and then
      !   write the finished term under the file lock.
      call system_clock (clockBefore, clockRate)
      call gaussOverlapEP(packedVVDims,packedBuffer)
      call system_clock (clockAfter)
      myStageTimes(1) = myStageTimes(1)&
            & + real (clockAfter - clockBefore, double)&
            & / real (clockRate, double)
      call writePotTermHDF5 (term, packedBuffer, packedVVDims,&
            & myStageTimes(2), myStageTimes(3))

      ! Record that this loop has finished
      if (mod(n,10) .eq. 0) then
         write (20,ADVANCE="NO",FMT="(a1)") "|"
      else
         write (20,ADVANCE="NO",FMT="(a1)") "."
      endif
      if (mod(n,50) .eq. 0) then
         write (20,*) " ",n
      endif
      call flush (20)
   enddo
   myStageTimes(4) = real (numOwned, double)

   ! Deallocate matrices that are no longer used.
   deallocate (packedBuffer)
   deallocate (anyElecPotInteraction)

   ! Every rank must be done writing before anyone reopens the file
   !   (root resumes its handles right after this returns), and the
   !   stage stamp must cover the wait for the slowest rank -- it is
   !   the stage's honest wall time.
   call barrierMPI

   ! Hand the per-rank accounting of PSEUDOCODE 25.6 to the stage
   !   timing report (PSEUDOCODE 40.8), which the end stamp below then
   !   writes: the balance is measured, not assumed, and the lock-wait
   !   and write phases answer DESIGN 9.5's serialized-write question
   !   on real decks.  The four calls are collective and come after
   !   the barrier, so the stage's wall time still covers the wait for
   !   the slowest rank.  The last one is a count, not a time: how many
   !   potential terms each rank was dealt.
   call recordDealtPhase (11, 'compute',   myStageTimes(1))
   call recordDealtPhase (11, 'lock wait', myStageTimes(2))
   call recordDealtPhase (11, 'write',     myStageTimes(3))
   call recordDealtPhase (11, 'terms',     myStageTimes(4), &
         & isCount=.true.)

   ! Make a finishing time stamp.
   call timeStampEnd (11)

end subroutine elecPotGaussOverlap


function checkElecPotInteraction (i,j,k)

   ! Make sure no funny variables are used.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: i ! Index for atom loop 1.
   integer, intent (in) :: j ! Index for atom loop 2.
   integer, intent (in) :: k ! Index for current superlattice cell.

   ! Define the function return variable.
   integer :: checkElecPotInteraction

   ! Determine the matrix index for this cell.  The matrix
   !   index is the third index of the anyElecPotInteraction matrix.  It
   !   is used basically to increase the number of bits for each
   !   atom/atom pair where each bit represents one of the real space
   !   superlattice cells.  The +1 on the end is to make the index
   !   count start from 1 instead of 0.  k-1 must be used because
   !   when k=64 we want the matrix index to still be 1.  Only when
   !   k=65 should the matrix index become 2.
   matrixIndex = (k-1)/hsize_t_bitsize+1

   ! Determine the cell index for this cell.  Note that the result
   !   of this mod call is a number from 0 to 63 (for 8 byte
   !   integers).  This number will be the bit number for the current
   !   matrix index atom/atom set.  Note also that the bit numbers
   !   are indexed from 0 to 63 (for 8 byte integers.)  The k-1 is
   !   used for the same reason as above.  The real space cells (k)
   !   count from 1 to numCellsReal, but the cell index must start
   !   from 0 when k=1 and be equal to 63 when k=64.
   cellIndex = mod(k-1,hsize_t_bitsize)

   ! Only proceed with this pair of atoms if there was an interaction
   !   for the previous alpha (or this is the first alpha of the set).
   if (btest(anyElecPotInteraction(i,j,matrixIndex),cellIndex) &
         & .eqv. .false.) then
      checkElecPotInteraction = 1
   else
      checkElecPotInteraction = 0
   endif

end function checkElecPotInteraction


! Make the list of the potential sites that lie inside a sphere, counting
!   every periodic image of a site as a site of its own (DESIGN 50.3,
!   PSEUDOCODE 81.4).
!
! WHY A LIST. The electronic potential integrals are three-centre
!   integrals: two orbital Gaussians on two atoms and one Gaussian of the
!   fitted potential on a potential site. The product of the two orbital
!   Gaussians is itself a Gaussian somewhere on the line between the two
!   atoms, and only potential sites near that line give an integral that
!   is not negligible. Which sites those are depends on the two atoms,
!   and hardly at all on which of their exponents are paired. So the
!   caller asks once for a pair of atoms, and every pair of exponents
!   then reads the answer from the list.
!
! HOW THE SITES ARE FOUND. The crystal is periodic, so each site of the
!   cell stands for an infinite lattice of images. For each site:
!
!!   1. Find the image nearest to the centre of the sphere. If even that
!!      one is outside the sphere, the site has no image inside it.
!!   2. Otherwise walk the table of lattice vectors, which is kept in
!!      order of length, and add every image that is inside the sphere.
!!      The walk can stop at a known length: an image displaced from the
!!      nearest one by a vector of length c is at least c - d from the
!!      centre (d being the distance of the nearest image), so no vector
!!      longer than d + r can give an image within r.
!
!   All distances here are SQUARED distances unless a square root is
!   written, as everywhere in this module.
!
! THE ORDER OF THE LIST. The entries are returned with those near the
!   centre of the sphere before those far from it (see orderPotSiteList,
!   which follows this routine). The sphere is sized for the most diffuse
!   pair of exponents of the two atoms, and a tight pair reaches only the
!   entries near the centre. With the list in order, such a pair reads
!   the first few entries and stops at the first one that is too far,
!   knowing that all the rest are farther still. Without the order every
!   pair would have to read the whole list to find its few, and in a
!   small cell (where one site has many images inside the sphere) that
!   made this stage slower than testing the sites directly.
!
! This is the one place where a list is made. A faster way of finding the
!   sites (sorting them into boxes in space, for very large cells) would
!   replace the body of this routine and keep its arguments.
subroutine makePotSiteList (listCentre,listRadiusSqrd,firstSite,numSites,&
      & firstEntry,numListedSites,listedSites,listedSepSqrd)

   ! Use necessary modules
   use O_Kinds
   use O_Constants, only: dim3
   use O_PotSites, only: potSites
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector
   use O_MPI, only: stopMPI

   ! Make sure no funny variables are used.
   implicit none

   ! Define passed dummy variables.
   real (kind=double), dimension (dim3), intent (in) :: listCentre ! The
         ! centre of the sphere.
   real (kind=double), intent (in) :: listRadiusSqrd ! The square of the
         ! radius of the sphere.
   integer, intent (in) :: firstSite ! Index in potSites of the first site
         ! to look at.
   integer, intent (in) :: numSites ! How many sites to look at, counting
         ! on from firstSite. (The sites of one potential type are stored
         ! one after another.)
   integer, intent (in) :: firstEntry ! The place in listedSites and
         ! listedSepSqrd where the first entry goes. It is 1 for a caller
         ! that keeps one list. A caller that keeps a list for each
         ! potential type, one after another in the same arrays, passes
         ! the place just after the lists already made.
   integer, intent (out) :: numListedSites ! The number of entries made.
   real (kind=double), allocatable, dimension (:,:), intent (inout) :: &
         & listedSites ! The position of each image found. It arrives
         ! allocated and is made longer here if it is too short.
   real (kind=double), allocatable, dimension (:), intent (inout) :: &
         & listedSepSqrd ! For each entry, a lower bound of its squared
         ! distance from listCentre that never falls from one entry to
         ! the next (orderPotSiteList says exactly what). It is made
         ! longer together with listedSites.

   ! Define local variables.
   integer :: site ! Loop index over potential sites.
   integer :: n    ! Loop index over the table of lattice vectors.
   integer :: lastEntry ! The place of the entry made most recently.
   real (kind=double) :: imageSepSqrd ! The squared distance of one image
         ! from the centre of the sphere.
   real (kind=double), allocatable, dimension (:) :: longerSepSqrd ! Used
         ! only to make listedSepSqrd longer.
   real (kind=double), dimension (dim3) :: sitePosition ! The position of
         ! the current site in the original cell.
   real (kind=double), dimension (dim3) :: nearestVector ! The lattice
         ! vector that brings the site nearest to the centre of the sphere.
   real (kind=double), dimension (dim3) :: nearestSep ! The vector from
         ! that nearest image to the centre of the sphere.
   real (kind=double) :: nearestSepSqrd ! The square of its length.
   real (kind=double) :: maxVectorSqrd ! The square of the longest lattice
         ! vector that can still give an image inside the sphere.
   real (kind=double), allocatable, dimension (:,:) :: longerList ! Used
         ! only to make listedSites longer.

   numListedSites = 0
   lastEntry = firstEntry - 1

   do site = firstSite, firstSite + numSites - 1

      sitePosition(:) = potSites(site)%cartPos(:)

      ! Step 1: the image of this site nearest to the centre.
      call findLatticeVector ((listCentre(:) - sitePosition(:)),&
            & nearestVector)
      nearestSep(:) = listCentre(:) - sitePosition(:) - nearestVector(:)
      nearestSepSqrd = sum(nearestSep(:)**2)

      ! If the nearest image is outside the sphere then every image is.
      if (nearestSepSqrd > listRadiusSqrd) cycle

      ! Step 2: how far out the table must be walked. This is the square
      !   of (d + r) written out, so that only one square root is taken.
      maxVectorSqrd = nearestSepSqrd + listRadiusSqrd + 2.0_double * &
            & sqrt(nearestSepSqrd * listRadiusSqrd)

      ! The table of lattice vectors is finite. If the sphere asks for a
      !   vector longer than any the table holds, images would be left
      !   out without a word, so stop and say so.
      if (maxVectorSqrd > cellSizesReal(numCellsReal)) then
         write (20,*) 'More lattice points needed for the potential site list'
         write (20,*) 'maxVectorSqrd requested=',maxVectorSqrd
         write (20,*) 'max available=',cellSizesReal(numCellsReal)
         call stopMPI ('Potential site list exceeds the lattice table.')
      endif

      do n = 1, numCellsReal

         ! The table is in order of length, so once a vector is too long
         !   all the rest are too.
         if (cellSizesReal(n) > maxVectorSqrd) exit

         ! Is this image inside the sphere?
         imageSepSqrd = sum((nearestSep(:) - cellDimsReal(:,n))**2)
         if (imageSepSqrd > listRadiusSqrd) cycle

         ! Make the arrays twice as long if they are full, keeping all
         !   that they hold (the lists made before this one included).
         if (lastEntry == size(listedSites,2)) then
            allocate (longerList(dim3,2*size(listedSites,2)))
            longerList(:,:lastEntry) = listedSites(:,:lastEntry)
            call move_alloc (longerList,listedSites)
            allocate (longerSepSqrd(2*size(listedSepSqrd)))
            longerSepSqrd(:lastEntry) = listedSepSqrd(:lastEntry)
            call move_alloc (longerSepSqrd,listedSepSqrd)
         endif

         ! Record where this image is, and how far from the centre.
         numListedSites = numListedSites + 1
         lastEntry = lastEntry + 1
         listedSites(:,lastEntry) = sitePosition(:) + &
               & nearestVector(:) + cellDimsReal(:,n)
         listedSepSqrd(lastEntry) = imageSepSqrd
      enddo
   enddo

   ! Put the entries near the centre before those far from it. A list of
   !   one entry (or none) is in order already. Only the entries made by
   !   this call are rearranged.
   if (numListedSites > 1) then
      call orderPotSiteList (numListedSites,listRadiusSqrd,&
            & listedSites(:,firstEntry:lastEntry),&
            & listedSepSqrd(firstEntry:lastEntry))
   endif

end subroutine makePotSiteList


! Put a list of potential sites in order of distance from the centre of
!   its sphere, nearest first, as far as the reader of the list needs
!   (PSEUDOCODE 81.4).
!
! WHAT THE READER NEEDS. electronicPE reads the list from the start and
!   stops at the first entry that is too far away for its pair of
!   exponents. For that to be safe, every entry after the stopping point
!   must also be too far. It does NOT need the entries in exact order.
!
! HOW IT IS DONE. The sphere is cut into shells, like the layers of an
!   onion, and the entries are arranged shell by shell from the inside
!   out. Within one shell they stay in whatever order they were found.
!
!!   Pass 1: work out which shell each entry is in, and count the
!!           entries of each shell.
!!   Then:   from the counts, the place in the list where each shell
!!           starts (shell 1 at place 1, shell 2 right after it, ...).
!!   Pass 2: copy each entry to the next free place of its shell.
!
!   This is a "counting sort". It never compares one entry with another,
!   so its cost is two passes over the list however long the list is. A
!   full sort was tried first and cost more than it saved: the list is
!   made anew for every pair of atoms, hundreds of thousands of times in
!   a run.
!
! THE SHELLS have equal width in SQUARED distance, because squared
!   distances are what is stored and no square root is then needed. In
!   distance itself the inner shells are therefore thicker than the outer
!   ones, and each shell holds more entries than the one inside it only
!   in proportion to its radius.
!
! WHAT COMES BACK IN listedSepSqrd. Not the squared distance of each
!   entry, but the squared INNER radius of its shell. That number is
!   never more than the entry's true squared distance, and it never falls
!   from one entry to the next; those two facts are all the stopping
!   test of electronicPE relies on.
subroutine orderPotSiteList (numListedSites,listRadiusSqrd,listedSites,&
      & listedSepSqrd)

   ! Use necessary modules
   use O_Kinds
   use O_Constants, only: dim3

   ! Make sure no funny variables are used.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: numListedSites ! The number of entries.
   real (kind=double), intent (in) :: listRadiusSqrd ! The square of the
         ! radius of the sphere. No entry is farther out than this.
   real (kind=double), dimension (dim3,numListedSites), intent (inout) :: &
         & listedSites ! The position of each entry; rearranged here.
   real (kind=double), dimension (numListedSites), intent (inout) :: &
         & listedSepSqrd ! In: the squared distance of each entry from the
         ! centre. Out: the squared inner radius of each entry's shell,
         ! in the new arrangement.

   ! Define local variables.
   integer, parameter :: numShells = 64 ! The number of shells. More
         ! shells let a reader stop a little sooner but cost more to
         ! count; the lists here average one to two hundred entries.
   integer :: entry ! Loop index over the entries.
   integer :: shell ! Loop index over the shells.
   integer :: place ! Where an entry goes in the new arrangement.
   real (kind=double) :: shellWidth ! The width of a shell in squared
         ! distance.
   integer, dimension (numShells) :: shellCount ! Entries in each shell.
   integer, dimension (numShells) :: nextPlace ! The next free place in
         ! the list for an entry of each shell.
   ! These two are as long as the list; they are made on entry to the
   !   routine and gone on leaving it.
   integer, dimension (numListedSites) :: shellOf ! The shell of each
         ! entry.
   real (kind=double), dimension (dim3,numListedSites) :: unorderedSites
         ! The positions as they arrived.

   shellWidth = listRadiusSqrd / real(numShells,double)

   ! Pass 1: the shell of each entry, and the count for each shell. The
   !   min keeps an entry lying exactly on the sphere in the last shell.
   shellCount(:) = 0
   do entry = 1, numListedSites
      shellOf(entry) = min(numShells,&
            & 1 + int(listedSepSqrd(entry) / shellWidth))
      shellCount(shellOf(entry)) = shellCount(shellOf(entry)) + 1
   enddo

   ! Where each shell starts in the new arrangement.
   nextPlace(1) = 1
   do shell = 2, numShells
      nextPlace(shell) = nextPlace(shell-1) + shellCount(shell-1)
   enddo

   ! Pass 2: put each entry in the next free place of its shell.
   unorderedSites(:,:) = listedSites(:,:)
   do entry = 1, numListedSites
      shell = shellOf(entry)
      place = nextPlace(shell)
      nextPlace(shell) = place + 1
      listedSites(:,place) = unorderedSites(:,entry)
      listedSepSqrd(place) = real(shell-1,double) * shellWidth
   enddo

end subroutine orderPotSiteList


! Make, for one pair of atoms, a list of the potential sites in reach for
!   EACH potential type, and a short table of the types that have any
!   (DESIGN 50.6, PSEUDOCODE 82.4).
!
! WHY A LIST FOR EACH TYPE. The nuclear potential of a site, and each
!   Gaussian of its fitted electronic potential, has a reach that depends
!   on the site's potential type (its element and its exponents). A reader
!   of a list can stop early only if the list is in order of distance and
!   there is ONE reach to compare against (see makePotSiteList). Sites of
!   one type share their reach, and stand one after another in potSites,
!   so each type gets a list of its own, made with the radius of its own
!   widest reach.
!
! HOW THEY ARE STORED. The lists stand end to end in listedSites and
!   listedSepSqrd. A type with no site in reach is simply absent from the
!   table, so that the caller's work for a pair of exponents grows with the
!   number of types NEAR the two atoms, not with the number of types in
!   the cell. For the r-th type that is present:
!
!!   reachFirstSite(r)    index in potSites of the first site of the type;
!!                        its type, element, nuclear charge and exponents
!!                        are found from it (initializePotSite)
!!   reachFirstEntry(r)   the first entry of the type's list
!!   reachLastEntry(r)    the last entry of the type's list
subroutine makeTypeSiteLists (listCentre,halfAtomSep,typeMaxReach,&
      & numTypesInReach,reachFirstSite,reachFirstEntry,reachLastEntry,&
      & listedSites,listedSepSqrd)

   ! Use necessary modules
   use O_Kinds
   use O_Constants, only: dim3
   use O_PotSites, only: potSites, numPotSites
   use O_PotTypes, only: potTypes

   ! Make sure no funny variables are used.
   implicit none

   ! Define passed dummy variables.
   real (kind=double), dimension (dim3), intent (in) :: listCentre ! The
         ! point midway between the two atoms.
   real (kind=double), intent (in) :: halfAtomSep ! Half the distance
         ! between the two atoms (a distance, NOT a squared distance).
   real (kind=double), dimension (:), intent (in) :: typeMaxReach ! For
         ! each potential type, the SQUARE of the largest distance from
         ! the centre of any overlap of Gaussians of the two atoms at
         ! which a site of the type still matters. Zero or less means
         ! the type is to be left out.
   integer, intent (out) :: numTypesInReach ! How many types have at
         ! least one entry.
   integer, dimension (:), intent (out) :: reachFirstSite  ! See above.
   integer, dimension (:), intent (out) :: reachFirstEntry ! See above.
   integer, dimension (:), intent (out) :: reachLastEntry  ! See above.
   real (kind=double), allocatable, dimension (:,:), intent (inout) :: &
         & listedSites ! The position of every entry of every list.
   real (kind=double), allocatable, dimension (:), intent (inout) :: &
         & listedSepSqrd ! The number makePotSiteList stores beside each
         ! entry, by which a reader knows where to stop.

   ! Define local variables.
   integer :: site ! Loop index over potential sites.
   integer :: potType ! The potential type of the current site.
   integer :: numEntries ! Entries in all the lists made so far.
   integer :: numTypeEntries ! Entries in the list of the current type.
   real (kind=double) :: listRadius ! The radius of the sphere, about
         ! listCentre, that holds every site of the type that matters.

   numTypesInReach = 0
   numEntries = 0

   do site = 1, numPotSites

      ! The sites of one type stand one after another, and only the first
      !   is marked. One list is made for the whole type when its first
      !   site is met.
      if (potSites(site)%firstPotType == 0) cycle
      potType = potSites(site)%potTypeAssn

      if (typeMaxReach(potType) <= 0.0_double) cycle

      ! The centre of an overlap lies on the line between the two atoms,
      !   so it is never more than half their separation from listCentre.
      !   A site within the type's reach of ANY such centre is therefore
      !   within (reach + half the separation) of listCentre.
      listRadius = sqrt(typeMaxReach(potType)) + halfAtomSep

      call makePotSiteList (listCentre,listRadius*listRadius,site,&
            & potTypes(potType)%multiplicity,numEntries+1,numTypeEntries,&
            & listedSites,listedSepSqrd)

      if (numTypeEntries == 0) cycle

      numTypesInReach = numTypesInReach + 1
      reachFirstSite(numTypesInReach)  = site
      reachFirstEntry(numTypesInReach) = numEntries + 1
      reachLastEntry(numTypesInReach)  = numEntries + numTypeEntries
      numEntries = numEntries + numTypeEntries
   enddo

end subroutine makeTypeSiteLists


subroutine nuclearPE(contrib,alphaIndex,currentElements,currentlmAlphaIndex,&
      & shiftedAtomSiteSep,currentPosition,shiftedAtomPos,oneAlphaPair,&
      & currentAlphas,numTypesInReach,reachFirstSite,reachFirstEntry,&
      & reachLastEntry,listedSites,listedSepSqrd,listCentre)

   ! Use necessary modules
   use O_Kinds
   use O_Constants, only: dim3
   use O_GaussianRelations, only: alphaDist, alphaCenter, alphaNucDist
   use O_Basis, only: initializePotSite
   use O_GaussianIntegrals, only: nuclear3CIntg

   ! Make sure no funny variables are used.
   implicit none

   ! Define passed dummy variables.
   logical, intent (out) :: contrib
   integer, dimension(2),    intent (in) :: alphaIndex
   integer, dimension(2),    intent (in) :: currentElements
   integer, dimension (:,:), intent (in) :: currentlmAlphaIndex
   real (kind=double),                     intent (in)  :: shiftedAtomSiteSep
   real (kind=double), dimension (dim3,2), intent (in)  :: currentPosition
   real (kind=double), dimension (dim3),   intent (in)  :: shiftedAtomPos
   real (kind=double), dimension (16,16),  intent (out) :: oneAlphaPair
   real (kind=double), dimension (:,:),    intent (in)  :: currentAlphas
   ! The lists of the nuclei in reach of the two atoms, one list for each
   !   potential type, made by makeTypeSiteLists in gaussOverlapNP. That
   !   routine explains the three tables whose names begin "reach".
   integer,                                intent (in)  :: numTypesInReach
   integer, dimension (:),                 intent (in)  :: reachFirstSite
   integer, dimension (:),                 intent (in)  :: reachFirstEntry
   integer, dimension (:),                 intent (in)  :: reachLastEntry
   real (kind=double), dimension (:,:),    intent (in)  :: listedSites
         ! The position of every entry of every list.
   real (kind=double), dimension (:),      intent (in)  :: listedSepSqrd
         ! For each entry, a number that is never more than its squared
         ! distance from listCentre and that never falls from one entry
         ! to the next within a list (see orderPotSiteList).
   real (kind=double), dimension (dim3),   intent (in)  :: listCentre
         ! The point the lists were made about: midway between the atoms.

   ! Declare local varibales.
   integer :: typeInReach ! Loop index over the types that have a list.
   integer :: entry ! Loop index over the entries of one list.
   integer :: potType ! The type number of the potential at the current site.
   integer :: potElement ! The element ID number of the potential sites.
   real (kind=double) :: zFactor  ! Charge on the current nucleus.
   real (kind=double) :: nucAlpha ! Alpha exponential factor for this nucleus.
   real (kind=double) :: threeAlphaDist ! A value like the alphaDist that
         ! can be pre-calculated since part of it will not change with the
         ! actual distance, but only with the choice of alphas (which are known
         ! at input time.)
   real (kind=double) :: pairFactor ! The part of threeAlphaDist that does
         ! not depend on the nucleus: one minus the squared separation of
         ! the atoms over the largest at which this alpha pair overlaps.
   real (kind=double) :: centreOffset ! The distance (not squared) from
         ! the centre of this alpha pair's overlap to the centre of the
         ! lists.
   real (kind=double) :: walkLimitSqrd ! The squared distance from the
         ! centre of the lists beyond which no nucleus of the current type
         ! can be in reach of this alpha pair.
   real (kind=double), dimension (dim3) :: overlapCenter ! The position of the
         ! center of the overlap between two alphas.  This is used to help get
         ! the distance to the third center (nuclear potential).
   real (kind=double), dimension (dim3) :: potPosition ! Original cell
         ! position of the first site of the current type. (Returned by
         ! initializePotSite; the positions used are those of the list.)
   real (kind=double), dimension (16,16) :: nucPotAlphaOverlap

   integer :: l1l2Switch
   integer, dimension(16) :: powerOfTwo = (/0,1,1,1,2,2,2,2,2,3,3,3,3,3,3,3/)

   ! At this point a sufficient overlap has been found for the current alpha
   !   pair so we start looking through nuclear potentials.

   ! First we find the center of the overlap between the two alphas.
   overlapCenter = alphaCenter(alphaIndex(1),alphaIndex(2),&
         & currentElements(1),currentElements(2)) * &
         & (currentPosition(:,1) - shiftedAtomPos(:)) + shiftedAtomPos(:)

   ! Initialize the result matrix to zero before starting the nuc pot loop.
   nucPotAlphaOverlap(:currentlmAlphaIndex(alphaIndex(1),1), &
         & :currentlmAlphaIndex(alphaIndex(2),2)) = 0.0_double

   ! Mark a flag as false.  This flag is set true if any nuclear potential
   !   causes a contribution.
   contrib=.false.

   ! Calculate the opcode to do the correct set of integrals for the current
   !   alpha pair. It says which shells (s, p, d, f) each of the two alphas
   !   is used by, so it is the same for every nucleus.
   l1l2Switch = ishft(1,&
     &(powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
     &+ ishft(16,&
     &(powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

   ! Two numbers that are the same for every nucleus: the part of the reach
   !   that depends only on this alpha pair, and how far the centre of this
   !   pair's overlap lies from the centre the lists were made about.
   pairFactor = 1 - shiftedAtomSiteSep / &
         & alphaDist(alphaIndex(1),alphaIndex(2),&
         & currentElements(1),currentElements(2))
   centreOffset = sqrt(sum((overlapCenter(:) - listCentre(:))**2))

   ! Go through the potential types that have a nucleus in reach of the two
   !   atoms. A type with none has no list and costs nothing here; and a
   !   type with (nearly) no nuclear charge was never given a list.
   do typeInReach = 1, numTypesInReach

      ! Get the charge, the exponent and the element that all the nuclei
      !   of this type share, from the first site of the type.
      call initializePotSite (reachFirstSite(typeInReach), potType, &
            & potElement, zFactor, nucAlpha, potPosition)

      ! Determine the maximum distance beyond which the overlap of the three
      !   gaussians is considered negligable.
      threeAlphaDist = pairFactor * &
            & alphaNucDist(alphaIndex(1),alphaIndex(2), &
            & potElement,currentElements(1),currentElements(2))

      ! Nothing is in reach when the reach is negative.
      if (threeAlphaDist < 0.0_double) cycle

      ! Where to stop reading this type's list. The list is in order of
      !   distance from ITS centre, and the reach is measured from the
      !   centre of this alpha pair's overlap, centreOffset away. By the
      !   triangle inequality a nucleus farther than (reach + centreOffset)
      !   from the centre of the list is out of reach, and so are all the
      !   entries after it. (electronicPE explains this at more length.)
      walkLimitSqrd = (sqrt(threeAlphaDist) + centreOffset)**2

      do entry = reachFirstEntry(typeInReach), reachLastEntry(typeInReach)

         ! Stop at the first entry beyond the reach of this alpha pair.
         if (listedSepSqrd(entry) > walkLimitSqrd) exit

         ! Check if this image of a nucleus is negligable for the current
         !   alpha pair.
         if (sum((overlapCenter(:) - listedSites(:,entry))**2) > &
               & threeAlphaDist) cycle

         ! At this point a contribution will be calculated.
         contrib = .true.

         call nuclear3CIntg (currentAlphas(alphaIndex(1),1),&
               & currentAlphas(alphaIndex(2),2),&
               & nucAlpha,currentPosition(:,1),&
               & shiftedAtomPos(:), listedSites(:,entry),&
               & l1l2Switch, oneAlphaPair)

         ! Accumulate the results returned for this alpha set.
         nucPotAlphaOverlap(:currentlmAlphaIndex (alphaIndex(1),1), &
               & :currentlmAlphaIndex (alphaIndex(2),2)) = &
               & nucPotAlphaOverlap(:currentlmAlphaIndex (alphaIndex(1),1),&
               & :currentlmAlphaIndex (alphaIndex(2),2)) - &
               & oneAlphaPair(:currentlmAlphaIndex (alphaIndex(1),1),&
               & :currentlmAlphaIndex (alphaIndex(2),2)) * zFactor

      enddo ! (entry of this type's list)
   enddo ! (typeInReach)

   ! Store the accumulated result in the matrix that is used in the common
   !   subroutine for SCF integrals.  Only the block within the lm coverage
   !   of the two alphas was zeroed and accumulated above, so only that
   !   block is handed back; the caller reads nothing outside it.
   oneAlphaPair(:currentlmAlphaIndex(alphaIndex(1),1), &
         & :currentlmAlphaIndex(alphaIndex(2),2)) = &
         & nucPotAlphaOverlap(:currentlmAlphaIndex(alphaIndex(1),1), &
         & :currentlmAlphaIndex(alphaIndex(2),2))

end subroutine nuclearPE


subroutine electronicPE(contrib,alphaIndex,currentElements,currentlmAlphaIndex,&
      & shiftedAtomSiteSep,currentPosition,shiftedAtomPos,oneAlphaPair,&
      & currentAlphas,numListedSites,listedSites,listCentre,listedSepSqrd)

   ! Use necessary modules
   use O_Kinds
   use O_Constants, only: dim3
   use O_GaussianRelations, only: alphaDist, alphaCenter, alphaPotDist
   use O_GaussianIntegrals, only: electron3CIntg

   ! Make sure no funny variables are used.
   implicit none

   ! Define passed dummy variables.
   logical, intent (out) :: contrib
   integer, dimension(2),    intent (in) :: alphaIndex
   integer, dimension(2),    intent (in) :: currentElements
   integer, dimension (:,:), intent (in) :: currentlmAlphaIndex
   real (kind=double),                     intent (in)  :: shiftedAtomSiteSep
   real (kind=double), dimension (dim3,2), intent (in)  :: currentPosition
   real (kind=double), dimension (dim3),   intent (in)  :: shiftedAtomPos
   real (kind=double), dimension (16,16),  intent (out) :: oneAlphaPair
   real (kind=double), dimension (:,:),    intent (in)  :: currentAlphas
   integer,                                intent (in)  :: numListedSites
         ! The number of entries of listedSites to walk.
   real (kind=double), dimension (:,:),    intent (in)  :: listedSites
         ! The position of every image of a potential site of the current
         ! term that can be in reach of ANY pair of alphas of the two
         ! atoms. It is made by makePotSiteList, once for the pair of
         ! atoms, in gaussOverlapEP.
   real (kind=double), dimension (dim3),   intent (in)  :: listCentre
         ! The point the list was made about: midway between the atoms.
   real (kind=double), dimension (:),      intent (in)  :: listedSepSqrd
         ! For each entry, a number that is never more than its squared
         ! distance from listCentre and that never falls from one entry
         ! to the next (the inner radius of the entry's shell: see
         ! orderPotSiteList).
   ! Define variables for gauss integrals
   integer :: l1l2Switch
   integer, dimension(16) :: powerOfTwo = (/0,1,1,1,2,2,2,2,2,3,3,3,3,3,3,3/)

   ! Declare local varibales.
   integer :: entry ! Loop index over the entries of the site list.
   real (kind=double) :: centreOffset ! The distance (not squared) from
         ! the centre of this alpha pair's overlap to the centre of the
         ! site list.
   real (kind=double) :: walkLimitSqrd ! The squared distance from the
         ! centre of the site list beyond which no entry can be in reach of
         ! this alpha pair.
   real (kind=double) :: threeAlphaDist ! A value like the alphaDist that
         ! can be pre-calculated since part of it will not change with the
         ! actual distance, but only with the choice of alphas (which are known
         ! at input time.)
   real (kind=double), dimension (dim3) :: overlapCenter ! The position of the
         ! center of the overlap between two alphas.  This is used to help get
         ! the distance to the third center (nuclear potential).
   real (kind=double), dimension (16,16) :: elecPotAlphaOverlap

   ! At this point a sufficient overlap has been found for the current alpha
   !   pair so we start looking through equivalent potential sites.

   ! First we find the center of the overlap between the two alphas.
   overlapCenter = alphaCenter(alphaIndex(1),alphaIndex(2),&
         & currentElements(1),currentElements(2)) * &
         & (currentPosition(:,1) - shiftedAtomPos(:)) + shiftedAtomPos(:)

   ! Determine the maximum distance beyond which the overlap of the three
   !   gaussians is considered negligable.
   threeAlphaDist = (1 - shiftedAtomSiteSep / &
         & alphaDist(alphaIndex(1),alphaIndex(2),&
         & currentElements(1),currentElements(2))) * &
         & alphaPotDist(alphaIndex(1),alphaIndex(2), &
         & currAlphaNumber,currentElements(1),currentElements(2),&
         & currPotElement)

   ! Initialize the result matrix to zero before starting the atomic potential
   !   loop.
   elecPotAlphaOverlap(:currentlmAlphaIndex(alphaIndex(1),1), &
         & :currentlmAlphaIndex(alphaIndex(2),2)) = 0.0_double

   ! Mark a flag as false.  This flag is set true if any atomic potential
   !   causes a contribution.
   contrib=.false.

   ! Calculate the opcode to do the correct set of integrals for the current
   !   alpha pair. It says which shells (s, p, d, f) each of the two alphas
   !   is used by, and so depends on the pair of alphas alone: it is the
   !   same for every potential site, and is computed once here.
   l1l2Switch = ishft(1,&
         &(powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
         &+ ishft(16,&
         &(powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

   ! Walk the list of potential sites in reach of this pair of atoms. Each
   !   entry is one periodic image of one site of the current potential
   !   term, already placed in space. The list was made for the most
   !   diffuse pair of alphas of the two atoms, so it may hold entries that
   !   the present (tighter) pair does not reach; the test below passes
   !   only those within threeAlphaDist of the centre of this pair's
   !   overlap. No lattice vector is searched for here, and no site of the
   !   cell outside the list is looked at.
   !
   ! Where to stop reading. The list is in order of distance from ITS
   !   centre (the midpoint of the two atoms), but the reach of this alpha
   !   pair is measured from the centre of ITS overlap, which lies
   !   elsewhere on the line between the atoms. By the triangle inequality
   !   an entry at distance d from the centre of the list is at least
   !   d - centreOffset from the centre of the overlap. So once
   !
   !!      d > reach + centreOffset
   !
   !   the entry is out of reach, and every later entry with it. The test
   !   is made on squares. What is stored for an entry is a lower bound of
   !   its d squared, so the test can only stop later than the exact
   !   distance would, never sooner.
   !   (A negative threeAlphaDist means nothing at all is in reach; the
   !   limit is then set so that the walk ends at once.)
   if (threeAlphaDist < 0.0_double) then
      walkLimitSqrd = -1.0_double
   else
      centreOffset = sqrt(sum((overlapCenter(:) - listCentre(:))**2))
      walkLimitSqrd = (sqrt(threeAlphaDist) + centreOffset)**2
   endif

   do entry = 1, numListedSites

      ! Stop at the first entry that is beyond the reach of this alpha
      !   pair; all the entries after it are farther away.
      if (listedSepSqrd(entry) > walkLimitSqrd) exit

      ! Check if this image of a potential site is negligable for the
      !   current alpha pair.
      if (sum((overlapCenter(:) - listedSites(:,entry))**2) > &
            & threeAlphaDist) cycle

      ! At this point a contribution will be calculated.
      contrib=.true.
      elecPotInteraction=1

      call electron3CIntg (currentAlphas(alphaIndex(1),1),&
            & currentAlphas(alphaIndex(2),2),currPotAlpha,&
            & currentPosition(:,1), shiftedAtomPos(:), &
            & listedSites(:,entry), l1l2Switch, oneAlphaPair)

      ! Accumulate the results returned for this alpha set.
      elecPotAlphaOverlap(:currentlmAlphaIndex(alphaIndex(1),1), &
            & :currentlmAlphaIndex (alphaIndex(2),2)) = &
            & elecPotAlphaOverlap(:currentlmAlphaIndex(alphaIndex(1),1), &
            & :currentlmAlphaIndex(alphaIndex(2),2)) + &
            & oneAlphaPair(:currentlmAlphaIndex(alphaIndex(1),1), &
            & :currentlmAlphaIndex(alphaIndex(2),2))

   enddo ! (entry of the site list)

   ! Store the accumulated result in the matrix that is used in the common
   !   subroutine for SCF integrals.  Only the block within the lm coverage
   !   of the two alphas was zeroed and accumulated above, so only that
   !   block is handed back; the caller reads nothing outside it.
   oneAlphaPair(:currentlmAlphaIndex(alphaIndex(1),1), &
         & :currentlmAlphaIndex(alphaIndex(2),2)) = &
         & elecPotAlphaOverlap(:currentlmAlphaIndex(alphaIndex(1),1), &
         & :currentlmAlphaIndex(alphaIndex(2),2))

end subroutine electronicPE



subroutine gaussOverlapHamPSCF(did,aid)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
   use O_KPoints, only: numKPoints
   use O_GaussianRelations, only: alphaDist, alphaCenter
   use O_AtomicSites, only: numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector, logBasisFnThresh
   use O_PotTypes, only: potTypes, numPotTypes
   use O_PotSites, only: potSites, numPotSites
   use O_GaussianIntegrals, only: kinetic2CIntg, nuclear3CIntg, &
         & electron3CIntg, massVel2CIntg
   use O_Basis, only: initializeAtomSite, initializePotSite
   use O_Potential, only: rel, spin, potCoeffs
   use O_IntgSaving

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.
   integer(hid_t), dimension(numKPoints,spin), intent(in) :: did
   integer(hid_t), intent(in) :: aid

   ! Define local variables for logging and loop control
   integer :: i,j,k,l,m,n,q ! Loop index variables
   integer :: hdf5Status
   integer :: hdferr
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Atom specific variables that change with each atom pair loop iteration.
   integer,              dimension (2)    :: currentAtomType
   integer,              dimension (2)    :: currentElements
   integer,              dimension (2)    :: currentNumAlphas
   integer,              dimension (2)    :: currentNumCoreStates
   integer,              dimension (2)    :: currentNumValeStates
   integer,              dimension (2)    :: currentNumTotalStates
   integer, allocatable, dimension (:,:)  :: currentlmIndex
   integer, allocatable, dimension (:,:)  :: currentlmAlphaIndex
   real (kind=double), dimension (dim3,2) :: currentPosition
   real (kind=double), allocatable, dimension (:,:)   :: currentAlphas
   real (kind=double), allocatable, dimension (:,:,:) :: currentBasisFns

   ! Alpha loop variables.  Once an overlap has been determined to exist for
   !   two atoms (including lattice shifting) a loop is initiated that goes
   !   over the alphas of those two atoms.  These variables are used there.
   integer :: currentMode ! A simple flag indicating weather (1) the alphas
         ! from atom 1 are being compared to the smallest untested alpha of
         ! atom 2, or (2) the other way around.  Case (0) is just the initial
         ! state.
   integer :: maxAlpha1Used ! Simply the largest alpha used from the current
         ! atom pair.
   integer, dimension (2) :: alphaIndex ! This tracks which alphas of the
         ! current atom pair are being tested for overlap.
   real (kind=double), dimension (16,16) :: oneAlphaSet ! The overlap from
         ! one alpha pair.
   real (kind=double), dimension (16,16,2) :: potAtomOverlap ! The accumulated
         ! values from all the oneAlphaSet calculations associated with the
         ! hamiltonian (KE, NP, EP, MV) for spin up and down.
   real (kind=double), allocatable, dimension (:,:,:,:) :: pairXBasisFn2Ham
         ! The pair overlap times the basis function from atom 2.  These
         ! are accumulated with each iteration of the alpha loop.

   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
   real (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn12Ham
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:,:) :: currentPairHam
#else
   real (kind=double), allocatable, dimension (:,:,:) :: currentPairHamGamma
#endif


   ! Local position and direction vectors and radii
   real (kind=double), dimension (dim3) :: latticeVector ! Vector to lattice
         ! point closest to the difference between the unit cell positions for
         ! atom 1 and atom 2.
   real (kind=double), dimension (dim3) :: shiftedAtomPos ! The position of
         ! atom 2 shifted to each relevant lattice point.
   real (kind=double), dimension (dim3) :: overlapCenter ! The position of the
         ! center of the overlap between two alphas.  This is used to help get
         ! the distance to the third center (nuclear potential).
   real (kind=double) :: atomSiteSepSqrd ! The square of the minimum distance
         ! seperating atom 1 and atom 2 according to their unit cell positions
         ! shifted by the lattice point closest to their difference.
   real (kind=double) :: shiftedAtomSiteSep ! The seperation distance between
         ! atom 1 and the shifted position of atom 2.
   real (kind=double) :: currentNegligLimit ! The distance beyond which all
         ! alpha pairs are considered to have no overlap.
   real (kind=double) :: maxLatticeRadius ! Maximum radius beyond which no
         ! lattice points will be considered for integration.

   ! The lists of the potential sites in reach of a pair of atoms, one
   !   list for each potential type (DESIGN 50.11, PSEUDOCODE 83). They are
   !   made once for each image of atom 2 by makeTypeSiteLists (which
   !   explains the three tables whose names begin "reach"), and are read
   !   for every pair of alphas by every Gaussian of the type's potential
   !   and by its nucleus.
   real (kind=double), allocatable, dimension (:,:) :: listedSites ! The
         ! position of every entry of every list, the lists end to end.
   real (kind=double), allocatable, dimension (:) :: listedSepSqrd ! For
         ! each entry, a lower bound of its squared distance from
         ! listCentre, by which a reader knows where to stop.
   real (kind=double), allocatable, dimension (:) :: typeMaxReach ! For
         ! each potential type, the square of the widest reach of its
         ! sites for the pair of atoms in hand.
   integer, allocatable, dimension (:) :: reachFirstSite
   integer, allocatable, dimension (:) :: reachFirstEntry
   integer, allocatable, dimension (:) :: reachLastEntry
   integer :: numTypesInReach ! The number of types that have a list.
   integer :: typeInReach ! Loop index over those types.
   integer :: entry ! Loop index over the entries of one list.
   real (kind=double), dimension (dim3) :: listCentre ! The point midway
         ! between atom 1 and the image of atom 2.
   real (kind=double) :: pairFactor ! One minus the squared separation of
         ! the two atoms over the largest at which a pair of their
         ! Gaussians still overlaps: the part of the reach that does not
         ! depend on the potential.
   real (kind=double) :: centreOffset ! The distance (not squared) from
         ! the centre of an alpha pair's overlap to listCentre.
   real (kind=double) :: walkLimitSqrd ! The squared distance from
         ! listCentre beyond which no site can be in reach of the alpha
         ! pair and the potential Gaussian in hand.

   ! Two tables with one element for each potential type, filled once
   !   before the loops over atoms.
   real (kind=double), allocatable, dimension (:) :: typeWidestAlpha ! The
         ! smallest exponent the type brings, among the Gaussians of its
         ! potential and its nuclear charge. The smallest exponent is the
         ! most diffuse Gaussian and so reaches farthest.
   integer, allocatable, dimension (:) :: typeCoeffBase ! The number of
         ! potential coefficients that come before the type's first one in
         ! potCoeffs. The coefficients of the whole system are stored in one
         ! run: those of the first type, then those of the second, ....

   ! Potential specific variables that change with each potential site
   !   or potential lattice point iteration.
   integer :: currentPotType
   integer :: currentNumPotAlphas
   real (kind=double), dimension (2) :: currentPotCoeff
   real (kind=double) :: currentPotAlpha

   ! Nuclear potential specific variables that will change with each potential
   !   site or potential lattice point iteration.
   integer :: potElement ! The element ID number of the potential sites.
   real (kind=double) :: zFactor  ! Charge on the current nucleus.
   real (kind=double) :: nucAlpha  ! Nuclear potential alpha.
   real (kind=double) :: threeAlphaDist ! A value like the alphaDist above that
         ! can be pre-calculated since part of it will not change with the
         ! actual distance, but only with the choice of alphas (which are known
         ! at input time.)
   real (kind=double), dimension (dim3) :: potPosition ! Original cell
         ! position of the current potential site.

   ! Define variables for gauss integrals
   integer :: l1l2Switch
   integer, dimension(16) :: powerOfTwo = (/0,1,1,1,2,2,2,2,2,3,3,3,3,3,3,3/)

   ! Record the beginning of this phase of the setup calculation.
   call timeStampStart(20)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.
   hdf5Status = 0
   attribIntDims(1) = 1
   call h5aread_f(aid,H5T_NATIVE_INTEGER,hdf5Status,attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to read atom Hamiltonian overlap status.'
   if (hdf5Status == 1) then
      write(20,*) "Hamiltonian overlap itegrals already exists. Skipping."
      call timeStampEnd(20)
      call h5aclose_f(aid,hdferr)
      if (hdferr /= 0) stop 'Failed to close atom Ham. overlap status.'
      return
   endif

   ! We need to understand which integrals were requested and which ones
   !   have already been computed.
   attribIntDims(1) = 1

   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2Ham    (16,maxNumAtomAlphas,maxNumStates,spin))
   allocate (pairXBasisFn12Ham   (maxNumStates,maxNumStates,spin))
#ifndef GAMMA
   allocate (currentPairHam      (maxNumStates,maxNumStates,numKPoints,spin))
#else
   allocate (currentPairHamGamma (maxNumStates,maxNumStates,spin))
#endif


   ! Allocate the lists of potential sites in reach. The two arrays of
   !   entries are made longer by makePotSiteList if a pair of atoms ever
   !   needs more, so 1024 is a starting size and not a limit. The tables
   !   have one element for each potential type.
   allocate (listedSites     (dim3,1024))
   allocate (listedSepSqrd   (1024))
   allocate (typeMaxReach    (numPotTypes))
   allocate (reachFirstSite  (numPotTypes))
   allocate (reachFirstEntry (numPotTypes))
   allocate (reachLastEntry  (numPotTypes))
   allocate (typeWidestAlpha (numPotTypes))
   allocate (typeCoeffBase   (numPotTypes))

   ! Find the most diffuse Gaussian of each potential type. Its reach
   !   bounds the reach of every Gaussian of the type, so it sets the size
   !   of the type's list. The nuclear charge is a (very tight) Gaussian
   !   too, and counts only where there is a charge to speak of.
   do m = 1, numPotTypes
      typeWidestAlpha(m) = huge(1.0_double)
      if (potTypes(m)%numAlphas > 0) then
         typeWidestAlpha(m) = minval(potTypes(m)%alphas(&
               & :potTypes(m)%numAlphas))
      endif
      if (potTypes(m)%nucCharge >= smallThresh) then
         typeWidestAlpha(m) = min(typeWidestAlpha(m),potTypes(m)%nucAlpha)
      endif
   enddo

   ! Find where the potential coefficients of each type begin. The types
   !   are taken in the order of their first sites, each bringing one
   !   coefficient for each Gaussian of its potential. (n counts the
   !   coefficients passed so far.)
   n = 0
   do m = 1, numPotSites
      if (potSites(m)%firstPotType == 0) cycle
      typeCoeffBase(potSites(m)%potTypeAssn) = n
      n = n + potTypes(potSites(m)%potTypeAssn)%numAlphas
   enddo

   ! Initialize key matrices
   pairXBasisFn12Ham(:,:,:) = 0.0_double
#ifndef GAMMA
   coreCoreHam (:,:,:,:) = 0.0_double
   coreValeHam (:,:,:,:) = 0.0_double
   valeValeHam (:,:,:,:) = 0.0_double
#else
   coreCoreHamGamma (:,:,:) = 0.0_double
   coreValeHamGamma (:,:,:) = 0.0_double
   valeValeHamGamma (:,:,:) = 0.0_double
#endif

   do i = 1, numAtomSites

      ! Obtain local copies of key data from larger global data structures for
      !   the first looped atom.
      call initializeAtomSite(i,1,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)

      ! Begin a loop over the other atoms in the system
      do j = i, numAtomSites

         ! Obtain local copies of key data from larger global data structures
         !   for the second looped atom.
         call initializeAtomSite(j,2,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)

         ! At this point all the data that defines the nature of the two atoms
         !   in this pair have been copied and defined.

         ! Find the lattice point closest to the difference between the two
         !   atom sites.
         call findLatticeVector((currentPosition(:,1)-currentPosition(:,2)),&
               & latticeVector)

         ! Determine the square of the minimum seperation distance between the
         !   two atoms.
         atomSiteSepSqrd = sum((currentPosition(:,1) - currentPosition(:,2) - &
               & latticeVector(:))**2)

         ! Calculate the maximum distance from either atom where the overlap
         !   is considered to be non-negligable.
         currentNegligLimit = alphaDist(1,1,currentElements(1),&
               & currentElements(2))

         ! Determine if there are no alpha terms for this atom pair that fall
         !   within the current negligability limit.  Cycle if there are none.
         if (atomSiteSepSqrd > currentNegligLimit) cycle

         ! Determine the maximum radius beyond which no lattice point will be
         !   considered to contribute to the overlap integral for this atom
         !   pair. (This is the law of cosines c^2 = a^2 + b^2 + 2ab*cos(g)
         !   with g = gamma = angle between a and b. Here atomSiteSepSqrd=a^2,
         !   currentNegligLimit = b^2,g=0.)
         maxLatticeRadius = atomSiteSepSqrd + currentNegligLimit + 2.0_double*&
                          & sqrt(atomSiteSepSqrd * currentNegligLimit)

         ! Check if we have to check more lattice points than were determined
         !   to be needed by comparing the maxlatticeRadius to the maximum
         !   radius of the lattice points defined earlier.
         if (maxLatticeRadius > cellSizesReal(numCellsReal)) then
            write (20,*) 'More lattice points needed for this atom overlap pair'
            write (20,*) 'maxLatticeRadius requested=',maxLatticeRadius
            write (20,*) 'max available=',cellSizesReal(numCellsReal)
            stop
         endif

         ! Initialize the matrices for this atom pair that will record the
         !   requested integrals with bloch vector (kpoint) phase factors.
#ifndef GAMMA
         currentPairHam(:,:,:,:) = 0.0_double
#else
         currentPairHamGamma(:,:,:) = 0.0_double
#endif


         ! Begin a loop over all the lattice points to shift the position of
         !   atom number 2 to all the replicated cells.
         do k = 1, numCellsReal

            ! Exit the loop when we have exceeded the necessary number of
            !   lattice points based on distance.
            if (cellSizesReal(k) > maxLatticeRadius) exit

            ! Obtain the position of atom #2 shifted by the current lattice.
            shiftedAtomPos(:) = currentPosition(:,2) + latticeVector(:) + &
                  & cellDimsReal(:,k)

            ! Obtain the seperation vector between atom 1 and the shifted
            !   position of atom 2.
            shiftedAtomSiteSep = sum ((currentPosition(:,1) - &
                  & shiftedAtomPos(:))**2)

            ! Determine if this shifted atom position puts it outside of the
            !   above determined negligability limit for this atom pair.
            if (shiftedAtomSiteSep > currentNegligLimit) cycle


            ! Make the lists of the potential sites in reach of this pair
            !   of atoms, one list for each potential type (PSEUDOCODE 83.4).
            !
            ! A site matters to a pair of orbital Gaussians only within a
            !   certain distance of the centre of their overlap. That reach
            !   is largest for the most diffuse Gaussian of each atom (the
            !   first) together with the most diffuse Gaussian the type
            !   brings, so this one number bounds the reach of every
            !   combination the loops below will meet. It is the very
            !   expression used below for threeAlphaDist, so the two agree
            !   exactly for the widest combination.
            pairFactor = 1 - shiftedAtomSiteSep / &
                  & alphaDist(1,1,currentElements(1),currentElements(2))
            do m = 1, numPotTypes
               typeMaxReach(m) = logBasisFnThresh * pairFactor * &
                     & (currentAlphas(1,1) + currentAlphas(1,2) + &
                     &  typeWidestAlpha(m)) / &
                     & (currentAlphas(1,1) + currentAlphas(1,2)) / &
                     &  typeWidestAlpha(m)
            enddo

            ! The lists are made about the point midway between the atoms.
            listCentre(:) = 0.5_double * (currentPosition(:,1) + &
                  & shiftedAtomPos(:))
            call makeTypeSiteLists (listCentre,&
                  & 0.5_double*sqrt(shiftedAtomSiteSep),typeMaxReach,&
                  & numTypesInReach,reachFirstSite,reachFirstEntry,&
                  & reachLastEntry,listedSites,listedSepSqrd)

            ! Initialize the matrices to hold the product of the integrals
            !    times the atom2 wave functions.
            pairXBasisFn2Ham(:,:currentNumAlphas(1),&
                  &:currentNumTotalStates(2),:spin) = 0.0_double

            ! Initialize a variable to track the largest atomic alpha used
            !   from atom 1.
            maxAlpha1Used = 0

            ! Now we start loops over the alphas of each atomic type.  For each
            !   alpha pair the overlap is tested to determine if it is
            !   negligable or not.  The alphas for atom 1 are tested in turn
            !   with the first alpha of atom 2.  After all the atom 1 alphas
            !   have been tested or the test fails we test all the alphas
            !   of atom 2 with the first alpha of atom 1 until all the alphas
            !   of atom 2 have been used or the test fails.  Then we increment
            !   the loop counter by 1.  The second iteration of the loop
            !   obviously works just like the first except that the only
            !   difference is that instead of starting with the first alphas
            !   of atom 1 and atom 2, we always start with the second alphas
            !   of both atoms.

            ! The loop must be up to the smaller number of alphas.
            do l = 1, min(currentNumAlphas(1),currentNumAlphas(2))

               ! Set the mode to zero to say that we are incrementing through
               !   neither the atom 1 alpha array nor the atom 2 alpha array.
               currentMode = 0

               ! Initialize the matrix index values for the two alphas.
               alphaIndex(:) = l

               ! Check if this alpha pair has any non-negligable contribution.
               if (alphaDist(l,l,currentElements(1),currentElements(2)) < &
                     & shiftedAtomSiteSep) exit

               ! Start looping over atomic alphas looking for a negligable
               !   contribution for each alpha pair.
               do while (.true.)

                  ! Check if we are going through atom 1 alphas.
                  if (currentMode == 1) then

                     ! Go to the next atom 1 alpha
                     alphaIndex(1) = alphaIndex(1) + 1

                     ! Check if there are no alphas left to do for atom 1
                     if (alphaIndex(1) > currentNumAlphas(1)) then

                        ! Switch mode to go through atom 2 alphas on the
                        !   current diagonal alpha of atom 1.
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     endif

                  ! Check if we are going through atom 2 alphas.
                  elseif (currentMode == 2) then

                     ! Go to the next atom 2 alpha
                     alphaIndex(2) = alphaIndex(2) + 1

                     ! Check if there are no alphas left to do for atom 2
                     if (alphaIndex(2) > currentNumAlphas(2)) exit
                  endif

                  ! Check if this atom alpha pair has any non negligable
                  !   overlap.
                  if (alphaDist(alphaIndex(1),alphaIndex(2),&
                        & currentElements(1),currentElements(2)) < &
                        & shiftedAtomSiteSep) then

                     ! Switch mode to go through atom 2 alphas on the current
                     !   diagonal alpha of atom 1.
                     if (currentMode == 1) then
                        currentMode = 2
                        alphaIndex(1) = l
                        cycle
                     else
                        exit
                     endif
                  endif

                  ! At this point a sufficient overlap has been found for
                  !   the current alpha pair so we start looking through
                  !   nuclear potentials.

                  ! First we find the center of the overlap between the two
                  !   alphas.
                  overlapCenter(:) = &
                        & alphaCenter(alphaIndex(1),alphaIndex(2),&
                        & currentElements(1),currentElements(2)) * &
                        & (currentPosition(:,1) - shiftedAtomPos(:)) + &
                        & shiftedAtomPos(:)

                  ! Initialize the result matrix to zero before starting the
                  !   nuclear+electronic potential loop.
                  potAtomOverlap(:currentlmAlphaIndex(alphaIndex(1),1), &
                        & :currentlmAlphaIndex(alphaIndex(2),2),:spin) = &
                        & 0.0_double

                  ! Calculate the opcode to do the correct set of integrals
                  !   for the current alpha pair. It says which shells
                  !   (s, p, d, f) each of the two alphas is used by, so it
                  !   is the same for every potential site.
                  l1l2Switch = ishft(1,(powerOfTwo(&
                        & currentlmAlphaIndex(alphaIndex(1),1)))) + &
                        & ishft(16,(powerOfTwo(&
                        & currentlmAlphaIndex(alphaIndex(2),2))))

                  ! Two numbers that are the same for every potential
                  !   site: the part of the reach that depends only on
                  !   this alpha pair, and how far the centre of this
                  !   pair's overlap lies from the centre the lists were
                  !   made about.
                  pairFactor = 1 - shiftedAtomSiteSep / &
                        & alphaDist(alphaIndex(1),alphaIndex(2),&
                        & currentElements(1),currentElements(2))
                  centreOffset = sqrt(sum((overlapCenter(:) - &
                        & listCentre(:))**2))

                  ! Go through the potential types that have a site in
                  !   reach of the two atoms. A type with none has no list
                  !   and is not visited at all.
                  do typeInReach = 1, numTypesInReach

                     ! Get what all the sites of this type share (the type
                     !   number, the element, the nuclear charge and its
                     !   exponent) from the first site of the type. The
                     !   position returned is not used: the positions come
                     !   from the list.
                     call initializePotSite (reachFirstSite(typeInReach),&
                           & currentPotType, potElement, zFactor, nucAlpha,&
                           & potPosition)

                     ! Initialize the parameters for this potential site
                     !   related to the type of this site.
                     currentNumPotAlphas = potTypes(currentPotType)%numAlphas

                     ! Initiate a loop over all the potential alphas present
                     !   for this site including the nuclear contribution.
                     do n = 1, currentNumPotAlphas + 1

                        ! Assign the potential alpha based on the value of n.
                        if (n <= currentNumPotAlphas) then

                           ! Apply the case for the atomic potential.

                           ! Store the current potential coefficient. The
                           !   coefficients of this type begin just after
                           !   typeCoeffBase of them, one for each Gaussian
                           !   of the type's potential.
                           currentPotCoeff(:spin) = potCoeffs(&
                                 & typeCoeffBase(currentPotType)+n,:spin)

                           ! Store the current potential alpha. 
                           currentPotAlpha = &
                                 & potTypes(currentPotType)%alphas(n)
                        else

                           ! Apply the case for the nuclear potential.

                           ! If the zFactor is sufficiently small we
                           !   consider the effect of the overlap to be
                           !   negligable and we cycle to the next one.
                           if (zFactor < smallThresh) cycle

                           ! Get the exponential alpha factor for the
                           !   nuclear potential.
                           currentPotAlpha = nucAlpha

                        endif

                        ! Determine the maximum distance beyond which the
                        !   overlap of the three gaussians is considered
                        !   negligable.
                        threeAlphaDist = logBasisFnThresh * pairFactor * &
                                 & (currentAlphas(alphaIndex(1),1) + &
                                 &  currentAlphas(alphaIndex(2),2) + &
                                 &  currentPotAlpha) / &
                                 & (currentAlphas(alphaIndex(1),1) + &
                                 &  currentAlphas(alphaIndex(2),2)) / &
                                 &  currentPotAlpha
!                        threeAlphaDist = (1 - shiftedAtomSiteSep / &
!                              & alphaDist(alphaIndex(1),alphaIndex(2),&
!                              & currentElements(1),currentElements(2))) * &
!                              & alphaNucDist(alphaIndex(1),alphaIndex(2), &
!                              & potElement,currentElements(1),&
!                              & currentElements(2))

                        ! Nothing is in reach when the reach is negative.
                        if (threeAlphaDist < 0.0_double) cycle

                        ! Where to stop reading this type's list. The list
                        !   is in order of distance from ITS centre, and the
                        !   reach is measured from the centre of this alpha
                        !   pair's overlap, centreOffset away. By the
                        !   triangle inequality a site farther than (reach
                        !   + centreOffset) from the centre of the list is
                        !   out of reach, and so are all the entries after
                        !   it. A tight Gaussian of the potential, and the
                        !   nucleus above all, therefore reads only the
                        !   first few entries. (electronicPE explains this
                        !   at more length.)
                        walkLimitSqrd = (sqrt(threeAlphaDist) + &
                              & centreOffset)**2

                        ! Read the list of this type: every entry is one
                        !   periodic image of one site of the type, already
                        !   placed in space.
                        do entry = reachFirstEntry(typeInReach), &
                              & reachLastEntry(typeInReach)

                           ! Stop at the first entry beyond the reach.
                           if (listedSepSqrd(entry) > walkLimitSqrd) exit

                           ! Check if this image of a site is negligable
                           !   for the current alphas.
                           if (sum((overlapCenter(:) - &
                                 & listedSites(:,entry))**2) > &
                                 & threeAlphaDist) cycle

                           if (n <= currentNumPotAlphas) then

                              call electron3CIntg (&
                                 & currentAlphas(alphaIndex(1),1),&
                                 & currentAlphas(alphaIndex(2),2),&
                                 & currentPotAlpha, currentPosition(:,1),&
                                 & shiftedAtomPos(:), listedSites(:,entry),&
                                 & l1l2Switch, oneAlphaSet)

                              ! Accumulate results returned for alpha set.
                              do q = 1, spin
                              potAtomOverlap(:currentlmAlphaIndex &
                                 & (alphaIndex(1),1),:currentlmAlphaIndex&
                                 & (alphaIndex(2),2),q) = &
                                 & potAtomOverlap(:currentlmAlphaIndex &
                                 & (alphaIndex(1),1),:currentlmAlphaIndex&
                                 & (alphaIndex(2),2),q) + &
                                 & oneAlphaSet(:currentlmAlphaIndex &
                                 & (alphaIndex(1),1),:currentlmAlphaIndex&
                                 & (alphaIndex(2),2)) * &
                                 & currentPotCoeff(q)
                              enddo
                           else
                                
                              call nuclear3CIntg (&
                                 & currentAlphas(alphaIndex(1),1),&
                                 & currentAlphas(alphaIndex(2),2),&
                                 & currentPotAlpha,currentPosition(:,1),&
                                 & shiftedAtomPos(:),listedSites(:,entry),&
                                 & l1l2Switch,oneAlphaSet)

                              ! Accumulate results returned for alpha set.
                              do q = 1, spin
                                 potAtomOverlap(:currentlmAlphaIndex &
                                    & (alphaIndex(1),1),&
                                    & :currentlmAlphaIndex &
                                    & (alphaIndex(2),2),q) = &
                                    & potAtomOverlap(:currentlmAlphaIndex&
                                    & (alphaIndex(1),1),&
                                    & :currentlmAlphaIndex &
                                    & (alphaIndex(2),2),q) - &
                                    & oneAlphaSet(:currentlmAlphaIndex &
                                    & (alphaIndex(1),1),&
                                    & :currentlmAlphaIndex &
                                    & (alphaIndex(2),2)) * zFactor
                              enddo
                           endif
                        enddo ! (entry of this type's list)
                     enddo ! (n numCurrentPotAlphas+1)
                  enddo ! (typeInReach)


                  ! Calculate the opcode to do the correct set of integrals
                  ! for the current alpha pair
                  l1l2Switch = ishft(1,&
                    &(powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
                    &+ ishft(16,&
                    &(powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

                  ! Determine the kinetic energy contribution.
                  call kinetic2CIntg (&
                        & currentAlphas(alphaIndex(1),1),&
                        & currentAlphas(alphaIndex(2),2),&
                        & currentPosition(:,1), shiftedAtomPos(:),&
                        & l1l2Switch, oneAlphaSet)

                  ! Accumulate the contribution from this alpha pair
                  do m = 1, spin
                     potAtomOverlap(:currentlmAlphaIndex &
                           & (alphaIndex(1),1),:currentlmAlphaIndex &
                           & (alphaIndex(2),2),m) = &
                           & potAtomOverlap(:currentlmAlphaIndex &
                           & (alphaIndex(1),1),:currentlmAlphaIndex &
                           & (alphaIndex(2),2),m) + &
                           & oneAlphaSet(:currentlmAlphaIndex &
                           & (alphaIndex(1),1),:currentlmAlphaIndex &
                           & (alphaIndex(2),2))
                  enddo

                  ! Compute the mass velocity integral if needed for the
                  !   scalar relativistic calculation.
                  if (rel == 1) then

                     ! Compute the integral.
                     call massVel2CIntg (currentAlphas(alphaIndex(1),1),&
                           & currentAlphas(alphaIndex(2),2),&
                           & currentPosition(:,1), shiftedAtomPos(:),&
                           & l1l2Switch, oneAlphaSet)
                        
                     ! Accumulate the contribution from this alpha pair.
                     !   Note: a minus sign is used in the accumulation
                     !   for the mass velocity integral because it has an
                     !   overall negative contribution to the Hamiltonian.
                     do m = 1, spin
                        potAtomOverlap(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),:currentlmAlphaIndex &
                              & (alphaIndex(2),2),m) = &
                              & potAtomOverlap(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),:currentlmAlphaIndex &
                              & (alphaIndex(2),2),m) - &
                              & oneAlphaSet(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),:currentlmAlphaIndex &
                              & (alphaIndex(2),2))
                     enddo
                  endif

                  ! Collect the results of the overlap of the current alpha
                  !   times the wave functions for atom 2.

                  ! Hamiltonian overlaps (if any were found).
                  do q = 1, spin
                     do m = 1, currentNumTotalStates(2)

                        ! Skip the states of atom 2 that lie above the lm
                        !   coverage of the current atom 2 alpha: their basis
                        !   coefficient is zero for this alpha and every
                        !   accumulation into potAtomOverlap above stayed
                        !   within that coverage.  See the same test in
                        !   gaussOverlapOL for the reasoning.
                        if (currentlmIndex(m,2) > &
                              & currentlmAlphaIndex(alphaIndex(2),2)) cycle

                        pairXBasisFn2Ham(:currentlmAlphaIndex( &
                              & alphaIndex(1),1),alphaIndex(1),m,q) = &
                              & pairXBasisFn2Ham(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m,q) + &
                              & potAtomOverlap(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2),q) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                     enddo
                  enddo

                  ! Update the maximum alpha used from atom 1.
                  maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)

                  ! Switch mode from the initial state of no searching to the
                  !   state of searching along alphas from atom 1.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l

            ! As long as at least *some* alpha from atom 1 was used then the
            !   pairXBasisFn2 will be non-zero and we should process it.
            if (maxAlpha1Used > 0) then

               ! At this point all the alpha loops are complete and we can form
               !   a product with the atom 1 basis functions to give the
               !   (spin) hamiltonian integral matrix elements.
               do q = 1, spin
                  call multWithBasisFn1 (currentBasisFns,&
                        & pairXBasisFn2Ham(:,:,:,q),&
                        & pairXBasisFn12Ham(:,:,q),currentlmIndex,&
                        & currentNumTotalStates,maxAlpha1Used)
               enddo

               ! Collect this atom 1, atom 2 basis function overlap matrix
               !   for all bloch vectors (kpoints) with phase factors
               !   appropriate to the current atom 2 lattice vector. NOTE
               !   that the k index is over the number of cells in the
               !   superlattice.
               do q = 1, spin
                  ! Pass this spin's OWN slab (:,:,:,q) / (:,:,q).  The
                  !   phase-factor routines take a single-spin pair
                  !   array, so handing them the whole spin-resolved
                  !   array would alias slab one for every spin and
                  !   leave spin two zero (dev/campaigns/debug.md BUG-031).
#ifndef GAMMA
                  call applyPhaseFactors (currentPairHam(:,:,:,q),&
                        & pairXBasisFn12Ham(1:&
                        & currentNumTotalStates(1),1:&
                        & currentNumTotalStates(2),q),&
                        & currentNumTotalStates(1),&
                        & currentNumTotalStates(2),k,0)
#else
                  call applyPhaseFactorsGamma (currentPairHamGamma(:,:,q),&
                        & pairXBasisFn12Ham(1:&
                        & currentNumTotalStates(1),1:&
                        & currentNumTotalStates(2),q),&
                        & currentNumTotalStates(1),&
                        & currentNumTotalStates(2),0)
#endif
               enddo
            endif ! maxAlpha1Used > 0
         enddo !(k superlattice)

         ! Now, make a correction for the atom 2 lattice origin shift.
         do k = 1, spin
#ifndef GAMMA
            call kPointLatticeOriginShift (currentNumTotalStates,&
                  & currentPairHam(:,:,:,k),latticeVector)
            call saveCurrentPair(i,j,numKPoints,currentPairHam(:,:,:,k),&
                  & valeValeHam(:,:,:,k),coreValeHam(:,:,:,k),&
                  & coreCoreHam(:,:,:,k))
#else
            call saveCurrentPairGamma(i,j,currentPairHamGamma(:,:,k),&
                  & valeValeHamGamma(:,:,k),coreValeHamGamma(:,:,k),&
                  & coreCoreHamGamma(:,:,k))
#endif
         enddo
      enddo ! (Atom loop #2)

      ! Mark the completion of this atom.
      if (mod(i,10) .eq. 0) then
         write (20,ADVANCE="NO",FMT="(a1)") "|"
      else
         write (20,ADVANCE="NO",FMT="(a1)") "."
      endif
      if (mod(i,50) .eq. 0) then
         write (20,*) " ",i
      endif
      call flush (20)

   enddo    ! (Atom loop #1)

   ! Deallocate all arrays and matrices before exiting.
   deallocate (currentBasisFns)
   deallocate (currentAlphas)
   deallocate (currentlmAlphaIndex)
   deallocate (currentlmIndex)
   deallocate (pairXBasisFn2Ham)
   deallocate (pairXBasisFn12Ham)
   deallocate (listedSites)
   deallocate (listedSepSqrd)
   deallocate (typeMaxReach)
   deallocate (reachFirstSite)
   deallocate (reachFirstEntry)
   deallocate (reachLastEntry)
   deallocate (typeWidestAlpha)
   deallocate (typeCoeffBase)
#ifndef GAMMA
   deallocate (currentPairHam)
#else
   deallocate (currentPairHamGamma)
#endif

   ! Perform orthogonalization and save the results to disk.
   call orthoHamPSCF(spin,did,aid)

   ! Log the date and time we start.
   call timeStampEnd(20)


end subroutine gaussOverlapHamPSCF


subroutine orthoOL(numComponents,fullCVDims,packedVVDims,did,CVdid,aid)

   ! Use necessary modules.
   use HDF5
   use O_Kinds
   use O_AtomicSites, only: coreDim, valeDim
   use O_KPoints, only: numKPoints
   use O_Orthogonalization

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer, intent(in) :: numComponents
   integer(hsize_t), dimension(2), intent(in) :: fullCVDims
   integer(hsize_t), dimension(2), intent(in) :: packedVVDims
   integer(hid_t), dimension(numKPoints), intent(in) :: did
   integer(hid_t), dimension(numComponents,numKPoints), intent(in) :: CVdid
   integer(hid_t), intent(in) :: aid

   ! Define local variables.
   integer :: i,j,k
   integer :: hdferr
   integer :: currIndex
   real (kind=double), allocatable, dimension (:,:) :: packedValeVale
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Allocate space for the valeCore matrix in a pre-transposed format for
   !   more efficient cache utilization during the matrix multiplication.  Also
   !   allocate space to store the packed valeVale matrix.
#ifndef GAMMA
   allocate (valeCore (coreDim,valeDim))
   allocate (packedValeVale (2,valeDim*(valeDim+1)/2))
#else
   allocate (valeCoreGamma  (coreDim,valeDim))
   allocate (packedValeVale (1,valeDim*(valeDim+1)/2))
#endif

   do i = 1, numKPoints

      ! It is only necessary to perform orthogonalization when the core
      !   dimension is non-zero.
      if (coreDim /= 0) then

#ifndef GAMMA
         ! Form a product of (valeCore)(coreValeOL) for the overlap
         !   integral (valeVale).
         call valeCoreCoreValeOL (valeDim,coreDim,valeVale(:,:,i),&
               & coreValeOL(:,:,i))

         ! Form product of (coreValeOL)(coreCore) in temp matrix (valeCore).
         call coreValeCoreCore (valeDim,coreDim,valeCore,&
               & coreValeOL(:,:,i),coreCore(:,:,i))

         ! Finally compute the product of the above
         !   (valeCore)(coreCore) with coreValeOL.
         call makeValeVale (valeDim,coreDim,valeDim,valeCore,&
               & coreValeOL(:,:,i),valeVale(:,:,i),packedValeVale,1)
#else
         ! Form a product of (valeCore)(coreValeOL) for the overlap
         !   integral (valeVale).
         call valeCoreCoreValeOLGamma (valeDim,coreDim,&
               & valeValeGamma,coreValeOLGamma)

         ! Form product of (coreValeOL)(coreCore) in temp matrix (valeCore).
         call coreValeCoreCoreGamma (valeDim,coreDim,valeCoreGamma,&
               & coreValeOLGamma,coreCoreGamma)

         ! Finally compute the product of the above
         !   (valeCore)(coreCore) with coreValeOL.
         call makeValeValeGamma (valeDim,coreDim,valeDim,valeCoreGamma,&
               & coreValeOLGamma,valeValeGamma,packedValeVale,1)
#endif
      else

         ! Initialize the index counter for packing.
         currIndex = 0

         ! Pack the valeVale matrix.
#ifndef GAMMA
         do j = 1, valeDim
            do k = 1, j
               currIndex = currIndex + 1
               packedValeVale(1,currIndex) = real(valeVale(k,j,i),double)
               packedValeVale(2,currIndex) = aimag(valeVale(k,j,i))
            enddo
         enddo
#else
         do j = 1, valeDim
            do k = 1, j
               currIndex = currIndex + 1
               packedValeVale(1,currIndex) = valeValeGamma(k,j)
            enddo
         enddo
#endif
      endif

      ! Write the overlap valeVale data onto disk in HDF5 format.
      call h5dwrite_f(did(i),H5T_NATIVE_DOUBLE,&
            & packedValeVale(:,:),packedVVDims,hdferr)
      if (hdferr /= 0) stop 'Cannot write atom overlap.'

      ! Write the overlap coreVale data onto disk in HDF5 format.
      if (coreDim /= 0) then
#ifndef GAMMA
         call h5dwrite_f(CVdid(1,i),H5T_NATIVE_DOUBLE,&
               & real(coreValeOL(:,:,i),double),fullCVDims,hdferr)
         if (hdferr /= 0) stop 'Cannot write real atom overlapCV.'
         call h5dwrite_f(CVdid(2,i),H5T_NATIVE_DOUBLE,&
               & aimag(coreValeOL(:,:,i)),fullCVDims,hdferr)
         if (hdferr /= 0) stop 'Cannot write imaginary atom overlapCV.'
#else
         call h5dwrite_f(CVdid(1,i),H5T_NATIVE_DOUBLE,&
               & real(coreValeOLGamma(:,:),double),fullCVDims,hdferr)
         if (hdferr /= 0) stop 'Cannot write real atom overlapCV.'
#endif
      endif

   enddo ! numKPoints

   ! Record that the overlap calculation is complete and close the attribute.
   attribIntDims(1) = 1
   call h5awrite_f(aid,H5T_NATIVE_INTEGER,1,attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to record atom overlap success.'
   call h5aclose_f(aid,hdferr)
   if (hdferr /= 0) stop 'Failed to close the atom overlap attribute.'

   ! Deallocate remaining unnecessary matrices
#ifndef GAMMA
   deallocate (valeCore)
   deallocate (packedValeVale)
#else
   deallocate (valeCoreGamma)
   deallocate (packedValeVale)
#endif

end subroutine orthoOL


subroutine ortho (opCode,packedVVDims,did,aid,packedBuffer)

   ! Use necessary modules.
   use HDF5
   use O_Kinds
   use O_PotTypes, only: potTypes
   use O_KPoints, only: numKPoints
   use O_AtomicSites, only: coreDim, valeDim
   use O_Orthogonalization

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy arguments. When packedBuffer is PRESENT the
   !   compute half runs exactly as always, but each k-point's packed
   !   result is deposited into the buffer instead of written to the
   !   did handles, and the completion attribute is left untouched --
   !   the caller writes both later, under the file-lock discipline
   !   of the distributed term stage (DESIGN 9.5, PSEUDOCODE 25.5),
   !   through writePotTermHDF5. In that mode did and aid are never
   !   referenced; the term stage runs with the file closed, so no
   !   valid handles even exist.
   integer, intent(in) :: opCode
   integer(hsize_t), dimension(2), intent(in) :: packedVVDims
   integer(hid_t), dimension(numKPoints), intent(in) :: did
   integer(hid_t), intent(in) :: aid
   real (kind=double), optional, dimension (:,:,:), intent(out) :: &
         & packedBuffer

   ! Define local variables.
   integer :: i,j,k
   integer :: hdferr
   integer :: currIndex
   integer :: potTermIdx
   real (kind=double), allocatable, dimension (:,:) :: packedValeVale
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Identify the index number of the current potential term in the list of
   !   all potential terms (of all types). This only needs to be done for
   !   electron potential integrals.
   if (opCode == 4) then
      potTermIdx = potTypes(currPotTypeNumber)%cumulAlphaSum + currAlphaNumber
   endif

   ! Orthogonalizing against the overlap matrix is unnecessary when the core
   !   dimension is zero.  However, we must still allocate some matrices for
   !   use later.
   if (coreDim /= 0) then
#ifndef GAMMA
      do i = 1, numKPoints
         ! Form product of (valeCoreOL)(coreVale) and (valeCore)(coreValeOL).
         !   Subtract both from the target matrix elements (valeVale).
         call valeCoreCoreVale (valeDim,coreDim,valeVale(:,:,i),&
               & coreVale(:,:,i),coreValeOL(:,:,i))
      enddo
#else
      ! Form a product of (valeCoreOL)(coreVale) and (valeCore)
      !   (coreValeOL).  Subtract both from the target matrix elements
      !   (valeValeGamma).
      call valeCoreCoreValeGamma (valeDim,coreDim,valeValeGamma,&
            & coreValeGamma,coreValeOLGamma)
#endif
   endif

   ! Allocate space to finish orthogonalization and pack the valeVale matrix.
#ifndef GAMMA
   deallocate (coreVale)
   allocate (valeCore(coreDim,valeDim)) ! Pre-transposed format.
   allocate (packedValeVale(2,valeDim*(valeDim+1)/2))
#else
   deallocate (coreValeGamma)
   allocate (valeCoreGamma(coreDim,valeDim)) ! Pre-transposed format.
   allocate (packedValeVale(1,valeDim*(valeDim+1)/2))
#endif

   do i = 1, numKPoints

      ! Orthogonalization is only necessary if the core dimension is non-zero.
      if (coreDim /= 0) then
#ifndef GAMMA
         ! Form product of (coreValeOL)(coreCore) in temp matrix (valeCore).
         call coreValeCoreCore (valeDim,coreDim,valeCore(:,:),&
               & coreValeOL(:,:,i),coreCore(:,:,i))

         ! Finally compute the product of the above
         !   (valeCore)(coreCore) with coreValeOL.
         call makeValeVale (valeDim,coreDim,valeDim,valeCore(:,:),&
               & coreValeOL(:,:,i),valeVale(:,:,i),packedValeVale(:,:),1)
#else
         ! Form product of (coreValeOL)(coreCore) in temp matrix (valeCore).
         call coreValeCoreCoreGamma (valeDim,coreDim,valeCoreGamma,&
               & coreValeOLGamma,coreCoreGamma)

         ! Finally compute the product of the above
         !   (valeCore)(coreCore) with coreValeOL.
         call makeValeValeGamma (valeDim,coreDim,valeDim,valeCoreGamma,&
               & coreValeOLGamma,valeValeGamma(:,:),&
               & packedValeVale(:,:),1)
#endif
      else

         ! Initialize the index for packing the valeVale matrix.
         currIndex = 0
#ifndef GAMMA
         do j = 1, valeDim
            do k = 1, j
               currIndex = currIndex + 1
               packedValeVale(1,currIndex) = &
                     & real(valeVale(k,j,i),double)
               packedValeVale(2,currIndex) = aimag(valeVale(k,j,i))
            enddo
         enddo
#else
         do j = 1, valeDim
            do k = 1, j
               currIndex = currIndex + 1
               packedValeVale(1,currIndex) = valeValeGamma(k,j)
            enddo
         enddo
#endif
      endif

      ! Deposit or write the packed valeVale term. Under the
      !   distributed term stage the caller supplied a buffer and
      !   owns the (lock-held) write; otherwise the term goes onto
      !   disk right here through the open handle, as always.
      if (present(packedBuffer)) then
         packedBuffer(:,:,i) = packedValeVale(:,:)
      else
         call h5dwrite_f(did(i),H5T_NATIVE_DOUBLE,packedValeVale(:,:),&
               & packedVVDims,hdferr)
         select case (opCode)
         case (2)
            if (hdferr /= 0) stop &
                  & 'Failed to write kinetic energy vale vale'
         case (3)
            if (hdferr /= 0) stop &
                  & 'Failed to write nuclear potential vale vale'
         case (4)
            if (hdferr /= 0) stop &
                  & 'Failed to write electronic potential vale vale'
         case (5) ! Implies that we are doing a scalar rel. calculation.
            if (hdferr /= 0) stop &
                  & 'Failed to write mass velocity vale vale'
         end select
      endif
   enddo ! numKPoints i

   ! In buffered mode the completion attribute belongs to the caller's
   !   lock-held write: skip the record-and-close block below and only
   !   release the local work arrays.
   if (present(packedBuffer)) then
#ifndef GAMMA
      deallocate (valeCore)
      deallocate (packedValeVale)
#else
      deallocate (valeCoreGamma)
      deallocate (packedValeVale)
#endif
      return
   endif

   ! Record that the calculation is complete..
   attribIntDims(1) = 1
   call h5awrite_f(aid,H5T_NATIVE_INTEGER,1,attribIntDims,hdferr)
   select case (opCode)
   case (2)
      if (hdferr /= 0) stop 'Failed to record atom KE overlap success.'
   case (3)
      if (hdferr /= 0) stop 'Failed to record atom nuclear overlap success.'
   case (4)
      if (hdferr /= 0) stop 'Failed to record atom pot term overlap success.'
   case (5)
      if (hdferr /= 0) stop 'Failed to record atom MV overlap success.'
   end select

   ! Close the attribute.
   call h5aclose_f(aid,hdferr)
   select case (opCode)
   case (2)
      if (hdferr /= 0) stop 'Failed to close atom KE overlap attribute.'
   case (3)
      if (hdferr /= 0) stop 'Failed to close atom nuclear overlap attribute.'
   case (4)
      if (hdferr /= 0) stop 'Failed to close atom pot term overlap attribute.'
   case (5)
      if (hdferr /= 0) stop 'Failed to close atom MV overlap attribute.'
   end select

   ! Deallocate matrices that are no longer necessary.
#ifndef GAMMA
   deallocate (valeCore)
   deallocate (packedValeVale)
#else
   deallocate (valeCoreGamma)
   deallocate (packedValeVale)
#endif

end subroutine ortho


subroutine orthoHamPSCF(spin,did,aid)

   ! Use necessary modules.
   use HDF5
   use O_Kinds
   use O_KPoints, only: numKPoints
   use O_AtomicSites, only: coreDim, valeDim
   use O_PSCFIntegralsHDF5, only: packedVVDimsPSCF
   use O_Orthogonalization

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer, intent(in) :: spin
   integer(hid_t), dimension(numKPoints,spin), intent(in) :: did
   integer(hid_t), intent(in) :: aid

   ! Define local variables.
   integer :: h,i,j,k
   integer :: hdferr
   integer :: currIndex
   real (kind=double), allocatable, dimension (:,:,:) :: packedValeVale
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Orthogonalizing against the overlap matrix is unnecessary when the core
   !   dimension is zero.  However, we must still allocate some matrices for
   !   use later.
   if (coreDim /= 0) then
      do h = 1, spin
#ifndef GAMMA
         do i = 1, numKPoints
            ! Form product of (valeCoreOL)(coreVale) and
            !   (valeCore)(coreValeOL). Subtract both from the target matrix
            !   elements (valeVale).
            call valeCoreCoreVale (valeDim,coreDim,valeValeHam(:,:,i,h),&
                  & coreValeHam(:,:,i,h),coreValeOL(:,:,i))
         enddo
#else
         ! Form a product of (valeCoreOL)(coreVale) and (valeCore)
         !   (coreValeOL).  Subtract both from the target matrix elements
         !   (valeValeGamma).
         call valeCoreCoreValeGamma (valeDim,coreDim,valeValeHamGamma(:,:,h),&
               & coreValeHamGamma(:,:,h),coreValeOLGamma)
#endif
      enddo
   endif

   ! Allocate space to finish orthogonalization and pack the valeVale matrix.
#ifndef GAMMA
   deallocate (coreValeHam)
   allocate (valeCore(coreDim,valeDim)) ! Pre-transposed format.
   allocate (packedValeVale(2,valeDim*(valeDim+1)/2,spin))
#else
   deallocate (coreValeHamGamma)
   allocate (valeCoreGamma(coreDim,valeDim)) ! Pre-transposed format.
   allocate (packedValeVale(1,valeDim*(valeDim+1)/2,spin))
#endif

   do h = 1, spin
      do i = 1, numKPoints

         ! Orthogonalization is only necessary if the core dimension is
         !   non-zero.
         if (coreDim /= 0) then
#ifndef GAMMA
            ! Form product of (coreValeOL)(coreCore) in temp matrix (valeCore).
            call coreValeCoreCore (valeDim,coreDim,valeCore,&
                  & coreValeOL(:,:,i),coreCoreHam(:,:,i,h))

            ! Finally compute the product of the above
            !   (valeCore)(coreCore) with coreValeOL.
            call makeValeVale (valeDim,coreDim,valeDim,valeCore,&
                  & coreValeOL(:,:,i),valeValeHam(:,:,i,h),&
                  & packedValeVale(:,:,h),1)
#else
            ! Form product of (coreValeOL)(coreCore) in temp matrix (valeCore).
            call coreValeCoreCoreGamma (valeDim,coreDim,valeCoreGamma,&
                  & coreValeOLGamma,coreCoreHamGamma(:,:,h))

            ! Finally compute the product of the above
            !   (valeCore)(coreCore) with coreValeOL.
            call makeValeValeGamma (valeDim,coreDim,valeDim,valeCoreGamma,&
                  & coreValeOLGamma,valeValeHamGamma(:,:,h),&
                  & packedValeVale(:,:,h),1)
#endif
         else

            ! Initialize the index for packing the valeVale matrix.
            currIndex = 0
            do j = 1, valeDim
               do k = 1, j
#ifndef GAMMA
                  currIndex = currIndex + 1
                  packedValeVale(1,currIndex,h) = &
                        & real(valeValeHam(k,j,i,h),double)
                  packedValeVale(2,currIndex,h) = &
                        & aimag(valeValeHam(k,j,i,h))
#else
                  currIndex = currIndex + 1
                  packedValeVale(1,currIndex,h) = valeValeHamGamma(k,j,h)
#endif
               enddo
            enddo
         endif

         ! Write the valeValeHam term onto disk in HDF5 format.
         call h5dwrite_f(did(i,h),H5T_NATIVE_DOUBLE,&
               & packedValeVale(:,:,h),packedVVDimsPSCF,hdferr)
         if (hdferr /= 0) stop 'Failed to write PSCF Hamiltonian vale vale'
      enddo ! numKPoints i
   enddo ! spin h

   ! Record that the calculation is complete and close the attribute.
   attribIntDims(1) = 1
   call h5awrite_f(aid,H5T_NATIVE_INTEGER,1,attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to record atom Ham overlap success.'
   call h5aclose_f(aid,hdferr)
   if (hdferr /= 0) stop 'Failed to close atom Ham overlap attribute.'

   ! Deallocate matrices that are no longer necessary.
#ifndef GAMMA
   deallocate (valeCore)
   deallocate (packedValeVale)
#else
   deallocate (valeCoreGamma)
   deallocate (packedValeVale)
#endif

end subroutine orthoHamPSCF


subroutine cleanUpIntegrals

   implicit none

#ifndef GAMMA
   deallocate (coreCore)
   deallocate (valeVale)
#else
   deallocate (coreCoreGamma)
   deallocate (valeValeGamma)
#endif

end subroutine cleanUpIntegrals


subroutine cleanUpHamIntegrals

   implicit none

#ifndef GAMMA
   deallocate (coreCoreHam)
   deallocate (valeValeHam)
#else
   deallocate (coreCoreHamGamma)
   deallocate (valeValeHamGamma)
#endif

end subroutine cleanUpHamIntegrals


subroutine secondCleanUpIntegrals

   implicit none

#ifndef GAMMA
   deallocate (coreValeOL) ! Needed in 3Terms
#else
   deallocate (coreValeOLGamma) ! Needed in 3Terms
#endif

end subroutine secondCleanUpIntegrals


end module O_Integrals
