!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_Integrals3Terms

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
   !   valence sections and their coreVale and valeCore interactions. The
   !   overlap valeVale and coreVale will be pulled from the previous
   !   integrals calculation for the purpose of orthogonalization.

#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:,:) :: coreCore
   complex (kind=double), allocatable, dimension (:,:,:)   :: valeCore
   complex (kind=double), allocatable, dimension (:,:,:,:) :: coreVale
   complex (kind=double), allocatable, dimension (:,:,:,:) :: valeVale

   ! The valence-core block of the k-point overlap (the "k-overlap" of
   !   DESIGN 15.3): valence rows, core columns, for each kpoint and each
   !   of the three reciprocal axes. Only the k-overlap has this array.
   !   The dipole and momentum operators are Hermitian, so their
   !   valence-core block is the conjugate transpose of coreVale and
   !   never needs to be stored. The k-overlap connects two DIFFERENT
   !   kpoints and is not Hermitian, so its valence-core block is an
   !   independent matrix (DESIGN 15.7). It is unrelated to the
   !   three-index work array valeCore declared above.
   complex (kind=double), allocatable, dimension (:,:,:,:) :: valeCoreKO
#else
   real    (kind=double), allocatable, dimension (:,:,:)   :: coreCoreGamma
   real    (kind=double), allocatable, dimension (:,:,:)   :: valeCoreGamma
   real    (kind=double), allocatable, dimension (:,:,:)   :: coreValeGamma
   real    (kind=double), allocatable, dimension (:,:,:)   :: valeValeGamma
#endif


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


! This allocation routine comes as a variant-specific pair, one member
!   per build, following the same convention as readMatrix and
!   readMatrixGamma. The multi-k arrays carry a k-point axis that the
!   gamma-point arrays do not have, so the two forms take honestly
!   different argument lists: the gamma form has no use for numKPoints
!   and therefore does not accept it. Callers select the correct name
!   under the same preprocessor guard that selects everything else
!   variant-specific.
#ifndef GAMMA
subroutine allocateIntegrals3Terms(coreDim,valeDim,numKPoints)

   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: coreDim
   integer, intent(in) :: valeDim
   integer, intent(in) :: numKPoints

   allocate (coreCore (coreDim,coreDim,numKPoints,3))
   allocate (valeVale (valeDim,valeDim,numKPoints,3))

end subroutine allocateIntegrals3Terms
#else
subroutine allocateIntegrals3TermsGamma(coreDim,valeDim)

   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: coreDim
   integer, intent(in) :: valeDim

   allocate (coreCoreGamma (coreDim,coreDim,3))
   allocate (valeValeGamma (valeDim,valeDim,3))

end subroutine allocateIntegrals3TermsGamma
#endif



! Three term dipole moment integral.
subroutine gaussOverlapDM(valeValeDims,did,aid)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
   use O_Input, only: dipoleCenter
   use O_KPoints, only: numKPoints
   use O_GaussianRelations, only: alphaDist
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector
   use O_GaussianIntegrals, only: dipole3CIntg
   use O_Basis, only: initializeAtomSite
   use O_IntgSaving

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.
   integer(hsize_t), dimension(2), intent(in) :: valeValeDims
   integer(hid_t), dimension(numKPoints,3), intent(in) :: did
   integer(hid_t), intent(in) :: aid

   ! Define local variables for logging and loop control
   integer :: i,j,k,l,m,n ! Loop index variables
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
   real (kind=double), dimension (16,16,3) :: oneAlphaSetDM ! One pair in xyz.
   real (kind=double), allocatable, dimension (:,:,:,:) :: pairXBasisFn2 ! The
         ! above overlap times the basis function from atom 2.  This is
         ! accumulated with each iteration of the alpha loop.

   logical :: contrib  ! At least one alpha pair contributes.  For the nuc and
         ! elec calculations this also requires that the pot term contribute.


   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:,:) :: currentPair
#else
   real (kind=double), allocatable, dimension (:,:,:) :: currentPairGamma
#endif
   real (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn12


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

   ! Record the beginning of this phase of the calculation.
   call timeStampStart (29)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.
   hdf5Status = 0
   attribIntDims(1) = 1
   call h5aread_f(aid,H5T_NATIVE_INTEGER,hdf5Status,attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to read atom DM overlap status.'
   if (hdf5Status == 1) then
      write(20,*) "Three-center DM overlap already exists. Skipping."
      call timeStampEnd(29)
      call h5aclose_f(aid,hdferr)
      if (hdferr /= 0) stop 'Failed to close atom DM overlap status.'
      return
   endif

   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2       (16,maxNumAtomAlphas,maxNumStates,3))
   allocate (pairXBasisFn12      (maxNumStates,maxNumStates,3))

#ifndef GAMMA
   allocate (coreVale            (coreDim,valeDim,numKPoints,3))
   allocate (currentPair         (maxNumStates,maxNumStates,numKPoints,3))
#else
   allocate (coreValeGamma       (coreDim,valeDim,3))
   allocate (currentPairGamma    (maxNumStates,maxNumStates,3))
#endif


   ! Initialize key matrices
#ifndef GAMMA
   coreVale      (:,:,:,:) = 0.0_double
   valeVale      (:,:,:,:) = 0.0_double
   coreCore      (:,:,:,:) = 0.0_double
#else
   coreValeGamma (:,:,:)   = 0.0_double
   valeValeGamma (:,:,:)   = 0.0_double
   coreCoreGamma (:,:,:)   = 0.0_double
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
         currentPair(:,:,:,:) = 0.0_double
#else
         currentPairGamma(:,:,:) = 0.0_double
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
            ! times the atom2 basis functions in the XYZ direction.
            pairXBasisFn2(:,:currentNumAlphas(1),&
                  &:currentNumTotalStates(2),:) = 0.0_double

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
                  !   overlap. If it does not, then cycle or exit as needed.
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

                  ! If we are in the initial state of "no searching" then
                  !   switch the mode from that state to the state of
                  !   searching along alphas from atom 1 while keeping the
                  !   atom 2 alpha fixed.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif

                  ! At this point a sufficient overlap between atomic
                  !   Gaussians has been shown to exist. FIX: This appears
                  !   to be a useless term. Similarly, the .eqv. test below
                  !   becomes useless.
                  contrib = .true.

                  ! Calculate the opcode to do the correct set of integrals
                  !   for the current alpha pair
                  l1l2Switch = ishft(1,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
                        &+ ishft(16,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

                  ! We can proceed with the next step of the calculation.
                  !   This is the actual integral from the Obara-Saika papers.
                  call dipole3CIntg (currentAlphas(alphaIndex(1),1), &
                        & currentAlphas(alphaIndex(2),2), &
                        & currentPosition(:,1), shiftedAtomPos(:), &
                        & dipoleCenter(:), l1l2Switch, oneAlphaSetDM)


                  ! Collect the results of the overlap of the current alpha
                  !   times the basis functions of atom 2.
                  if (contrib .eqv. .true.) then
                     do n = 1, 3
                        do m = 1, currentNumTotalStates(2)
                           pairXBasisFn2(:currentlmAlphaIndex(&
                              & alphaIndex(1),1),alphaIndex(1),m,n) = &
                              & pairXBasisFn2(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m,n) + &
                              & oneAlphaSetDM(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2),n) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                        enddo
                     enddo

                     ! Update the maximum alpha used from atom 1.
                     maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l


            ! At this point all the alpha loops are complete and we can form
            !   a product with the atom 1 basis function to give the overlap
            !   integral in a complete basis representation.
            do l = 1, 3
               call multWithBasisFn1 (currentBasisFns,pairXBasisFn2(:,:,:,l),&
                     & pairXBasisFn12(:,:,l),currentlmIndex,&
                     & currentNumTotalStates,maxAlpha1Used)
            enddo


            ! Collect this atom 1, atom 2 basis function overlap matrix for
            !   all bloch vectors (kpoints) with phase factors appropriate
            !   to the current atom 2 lattice vector.  NOTE that the k
            !   index is over the number of cells in the superlattice.
            do l = 1, 3
#ifndef GAMMA
!               call applyPhaseFactors (currentPair(:,:,:,l),&
!                     & pairXBasisFn12(1:currentNumTotalStates(1),&
!                     & 1:currentNumTotalStates(2),l),&
!                     & currentNumTotalStates(1),currentNumTotalStates(2),&
!                     & k,0)
               call applyPhaseFactors (currentPair(:,:,:,l),&
                     & pairXBasisFn12(:,:,l),currentNumTotalStates(1),&
                     & currentNumTotalStates(2),k,0)
#else
               call applyPhaseFactorsGamma (currentPairGamma(:,:,l),&
                     & pairXBasisFn12(1:currentNumTotalStates(1),&
                     & 1:currentNumTotalStates(2),l),&
                     & currentNumTotalStates(1),currentNumTotalStates(2),0)
#endif
            enddo
         enddo !(k superlattice)

         ! At this point all the lattice sums for the current atom pair are
         !   complete.

         ! So now we can arrange the data from this atom into a set of three
         !   large matrices.  A valence-valence matrix, a core-valence matrix,
         !   and a core-core matrix.

#ifndef GAMMA
         ! First we must make a correction for the atom 2 lattice origin shift.
         do k = 1, 3
            call kPointLatticeOriginShift (currentNumTotalStates,&
                  & currentPair(:,:,:,k),latticeVector)
            call saveCurrentPair(i,j,numKPoints,currentPair(:,:,:,k),&
                  & valeVale(:,:,:,k),coreVale(:,:,:,k),coreCore(:,:,:,k),0)
         enddo
#else
         do k = 1, 3
            call saveCurrentPairGamma(i,j,currentPairGamma(:,:,k),&
                  & valeValeGamma(:,:,k),coreValeGamma(:,:,k),&
                  & coreCoreGamma(:,:,k))
         enddo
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

   ! Perform orthogonalization and save the results to disk.
   call ortho3Terms(6,valeValeDims,did,aid)

   ! Make a finishing time stamp.
   call timeStampEnd (29)

end subroutine gaussOverlapDM


! Three term (xyz) momentum matrix integral.
subroutine gaussOverlapMM(valeValeDims,did,aid)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
   use O_KPoints, only: numKPoints
   use O_GaussianRelations, only: alphaDist
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector, logBasisFnThresh
   use O_GaussianIntegrals, only: momentum2CIntg
   use O_Basis, only: initializeAtomSite
   use O_IntgSaving

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.
   integer(hsize_t), dimension(2), intent(in) :: valeValeDims
   integer(hid_t), dimension(numKPoints,3), intent(in) :: did
   integer(hid_t), intent(in) :: aid

   ! Define local variables for logging and loop control
   integer :: i,j,k,l,m,n ! Loop index variables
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
   real (kind=double), dimension (16,16,3) :: oneAlphaSetMM ! One pair in xyz.
   real (kind=double), allocatable, dimension (:,:,:,:) :: pairXBasisFn2 ! The
         ! above overlap times the basis function from atom 2.  This is
         ! accumulated with each iteration of the alpha loop.

   logical :: contrib  ! At least one alpha pair contributes.  For the nuc and
         ! elec calculations this also requires that the pot term contribute.


   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:,:) :: currentPair
#else
   real (kind=double), allocatable, dimension (:,:,:) :: currentPairGamma
#endif
   real (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn12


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

   ! Record the beginning of this phase of the calculation.
   call timeStampStart (12)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.
   hdf5Status = 0
   attribIntDims(1) = 1
   call h5aread_f(aid,H5T_NATIVE_INTEGER,hdf5Status,attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to read atom MM overlap status.'
   if (hdf5Status == 1) then
      write(20,*) "Two-center MM overlap already exists. Skipping."
      call timeStampEnd(12)
      call h5aclose_f(aid,hdferr)
      if (hdferr /= 0) stop 'Failed to close atom MM overlap status.'
      return
   endif

   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2       (16,maxNumAtomAlphas,maxNumStates,3))
   allocate (pairXBasisFn12      (maxNumStates,maxNumStates,3))

#ifndef GAMMA
   allocate (coreVale            (coreDim,valeDim,numKPoints,3))
   allocate (currentPair         (maxNumStates,maxNumStates,numKPoints,3))
#else
   allocate (coreValeGamma       (coreDim,valeDim,3))
   allocate (currentPairGamma    (maxNumStates,maxNumStates,3))
#endif


   ! Initialize key matrices
#ifndef GAMMA
   coreVale      (:,:,:,:) = 0.0_double
   valeVale      (:,:,:,:) = 0.0_double
   coreCore      (:,:,:,:) = 0.0_double
#else
   coreValeGamma (:,:,:)   = 0.0_double
   valeValeGamma (:,:,:)   = 0.0_double
   coreCoreGamma (:,:,:)   = 0.0_double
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
!         currentNegligLimit = alphaDist(1,1,currentElements(1),&
!               & currentElements(2))
         currentNegligLimit = logBasisFnThresh * (currentAlphas(1,1) + &
               & currentAlphas(1,2)) / (currentAlphas(1,1) * &
               & currentAlphas(1,2))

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
         currentPair(:,:,:,:) = 0.0_double
#else
         currentPairGamma(:,:,:) = 0.0_double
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
            ! times the atom2 basis functions in the XYZ direction.
            pairXBasisFn2(:,:currentNumAlphas(1),&
                  & :currentNumTotalStates(2),:) = 0.0_double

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
                  !   overlap. If it does not, then cycle or exit as needed.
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

                  ! If we are in the initial state of "no searching" then
                  !   switch the mode from that state to the state of
                  !   searching along alphas from atom 1 while keeping the
                  !   atom 2 alpha fixed.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif

                  ! At this point a sufficient overlap between atomic
                  !   Gaussians has been shown to exist. FIX: This appears
                  !   to be a useless term. Similarly, the .eqv. test below
                  !   becomes useless.
                  contrib = .true.

                  ! Calculate the opcode to do the correct set of integrals
                  !   for the current alpha pair
                  l1l2Switch = ishft(1,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
                        &+ ishft(16,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

                  ! We can proceed with the next step of the calculation.
                  !   This is the actual integral from the Obara-Saika papers.

                  call momentum2CIntg (currentAlphas(alphaIndex(1),1), &
                        & currentAlphas(alphaIndex(2),2), &
                        & currentPosition(:,1), shiftedAtomPos(:), &
                        & l1l2Switch, oneAlphaSetMM)

                  ! Collect the results of the overlap of the current alpha
                  !   times the basis functions of atom 2.
                  if (contrib .eqv. .true.) then
                     do n = 1, 3
                        do m = 1, currentNumTotalStates(2)
                           pairXBasisFn2(:currentlmAlphaIndex(&
                              & alphaIndex(1),1),alphaIndex(1),m,n) = &
                              & pairXBasisFn2(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m,n) + &
                              & oneAlphaSetMM(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2),n) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                        enddo
                     enddo

                     ! Update the maximum alpha used from atom 1.
                     maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l


            ! At this point all the alpha loops are complete and we can form
            !   a product with the atom 1 basis function to give the overlap
            !   integral in a complete basis representation.
            do l = 1, 3
               call multWithBasisFn1 (currentBasisFns,pairXBasisFn2(:,:,:,l),&
                     & pairXBasisFn12(:,:,l),currentlmIndex,&
                     & currentNumTotalStates,maxAlpha1Used)
            enddo

            ! Collect this atom 1, atom 2 basis function overlap matrix for
            !   all bloch vectors (kpoints) with phase factors appropriate
            !   to the current atom 2 lattice vector.  NOTE that the k
            !   index is over the number of cells in the superlattice.
            do l = 1, 3
#ifndef GAMMA
               call applyPhaseFactors (currentPair(:,:,:,l),&
                     & pairXBasisFn12(1:currentNumTotalStates(1),&
                     & 1:currentNumTotalStates(2),l),&
                     & currentNumTotalStates(1),currentNumTotalStates(2),&
                     & k,1)
#else
               call applyPhaseFactorsGamma (currentPairGamma(:,:,l),&
                     & pairXBasisFn12(1:currentNumTotalStates(1),&
                     & 1:currentNumTotalStates(2),l),&
                     & currentNumTotalStates(1),currentNumTotalStates(2),1)
#endif
            enddo
         enddo !(k superlattice)

         ! At this point all the lattice sums for the current atom pair are
         !   complete.

         ! So now we can arrange the data from this atom into a set of three
         !   large matrices.  A valence-valence matrix, a core-valence matrix,
         !   and a core-core matrix.

         do k = 1, 3
#ifndef GAMMA
            ! Make a correction for the atom 2 lattice origin shift.
            call kPointLatticeOriginShift (currentNumTotalStates,&
                  & currentPair(:,:,:,k),latticeVector)
            call saveCurrentPair(i,j,numKPoints,currentPair(:,:,:,k),&
                  & valeVale(:,:,:,k),coreVale(:,:,:,k),coreCore(:,:,:,k),0)
#else
            call saveCurrentPairGamma(i,j,currentPairGamma(:,:,k),&
                  & valeValeGamma(:,:,k),coreValeGamma(:,:,k),&
                  & coreCoreGamma(:,:,k))
#endif
         enddo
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

   ! Perform orthogonalization and save the results to disk.
   call ortho3Terms(7,valeValeDims,did,aid)

   ! Make a finishing time stamp.
   call timeStampEnd (12)

end subroutine gaussOverlapMM


! Two center K-Overlap integral: the matrices of exp(-i b.r) between
!   Bloch sums at neighbouring kpoints, for the electric polarization
!   (DESIGN 15.3 to 15.7). b is one mesh step along a reciprocal axis,
!   and there is one set of matrices for each of the three axes. The
!   real parts are written under the dataset identifiers did1 and the
!   imaginary parts under did2.
#ifndef GAMMA
subroutine gaussKOverlap(valeValeDims,did1,did2,aid)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
   use O_KPoints, only: numKPoints, numAxialKPoints
   use O_GaussianRelations, only: alphaDist
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector, logBasisFnThresh, recipVectors
   use O_GaussianIntegrals, only: KOverlap2CIntg
   use O_Basis, only: initializeAtomSite
   use O_IntgSaving

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define passed parameters.
   integer(hsize_t), dimension(2), intent(in) :: valeValeDims
   integer(hid_t), dimension(numKPoints,3), intent(in) :: did1,did2
   integer(hid_t), intent(in) :: aid

   ! Define local variables for logging and loop control
   integer :: axis
   integer :: i,j,k,l,m,n ! Loop index variables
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
   complex (kind=double), dimension (16,16,3) :: oneAlphaSetK ! One pair in xyz.
   complex (kind=double), allocatable, dimension (:,:,:,:) :: pairXBasisFn2 ! The
         ! above overlap times the basis function from atom 2.  This is
         ! accumulated with each iteration of the alpha loop.

   logical :: contrib  ! At least one alpha pair contributes.  For the nuc and
         ! elec calculations this also requires that the pot term contribute.


   ! Variables and data structures that change or are accumulated with each
   !   iteration of the lattice loop.
   complex (kind=double), allocatable, dimension (:,:,:,:) :: currentPair
   complex (kind=double), allocatable, dimension (:,:,:) :: pairXBasisFn12

   ! The block for the same two atoms in the opposite order (the "partner"
   !   pair), accumulated beside currentPair from the same integrals. Its
   !   rows are the states of the second atom of the pair being computed
   !   and its columns the states of the first. See the explanation above
   !   the atom loops.
   complex (kind=double), allocatable, dimension (:,:,:,:) :: partnerPair
   integer :: firstSecondAtom ! Where the second atom loop starts.
   logical :: makePartner     ! Whether this pair also fills its partner.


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

   ! Record the beginning of this phase of the calculation.
   call timeStampStart (32)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.
   hdf5Status = 0
   attribIntDims(1) = 1
   call h5aread_f(aid,H5T_NATIVE_INTEGER,hdf5Status,attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to read atom KOverlap status.'
   if (hdf5Status == 1) then
      write(20,*) "Two-center KOverlap already exists. Skipping."
      call timeStampEnd(32)
      call h5aclose_f(aid,hdferr)
      if (hdferr /= 0) stop 'Failed to close atom KOverlap status.'
      return
   endif

   ! Allocate space for locally defined allocatable arrays
   allocate (currentBasisFns     (maxNumAtomAlphas,maxNumStates,2))
   allocate (currentAlphas       (maxNumAtomAlphas,2))
   allocate (currentlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (currentlmIndex      (maxNumStates,2))
   allocate (pairXBasisFn2       (16,maxNumAtomAlphas,maxNumStates,3))
   allocate (pairXBasisFn12      (maxNumStates,maxNumStates,3))

   allocate (coreVale            (coreDim,valeDim,numKPoints,3))
   allocate (valeCoreKO          (valeDim,coreDim,numKPoints,3))
   allocate (currentPair         (maxNumStates,maxNumStates,numKPoints,3))
   allocate (partnerPair         (maxNumStates,maxNumStates,numKPoints,3))


   ! Initialize key matrices
   coreVale      (:,:,:,:) = 0.0_double
   valeCoreKO    (:,:,:,:) = 0.0_double
   valeVale      (:,:,:,:) = 0.0_double
   coreCore      (:,:,:,:) = 0.0_double

   ! Begin atom-atom overlap loops.
   !
   ! HOW THE TWO ORDERS OF AN ATOM PAIR ARE OBTAINED (DESIGN 15.6,
   !   PSEUDOCODE 41.4 and 41.5). The other two-centre integral routines
   !   visit each pair of atoms once, with the second atom index starting
   !   at the first, and obtain the block for the pair in the opposite
   !   order by conjugate transposition. That is correct for a Hermitian
   !   operator and it is NOT correct here. The operator is exp(-i b.r),
   !   and the two Bloch sums on either side of it belong to two
   !   different kpoints: the bra to the predecessor of the kpoint the
   !   matrix is filed under, and the ket to that kpoint itself.
   !   Exchanging the two atoms exchanges which of them carries the
   !   lattice sum and its phase factor, and the result is not the
   !   conjugate transpose of the original block. The simplest
   !   demonstration is a single atom at position tau with one s orbital:
   !   its own diagonal element is exp(-i b.tau) times a real number, and
   !   a Hermitian matrix cannot have a complex diagonal. That phase is
   !   where the position of the electronic charge enters the
   !   polarization, so it must survive.
   !
   !   Every ORDERED pair (i,j) therefore has its own block, stored
   !   without conjugation or transposition. There are two ways to obtain
   !   the blocks, and they agree to rounding.
   !
   !   The half-cost form, which is the one normally compiled, visits
   !   each pair of atoms once (the second atom index starts at the
   !   first). Besides the pair's own block it accumulates the block of
   !   the PARTNER pair, the same two atoms in the opposite order, from
   !   the same integrals: transposed without conjugation, and weighted
   !   by the complex conjugate of the phase factor of the PREDECESSOR
   !   kpoint. kOverlapPartnerPhaseFactors (intgSaving.F90) explains why
   !   that is exact. A pair of an atom with itself has no partner; its
   !   one block is complete as computed.
   !
   !   The reference form computes every ordered pair from its own
   !   integrals, with both atom loops running over all atoms. It costs
   !   twice the integrals and is correct by inspection, which is its
   !   whole purpose: it is what the half-cost form is checked against.
   !   It is compiled when the preprocessor symbol KOVERLAP_ALL_PAIRS is
   !   defined (for example by adding -DKOVERLAP_ALL_PAIRS to the Fortran
   !   flags of a test build).
   do i = 1, numAtomSites

      ! Obtain local copies of key data from larger global data structures for
      !   the first looped atom.
      call initializeAtomSite(i,1,currentAtomType,currentElements,&
            & currentNumTotalStates,currentNumCoreStates,currentNumValeStates,&
            & currentNumAlphas,currentlmIndex,currentlmAlphaIndex,&
            & currentPosition,currentAlphas,currentBasisFns)

      ! Begin the loop over the second atom of the pair. In the half-cost
      !   form it starts at the first atom, and each pair of different
      !   atoms also fills its partner. In the reference form it covers
      !   ALL atoms and no partner is made (see the explanation above the
      !   first atom loop).
#ifdef KOVERLAP_ALL_PAIRS
      firstSecondAtom = 1
#else
      firstSecondAtom = i
#endif
      do j = firstSecondAtom, numAtomSites

#ifdef KOVERLAP_ALL_PAIRS
         makePartner = .false.
#else
         makePartner = (i /= j)
#endif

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
!         currentNegligLimit = alphaDist(1,1,currentElements(1),&
!               & currentElements(2))
         currentNegligLimit = logBasisFnThresh * (currentAlphas(1,1) + &
               & currentAlphas(1,2)) / (currentAlphas(1,1) * &
               & currentAlphas(1,2))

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
         currentPair(:,:,:,:) = 0.0_double
         if (makePartner) then
            partnerPair(:,:,:,:) = 0.0_double
         endif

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
            ! times the atom2 basis functions in the XYZ direction.
            pairXBasisFn2(:,:currentNumAlphas(1),&
                  & :currentNumTotalStates(2),:) = 0.0_double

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
                  !   overlap. If it does not, then cycle or exit as needed.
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

                  ! If we are in the initial state of "no searching" then
                  !   switch the mode from that state to the state of
                  !   searching along alphas from atom 1 while keeping the
                  !   atom 2 alpha fixed.
                  if (currentMode == 0) then
                     currentMode = 1
                  endif

                  ! At this point a sufficient overlap between atomic
                  !   Gaussians has been shown to exist. FIX: This appears
                  !   to be a useless term. Similarly, the .eqv. test below
                  !   becomes useless.
                  contrib = .true.

                  ! Calculate the opcode to do the correct set of integrals
                  !   for the current alpha pair
                  l1l2Switch = ishft(1,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(1),1))))&
                        &+ ishft(16,&
                        &(powerOfTwo(currentlmAlphaIndex(alphaIndex(2),2))))

                  ! Loop over the three reciprocal axes. For each, the
                  !   operator is exp(-i b.r) with b one mesh step along
                  !   that axis: the reciprocal lattice vector divided by
                  !   the number of kpoints along it.
                  !
                  ! PHYSICS NOTE: the same step serves EVERY link of a
                  !   string of kpoints, including the closing link from
                  !   the last kpoint back to the first. That link spans
                  !   one mesh step plus a whole reciprocal lattice
                  !   vector G, and it is tempting to give it its own
                  !   integrals with b + G in the operator. That would
                  !   be wrong here. Imago's Bloch sums are built as
                  !   sums over lattice cells of exp(+i k.D) times an
                  !   orbital, with no extra factor of exp(i k.r), so
                  !   adding G to the kpoint leaves them unchanged. The
                  !   states at "first kpoint plus G" are the states at
                  !   the first kpoint, and the operator between the
                  !   last kpoint and them is the ordinary exp(-i b.r)
                  !   (DESIGN 15.5). The exact test is a rigid
                  !   translation of the crystal on a mesh with one
                  !   kpoint along the axis, where every link is a
                  !   closing link (DESIGN 15.15 check 6).
                  do axis = 1,3
                     call KOverlap2CIntg (currentAlphas(alphaIndex(1),1), &
                           & currentAlphas(alphaIndex(2),2), &
                           & currentPosition(:,1), shiftedAtomPos(:), &
                           & (recipVectors(:,axis) / numAxialKPoints(axis)), &
                           & l1l2Switch, oneAlphaSetK(:,:,axis))
                  enddo

                  ! Collect the results of the overlap of the current alpha
                  !   times the basis functions of atom 2.
                  if (contrib .eqv. .true.) then
                     do n = 1, 3
                        do m = 1, currentNumTotalStates(2)
                           pairXBasisFn2(:currentlmAlphaIndex(&
                              & alphaIndex(1),1),alphaIndex(1),m,n) = &
                              & pairXBasisFn2(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),alphaIndex(1),m,n) + &
                              & oneAlphaSetK(:currentlmAlphaIndex &
                              & (alphaIndex(1),1),currentlmIndex(m,2),n) * &
                              & currentBasisFns(alphaIndex(2),m,2)
                        enddo
                     enddo

                     ! Update the maximum alpha used from atom 1.
                     maxAlpha1Used = max(alphaIndex(1),maxAlpha1Used)
                  endif
               enddo
            enddo  ! min number of alphas between the two atoms l


            ! At this point all the alpha loops are complete and we can form
            !   a product with the atom 1 basis function to give the overlap
            !   integral in a complete basis representation.
            do l = 1, 3
               call cmplxMultWithBasisFn1 (currentBasisFns,&
                     & pairXBasisFn2(:,:,:,l),pairXBasisFn12(:,:,l),&
                     & currentlmIndex,currentNumTotalStates,maxAlpha1Used)
            enddo

            ! Collect this atom 1, atom 2 basis function overlap matrix for
            !   all bloch vectors (kpoints) with phase factors appropriate
            !   to the current atom 2 lattice vector.  NOTE that the k
            !   index is over the number of cells in the superlattice.
            do l = 1, 3
               call cmplxApplyPhaseFactors (currentPair(:,:,:,l),&
                     & pairXBasisFn12(1:currentNumTotalStates(1),&
                     & 1:currentNumTotalStates(2),l),&
                     & currentNumTotalStates(1),currentNumTotalStates(2),&
                     & k,0)

               ! The same integrals, transposed and weighted by the
               !   conjugate phase factor of the predecessor kpoint along
               !   this axis, are this cell's contribution to the partner
               !   pair.
               if (makePartner) then
                  call kOverlapPartnerPhaseFactors (partnerPair(:,:,:,l),&
                        & pairXBasisFn12(1:currentNumTotalStates(1),&
                        & 1:currentNumTotalStates(2),l),&
                        & currentNumTotalStates(1),&
                        & currentNumTotalStates(2),k,l)
               endif
            enddo
         enddo !(k superlattice)

         ! At this point all the lattice sums for the current atom pair are
         !   complete.

         ! So now we can arrange the data from this ordered pair of atoms
         !   into a set of four large matrices: valence-valence,
         !   core-valence, valence-core and core-core. Each ordered pair
         !   fills only its own block of each (see saveKOverlapPair).

         do k = 1, 3
            ! Make a correction for the atom 2 lattice origin shift.
            call kPointLatticeOriginShift (currentNumTotalStates,&
                  & currentPair(:,:,:,k),latticeVector)
            call saveKOverlapPair(i,j,currentPair(:,:,:,k),&
                  & valeVale(:,:,:,k),coreVale(:,:,:,k),&
                  & valeCoreKO(:,:,:,k),coreCore(:,:,:,k))

            ! The partner pair is owed the matching correction and is
            !   stored with the two atoms named in the opposite order, so
            !   that its blocks go where the pair (j,i) belongs.
            if (makePartner) then
               call kOverlapPartnerOriginShift (currentNumTotalStates,&
                     & partnerPair(:,:,:,k),latticeVector,k)
               call saveKOverlapPair(j,i,partnerPair(:,:,:,k),&
                     & valeVale(:,:,:,k),coreVale(:,:,:,k),&
                     & valeCoreKO(:,:,:,k),coreCore(:,:,:,k))
            endif
         enddo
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


   deallocate (currentPair)
   deallocate (partnerPair)

   ! Remove the core states from the valence-valence block and save the
   !   results to disk. The k-overlap has its own routine for this
   !   because its bra and ket are at different kpoints; the routine
   !   also releases coreVale and valeCoreKO, which were allocated above.
   call orthoKOverlap(valeValeDims,did1,did2,aid)

   ! Make a finishing time stamp.
   call timeStampEnd (32)

end subroutine gaussKOverlap


! Finish the k-point overlap matrices (the "k-overlap" of DESIGN 15.3):
!   remove the core states from every one of them and write them to the
!   HDF5 file. This is PSEUDOCODE 41.6.
!
! On entry the module arrays valeVale, coreVale, valeCoreKO and coreCore
!   hold, for every kpoint k and every reciprocal axis, the four blocks
!   of the k-overlap between the Bloch sums as they come from the atomic
!   orbitals, before any orthogonalization to the core. The matrix filed
!   under (k, axis) has its bra at the PREDECESSOR of k on the string
!   through k along that axis, and its ket at k itself (DESIGN 15.4).
!
! The dipole and momentum integrals finish in ortho3Terms, which uses
!   the core-valence overlap coreValeOL of ONE kpoint for both sides of
!   a matrix element. That is right for them, because their bra and ket
!   are at the same kpoint. Here the two sides are at different kpoints,
!   so the bra needs coreValeOL of the predecessor and the ket needs
!   coreValeOL of k (DESIGN 15.7). Every kpoint's coreValeOL is in
!   memory throughout this stage, so both are simply looked up.
!
! What is written, for each kpoint and axis, is the full valeDim by
!   valeDim projected matrix as two datasets: its real part and its
!   imaginary part. It is NOT packed as an upper triangle the way the
!   Hermitian matrices are, because it is not Hermitian and its lower
!   triangle cannot be rebuilt from its upper one.
subroutine orthoKOverlap (valeValeDims,did1,did2,aid)

   ! Use necessary modules.
   use O_Kinds
   use O_KPoints, only: numKPoints, prevKPoint
   use O_AtomicSites, only: coreDim, valeDim
   use O_Orthogonalization, only: projectKOverlap
   use O_Integrals, only: coreValeOL

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy parameters. The two families of dataset
   !   identifiers receive the real parts (did1) and the imaginary parts
   !   (did2).
   integer(hsize_t), dimension(2), intent(in) :: valeValeDims
   integer(hid_t), dimension(numKPoints,3), intent(in) :: did1,did2
   integer(hid_t), intent(in) :: aid

   ! Define local variables.
   integer :: kPointIndex ! The filing kpoint: the ket of the matrix.
   integer :: predecessor ! The kpoint of the bra of the matrix.
   integer :: axis        ! Which of the three reciprocal axes.
   integer :: hdferr
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   do kPointIndex = 1, numKPoints
      do axis = 1, 3

         ! With no core states there is nothing to remove and the
         !   valence-valence block is already the finished matrix.
         if (coreDim /= 0) then

            ! The bra of this matrix is one step back along the string
            !   through this kpoint in the direction of this axis.
            predecessor = prevKPoint(kPointIndex,axis)

            call projectKOverlap (valeDim,coreDim,&
                  & valeVale(:,:,kPointIndex,axis),&
                  & coreVale(:,:,kPointIndex,axis),&
                  & valeCoreKO(:,:,kPointIndex,axis),&
                  & coreCore(:,:,kPointIndex,axis),&
                  & coreValeOL(:,:,kPointIndex),coreValeOL(:,:,predecessor))
         endif

         ! Write the finished matrix onto disk in HDF5 format.
         call h5dwrite_f(did1(kPointIndex,axis),H5T_NATIVE_DOUBLE,&
               & real(valeVale(:,:,kPointIndex,axis),double),valeValeDims,&
               & hdferr)
         if (hdferr /= 0) stop 'Failed to write real part of KOverlap.'
         call h5dwrite_f(did2(kPointIndex,axis),H5T_NATIVE_DOUBLE,&
               & aimag(valeVale(:,:,kPointIndex,axis)),valeValeDims,hdferr)
         if (hdferr /= 0) stop 'Failed to write imaginary part of KOverlap.'
      enddo
   enddo

   ! The core-valence and valence-core blocks have been consumed.
   deallocate (coreVale)
   deallocate (valeCoreKO)

   ! Record that the calculation is complete. A later run that finds this
   !   attribute set reuses the datasets instead of recomputing them.
   attribIntDims(1) = 1
   call h5awrite_f(aid,H5T_NATIVE_INTEGER,1,attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to record atom KOverlap success.'

   ! Close the attribute.
   call h5aclose_f(aid,hdferr)
   if (hdferr /= 0) stop 'Failed to close atom KOverlap attribute.'

end subroutine orthoKOverlap
#endif


! Finish the dipole moment (opCode 6) or momentum (opCode 7) integrals:
!   orthogonalize the valence-valence block against the core states and
!   write the result to disk as a packed upper triangle, one dataset per
!   kpoint and Cartesian direction. Both operators are Hermitian, which
!   is what allows the packed storage and the Hermitian BLAS routines
!   used below. (The k-point overlap is not Hermitian and finishes in
!   orthoKOverlap.)
subroutine ortho3Terms (opCode,valeValeDims,did,aid)

   ! Use necessary modules.
   use O_Kinds
   use O_KPoints, only: numKPoints
   use O_AtomicSites, only: coreDim, valeDim
   use O_Orthogonalization
#ifndef GAMMA
   use O_Integrals, only: coreValeOL
#else
   use O_Integrals, only: coreValeOLGamma
#endif

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy parameters.
   integer, intent(in) :: opCode
   integer(hsize_t), dimension(2), intent(in) :: valeValeDims
   integer(hid_t), dimension(numKPoints,3), intent(in) :: did
   integer(hid_t), intent(in) :: aid

   ! Define local variables.
   integer :: i,j,k,l
   integer :: hdferr
   integer :: currIndex
   real (kind=double), allocatable, dimension (:,:,:) :: packedValeVale
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Orthogonalizing against the overlap matrix is unnecessary when the core
   !   dimension is zero.  However, we must still allocate some matrices for
   !   use later.
   if (coreDim /= 0) then
#ifndef GAMMA
      do i = 1, numKPoints
         ! Form product of (valeCoreOL)(coreVale) and (valeCore)(coreValeOL).
         !   Subtract both from the target matrix elements (valeVale).
         do j = 1, 3
            call valeCoreCoreVale (valeDim,coreDim,valeVale(:,:,i,j),&
                  & coreVale(:,:,i,j),coreValeOL(:,:,i))
         enddo
      enddo
#else
      ! Form a product of (valeCoreOL)(coreVale) and (valeCore)
      !   (coreValeOL).  Subtract both from the target matrix elements
      !   (valeValeGamma).
      do j = 1, 3
         call valeCoreCoreValeGamma (valeDim,coreDim,&
               & valeValeGamma(:,:,j),coreValeGamma(:,:,j),&
               & coreValeOLGamma(:,:))
      enddo
#endif
   endif

   ! Allocate space to finish orthogonalization and pack the valeVale matrix.
#ifndef GAMMA
   deallocate (coreVale)
   allocate (valeCore(coreDim,valeDim,3)) ! Pre-transposed format.
   allocate (packedValeVale(2,valeDim*(valeDim+1)/2,3))
#else
   deallocate (coreValeGamma)
   allocate (valeCoreGamma(coreDim,valeDim,3)) ! Pre-transposed format.
   allocate (packedValeVale(1,valeDim*(valeDim+1)/2,3))
#endif

   do i = 1, numKPoints

      ! Orthogonalization is only necessary if the core dimension is non-zero.
      if (coreDim /= 0) then
         do j = 1, 3
#ifndef GAMMA
            ! Form product of (coreValeOL)(coreCore) in temp matrix (valeCore).
            call coreValeCoreCore (valeDim,coreDim,valeCore(:,:,j),&
                  & coreValeOL(:,:,i),coreCore(:,:,i,j))

            ! Finally compute the product of the above
            !   (valeCore)(coreCore) with coreValeOL.
            call makeValeVale (valeDim,coreDim,valeDim,valeCore(:,:,j),&
                  & coreValeOL(:,:,i),valeVale(:,:,i,j),&
                  & packedValeVale(:,:,j),1)
#else
            ! Form product of (coreValeOL)(coreCore) in temp matrix (valeCore).
            call coreValeCoreCoreGamma (valeDim,coreDim,valeCoreGamma(:,:,j),&
                  & coreValeOLGamma,coreCoreGamma(:,:,j))

            ! Finally compute the product of the above
            !   (valeCore)(coreCore) with coreValeOL.
            call makeValeValeGamma (valeDim,coreDim,valeDim,&
                  & valeCoreGamma(:,:,j), coreValeOLGamma,&
                  & valeValeGamma(:,:,j), packedValeVale(:,:,j),1)
#endif
         enddo
      else

         ! Initialize the index for packing the valeVale matrix.
#ifndef GAMMA
         do j = 1, 3
            currIndex = 0
            do k = 1, valeDim
               do l = 1, k
                  currIndex = currIndex + 1
                  packedValeVale(1,currIndex,j) = &
                        & real(valeVale(l,k,i,j),double)
                  packedValeVale(2,currIndex,j) = aimag(valeVale(l,k,i,j))
               enddo
            enddo
         enddo
#else
         do j = 1, 3
            currIndex = 0
            do k = 1, valeDim
               do l = 1, k
                  currIndex = currIndex + 1
                  packedValeVale(1,currIndex,j) = valeValeGamma(l,k,j)
               enddo
            enddo
         enddo
#endif
      endif

      ! Write the valeVale term onto disk in HDF5 format.
      do j = 1, 3
         call h5dwrite_f(did(i,j),H5T_NATIVE_DOUBLE,packedValeVale(:,:,j),&
               & valeValeDims,hdferr)
         select case (opCode)
         case (6)
            if (hdferr /= 0) stop 'failed to write dipole moment vale vale'
         case (7)
            if (hdferr /= 0) stop 'failed to write momentum matrix vale vale'
         end select
      enddo
   enddo ! KPoints i


   ! Record that the calculation is complete.
   attribIntDims(1) = 1
   call h5awrite_f(aid,H5T_NATIVE_INTEGER,1,attribIntDims,hdferr)
   select case (opCode)
   case (6)
      if (hdferr /= 0) stop 'Failed to record atom DM overlap success.'
   case (7)
      if (hdferr /= 0) stop 'Failed to record atom momentum matrix success.'
   end select

   ! Close the attribute.
   call h5aclose_f(aid,hdferr)
   select case (opCode)
   case (6)
      if (hdferr /= 0) stop 'Failed to close atom DM overlap attribute.'
   case (7)
      if (hdferr /= 0) stop 'Failed to close atom momentum matrix attribute.'
   end select


   ! Deallocate matrices that are no longer necessary.
#ifndef GAMMA
   deallocate (valeCore)
#else
   deallocate (valeCoreGamma)
#endif
   deallocate (packedValeVale)

end subroutine ortho3Terms


subroutine cleanUpIntegrals3Terms

   implicit none

#ifndef GAMMA
   deallocate (coreCore)
   deallocate (valeVale)
#else
   deallocate (coreCoreGamma)
   deallocate (valeValeGamma)
#endif

end subroutine cleanUpIntegrals3Terms


end module O_Integrals3Terms
