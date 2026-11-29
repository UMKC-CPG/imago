!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_IntgSaving

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


subroutine multWithBasisFn1Vec (currentBasisFns,pairXBasisFn2,pairXBasisFn12,&
      & currentlmIndex,currentNumTotalStates,maxAlpha1Used)

   ! Import the necessary modules
   use O_Kinds
   use O_Constants, only: num_lAngMomTerms

   ! Import the necessary data modules
   use O_AtomicTypes

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   real (kind=double), dimension (maxNumAtomAlphas,&
         & maxNumStates,2) :: currentBasisFns
   real (kind=double), dimension (maxNumAtomAlphas,num_lAngMomTerms,&
         & maxNumStates) :: pairXBasisFn2
   real (kind=double), dimension (maxNumStates,maxNumStates) :: pairXBasisFn12
   integer, dimension (maxNumStates,2)  :: currentlmIndex
   integer, dimension(2) :: currentNumTotalStates
   integer :: maxAlpha1Used

   ! Define local variables
   integer :: l,m

   do l = 1, currentNumTotalStates(2)
      do m = 1, currentNumTotalStates(1)
         pairXBasisFn12(m,l) = &
               & sum(currentBasisFns(:maxAlpha1Used,m,1) * &
               & pairXBasisFn2(:maxAlpha1Used,currentlmIndex(m,1),l))
      enddo
   enddo

end subroutine multWithBasisFn1Vec


subroutine multWithBasisFn1 (currentBasisFns,pairXBasisFn2,pairXBasisFn12,&
      & currentlmIndex,currentNumTotalStates,maxAlpha1Used)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_AtomicTypes

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   real (kind=double), dimension (maxNumAtomAlphas,&
         & maxNumStates,2) :: currentBasisFns
   real (kind=double), dimension (16,maxNumAtomAlphas,&
         & maxNumStates) :: pairXBasisFn2
   real (kind=double), dimension (maxNumStates,maxNumStates) :: pairXBasisFn12
   integer, dimension (maxNumStates,2)  :: currentlmIndex
   integer, dimension(2) :: currentNumTotalStates
   integer :: maxAlpha1Used

   ! Define local variables
   integer :: l,m

   do l = 1, currentNumTotalStates(2)
      do m = 1, currentNumTotalStates(1)
         pairXBasisFn12(m,l) = &
               & sum(currentBasisFns(:maxAlpha1Used,m,1) * &
               & pairXBasisFn2(currentlmIndex(m,1),:maxAlpha1Used,l))
      enddo
   enddo

end subroutine multWithBasisFn1


subroutine cmplxMultWithBasisFn1 (currentBasisFns,pairXBasisFn2,pairXBasisFn12,&
      & currentlmIndex,currentNumTotalStates,maxAlpha1Used)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_AtomicTypes

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   real (kind=double), dimension (maxNumAtomAlphas,&
         & maxNumStates,2) :: currentBasisFns
   complex (kind=double), dimension (16,maxNumAtomAlphas,&
         & maxNumStates) :: pairXBasisFn2
   complex (kind=double), dimension (maxNumStates,maxNumStates) :: &
         & pairXBasisFn12
   integer, dimension (maxNumStates,2)  :: currentlmIndex
   integer, dimension(2) :: currentNumTotalStates
   integer :: maxAlpha1Used

   ! Define local variables
   integer :: l,m

   do l = 1, currentNumTotalStates(2)
      do m = 1, currentNumTotalStates(1)
         pairXBasisFn12(m,l) = &
               & sum(currentBasisFns(:maxAlpha1Used,m,1) * &
               & pairXBasisFn2(currentlmIndex(m,1),:maxAlpha1Used,l))
      enddo
   enddo

end subroutine cmplxMultWithBasisFn1


#ifndef GAMMA


subroutine applyPhaseFactors (currentPair,pairXBasisFn12,statesDim1,statesDim2,&
      & k,runCode)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_KPoints
   use O_AtomicTypes

   ! Make sure no funny variables are defined accidentally.
   implicit none

   ! Define the variables passed to this subroutine
   integer, intent(in) :: statesDim1
   integer, intent(in) :: statesDim2
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints), intent(inout) :: currentPair
   real (kind=double), dimension (:,:), intent(in) :: pairXBasisFn12
!   real (kind=double), dimension (statesDim1,statesDim2), &
!         & intent(in) :: pairXBasisFn12
   integer, intent(in) :: k ! Cell loop index
   integer, intent(in) :: runCode

   ! Define the local variables
   integer :: l,m,n

   if (runCode == 0) then
      do l = 1, numKPoints
!if (l==1) then
!write(20,*) "pXBF12",pairXBasisFn12(5,1),pairXBasisFn12(6,1)
!endif
!if ((l==2) .or. (l==26)) then
!write(20,*) "l,k,pF",l,k,phaseFactor(l,k)
!write(20,*) "aPF:cP",l,currentPair(5,1,l),currentPair(6,1,l)
!endif
         do m = 1, statesDim2
            do n = 1, statesDim1
               currentPair(n,m,l) = currentPair(n,m,l) + &
                     & phaseFactor(l,k) * pairXBasisFn12(n,m)
            enddo
         enddo
!if ((l==2) .or. (l==26)) then
!write(20,*) "aPF:cP",l,currentPair(5,1,l),currentPair(6,1,l)
!endif
      enddo
   else ! runCore == 1; Include a -i factor.
      do l = 1, numKPoints
         do m = 1, statesDim2
            do n = 1, statesDim1
               ! The kind argument matters even though 0 and -1 are
               !   exact in single precision: without it cmplx
               !   returns default kind, and the habit is what
               !   silently truncated a real computation elsewhere
               !   in this code base (see field.F90's neutral
               !   coefficients).
               currentPair(n,m,l) = currentPair(n,m,l) &
                     & + cmplx(0.0_double,-1.0_double,double) &
                     & * phaseFactor(l,k) * pairXBasisFn12(n,m)
            enddo
         enddo
      enddo
   endif

end subroutine applyPhaseFactors


subroutine cmplxApplyPhaseFactors (currentPair,pairXBasisFn12,statesDim1,&
      & statesDim2,k,runCode)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_KPoints
   use O_AtomicTypes

   ! Make sure no funny variables are defined accidentally.
   implicit none

   ! Define the variables passed to this subroutine
   integer, intent(in) :: statesDim1
   integer, intent(in) :: statesDim2
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints), intent(inout) :: currentPair
   complex (kind=double), dimension (statesDim1,statesDim2), &
         & intent(in) :: pairXBasisFn12
   integer, intent(in) :: k ! Cell loop index
   integer, intent(in) :: runCode

   ! Define the local variables
   integer :: l,m,n

   if (runCode == 0) then
      do l = 1, numKPoints
         do m = 1, statesDim2
            do n = 1, statesDim1
               currentPair(n,m,l) = currentPair(n,m,l) + &
                     & phaseFactor(l,k) * pairXBasisFn12(n,m)
            enddo
         enddo
      enddo
   else ! runCode == 1; Include a -i factor.
      do l = 1, numKPoints
         do m = 1, statesDim2
            do n = 1, statesDim1
               ! The kind argument matters even though 0 and -1 are
               !   exact in single precision: without it cmplx
               !   returns default kind, and the habit is what
               !   silently truncated a real computation elsewhere
               !   in this code base (see field.F90's neutral
               !   coefficients).
               currentPair(n,m,l) = currentPair(n,m,l) &
                     & + cmplx(0.0_double,-1.0_double,double) &
                     & * phaseFactor(l,k) * pairXBasisFn12(n,m)
            enddo
         enddo
      enddo
   endif

end subroutine cmplxApplyPhaseFactors


subroutine kPointLatticeOriginShift (currentNumTotalStates,currentPair,&
      & latticeVector)

   ! Import the necessary modules
   use O_Kinds
   use O_Constants, only: smallThresh

   ! Import the necessary data modules
   use O_KPoints, only: numKPoints, kPoints
   use O_AtomicTypes

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer, dimension(2), intent(in) :: currentNumTotalStates
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints), intent(inout) :: currentPair
   real (kind=double), dimension (3), intent(in) :: latticeVector

   ! Define local variables for loop control.
   integer :: i,j,k

   ! Lattice origin shift kpoint effect variables
   complex (kind=double) :: dotProduct
   real (kind=double) :: kPointShiftDot

   do i = 1, numKPoints

      ! Find the kpoint, lattice vector dot product   
      kPointShiftDot = sum(kPoints(:,i) * latticeVector(:))

      ! Check that the vectors are not perpendicular.
      !if (kPointShiftDot .ne. 0.0_double) then
      if (abs(kPointShiftDot) .ge. smallThresh) then

         ! Get the cosine and sine of the dot product
         dotProduct = cmplx(cos(kPointShiftDot),sin(kPointShiftDot),double)
!if ((i==2) .or. (i==4)) then
!write(20,*) "dP,lV",dotProduct, latticeVector(:)
!endif

         ! Loop over both atom wave functions.
         do j = 1, currentNumTotalStates(2)
            do k = 1, currentNumTotalStates(1)
               currentPair(k,j,i) = dotProduct * currentPair(k,j,i)
            enddo
         enddo
      endif
   enddo

end subroutine kPointLatticeOriginShift


!subroutine kPointLatticeOriginShift (currentNumTotalStates,currentPair,&
!      & latticeVector,kPointCount,kPointIndex)
!
!   ! Import the necessary modules
!   use O_Kinds
!
!   ! Import the necessary data modules
!   use O_KPoints
!   use O_AtomicTypes
!
!   ! Make sure that there are not accidental variable declarations.
!   implicit none
!
!   ! Define variables passed to this subroutine
!   integer, dimension(2) :: currentNumTotalStates
!   integer :: KPointCount
!   complex (kind=double), dimension (maxNumStates,maxNumStates,&
!         & kPointCount) :: currentPair
!   real (kind=double), dimension (3) :: latticeVector
!   integer :: kPointIndex
!
!   ! Define local variables for loop control.
!   integer :: i,j,k
!
!   ! Lattice origin shift kpoint effect variables
!   complex (kind=double) :: dotProduct
!   real (kind=double) :: kPointShiftDot
!
!   do i = 1, kPointCount
!
!      ! Find the kpoint, lattice vector dot product   
!      kPointShiftDot = sum(kPoints(:,kPointIndex+i) * latticeVector(:))
!
!      ! Check that the vectors are not perpendicular.
!      if (kPointShiftDot .ne. 0.0_double) then
!
!         ! Get the cosine and sine of the dot product
!         dotProduct = cmplx(cos(kPointShiftDot),sin(kPointShiftDot),double)
!
!         ! Loop over both atom wave functions.
!         do j = 1, currentNumTotalStates(2)
!            do k = 1, currentNumTotalStates(1)
!               currentPair(k,j,i) = dotProduct * currentPair(k,j,i)
!            enddo
!         enddo
!      endif
!   enddo
!
!end subroutine kPointLatticeOriginShift


subroutine saveCurrentPair (i,j,kPointCount,currentPair,&
      & valeVale,coreVale,coreCore,saveFull)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_KPoints
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the variables passed to this subroutine.
   integer :: i,j  ! Atom1 and Atom2
   integer :: kPointCount
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPair
   complex (kind=double), dimension (valeDim,valeDim,numKPoints) :: valeVale
   complex (kind=double), dimension (coreDim,valeDim,numKPoints) :: coreVale
   complex (kind=double), dimension (coreDim,coreDim,numKPoints) :: coreCore
   integer :: saveFull ! Used to save all terms even when atom1 == atom2

   ! Define the matrix necessary for quickly accessing the complex conjugate
   !   of the currentPair.
   complex (kind=double), allocatable, dimension (:,:,:) :: currentPairDagger
   integer :: kPointCounter


   ! Index variables for tracking the locations in the large matrices where
   !   the accumulated results should be stored.
   integer, dimension (2) :: valeStateIndex
   integer, dimension (2) :: valeStateNum
   integer, dimension (2) :: coreStateIndex
   integer, dimension (2) :: coreStateNum

   ! Other local variables
   integer, dimension (2) :: currentAtomType

   ! Assign the current atom types
   currentAtomType(1) = atomSites(i)%atomTypeAssn
   currentAtomType(2) = atomSites(j)%atomTypeAssn


   ! Create the complex conjugate of the relevant currentPair section.
   allocate (currentPairDagger(maxNumStates,maxNumStates,kPointCount))
currentPairDagger(:,:,:) = 0.0_double
   do kPointCounter = 1, kPointCount
      currentPairDagger(:,:,kPointCounter) = &
            & transpose(conjg(currentPair(:,:,kPointCounter)))
!      currentPairDagger(1:valeStateNum(2)+coreStateNum(2),1:valeStateNum(1) + &
!            & coreStateNum(1),i) = &
!            & transpose(conjg(currentPair(1:valeStateNum(1)+coreStateNum(1),&
!            & 1:valeStateNum(2)+coreStateNum(2),i)))
!      currentPairDagger(1:valeStateNum(2)+coreStateNum(2),1:valeStateNum(1) + &
!            & coreStateNum(1),kPointCounter) = &
!            & transpose(conjg(currentPair(1:valeStateNum(1)+coreStateNum(1),&
!            & 1:valeStateNum(2)+coreStateNum(2),kPointCounter)))
   enddo

   ! Get the indices for where the states for these atoms should begin to
   !   be recorded in the core containing matrices.  Also get the number
   !   of states that these atoms occupy.
   valeStateIndex(1) = atomSites(i)%cumulValeStates
   valeStateIndex(2) = atomSites(j)%cumulValeStates
   valeStateNum(1)   = atomTypes(currentAtomType(1))%numValeStates
   valeStateNum(2)   = atomTypes(currentAtomType(2))%numValeStates

   ! Save the valence valence part.  The upper triangle contains the real
   !   part while the strict lower triangle contains the imaginary part.
   if (saveFull == 0) then
      call valeValeSaving (i,j,kPointCount,valeStateIndex,valeStateNum,&
            & valeVale,currentPair)
   else
      call valeValeSavingFull (kPointCount,valeStateIndex,valeStateNum,&
            & valeVale,currentPair,currentPairDagger)
   endif

   ! If there is no core contribution then we don't have to save any
   !   core parts.
   if (coreDim == 0) return

   ! Get the indices for where the states for these atoms should begin to
   !   be recorded in the core containing matrices.  Also get the number
   !   of states that these atoms occupy.
   coreStateIndex(1) = atomSites(i)%cumulCoreStates
   coreStateIndex(2) = atomSites(j)%cumulCoreStates
   coreStateNum(1)   = atomTypes(currentAtomType(1))%numCoreStates
   coreStateNum(2)   = atomTypes(currentAtomType(2))%numCoreStates

   ! Save the overlap from the core of atom 1 with the valence of atom 2.
   !   This code is basically a replication of the old code.
   call coreValeSaving (kPointCount,valeStateIndex,valeStateNum,&
         & coreStateIndex,coreStateNum,coreVale,currentPair,currentPairDagger)

   ! Now we do the Core Core part just the same as we did for the Vale
   !   Vale part.  The only difference is the shift of valeStateNum(:)
   !   in determining the start and end points of the matrix to copy.

   if ((coreStateNum(1) == 0) .or. (coreStateNum(2) == 0)) return

   if (saveFull == 0) then
      call coreCoreSaving (i,j,kPointCount,valeStateNum,coreStateIndex,&
            & coreStateNum,coreCore,currentPair,currentPairDagger)
   else
      call coreCoreSavingFull (kPointCount,valeStateNum,coreStateIndex,&
            & coreStateNum,coreCore,currentPair,currentPairDagger)
   endif

   ! Deallocate the dagger of the current pair since it is no longer needed.
   deallocate (currentPairDagger)

end subroutine saveCurrentPair



subroutine valeValeSaving (atom1,atom2,kPointCount,valeStateIndex,valeStateNum,&
      & valeVale,currentPair)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules.
   use O_KPoints
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer :: atom1
   integer :: atom2
   integer :: kPointCount
   integer, dimension (2) :: valeStateIndex
   integer, dimension (2) :: valeStateNum
   complex (kind=double), dimension (valeDim,valeDim,numKPoints) :: valeVale
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPair

   ! Define local variables for loop control and tracking.
   integer :: i,j,k

   if (atom1 == atom2) then
      do i = 1, kPointCount
         valeVale(valeStateIndex(1)+1:valeStateIndex(1)+valeStateNum(1),&
               & valeStateIndex(2)+1:valeStateIndex(2)+valeStateNum(2),i) = &
               & currentPair(1:valeStateNum(1),1:valeStateNum(2),i)
         do j = valeStateIndex(1)+1,valeStateIndex(1)+valeStateNum(1)
            do k = j+1,valeStateIndex(2)+valeStateNum(2)
               valeVale(k,j,i) = (0.0_double,0.0_double)
            enddo
         enddo
      enddo
   else
      do i = 1, kPointCount
         valeVale(valeStateIndex(1)+1:valeStateIndex(1)+valeStateNum(1),&
               & valeStateIndex(2)+1:valeStateIndex(2)+valeStateNum(2),i) = &
               & currentPair(1:valeStateNum(1),1:valeStateNum(2),i)
      enddo
   endif

end subroutine valeValeSaving



! Unlike the triangle-packed valeValeSaving above, this full-matrix
!   form writes both the (atom1,atom2) block and its dagger partner
!   explicitly, so it never needs to know which atoms it is saving and
!   takes no atom indices.
subroutine valeValeSavingFull (kPointCount,valeStateIndex,&
      & valeStateNum,valeVale,currentPair,currentPairDagger)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules.
   use O_KPoints
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer :: kPointCount
   integer, dimension (2) :: valeStateIndex
   integer, dimension (2) :: valeStateNum
   complex (kind=double), dimension (valeDim,valeDim,numKPoints) :: valeVale
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPair
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPairDagger

   ! Define local variables for loop control and tracking.
   integer :: i

   do i = 1, kPointCount
      valeVale(valeStateIndex(1)+1:valeStateIndex(1)+valeStateNum(1),&
            & valeStateIndex(2)+1:valeStateIndex(2)+valeStateNum(2),i) = &
            & currentPair(1:valeStateNum(1),1:valeStateNum(2),i)
      valeVale(valeStateIndex(2)+1:valeStateIndex(2)+valeStateNum(2),&
            & valeStateIndex(1)+1:valeStateIndex(1)+valeStateNum(1),i)=&
            & currentPairDagger(1:valeStateNum(2),1:valeStateNum(1),i)
   enddo

end subroutine valeValeSavingFull



subroutine coreValeSaving (kPointCount,valeStateIndex,valeStateNum,&
      & coreStateIndex,coreStateNum,coreVale,currentPair,currentPairDagger)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules.
   use O_KPoints
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer :: kPointCount
   integer, dimension (2) :: valeStateIndex
   integer, dimension (2) :: valeStateNum
   integer, dimension (2) :: coreStateIndex
   integer, dimension (2) :: coreStateNum
   complex (kind=double), dimension (coreDim,valeDim,numKPoints) :: coreVale
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPair
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPairDagger

   ! Define local variables for loop control.
   integer :: i

   ! Note the slightly tricky aspect of this action. At this point the
   !   currentPair holds integrals between two atoms (i,j). The problem is that
   !   when constructing the coreVale matrix we only have the core_i integrals
   !   with the valence_j in the correct orientation in currentPair. The core_j
   !   and valence_i orbitals are cc-transposed. Thus, to store the core_j and
   !   valence_i we take values from the currentPairDagger.

   if (coreStateNum(1) /= 0) then
      do i = 1, kPointCount
         coreVale(coreStateIndex(1)+1:coreStateIndex(1)+coreStateNum(1),&
               & valeStateIndex(2)+1:valeStateIndex(2)+valeStateNum(2),i) = &
               & currentPair(valeStateNum(1)+1:valeStateNum(1)+coreStateNum(1),&
               & 1:valeStateNum(2),i)
      enddo
   endif
   if (coreStateNum(2) /= 0) then
      do i = 1, kPointCount
         coreVale(coreStateIndex(2)+1:coreStateIndex(2)+coreStateNum(2),&
               & valeStateIndex(1)+1:valeStateIndex(1)+valeStateNum(1),i) = &
               & currentPairDagger(valeStateNum(2)+1:valeStateNum(2)+&
               & coreStateNum(2),1:valeStateNum(1),i)
      enddo
   endif

end subroutine coreValeSaving


subroutine coreCoreSaving (atom1,atom2,kPointCount,valeStateNum,&
      & coreStateIndex,coreStateNum,coreCore,currentPair,currentPairDagger)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules.
   use O_KPoints
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer :: atom1
   integer :: atom2
   integer :: kPointCount
   integer, dimension (2) :: valeStateNum
   integer, dimension (2) :: coreStateIndex
   integer, dimension (2) :: coreStateNum
   complex (kind=double), dimension (coreDim,coreDim,numKPoints) :: coreCore
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPair
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPairDagger

   ! Define local variables for loop control.
   integer :: i

   do i = 1, kPointCount
      coreCore(coreStateIndex(1)+1:coreStateIndex(1)+coreStateNum(1),&
            & coreStateIndex(2)+1:coreStateIndex(2)+coreStateNum(2),i) = &
            & currentPair(valeStateNum(1)+1:valeStateNum(1)+coreStateNum(1),&
            & valeStateNum(2)+1:valeStateNum(2)+coreStateNum(2),i)
      if (atom1 .ne. atom2) then
         coreCore(coreStateIndex(2)+1:coreStateIndex(2)+coreStateNum(2),&
               & coreStateIndex(1)+1:coreStateIndex(1)+coreStateNum(1),i)=&
               & currentPairDagger(valeStateNum(2)+1:valeStateNum(2)+ &
               & coreStateNum(2),valeStateNum(1)+1:valeStateNum(1)+ &
               & coreStateNum(1),i)
      endif
   enddo

end subroutine coreCoreSaving


! Unlike the triangle-packed coreCoreSaving above, this full-matrix
!   form writes both the (atom1,atom2) block and its dagger partner
!   explicitly, so it never needs to know which atoms it is saving and
!   takes no atom indices.
subroutine coreCoreSavingFull (kPointCount,valeStateNum,&
      & coreStateIndex,coreStateNum,coreCore,currentPair,currentPairDagger)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules.
   use O_KPoints
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer :: kPointCount
   integer, dimension (2) :: valeStateNum
   integer, dimension (2) :: coreStateIndex
   integer, dimension (2) :: coreStateNum
   complex (kind=double), dimension (coreDim,coreDim,numKPoints) :: coreCore
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPair
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints) :: currentPairDagger

   ! Define local variables for loop control.
   integer :: i

   do i = 1, kPointCount
      coreCore(coreStateIndex(1)+1:coreStateIndex(1)+coreStateNum(1),&
            & coreStateIndex(2)+1:coreStateIndex(2)+coreStateNum(2),i) = &
            & currentPair(valeStateNum(1)+1:valeStateNum(1)+coreStateNum(1),&
            & valeStateNum(2)+1:valeStateNum(2)+coreStateNum(2),i)
      coreCore(coreStateIndex(2)+1:coreStateIndex(2)+coreStateNum(2),&
            & coreStateIndex(1)+1:coreStateIndex(1)+coreStateNum(1),i)=&
            & currentPairDagger(valeStateNum(2)+1:valeStateNum(2)+ &
            & coreStateNum(2),valeStateNum(1)+1:valeStateNum(1)+ &
            & coreStateNum(1),i)
   enddo

end subroutine coreCoreSavingFull


! Add one lattice cell's contribution to the k-point overlap block of the
!   PARTNER pair: the same two atoms taken in the opposite order
!   (PSEUDOCODE 41.5, DESIGN 15.6 relation B).
!
! WHAT THIS SAVES. The k-point overlap (the "k-overlap") is the matrix of
!   exp(-i b.r) between a Bloch sum at the predecessor of kpoint k (the
!   bra) and a Bloch sum at k (the ket). For atoms i and j the block
!   with the states of i as rows is the lattice sum
!
!!    U_ij(k) = sum over cells D of  exp(+i k.D) * I_ij(D)
!
!   where I_ij(D) holds the integrals between the orbitals of atom i in
!   the home cell and the orbitals of atom j displaced by D. The block
!   with the atoms in the other order, U_ji(k), could be computed the
!   same way from its own integrals I_ji(D), and gaussKOverlap can be
!   built to do exactly that. But the integrals are the expensive part,
!   and I_ji is not new information.
!
! WHY. Imago's atomic orbitals are real functions, and the operator
!   exp(-i b.r) is a plain multiplying factor, so exchanging which
!   orbital is called the bra only transposes the block of integrals,
!   with NO complex conjugation. Moving the origin to the displaced atom
!   then turns the displacement D into -D and brings out a factor
!   exp(-i b.D) from the operator. Putting the two together,
!
!!    U_ji(k) = sum over D of  exp(-i (k-b).D) * transpose( I_ij(D) )
!
!   and k-b is the predecessor of k. So the partner block is built from
!   the SAME integrals, transposed, each weighted by the complex
!   conjugate of the PREDECESSOR's phase factor. This is not the
!   conjugate transpose of U_ij(k), which is what a Hermitian matrix
!   would give: the integrals are not conjugated, and the phase belongs
!   to a different kpoint.
!
! The predecessor depends on the reciprocal axis, because a string of
!   kpoints runs along one axis, so the axis is an argument here.
subroutine kOverlapPartnerPhaseFactors (partnerPair,pairXBasisFn12,&
      & statesDim1,statesDim2,cellIndex,axis)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_KPoints, only: numKPoints, phaseFactor, prevKPoint
   use O_AtomicTypes, only: maxNumStates

   ! Make sure no funny variables are defined accidentally.
   implicit none

   ! Define the variables passed to this subroutine. pairXBasisFn12 has
   !   the states of the first atom as rows and of the second as columns;
   !   partnerPair has them the other way round.
   integer, intent(in) :: statesDim1 ! Number of states of the first atom.
   integer, intent(in) :: statesDim2 ! Number of states of the second atom.
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints), intent(inout) :: partnerPair
   complex (kind=double), dimension (statesDim1,statesDim2), &
         & intent(in) :: pairXBasisFn12
   integer, intent(in) :: cellIndex ! Which lattice cell D this is.
   integer, intent(in) :: axis      ! Which reciprocal axis (1, 2 or 3).

   ! Define the local variables
   integer :: kPointIndex, state1, state2
   complex (kind=double) :: predecessorPhase

   do kPointIndex = 1, numKPoints

      ! The complex conjugate of the predecessor's phase factor for this
      !   cell: exp(-i (k-b).D).
      predecessorPhase = conjg(&
            & phaseFactor(prevKPoint(kPointIndex,axis),cellIndex))

      ! Transpose the block of integrals (no conjugation) as it is added.
      do state1 = 1, statesDim1
         do state2 = 1, statesDim2
            partnerPair(state2,state1,kPointIndex) = &
                  & partnerPair(state2,state1,kPointIndex) + &
                  & predecessorPhase * pairXBasisFn12(state1,state2)
         enddo
      enddo
   enddo

end subroutine kOverlapPartnerPhaseFactors


! The partner pair's counterpart of kPointLatticeOriginShift.
!
! The lattice sum for a pair of atoms is taken about the lattice vector
!   L that brings the second atom closest to the first, so every
!   displacement is really L + D and each term is owed one more phase
!   factor for L. For the pair as computed that factor is exp(+i k.L),
!   which kPointLatticeOriginShift applies. For the partner pair the
!   same reasoning as in kOverlapPartnerPhaseFactors gives the complex
!   conjugate of the PREDECESSOR's factor, exp(-i (k-b).L), where k-b is
!   the predecessor of k along the given reciprocal axis.
subroutine kOverlapPartnerOriginShift (currentNumTotalStates,partnerPair,&
      & latticeVector,axis)

   ! Import the necessary modules
   use O_Kinds
   use O_Constants, only: smallThresh

   ! Import the necessary data modules
   use O_KPoints, only: numKPoints, kPoints, prevKPoint
   use O_AtomicTypes, only: maxNumStates

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine. currentNumTotalStates
   !   holds the number of states of the first and second atom of the
   !   pair AS COMPUTED; partnerPair has the second atom's states as its
   !   rows and the first atom's as its columns.
   integer, dimension(2), intent(in) :: currentNumTotalStates
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints), intent(inout) :: partnerPair
   real (kind=double), dimension (3), intent(in) :: latticeVector
   integer, intent(in) :: axis ! Which reciprocal axis (1, 2 or 3).

   ! Define local variables.
   integer :: kPointIndex, state1, state2
   real (kind=double) :: kPointShiftDot
   complex (kind=double) :: shiftPhase

   do kPointIndex = 1, numKPoints

      ! The dot product of the PREDECESSOR kpoint with the lattice vector.
      kPointShiftDot = sum(kPoints(:,prevKPoint(kPointIndex,axis)) * &
            & latticeVector(:))

      ! A zero dot product means a factor of one; skip the multiplication.
      if (abs(kPointShiftDot) >= smallThresh) then

         ! exp(-i (k-b).L): note the minus sign on the sine.
         shiftPhase = cmplx(cos(kPointShiftDot),-sin(kPointShiftDot),double)

         do state1 = 1, currentNumTotalStates(1)
            do state2 = 1, currentNumTotalStates(2)
               partnerPair(state2,state1,kPointIndex) = shiftPhase * &
                     & partnerPair(state2,state1,kPointIndex)
            enddo
         enddo
      endif
   enddo

end subroutine kOverlapPartnerOriginShift


! Store the k-point overlap integrals of ONE ORDERED pair of atoms in the
!   four large matrices that hold them for the whole system (PSEUDOCODE
!   41.4 and 41.5, DESIGN 15.6).
!
! The k-point overlap (the "k-overlap") is the matrix of exp(-i b.r)
!   between Bloch sums at two neighbouring kpoints. It is NOT Hermitian,
!   and that single fact is the reason this routine exists beside
!   saveCurrentPair and looks so much simpler. saveCurrentPair serves
!   Hermitian operators: it is called once per unordered pair of atoms
!   and fills the block for the opposite order from the conjugate
!   transpose. This routine is called once for EVERY ordered pair (i,j),
!   and it writes exactly the four blocks that belong to that ordered
!   pair. The caller supplies the pair's blocks either from the pair's
!   own integrals or, for the second order of two different atoms, from
!   the partner block built by kOverlapPartnerPhaseFactors; this routine
!   does not know or care which. The four blocks are:
!
!!     valence(i) rows, valence(j) columns   -> valeVale
!!     core(i)    rows, valence(j) columns   -> coreVale
!!     valence(i) rows, core(j)    columns   -> valeCore
!!     core(i)    rows, core(j)    columns   -> coreCore
!
!   Nothing is conjugated, nothing is transposed, and no block is written
!   twice. In particular the pair (i,i) is stored as computed, and the
!   pair (j,i) is left for the call that supplies it. There is no flag
!   to select a Hermitian behaviour, by design: a routine that serves
!   both kinds of matrix is how the Hermitian fill reached this integral
!   in the first place.
!
! Layout of currentPair. Its rows are the states of atom i and its
!   columns the states of atom j. Within each atom the valence states
!   come first and the core states follow them. That is the order the
!   integral routines produce and the order coreValeSaving reads.
!
! The valence-core matrix is an argument of its own because for this
!   operator it is not the conjugate transpose of the core-valence
!   matrix. The core projection of DESIGN 15.7 needs both.
subroutine saveKOverlapPair (atom1,atom2,currentPair,valeVale,coreVale,&
      & valeCore,coreCore)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_KPoints, only: numKPoints
   use O_AtomicTypes, only: atomTypes, maxNumStates
   use O_AtomicSites, only: atomSites, valeDim, coreDim

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the variables passed to this subroutine.
   integer, intent(in) :: atom1 ! The atom whose states index the rows.
   integer, intent(in) :: atom2 ! The atom whose states index the columns.
   complex (kind=double), dimension (maxNumStates,maxNumStates,&
         & numKPoints), intent(in) :: currentPair
   complex (kind=double), dimension (valeDim,valeDim,numKPoints), &
         & intent(inout) :: valeVale
   complex (kind=double), dimension (coreDim,valeDim,numKPoints), &
         & intent(inout) :: coreVale
   complex (kind=double), dimension (valeDim,coreDim,numKPoints), &
         & intent(inout) :: valeCore
   complex (kind=double), dimension (coreDim,coreDim,numKPoints), &
         & intent(inout) :: coreCore

   ! Define the local variables. The "First" values are the positions
   !   just BEFORE each atom's first state in the large matrices, so a
   !   block runs from First+1 to First+Num.
   integer :: kPointIndex   ! Loop index over the kpoints.
   integer :: numVale1      ! Number of valence states of atom 1.
   integer :: numVale2      ! Number of valence states of atom 2.
   integer :: numCore1      ! Number of core states of atom 1.
   integer :: numCore2      ! Number of core states of atom 2.
   integer :: valeFirst1    ! Valence offset of atom 1 in the big matrices.
   integer :: valeFirst2    ! Valence offset of atom 2 in the big matrices.
   integer :: coreFirst1    ! Core offset of atom 1 in the big matrices.
   integer :: coreFirst2    ! Core offset of atom 2 in the big matrices.

   ! Collect the sizes and positions of the two atoms' sets of states.
   numVale1   = atomTypes(atomSites(atom1)%atomTypeAssn)%numValeStates
   numVale2   = atomTypes(atomSites(atom2)%atomTypeAssn)%numValeStates
   numCore1   = atomTypes(atomSites(atom1)%atomTypeAssn)%numCoreStates
   numCore2   = atomTypes(atomSites(atom2)%atomTypeAssn)%numCoreStates
   valeFirst1 = atomSites(atom1)%cumulValeStates
   valeFirst2 = atomSites(atom2)%cumulValeStates
   coreFirst1 = atomSites(atom1)%cumulCoreStates
   coreFirst2 = atomSites(atom2)%cumulCoreStates

   do kPointIndex = 1, numKPoints

      ! Valence of atom 1 with valence of atom 2.
      valeVale(valeFirst1+1:valeFirst1+numVale1,&
            & valeFirst2+1:valeFirst2+numVale2,kPointIndex) = &
            & currentPair(1:numVale1,1:numVale2,kPointIndex)

      ! Core of atom 1 with valence of atom 2. The core states of atom 1
      !   are the rows of currentPair that follow its valence states.
      if (numCore1 > 0) then
         coreVale(coreFirst1+1:coreFirst1+numCore1,&
               & valeFirst2+1:valeFirst2+numVale2,kPointIndex) = &
               & currentPair(numVale1+1:numVale1+numCore1,1:numVale2,&
               & kPointIndex)
      endif

      ! Valence of atom 1 with core of atom 2. The core states of atom 2
      !   are the columns of currentPair that follow its valence states.
      if (numCore2 > 0) then
         valeCore(valeFirst1+1:valeFirst1+numVale1,&
               & coreFirst2+1:coreFirst2+numCore2,kPointIndex) = &
               & currentPair(1:numVale1,numVale2+1:numVale2+numCore2,&
               & kPointIndex)
      endif

      ! Core of atom 1 with core of atom 2.
      if ((numCore1 > 0) .and. (numCore2 > 0)) then
         coreCore(coreFirst1+1:coreFirst1+numCore1,&
               & coreFirst2+1:coreFirst2+numCore2,kPointIndex) = &
               & currentPair(numVale1+1:numVale1+numCore1,&
               & numVale2+1:numVale2+numCore2,kPointIndex)
      endif
   enddo

end subroutine saveKOverlapPair

#else

subroutine applyPhaseFactorsGamma (currentPairGamma,pairXBasisFn12,statesDim1,&
      & statesDim2,runCode)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_AtomicTypes

   ! Make sure no funny variables are defined
   implicit none

   ! Define the variables passed to this subroutine
   integer :: statesDim1
   integer :: statesDim2
   real (kind=double), dimension (maxNumStates,maxNumStates) :: currentPairGamma
   real (kind=double), dimension (statesDim1,statesDim2) :: pairXBasisFn12
   integer :: runCode

   if (runCode == 0) then
      currentPairGamma(:statesDim1,:statesDim2) = &
            & currentPairGamma(:statesDim1,:statesDim2) + &
            & pairXBasisFn12(:statesDim1,:statesDim2) 
   else  ! Inlude a -i factor and store the imaginary part (real=0 now).
      currentPairGamma(:statesDim1,:statesDim2) = &
            & currentPairGamma(:statesDim1,:statesDim2) - &
            & pairXBasisFn12(:statesDim1,:statesDim2)
   endif


end subroutine applyPhaseFactorsGamma

subroutine saveCurrentPairGamma (i,j,currentPairGamma,&
      & valeValeGamma,coreValeGamma,coreCoreGamma)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_KPoints
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the variables passed to this subroutine.
   integer :: i,j ! Atom1 and Atom2
   real (kind=double), dimension (maxNumStates,maxNumStates) :: currentPairGamma
   real (kind=double), dimension (valeDim,valeDim) :: valeValeGamma
   real (kind=double), dimension (coreDim,valeDim) :: coreValeGamma
   real (kind=double), dimension (coreDim,coreDim) :: coreCoreGamma

   ! Define the matrix for quickly accessing the transpose of the currentPair.
   real (kind=double), allocatable, dimension (:,:) :: currentPairGammaTranspose

   ! Index variables for tracking the locations in the large matrices where
   !   the accumulated results should be stored.
   integer, dimension (2) :: valeStateIndex
   integer, dimension (2) :: valeStateNum
   integer, dimension (2) :: coreStateIndex
   integer, dimension (2) :: coreStateNum

   ! Other local variables
   integer, dimension (2) :: currentAtomType

   ! Assign the current atom types
   currentAtomType(1) = atomSites(i)%atomTypeAssn
   currentAtomType(2) = atomSites(j)%atomTypeAssn

   ! Create the transpose of the relevant currentPairGamma section.
   !
   ! The "(:,:)" on the left is deliberate. Assigning to a whole
   !   ALLOCATABLE makes Fortran silently reallocate it to whatever
   !   shape the right-hand side has, which would quietly overrule
   !   the allocate on the line above and make that allocate an
   !   intent the language ignores. A section assignment cannot
   !   resize, so the declared shape is enforced and a future
   !   mismatch becomes an error instead of a surprise. The shapes
   !   do agree today: currentPairGamma is declared
   !   (maxNumStates,maxNumStates), so its transpose is too.
   allocate (currentPairGammaTranspose(maxNumStates,maxNumStates))
   currentPairGammaTranspose(:,:) = transpose(currentPairGamma)
!   currentPairGammaTranspose(1:valeStateNum(2)+coreStateNum(2),&
!         & 1:valeStateNum(1)+coreStateNum(1)) = &
!         & transpose(currentPairGamma(1:valeStateNum(1)+coreStateNum(1),&
!         & 1:valeStateNum(2)+coreStateNum(2)))

   ! Get the indices for where the states for these atoms should begin to
   !   be recorded in the core containing matrices.  Also get the number
   !   of states that these atoms occupy.
   valeStateIndex(1) = atomSites(i)%cumulValeStates
   valeStateIndex(2) = atomSites(j)%cumulValeStates
   valeStateNum(1)   = atomTypes(currentAtomType(1))%numValeStates
   valeStateNum(2)   = atomTypes(currentAtomType(2))%numValeStates

   ! Save the valence valence part.  The upper triangle contains the real
   !   part while the strict lower triangle contains the imaginary part.
   call valeValeSavingGamma (i,j,valeStateIndex,valeStateNum,&
         & valeValeGamma,currentPairGamma)

   ! If there is no core contribution then we don't have to save any
   !   core parts.
   if (coreDim == 0) return

   ! Get the indices for where the states for these atoms should begin to
   !   be recorded in the core containing matrices.  Also get the number
   !   of states that these atoms occupy.
   coreStateIndex(1) = atomSites(i)%cumulCoreStates
   coreStateIndex(2) = atomSites(j)%cumulCoreStates
   coreStateNum(1)   = atomTypes(currentAtomType(1))%numCoreStates
   coreStateNum(2)   = atomTypes(currentAtomType(2))%numCoreStates

   ! Save the overlap from the core of atom 1 with the valence of atom 2.
   !   This code is basically a replication of the old code.
   call coreValeSavingGamma (valeStateIndex,valeStateNum,&
         & coreStateIndex,coreStateNum,coreValeGamma,currentPairGamma,&
         & currentPairGammaTranspose)

   ! Now we do the Core Core part just the same as we did for the Vale
   !   Vale part.  The only difference is the shift of valeStateNum(:)
   !   in determining the start and end points of the matrix to copy.

   if ((coreStateNum(1) == 0) .or. (coreStateNum(2) == 0)) return

   call coreCoreSavingGamma (i,j,valeStateNum,coreStateIndex,&
         & coreStateNum,coreCoreGamma,currentPairGamma,&
         & currentPairGammaTranspose)

   ! Deallocate the transpose of the current pair since it is no longer needed.
   deallocate (currentPairGammaTranspose)

end subroutine saveCurrentPairGamma



subroutine valeValeSavingGamma (atom1,atom2,valeStateIndex,valeStateNum,&
      & valeValeGamma,currentPairGamma)


   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer :: atom1
   integer :: atom2
   integer, dimension (2) :: valeStateIndex
   integer, dimension (2) :: valeStateNum
   real (kind=double), dimension (valeDim,valeDim) :: valeValeGamma
   real (kind=double), dimension (maxNumStates,&
         & maxNumStates) :: currentPairGamma

   ! Define local variables for loop control and tracking.
   integer :: i,j

   if (atom1 == atom2) then
      valeValeGamma(valeStateIndex(1)+1:valeStateIndex(1)+valeStateNum(1),&
            & valeStateIndex(2)+1:valeStateIndex(2)+valeStateNum(2)) = &
            & currentPairGamma(1:valeStateNum(1),1:valeStateNum(2))
      do i = valeStateIndex(1)+1,valeStateIndex(1)+valeStateNum(1)
         do j = i+1,valeStateIndex(2)+valeStateNum(2)
            valeValeGamma(j,i) = 0.0_double
         enddo
      enddo
   else
      valeValeGamma(valeStateIndex(1)+1:valeStateIndex(1)+valeStateNum(1),&
            & valeStateIndex(2)+1:valeStateIndex(2)+valeStateNum(2)) = &
            & currentPairGamma(1:valeStateNum(1),1:valeStateNum(2))
   endif
end subroutine valeValeSavingGamma



subroutine coreValeSavingGamma (valeStateIndex,valeStateNum,&
      & coreStateIndex,coreStateNum,coreValeGamma,currentPairGamma,&
      & currentPairGammaTranspose)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer, dimension (2) :: valeStateIndex
   integer, dimension (2) :: valeStateNum
   integer, dimension (2) :: coreStateIndex
   integer, dimension (2) :: coreStateNum
   real (kind=double), dimension (coreDim,valeDim) :: coreValeGamma
   real (kind=double), dimension (maxNumStates,&
         & maxNumStates) :: currentPairGamma
   real (kind=double), dimension (maxNumStates,&
         & maxNumStates) :: currentPairGammaTranspose

   if (coreStateNum(1) .ne. 0) then
      coreValeGamma(coreStateIndex(1)+1:coreStateIndex(1)+coreStateNum(1),&
            & valeStateIndex(2)+1:valeStateIndex(2)+valeStateNum(2)) = &
            & currentPairGamma(valeStateNum(1)+1:&
            & valeStateNum(1)+coreStateNum(1),1:valeStateNum(2))
   endif
   if (coreStateNum(2) .ne. 0) then
      coreValeGamma(coreStateIndex(2)+1:coreStateIndex(2)+coreStateNum(2),&
            & valeStateIndex(1)+1:valeStateIndex(1)+valeStateNum(1)) = &
            & currentPairGammaTranspose(valeStateNum(2)+1:valeStateNum(2) + &
            & coreStateNum(2),1:valeStateNum(1))
   endif
end subroutine coreValeSavingGamma



subroutine coreCoreSavingGamma (atom1,atom2,valeStateNum,coreStateIndex,&
      & coreStateNum,coreCoreGamma,currentPairGamma,currentPairGammaTranspose)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary data modules
   use O_AtomicTypes
   use O_AtomicSites

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define variables passed to this subroutine
   integer :: atom1
   integer :: atom2
   integer, dimension (2) :: valeStateNum
   integer, dimension (2) :: coreStateIndex
   integer, dimension (2) :: coreStateNum
   real (kind=double), dimension (coreDim,coreDim) :: coreCoreGamma
   real (kind=double), dimension (maxNumStates,&
         & maxNumStates) :: currentPairGamma
   real (kind=double), dimension (maxNumStates,&
         & maxNumStates) :: currentPairGammaTranspose


   coreCoreGamma(coreStateIndex(1)+1:coreStateIndex(1)+coreStateNum(1),&
         & coreStateIndex(2)+1:coreStateIndex(2)+coreStateNum(2)) = &
         & currentPairGamma(valeStateNum(1)+1:valeStateNum(1)+coreStateNum(1),&
         & valeStateNum(2)+1:valeStateNum(2)+coreStateNum(2))
   if (atom1 .ne. atom2) then
      coreCoreGamma(coreStateIndex(2)+1:coreStateIndex(2)+coreStateNum(2), &
            & coreStateIndex(1)+1:coreStateIndex(1)+coreStateNum(1)) = &
            & currentPairGammaTranspose(valeStateNum(2)+1:valeStateNum(2) + &
            & coreStateNum(2),valeStateNum(1)+1:valeStateNum(1)+coreStateNum(1))
   endif
end subroutine coreCoreSavingGamma

#endif

end module O_IntgSaving
