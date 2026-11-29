!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_Orthogonalization

   ! Import necessary modules.
   use O_Kinds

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

#ifndef GAMMA

subroutine valeCoreCoreValeOL (valeDim,coreDim,valeVale,coreValeOL)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary interface.
   use zherkInterface

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters
   integer :: valeDim
   integer :: coreDim
   complex (kind=double), dimension (valeDim,valeDim) :: valeVale
   complex (kind=double), dimension (coreDim,valeDim) :: coreValeOL

   call zherk('U','C',valeDim,coreDim,-2.0_double,coreValeOL,coreDim,&
         & 1.0_double,valeVale,valeDim)

!   valeVale = valeVale - 2.0_double * matmul(conjg(transpose(coreValeOL)),&
!         & coreValeOL)

end subroutine valeCoreCoreValeOL

subroutine valeCoreCoreVale (valeDim,coreDim,valeVale,coreVale,coreValeOL,&
      & fullFlag)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary interface.
   use zher2kInterface

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters
   integer :: valeDim
   integer :: coreDim
   complex (kind=double), dimension (valeDim,valeDim) :: valeVale
   complex (kind=double), dimension (coreDim,valeDim) :: coreVale
   complex (kind=double), dimension (coreDim,valeDim) :: coreValeOL
   integer :: fullFlag

   if (fullFlag == 0) then
      call zher2k('U','C',valeDim,coreDim,(-1.0_double,0.0_double),&
            & coreValeOL,coreDim,coreVale,coreDim,1.0_double,valeVale,valeDim)
   else
      valeVale = valeVale - matmul(conjg(transpose(coreValeOL)),coreVale) - &
            & matmul(conjg(transpose(coreVale)),coreValeOL)
   endif

end subroutine valeCoreCoreVale

subroutine coreValeCoreCore (valeDim,coreDim,valeCore,coreVale,coreCore)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary blas interface
!   use zhemmInterface

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters
   integer :: valeDim
   integer :: coreDim
   complex (kind=double), dimension (coreDim,valeDim) :: valeCore ! Transposed
   complex (kind=double), dimension (coreDim,ValeDim) :: coreVale
   complex (kind=double), dimension (coreDim,coreDim) :: coreCore

   ! Define local variables.
   integer :: i,j


!   call zhemm ('R','U',valeDim,coreDim,(1.0_double,0.0_double),&
!         & coreCore,coreDim,coreVale,coreDim,(1.0_double,0.0_double),&
!         & valeCore,valeDim)

   do i = 1,coreDim
      do j = 1, valeDim
         valeCore(i,j) = sum(conjg(coreVale(1:coreDim,j)) * &
              & coreCore(1:coreDim,i))
      enddo
   enddo

!   valeCore = matmul(conjg(transpose(coreVale)),coreCore)

end subroutine coreValeCoreCore

subroutine makeValeVale (valeDim,coreDim,packedValeDim,valeCore,coreVale,&
      & valeVale,packedValeVale,storeFlag,fullFlag)

   ! Import the necessary modules
   use O_Kinds

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters
   integer :: valeDim
   integer :: coreDim
   integer :: packedValeDim
   complex (kind=double), dimension (coreDim,valeDim) :: valeCore ! Transposed
   complex (kind=double), dimension (coreDim,valeDim) :: coreVale
   complex (kind=double), dimension (valeDim,valeDim) :: valeVale
   real    (kind=double), dimension (2,packedValeDim * &
         & (packedValeDim+1)/2) :: packedValeVale
   integer :: storeFlag ! 1=Copy matrix for packed storage, 0=Do not.
   integer :: fullFlag  ! 1=make full matrix (useful for non-Herm.), 0=do not.

   ! Define loop control variables
   integer :: i,j
   integer :: currentIndex


   ! Define the small threshhold for eliminating resultant values
   real (kind=double) :: smallThresh10
   smallThresh10 = real(1.0D-10,double)


   if (storeFlag == 0) then
      if (fullFlag == 0) then
         do i = 1, valeDim
            do j = 1, i
               valeVale(j,i) = valevale(j,i) + sum( &
                     & valeCore(1:coreDim,j) * coreVale(1:coreDim,i))
            enddo
         enddo
      else
         ! Full storage, but assuming Hermitian
         do i = 1, valeDim
            do j = 1, i
               valeVale(j,i) = valevale(j,i) + sum( &
                     & valeCore(1:coreDim,j) * coreVale(1:coreDim,i))
               valeVale(i,j) = conjg(valeVale(j,i))
            enddo
         enddo
      endif
   else
      if (fullFlag == 0) then

         ! Initialize the current index for packing the valeVale matrix.
         currentIndex = 0

         do i = 1, valeDim
            do j = 1, i

               ! Compute the result.
               valeVale(j,i) = valeVale(j,i) + sum( &
                     & valeCore(1:coreDim,j) * coreVale(1:coreDim,i))

               ! Increment the array index for packing the valeVale matrix.
               currentIndex = currentIndex + 1

               ! Pack it.
               packedValeVale(1,currentIndex) =  real(valeVale(j,i),double)
               packedValeVale(2,currentIndex) = aimag(valeVale(j,i))

               ! Check for negligable components and reduce them to 0.
               if (abs(packedValeVale(1,currentIndex)) < smallThresh10) then
                  packedValeVale(1,currentIndex) = 0.0_double
               endif
               if (abs(packedValeVale(2,currentIndex)) < smallThresh10) then
                  packedValeVale(2,currentIndex) = 0.0_double
               endif
            enddo
         enddo
!do i = 1, valeDim
!do j = 1, valeDim
!valeVale(j,i) = valeVale(i,j)
!if (i > 36) then
!write (30,*) "j,i,vv(j,i)",j,i,valeVale(j,i)
!endif
!enddo
!enddo
      else
         ! Full storage, and not assuming Hermitian
         do i = 1, valeDim
            do j = 1, valeDim
               valeVale(j,i) = valevale(j,i) + sum( &
                     & valeCore(1:coreDim,j) * coreVale(1:coreDim,i))
            enddo
         enddo
      endif
   endif
end subroutine makeValeVale


! Remove the core states from one k-point overlap matrix (the
!   "k-overlap" of DESIGN 15.3), for one filing kpoint and one
!   reciprocal axis. This is the two-kpoint projection of DESIGN 15.7
!   (PSEUDOCODE 41.6).
!
! The k-overlap is the matrix of the operator exp(-i b.r) between a
!   Bloch sum at one kpoint (the bra, at the predecessor kpoint k') and
!   a Bloch sum at the next kpoint along a string (the ket, at k).
!   Imago's valence functions are made orthogonal to the core states
!   separately at every kpoint,
!
!!    v'_nu(k) = v_nu(k) - sum over core c of  c(k) * O(k)_(c,nu)
!
!   where O(k) is the core-valence overlap coreValeOL at that kpoint.
!   Substituting that on both sides of the matrix element, with the bra
!   at k' and the ket at k, gives four terms:
!
!!    T = U^vv - O(k')^H U^cv - U^vc O(k) + O(k')^H U^cc O(k)
!
!   Here U^vv, U^cv, U^vc and U^cc are the valence-valence,
!   core-valence, valence-core and core-core blocks of the k-overlap
!   between the UNprojected Bloch sums, and ^H is the conjugate
!   transpose. The bra carries O(k') and the ket carries O(k): they are
!   two different matrices, which is the whole difference between this
!   routine and the one-kpoint routines above.
!
! The four terms are grouped so that only three matrix products are
!   needed:
!
!!    T = U^vv - U^vc O(k) - O(k')^H ( U^cv - U^cc O(k) )
!
! Nothing here may assume a Hermitian matrix. The k-overlap is not
!   Hermitian, so U^vc is NOT the conjugate transpose of U^cv, and
!   every product is a general complex product (zgemm). Also, no small
!   element is set to zero: the quantity wanted from this matrix in the
!   end is the PHASE of a determinant, and discarding small real or
!   imaginary parts would alter phases.
subroutine projectKOverlap (valeDim,coreDim,valeVale,coreVale,valeCore,&
      & coreCore,coreValeOLKet,coreValeOLBra)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary interface.
   use zgemmInterface

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters. On entry valeVale holds U^vv; on exit it
   !   holds the projected matrix T. Its rows belong to the bra (the
   !   predecessor kpoint) and its columns to the ket (the filing
   !   kpoint). The other arrays are not changed.
   integer, intent(in) :: valeDim
   integer, intent(in) :: coreDim
   complex (kind=double), dimension (valeDim,valeDim), &
         & intent(inout) :: valeVale                         ! U^vv, then T
   complex (kind=double), dimension (coreDim,valeDim), &
         & intent(in) :: coreVale                            ! U^cv
   complex (kind=double), dimension (valeDim,coreDim), &
         & intent(in) :: valeCore                            ! U^vc
   complex (kind=double), dimension (coreDim,coreDim), &
         & intent(in) :: coreCore                            ! U^cc
   complex (kind=double), dimension (coreDim,valeDim), &
         & intent(in) :: coreValeOLKet     ! O(k),  the filing kpoint.
   complex (kind=double), dimension (coreDim,valeDim), &
         & intent(in) :: coreValeOLBra     ! O(k'), its predecessor.

   ! Define local variables.
   complex (kind=double), allocatable, dimension (:,:) :: coreValeWork
   complex (kind=double) :: plusOne, minusOne

   plusOne  = cmplx( 1.0_double,0.0_double,double)
   minusOne = cmplx(-1.0_double,0.0_double,double)

   ! Form the bracketed quantity ( U^cv - U^cc O(k) ) in a work array.
   !   It has the shape of a core-valence block.
   allocate (coreValeWork(coreDim,valeDim))
   coreValeWork(:,:) = coreVale(:,:)
   call zgemm ('N','N',coreDim,valeDim,coreDim,minusOne,coreCore,coreDim,&
         & coreValeOLKet,coreDim,plusOne,coreValeWork,coreDim)

   ! Subtract U^vc O(k): the correction for the core content of the ket.
   call zgemm ('N','N',valeDim,valeDim,coreDim,minusOne,valeCore,valeDim,&
         & coreValeOLKet,coreDim,plusOne,valeVale,valeDim)

   ! Subtract O(k')^H times the work array: the correction for the core
   !   content of the bra. The 'C' asks zgemm for the conjugate
   !   transpose of its first matrix, which is the bra's O(k').
   call zgemm ('C','N',valeDim,valeDim,coreDim,minusOne,coreValeOLBra,&
         & coreDim,coreValeWork,coreDim,plusOne,valeVale,valeDim)

   deallocate (coreValeWork)

end subroutine projectKOverlap

#else

subroutine valeCoreCoreValeOLGamma (valeDim,coreDim,valeValeOLGamma,&
      & coreValeOLGamma)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary interface.
   use dsyrkInterface

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters
   integer :: valeDim
   integer :: coreDim
   real (kind=double), dimension (valeDim,valeDim) :: valeValeOLGamma
   real (kind=double), dimension (coreDim,valeDim) :: coreValeOLGamma

   call dsyrk('U','C',valeDim,coreDim,-2.0_double,coreValeOLGamma,coreDim,&
         & 1.0_double,valeValeOLGamma,valeDim)

!   valeValeOLGamma = valeValeOLGamma - 2.0_double * matmul(transpose( &
!         & coreValeOLGamma),coreValeOLGamma)

end subroutine valeCoreCoreValeOLGamma



subroutine valeCoreCoreValeGamma (valeDim,coreDim,valeValeGamma,&
      & coreValeGamma,coreValeOLGamma,fullFlag)

   ! Import the necessary modules
   use O_Kinds

   ! Import the necessary interface.
   use dsyr2kInterface

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters
   integer :: valeDim
   integer :: coreDim
   real (kind=double), dimension (valeDim,valeDim) :: valeValeGamma
   real (kind=double), dimension (coreDim,valeDim) :: coreValeGamma
   real (kind=double), dimension (coreDim,valeDim) :: coreValeOLGamma
   integer :: fullFlag

   if (fullFlag == 0) then
      call dsyr2k('U','C',valeDim,coreDim,-1.0_double,coreValeOLGamma,coreDim,&
            & coreValeGamma,coreDim,1.0_double,valeValeGamma,valeDim)
   else
      valeValeGamma = valeValeGamma - matmul(transpose(coreValeOLGamma),&
            & coreValeGamma) - matmul(transpose(coreValeGamma),coreValeOLGamma)
   endif

end subroutine valeCoreCoreValeGamma



subroutine coreValeCoreCoreGamma (valeDim,coreDim,valeCoreGamma,&
      & coreValeGamma,coreCoreGamma)

   ! Import the necessary modules
   use O_Kinds

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters
   integer :: valeDim
   integer :: coreDim
   real (kind=double), dimension (coreDim,valeDim) :: valeCoreGamma !Transposed
   real (kind=double), dimension (coreDim,valeDim) :: coreValeGamma
   real (kind=double), dimension (coreDim,coreDim) :: coreCoreGamma

   ! Define local loop variables
   integer :: i,j

!   valeCoreGamma = matmul(transpose(coreValeGamma),coreCoreGamma)

   do i = 1,coreDim
      do j = 1, valeDim
         valeCoreGamma(i,j) = sum(coreValeGamma(1:coreDim,j) * &
              & coreCoreGamma(1:coreDim,i))
      enddo
   enddo

end subroutine coreValeCoreCoreGamma



subroutine makeValeValeGamma (valeDim,coreDim,packedValeDim,valeCoreGamma,&
      & coreValeGamma,valeValeGamma,packedValeVale,storeFlag,fullFlag)

   ! Import the necessary modules
   use O_Kinds

   ! Make sure no variables are accidently declared
   implicit none

   ! Define passed parameters
   integer :: valeDim
   integer :: coreDim
   integer :: packedValeDim
   real (kind=double), dimension (coreDim,valeDim) :: valeCoreGamma !Transposed
   real (kind=double), dimension (coreDim,valeDim) :: coreValeGamma
   real (kind=double), dimension (valeDim,valeDim) :: valeValeGamma
   real (kind=double), dimension (1,packedValeDim * &
         & (packedValeDim+1)/2) :: packedValeVale
   integer :: storeFlag
   integer :: fullFlag

   ! Define local loop control
   integer :: i,j
   integer :: currentIndex

   ! Define the small threshhold for eliminating resultant values
   real (kind=double) :: smallThresh10
   smallThresh10 = real(1.0D-10,double)

   if (storeFlag == 0) then
      if (fullFlag == 0) then
         do i = 1, valeDim
            do j = 1, i
               valeValeGamma(j,i) = valeValeGamma(j,i) + sum( &
                     & valeCoreGamma(1:coreDim,j) * coreValeGamma(1:coreDim,i))
            enddo
         enddo
      else
         ! Full storage, but assuming Hermitian
         do i = 1, valeDim
            do j = 1, i
               valeValeGamma(j,i) = valeValeGamma(j,i) + sum( &
                     & valeCoreGamma(1:coreDim,j) * coreValeGamma(1:coreDim,i))
               valeValeGamma(i,j) = valeValeGamma(j,i)
            enddo
         enddo
      endif
   else
      if (fullFlag == 0) then

         ! Initialize the current index for packing the valeVale matrix.
         currentIndex = 0

         do i = 1, valeDim
            do j = 1, i

               ! Increment the array index for packing the valeVale matrix.
               currentIndex = currentIndex + 1

               ! Compute the result.
               valeValeGamma(j,i) = valeValeGamma(j,i) + sum( &
                     & valeCoreGamma(1:coreDim,j) * coreValeGamma(1:coreDim,i))

               ! Pack it.
               packedValeVale(1,currentIndex) = valeValeGamma(j,i)

               ! Check for negligable components and reduce them to 0.
               if (abs(packedValeVale(1,currentIndex)) < smallThresh10) then
                  packedValeVale(1,currentIndex) = 0.0_double
               endif
            enddo
         enddo
      else
         ! Full storage, and not assuming Hermitian
         do i = 1, valeDim
            do j = 1, valeDim
               valeValeGamma(j,i) = valeValeGamma(j,i) + sum( &
                     & valeCoreGamma(1:coreDim,j) * coreValeGamma(1:coreDim,i))
            enddo
         enddo
      endif
   endif
end subroutine makeValeValeGamma

#endif

end module O_Orthogonalization
