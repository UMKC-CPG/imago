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

   ! THE ROUNDING OF THE STORED MATRICES (DESIGN 48).
   !
   ! When makeValeVale and makeValeValeGamma have copied a finished matrix
   !   into the packed list that is written to the HDF5 file, every element
   !   of the list is rounded to the nearest multiple of storedElementStep
   !   (for a complex matrix the real and the imaginary part separately). An
   !   element below half a step becomes exactly zero; an element of
   !   magnitude 1 or more is not changed at all.
   !
   ! WHAT IT IS FOR. Compression of the file, and nothing else. It works in
   !   two ways. (1) Many elements are zero by the symmetry of the structure,
   !   or are between functions too far apart to overlap, and the
   !   computation leaves rounding noise of about 1e-17 in their place: a
   !   different meaningless number in each. Noise does not compress, and a
   !   run of exact zeros compresses to almost nothing. Roughly half of the
   !   elements of a typical matrix are of this kind. (2) Most of the other
   !   elements are small, and the computer keeps sixteen significant digits
   !   of a number whatever its size, so an element of 1e-6 is held with
   !   digits down to 1e-22. Those digits carry nothing: the element is
   !   uncertain at about 1e-16 already, and it is only ever added into
   !   matrices whose elements are of ordinary size. Rounded away, they
   !   become zeros that compress. The method does not need the rounding and
   !   nothing that reads the matrices relies on it.
   !
   ! WHY THE STEP IS A POWER OF TWO. A real number is held in binary. A
   !   multiple of 2**(-53) has zeros in every binary digit below that
   !   place, and those zeros are what the compression removes. A multiple
   !   of the decimal number 1e-16 has no such zeros and would compress no
   !   better than the element it replaced. For the same reason the two
   !   multiplications that do the rounding are exact.
   !
   ! WHY THE STEP MUST BE THIS SMALL. A stored matrix is used multiplied by
   !   a coefficient: the matrix of one Gaussian of the fitted potential is
   !   multiplied by that Gaussian's coefficient when the Hamiltonian is
   !   assembled. The error that the rounding can put into an element of the
   !   Hamiltonian is therefore half the step TIMES the coefficients, and
   !   some of those are very large. The sharpest Gaussians of the potential
   !   have small integrals (a narrow function fills almost no volume) and,
   !   in a scalar relativistic calculation, carry the Darwin correction
   !   with large coefficients. An earlier form of this step stored every
   !   element below 1e-10 as zero. That emptied most of the matrix of such
   !   a Gaussian although its elements were far above the noise; the total
   !   energy of scalar relativistic gold was wrong by 48 hartree, while
   !   calculations that are not relativistic showed nothing in eight
   !   decimals. With the step below, every result agrees with a run that
   !   stores the elements as computed.
   !
   ! Do not make the step coarser to make a file smaller without repeating
   !   the measurement recorded in DESIGN 48.3. The step is close to the
   !   default of the input's cutoff for negligible products of Gaussians
   !   (1e-16), but it is a fixed number of its own and is not read from the
   !   input.
   !
   !! storedElementStep   The step: 2**(-53), about 1.11e-16.
   !! stepsPerUnit        Its reciprocal, 2**53, exact.
   real (kind=double), parameter :: storedElementStep = 2.0_double**(-53)
   real (kind=double), parameter :: stepsPerUnit = 2.0_double**53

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

subroutine valeCoreCoreVale (valeDim,coreDim,valeVale,coreVale,coreValeOL)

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

   ! A Hermitian rank-2k update of the upper triangle:
   !   valeVale = valeVale - coreValeOL^H coreVale - coreVale^H coreValeOL
   call zher2k('U','C',valeDim,coreDim,(-1.0_double,0.0_double),&
         & coreValeOL,coreDim,coreVale,coreDim,1.0_double,valeVale,valeDim)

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
      & valeVale,packedValeVale,storeFlag)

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

   ! Define loop control variables
   integer :: i,j
   integer :: currentIndex


   ! Only the upper triangle is computed. Every matrix this routine
   !   serves is Hermitian, so the lower triangle carries no further
   !   information.
   if (storeFlag == 0) then
      do i = 1, valeDim
         do j = 1, i
            valeVale(j,i) = valevale(j,i) + sum( &
                  & valeCore(1:coreDim,j) * coreVale(1:coreDim,i))
         enddo
      enddo
   else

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
         enddo
      enddo

      ! Round every real and every imaginary part of the packed list to the
      !   nearest multiple of storedElementStep, so that the file compresses
      !   (see the head of the module). anint returns a real number, so a
      !   large element does not pass through an integer. valeVale itself
      !   keeps its computed values.
      packedValeVale(:,1:currentIndex) = storedElementStep * &
            & anint(packedValeVale(:,1:currentIndex) * stepsPerUnit)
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
      & coreValeGamma,coreValeOLGamma)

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

   ! A symmetric rank-2k update of the upper triangle.
   call dsyr2k('U','C',valeDim,coreDim,-1.0_double,coreValeOLGamma,coreDim,&
         & coreValeGamma,coreDim,1.0_double,valeValeGamma,valeDim)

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
      & coreValeGamma,valeValeGamma,packedValeVale,storeFlag)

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

   ! Define local loop control
   integer :: i,j
   integer :: currentIndex

   if (storeFlag == 0) then
      do i = 1, valeDim
         do j = 1, i
            valeValeGamma(j,i) = valeValeGamma(j,i) + sum( &
                  & valeCoreGamma(1:coreDim,j) * coreValeGamma(1:coreDim,i))
         enddo
      enddo
   else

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
         enddo
      enddo

      ! Round every element of the packed list to the nearest multiple of
      !   storedElementStep, so that the file compresses (see the head of
      !   the module). anint returns a real number, so a large element does
      !   not pass through an integer. valeValeGamma itself keeps its
      !   computed values.
      packedValeVale(:,1:currentIndex) = storedElementStep * &
            & anint(packedValeVale(:,1:currentIndex) * stepsPerUnit)
   endif
end subroutine makeValeValeGamma

#endif

end module O_Orthogonalization
