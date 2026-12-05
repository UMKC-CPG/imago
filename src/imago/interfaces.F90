!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_LAPACKParameters

   ! Make sure nothing funny is declared.
   implicit none

   ! The optimal blocksize; if this value is 1, an unblocked
   !   algorithm will give the best performance
   integer :: blockSize

   contains

subroutine setBlockSize(arrayDim)

   ! Make sure nothing funny is declared.
   implicit none

   ! Define passed parameters.
   integer :: arrayDim

   interface
      integer function ilaenv (ISPEC,NAME,OPTS,N1,N2,N3,N4)
         use O_Kinds
         integer       :: ISPEC
         character*(*) :: NAME
         character*(*) :: OPTS
         integer       :: N1
         integer       :: N2
         integer       :: N3
         integer       :: N4
      end function ilaenv
   end interface

#ifndef GAMMA
   blockSize = (ilaenv (1,'zhetrd','U',arrayDim,arrayDim,-1,-1)+1) * arrayDim
#else
   blockSize = (ilaenv (1,'dsytrd','U',arrayDim,arrayDim,-1,-1)+2) * arrayDim
#endif


end subroutine setBlockSize

end module O_LAPACKParameters




module O_LAPACKZHEGV

   ! Make sure nothing funny is declared by accident.
   implicit none

   interface
      subroutine zhegv (ITYPE,JOBZ,UPLO,N,A,LDA,B,LDB,W,WORK,LWORK,RWORK,INFO)
         use O_Kinds      
         integer     :: LWORK
         integer     :: ITYPE   
         character*1 :: JOBZ
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         integer     :: LDB
         complex     (kind=double), dimension (LDA,N) :: A
         complex     (kind=double), dimension (LDB,N) :: B
         real        (kind=double), dimension (N) :: W
         complex     (kind=double), dimension (LWORK) :: WORK
         real        (kind=double), dimension (3*N-2) :: RWORK
         integer     :: INFO
      end subroutine zhegv

      ! The 1-norm (largest column sum of magnitudes) of a Hermitian
      !   matrix of which only the triangle named by UPLO is stored.
      function zlanhe (NORM,UPLO,N,A,LDA,WORK)
         use O_Kinds
         real (kind=double) :: zlanhe
         character*1 :: NORM
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         complex     (kind=double), dimension (LDA,N) :: A
         real        (kind=double), dimension (N) :: WORK
      end function zlanhe

      ! The Cholesky factoring A = U^H U of a Hermitian positive
      !   definite matrix. INFO > 0 names the leading minor that is
      !   not positive definite.
      subroutine zpotrf (UPLO,N,A,LDA,INFO)
         use O_Kinds
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         complex     (kind=double), dimension (LDA,N) :: A
         integer     :: INFO
      end subroutine zpotrf

      ! The estimate of the reciprocal condition number (in the
      !   1-norm) of a Hermitian positive definite matrix, from its
      !   Cholesky factor in A and the 1-norm ANORM of the matrix
      !   before it was factored.
      subroutine zpocon (UPLO,N,A,LDA,ANORM,RCOND,WORK,RWORK,INFO)
         use O_Kinds
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         complex     (kind=double), dimension (LDA,N) :: A
         real        (kind=double) :: ANORM
         real        (kind=double) :: RCOND
         complex     (kind=double), dimension (2*N) :: WORK
         real        (kind=double), dimension (N) :: RWORK
         integer     :: INFO
      end subroutine zpocon
   end interface

   contains

! Solve the generalized eigenproblem A c = E B c for a Hermitian A
!   (the Hamiltonian) and a Hermitian positive definite B (the overlap
!   of the valence functions after the core has been orthogonalized
!   out), and measure on the way how close B is to singular.
!
! LAPACK begins the solution by factoring B = U^H U and leaves U in
!   the array B was passed in. That factor is exactly what is needed
!   to estimate the reciprocal condition number of B,
!
!!   overlapRcond = 1 / ( ||B||_1 * ||B^(-1)||_1 )
!
!   which is 1 for a perfectly conditioned matrix and falls toward
!   the rounding unit (about 1e-16) as the basis functions approach
!   linear dependence. A solution loses about log10(1/overlapRcond)
!   of its sixteen digits. The estimate costs two operations of order
!   N^2 beside a solve of order N^3, so it is made on every call
!   (DESIGN 21.3, PSEUDOCODE 47.3). The product
!   overlapRcond * overlapNorm bounds the smallest eigenvalue of B
!   from below, and sqrt(N) times it bounds it from above.
!
! On return: the leading resultDim columns of A are the eigenvectors,
!   eigenValues holds the lowest resultDim eigenvalues, and the upper
!   triangle of B holds the factor U (B itself is destroyed).
!   kPointIndex is used only to say which k-point failed.
subroutine solveZHEGV(N,resultDim,A,B,eigenValues,kPointIndex,&
      & overlapNorm,overlapRcond)

   ! Use necessary modules.
   use O_Kinds
   use O_LAPACKParameters, only: blockSize
   use O_MPI, only: stopMPI

   ! Make sure no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer, intent(IN) :: N
   integer, intent(IN) :: resultDim
   complex (kind=double), dimension (N,N), intent(INOUT) :: A
   complex (kind=double), dimension (N,N), intent(INOUT) :: B
   real    (kind=double), dimension (resultDim) , intent(OUT)   :: eigenValues
   integer, intent(IN) :: kPointIndex
   real    (kind=double), intent(OUT) :: overlapNorm
   real    (kind=double), intent(OUT) :: overlapRcond

   ! Define local variables.
   integer :: lwork !LAPACK
   integer :: info  !LAPACK
   real    (kind=double), allocatable, dimension (:)   :: rwork     !LAPACK
   complex (kind=double), allocatable, dimension (:)   :: work      !LAPACK
   real    (kind=double), allocatable, dimension (:)   :: tempLambda
   real    (kind=double), allocatable, dimension (:)   :: normWork
   complex (kind=double), allocatable, dimension (:)   :: rcondWork
   character (len=200) :: message

   ! Get the optimal block size.
   lwork = blockSize

   ! Allocate space for temporary work
   allocate (work (lwork))
   allocate (rwork (3 * N - 2))
   allocate (tempLambda (N))
   allocate (normWork (N))
   allocate (rcondWork (2 * N))

   ! The 1-norm of the overlap must be taken now: the solver is about
   !   to replace the overlap with its factor. Only the upper triangle
   !   is read, which is all that the callers fill.
   overlapNorm = zlanhe ('1','U',N,B(:,:),N,normWork)

   call zhegv (1,'V','U',N,A(:,:),N,B(:,:),N,tempLambda,work,lwork,rwork,info)

   ! A code above N says that the factoring of the overlap itself
   !   failed: the overlap is not positive definite to working
   !   accuracy, which for a basis of atomic functions means that some
   !   combination of them is numerically zero at this k-point. Say
   !   that in words, because it is the failure a user can act on (by
   !   removing the most diffuse functions from the basis).
   if (info > N) then
      write (message,fmt="(a,i0,a,i0,a,i0,a)") &
            & 'The overlap matrix at k-point ',kPointIndex,&
            & ' is not positive definite (leading minor of order ',&
            & info-N,' of ',N,&
            & '). The basis is linearly dependent there.'
      call stopMPI (trim(message))
   elseif (info /= 0) then
      write (message,fmt="(a,i0,a,i0,a)") 'ZHEGV failed at k-point ',&
            & kPointIndex,' with error code ',info,'.'
      call stopMPI (trim(message))
   endif

   ! Estimate the reciprocal condition number of the overlap from the
   !   factor that the solver left in the upper triangle of B.
   call zpocon ('U',N,B(:,:),N,overlapNorm,overlapRcond,rcondWork,&
         & normWork,info)
   if (info /= 0) then
      write (message,fmt="(a,i0,a,i0,a)") 'ZPOCON failed at k-point ',&
            & kPointIndex,' with error code ',info,'.'
      call stopMPI (trim(message))
   endif

   ! Copy the result from the temp array.
   eigenValues(:resultDim) = tempLambda(:resultDim)

   ! Deallocate unnecessary arrays and matrices.
   deallocate (tempLambda)
   deallocate (work)
   deallocate (rwork)
   deallocate (normWork)
   deallocate (rcondWork)

end subroutine solveZHEGV


! Estimate the reciprocal condition number of an overlap matrix that
!   has NOT been through solveZHEGV, by factoring it here. This serves
!   the one solve that LAPACK does not make: the collective ELPA solve
!   at a single k-point, after which root still holds the whole
!   overlap but no factor of it (DESIGN 21.4, PSEUDOCODE 47.4).
!
! The factoring is serial and of order N^3 / 3, so unlike the estimate
!   inside solveZHEGV this is not free, and the caller makes it only
!   when the number has been asked for.
!
! B is destroyed (its upper triangle becomes the factor). A matrix
!   that is not positive definite to working accuracy is reported as
!   singular (overlapRcond = 0) and does not stop the run: the solve
!   that matters has already succeeded by the time this is called.
subroutine estimateOverlapRcond(N,B,overlapNorm,overlapRcond)

   ! Use necessary modules.
   use O_Kinds
   use O_MPI, only: stopMPI

   ! Make sure no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer, intent(IN) :: N
   complex (kind=double), dimension (N,N), intent(INOUT) :: B
   real    (kind=double), intent(OUT) :: overlapNorm
   real    (kind=double), intent(OUT) :: overlapRcond

   ! Define local variables.
   integer :: info  !LAPACK
   real    (kind=double), allocatable, dimension (:)   :: normWork
   complex (kind=double), allocatable, dimension (:)   :: rcondWork
   character (len=200) :: message

   allocate (normWork (N))
   allocate (rcondWork (2 * N))

   ! The norm first, because the factoring overwrites the matrix.
   overlapNorm = zlanhe ('1','U',N,B(:,:),N,normWork)

   call zpotrf ('U',N,B(:,:),N,info)
   if (info > 0) then
      overlapRcond = 0.0_double
   elseif (info < 0) then
      write (message,fmt="(a,i0,a)") &
            & 'ZPOTRF was given a malformed argument (',info,').'
      call stopMPI (trim(message))
   else
      call zpocon ('U',N,B(:,:),N,overlapNorm,overlapRcond,rcondWork,&
            & normWork,info)
      if (info /= 0) then
         write (message,fmt="(a,i0,a)") &
               & 'ZPOCON failed with error code ',info,'.'
         call stopMPI (trim(message))
      endif
   endif

   deallocate (normWork)
   deallocate (rcondWork)

end subroutine estimateOverlapRcond

end module O_LAPACKZHEGV




module O_LAPACKDSYGV

   ! Make sure nothing funny is declared by accident.
   implicit none

   interface
      subroutine dsygv (ITYPE,JOBZ,UPLO,N,A,LDA,B,LDB,W,WORK,LWORK,INFO)
         use O_Kinds
         integer     :: LWORK
         integer     :: ITYPE
         character*1 :: JOBZ
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         integer     :: LDB
         real        (kind=double), dimension (LDA,N) :: A
         real        (kind=double), dimension (LDB,N) :: B
         real        (kind=double), dimension (N) :: W
         real        (kind=double), dimension (LWORK) :: WORK
         integer     :: INFO
      end subroutine dsygv

      ! The 1-norm (largest column sum of magnitudes) of a symmetric
      !   matrix of which only the triangle named by UPLO is stored.
      function dlansy (NORM,UPLO,N,A,LDA,WORK)
         use O_Kinds
         real (kind=double) :: dlansy
         character*1 :: NORM
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         real        (kind=double), dimension (LDA,N) :: A
         real        (kind=double), dimension (N) :: WORK
      end function dlansy

      ! The Cholesky factoring A = U^T U of a symmetric positive
      !   definite matrix. INFO > 0 names the leading minor that is
      !   not positive definite.
      subroutine dpotrf (UPLO,N,A,LDA,INFO)
         use O_Kinds
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         real        (kind=double), dimension (LDA,N) :: A
         integer     :: INFO
      end subroutine dpotrf

      ! The estimate of the reciprocal condition number (in the
      !   1-norm) of a symmetric positive definite matrix, from its
      !   Cholesky factor in A and the 1-norm ANORM of the matrix
      !   before it was factored.
      subroutine dpocon (UPLO,N,A,LDA,ANORM,RCOND,WORK,IWORK,INFO)
         use O_Kinds
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         real        (kind=double), dimension (LDA,N) :: A
         real        (kind=double) :: ANORM
         real        (kind=double) :: RCOND
         real        (kind=double), dimension (3*N) :: WORK
         integer, dimension (N) :: IWORK
         integer     :: INFO
      end subroutine dpocon
   end interface

   contains

! The real-arithmetic twin of solveZHEGV, for a calculation at the
!   gamma k-point only, where the Hamiltonian and overlap are real
!   symmetric. See solveZHEGV in this file for what is measured and
!   why; everything said there holds here with the transpose in place
!   of the Hermitian conjugate (DESIGN 21.3, PSEUDOCODE 47.3).
!
! On return: the leading numStates columns of valeValeGamma are the
!   eigenvectors, eigenValues holds the lowest numStates eigenvalues,
!   and the upper triangle of valeValeOLGamma holds the Cholesky
!   factor of the overlap (the overlap itself is destroyed).
!   kPointIndex is used only to say which k-point failed.
subroutine solveDSYGV(valeDim,numStates,valeValeGamma,valeValeOLGamma,&
      & eigenValues,kPointIndex,overlapNorm,overlapRcond)

   ! Use necessary modules.
   use O_Kinds
   use O_LAPACKParameters, only: blockSize
   use O_MPI, only: stopMPI

   ! Make sure no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer :: valeDim
   integer :: numStates
   real (kind=double), dimension (valeDim,valeDim), intent(INOUT) :: &
         & valeValeGamma
   real (kind=double), dimension (valeDim,valeDim), intent(INOUT) :: &
         & valeValeOLGamma
   real (kind=double), dimension (valeDim)        , intent(OUT)   :: &
         & eigenValues
   integer, intent(IN) :: kPointIndex
   real (kind=double), intent(OUT) :: overlapNorm
   real (kind=double), intent(OUT) :: overlapRcond

   ! Define local variables.
   integer :: lwork !LAPACK
   integer :: info  !LAPACK
   real    (kind=double), allocatable, dimension (:)   :: workGamma !LAPACK
   real    (kind=double), allocatable, dimension (:)   :: tempEigenValues
   real    (kind=double), allocatable, dimension (:)   :: rcondWork
   integer, allocatable, dimension (:) :: rcondIntWork
   character (len=200) :: message

   ! Get the optimal block size.
   lwork = blockSize

   ! Allocate space for temporary work.
   allocate (workGamma (lwork))
   allocate (tempEigenValues (valeDim))
   allocate (rcondWork (3 * valeDim))
   allocate (rcondIntWork (valeDim))

   ! The 1-norm of the overlap must be taken now: the solver is about
   !   to replace the overlap with its factor. Only the upper triangle
   !   is read, which is all that the callers fill.
   overlapNorm = dlansy ('1','U',valeDim,valeValeOLGamma(:,:),valeDim,&
         & rcondWork)

   call dsygv (1,'V','U',valeDim,valeValeGamma(:,:),valeDim,&
         & valeValeOLGamma(:,:),valeDim,tempEigenValues,workGamma,lwork,info)

   ! A code above valeDim says that the factoring of the overlap itself
   !   failed: the basis is linearly dependent to working accuracy.
   if (info > valeDim) then
      write (message,fmt="(a,i0,a,i0,a,i0,a)") &
            & 'The overlap matrix at k-point ',kPointIndex,&
            & ' is not positive definite (leading minor of order ',&
            & info-valeDim,' of ',valeDim,&
            & '). The basis is linearly dependent there.'
      call stopMPI (trim(message))
   elseif (info /= 0) then
      write (message,fmt="(a,i0,a,i0,a)") 'DSYGV failed at k-point ',&
            & kPointIndex,' with error code ',info,'.'
      call stopMPI (trim(message))
   endif

   ! Estimate the reciprocal condition number of the overlap from the
   !   factor that the solver left in its upper triangle.
   call dpocon ('U',valeDim,valeValeOLGamma(:,:),valeDim,overlapNorm,&
         & overlapRcond,rcondWork,rcondIntWork,info)
   if (info /= 0) then
      write (message,fmt="(a,i0,a,i0,a)") 'DPOCON failed at k-point ',&
            & kPointIndex,' with error code ',info,'.'
      call stopMPI (trim(message))
   endif

   ! Copy the result from the temp array.
   eigenValues(:numStates) = tempEigenValues(:numStates)

   ! Deallocate unnecessary arrays and matrices.
   deallocate (workGamma)
   deallocate (tempEigenValues)
   deallocate (rcondWork)
   deallocate (rcondIntWork)

end subroutine solveDSYGV


! The real-arithmetic twin of estimateOverlapRcond in O_LAPACKZHEGV:
!   the estimate for an overlap matrix that has not been through
!   solveDSYGV, made by factoring it here (DESIGN 21.4, PSEUDOCODE
!   47.4). The overlap is destroyed. A matrix that is not positive
!   definite to working accuracy is reported as singular
!   (overlapRcond = 0) and does not stop the run.
subroutine estimateOverlapRcond(valeDim,valeValeOLGamma,overlapNorm,&
      & overlapRcond)

   ! Use necessary modules.
   use O_Kinds
   use O_MPI, only: stopMPI

   ! Make sure no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer, intent(IN) :: valeDim
   real (kind=double), dimension (valeDim,valeDim), intent(INOUT) :: &
         & valeValeOLGamma
   real (kind=double), intent(OUT) :: overlapNorm
   real (kind=double), intent(OUT) :: overlapRcond

   ! Define local variables.
   integer :: info  !LAPACK
   real    (kind=double), allocatable, dimension (:)   :: rcondWork
   integer, allocatable, dimension (:) :: rcondIntWork
   character (len=200) :: message

   allocate (rcondWork (3 * valeDim))
   allocate (rcondIntWork (valeDim))

   ! The norm first, because the factoring overwrites the matrix.
   overlapNorm = dlansy ('1','U',valeDim,valeValeOLGamma(:,:),valeDim,&
         & rcondWork)

   call dpotrf ('U',valeDim,valeValeOLGamma(:,:),valeDim,info)
   if (info > 0) then
      overlapRcond = 0.0_double
   elseif (info < 0) then
      write (message,fmt="(a,i0,a)") &
            & 'DPOTRF was given a malformed argument (',info,').'
      call stopMPI (trim(message))
   else
      call dpocon ('U',valeDim,valeValeOLGamma(:,:),valeDim,overlapNorm,&
            & overlapRcond,rcondWork,rcondIntWork,info)
      if (info /= 0) then
         write (message,fmt="(a,i0,a)") &
               & 'DPOCON failed with error code ',info,'.'
         call stopMPI (trim(message))
      endif
   endif

   deallocate (rcondWork)
   deallocate (rcondIntWork)

end subroutine estimateOverlapRcond

end module O_LAPACKDSYGV



module O_LAPACKDPOSVX
   interface
      subroutine dposvx(FACT,UPLO,N,NRHS,A,LDA,AF,LDAF,EQUED,S,B,LDB,X,&
         & LDX,RCOND,FERR,BERR,WORK,IWORK,INFO)
         use O_Kinds
         character*1 :: FACT
         character*1 :: UPLO
         integer :: N
         integer :: NRHS
         integer :: LDA
         integer :: LDAF
         integer :: LDB
         integer :: LDX
         real (kind=double), dimension (LDA,N) :: A
         real (kind=double), dimension (LDAF,N) :: AF
         character*1 :: EQUED
         real (kind=double), dimension (N) :: S
         real (kind=double), dimension (LDB,NRHS) :: B
         real (kind=double), dimension (LDX,NRHS) :: X
         real (kind=double) :: RCOND
         real (kind=double), dimension (NRHS) :: FERR
         real (kind=double), dimension (NRHS) :: BERR
         real (kind=double), dimension (3*N) :: WORK
         integer, dimension (N) :: IWORK
         integer :: INFO
      end subroutine dposvx
   end interface

   contains

subroutine solveDPOSVX (N, NRHS, A, LD, B, INFO)

   ! Use necessary modules.
   use O_Kinds

   ! Make sure no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer, intent(IN) :: N
   integer, intent(IN) :: NRHS
   integer, intent(IN) :: LD
   integer, intent(OUT) :: INFO
   real (kind=double), dimension (LD,N), intent(IN)  :: A
   real (kind=double), dimension (LD,NRHS), intent(INOUT)  :: B

   ! Define local variables.
   character*1 :: equilibrated
   real (kind=double) :: conditionNumber
   real (kind=double), allocatable, dimension (:) :: scaleFactor
   real (kind=double), allocatable, dimension (:) :: forwardError
   real (kind=double), allocatable, dimension (:) :: backwardError
   real (kind=double), allocatable, dimension (:) :: realWorkSpace
   real (kind=double), allocatable, dimension (:,:) :: resultMatrix
   real (kind=double), allocatable, dimension (:,:) :: factor
   integer, allocatable, dimension (:) :: integerWorkSpace

   ! Allocate space to hold the working arrays.
   allocate (scaleFactor(N))
   allocate (forwardError(NRHS))
   allocate (backwardError(NRHS))
   allocate (realWorkSpace(3*N))
   allocate (resultMatrix(N,NRHS))
   allocate (factor (LD,LD))
   allocate (integerWorkSpace(N))

   call dposvx('E','U',N,NRHS,A,LD,factor,LD,equilibrated,scaleFactor,B,LD,&
         & resultMatrix,LD,conditionNumber,forwardError,backwardError,&
         & realWorkSpace,integerWorkSpace,info)

!   if (info /= 0) then
!      write (20, *) 'dposvx failed. INFO= ', info
!      stop
!   endif

   ! Recover the solution into the given B matrix.
   B(:,:) = resultMatrix(:,:)

   ! Deallocate space for the working arrays.
   deallocate (scaleFactor)
   deallocate (forwardError)
   deallocate (backwardError)
   deallocate (realWorkSpace)
   deallocate (resultMatrix)
   deallocate (factor)
   deallocate (integerWorkSpace)

end subroutine solveDPOSVX

end module O_LAPACKDPOSVX



module O_LAPACKZGETRF

   ! Explicit interface for zgetrf, the LAPACK LU factorization of a
   !   general complex matrix (A = P*L*U with partial pivoting). Imago
   !   forms a determinant from the factors' diagonal (mtop.F90).
   !   Unlike the solver modules above, no wrapper subroutine is
   !   provided: zgetrf takes no work arrays and needs no sizing
   !   ceremony, so callers use the routine directly and this module
   !   exists purely so the compiler can check the call.
   interface
      subroutine zgetrf(M,N,A,LDA,IPIV,INFO)
         use O_Kinds
         integer :: M
         integer :: N
         integer :: LDA
         complex (kind=double), dimension (LDA,N) :: A
         integer, dimension (min(M,N)) :: IPIV
         integer :: INFO
      end subroutine zgetrf
   end interface
end module O_LAPACKZGETRF

module O_BLASZHER
   interface
      subroutine zher(UPLO,N,ALPHA,X,INCX,A,LDA)
         use O_Kinds
         character*1 :: UPLO
         integer :: N
         integer :: LDA
         real (kind=double) :: ALPHA
         complex (kind=double), dimension (N) :: X
         integer :: INCX
         complex (kind=double), dimension (LDA,N) :: A
      end subroutine zher
   end interface
end module O_BLASZHER

module O_BLASDSYR
   interface
      subroutine dsyr(UPLO,N,ALPHA,X,INCX,A,LDA)
         use O_Kinds
         character*1 :: UPLO
         integer :: N
         integer :: LDA
         real (kind=double) :: ALPHA
         real (kind=double), dimension (N) :: X
         integer :: INCX
         real (kind=double), dimension (LDA,N) :: A
      end subroutine dsyr
   end interface
end module O_BLASDSYR

module zherkInterface
   interface
      subroutine zherk (UPLO,TRANS,N,K,ALPHA,A,LDA,BETA,C,LDC)
         use O_Kinds
         character*1 :: UPLO
         character*1 :: TRANS
         integer :: N
         integer :: K
         integer :: LDA
         integer :: LDC
         real (kind=double) :: ALPHA
         ! A is LDA by K when TRANS is 'N' and LDA by N when it is 'C',
         !   so its second extent is left assumed; callers may then pass
         !   the first element of a column block (sequence association)
         !   as well as a whole array.
         complex (kind=double), dimension(LDA,*) :: A
         real (kind=double) :: BETA
         complex (kind=double), dimension(LDC,N) :: C
      end subroutine zherk
   end interface
end module zherkInterface

module zher2kInterface
   interface
      subroutine zher2k (UPLO,TRANS,N,K,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
         use O_Kinds
         character*1 :: UPLO
         character*1 :: TRANS
         integer :: N
         integer :: K
         integer :: LDA
         integer :: LDB
         integer :: LDC
         complex (kind=double) :: ALPHA
         complex (kind=double), dimension(LDA,N) :: A
         complex (kind=double), dimension(LDB,N) :: B
         real (kind=double) :: BETA
         complex (kind=double), dimension(LDC,N) :: C
      end subroutine zher2k
   end interface
end module zher2kInterface

module dsyrkInterface
   interface
      subroutine dsyrk (UPLO,TRANS,N,K,ALPHA,A,LDA,BETA,C,LDC)
         use O_Kinds
         character*1 :: UPLO
         character*1 :: TRANS
         integer :: N
         integer :: K
         integer :: LDA
         integer :: LDC
         real (kind=double) :: ALPHA
         ! A is LDA by K when TRANS is 'N' and LDA by N when it is 'T',
         !   so its second extent is left assumed (see zherk above).
         real (kind=double), dimension(LDA,*) :: A
         real (kind=double) :: BETA
         real (kind=double), dimension(LDC,N) :: C
      end subroutine dsyrk
   end interface
end module dsyrkInterface

module dsyr2kInterface
   interface
      subroutine dsyr2k (UPLO,TRANS,N,K,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
         use O_Kinds
         character*1 :: UPLO
         character*1 :: TRANS
         integer :: N
         integer :: K
         integer :: LDA
         integer :: LDB
         integer :: LDC
         real (kind=double) :: ALPHA
         real (kind=double), dimension(LDA,N) :: A
         real (kind=double), dimension(LDB,N) :: B
         real (kind=double) :: BETA
         real (kind=double), dimension(LDC,N) :: C
      end subroutine dsyr2k
   end interface
end module dsyr2kInterface

module zhemmInterface
   interface
      subroutine zhemm (SIDE,UPLO,M,N,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
         use O_Kinds
         character*1 :: SIDE
         character*1 :: UPLO
         integer :: M
         integer :: N
         integer :: LDA
         integer :: LDB
         integer :: LDC
         complex (kind=double) :: ALPHA
         ! A is the Hermitian factor: M by M when SIDE is 'L' and N by
         !   N when SIDE is 'R', so its second extent is left assumed
         !   (see zherk above).  Only the triangle named by UPLO is
         !   read, and the imaginary part of the diagonal is taken to
         !   be zero.
         complex (kind=double), dimension(LDA,*) :: A
         complex (kind=double), dimension(LDB,N) :: B
         complex (kind=double) :: BETA
         complex (kind=double), dimension(LDC,N) :: C
      end subroutine zhemm
   end interface
end module zhemmInterface

module dsymmInterface
   interface
      subroutine dsymm (SIDE,UPLO,M,N,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
         use O_Kinds
         character*1 :: SIDE
         character*1 :: UPLO
         integer :: M
         integer :: N
         integer :: LDA
         integer :: LDB
         integer :: LDC
         real (kind=double) :: ALPHA
         ! A is the symmetric factor: M by M when SIDE is 'L' and N by
         !   N when SIDE is 'R', so its second extent is left assumed
         !   (see zhemm above).  Only the triangle named by UPLO is
         !   read.
         real (kind=double), dimension(LDA,*) :: A
         real (kind=double), dimension(LDB,N) :: B
         real (kind=double) :: BETA
         real (kind=double), dimension(LDC,N) :: C
      end subroutine dsymm
   end interface
end module dsymmInterface

module zgemmInterface
   interface
      subroutine zgemm (TRANSA,TRANSB,M,N,K,ALPHA,A,LDA,B,LDB, &
            & BETA,C,LDC)
         use O_Kinds
         character*1 :: TRANSA
         character*1 :: TRANSB
         integer :: M
         integer :: N
         integer :: K
         integer :: LDA
         integer :: LDB
         integer :: LDC
         complex (kind=double) :: ALPHA
         ! A is LDA by K when TRANSA is 'N' and LDA by M otherwise;
         !   B is LDB by N when TRANSB is 'N' and LDB by K otherwise.
         !   Both second extents are left assumed so a caller may pass
         !   the first element of a column block (sequence association).
         complex (kind=double), dimension(LDA,*) :: A
         complex (kind=double), dimension(LDB,*) :: B
         complex (kind=double) :: BETA
         complex (kind=double), dimension(LDC,N) :: C
      end subroutine zgemm
   end interface
end module zgemmInterface

module dgemmInterface
   interface
      subroutine dgemm (TRANSA,TRANSB,M,N,K,ALPHA,A,LDA,B,LDB, &
            & BETA,C,LDC)
         use O_Kinds
         character*1 :: TRANSA
         character*1 :: TRANSB
         integer :: M
         integer :: N
         integer :: K
         integer :: LDA
         integer :: LDB
         integer :: LDC
         real (kind=double) :: ALPHA
         ! A and B second extents assumed, as in zgemm above.
         real (kind=double), dimension(LDA,*) :: A
         real (kind=double), dimension(LDB,*) :: B
         real (kind=double) :: BETA
         real (kind=double), dimension(LDC,N) :: C
      end subroutine dgemm
   end interface
end module dgemmInterface
