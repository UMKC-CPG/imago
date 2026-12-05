!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the measure of the conditioning of the overlap matrix that the
!   eigensolver wrappers of interfaces.F90 return (DESIGN 21.7 tests 1 and
!   2; PSEUDOCODE 47.9).
!
! Inside the engine the overlap matrix comes from a crystal and a basis,
!   and nobody knows its condition number in advance. This program gives
!   the same routines a matrix whose condition number is known in closed
!   form, so that what they return can be checked with no crystal, no files
!   and no self-consistent cycle. The matrix is
!
!!   S = (1 - a) I + a J        J = the N by N matrix of all ones
!
!   which is what the overlap of N identical, equally overlapping functions
!   looks like: a is the overlap of any two of them. As a approaches 1 the
!   functions become the same function and S becomes singular. Its 1-norm
!   is 1 + (N-1) a, its smallest eigenvalue is 1 - a, and its inverse is
!   known exactly, so its reciprocal condition number is too.
!
! In the complex case row i and column i of S are multiplied by a phase
!   and its conjugate. That leaves the norm, the eigenvalues and the
!   condition number unchanged while making the matrix genuinely complex.
!
! The Hamiltonian is 2 S, so every generalized eigenvalue is exactly 2.
!   That is printed too: the measure must not have disturbed the solution.
!
! This program judges nothing. It prints what the routines returned, and
!   the companion test (test_overlap_rcond.py in src/tests) compares that
!   with the closed forms.
!
! INPUT, read list-directed from standard input:
!
!!   arithmetic  N  a  kPointIndex
!
!   arithmetic is 1 for the complex routines (solveZHEGV) and 2 for the
!   real ones (solveDSYGV). kPointIndex is passed to the solver only so
!   that the message of a failure can be seen to carry it.
!
! OUTPUT, to standard output. Each block is a label line followed by its
!   values, one per line:
!
!!   estimate     norm, rcond   from estimateOverlapRcond (factors here)
!!   solve        norm, rcond   from the solver (reuses its own factor)
!!   eigenvalues  lowest, highest of the N generalized eigenvalues
!
!   With a = 1 the matrix is exactly singular. The estimate block then
!   shows rcond = 0, and the solver stops the program with a message on
!   standard error that names the k-point.
!
!****************************************************************************
program overlapRcondTest

   ! Import necessary modules. Both solver modules export a routine named
   !   estimateOverlapRcond (the engine only ever uses one of the two
   !   modules in a given build), so each is renamed here.
   use O_Kinds
   use O_LAPACKParameters, only: setBlockSize
   use O_LAPACKZHEGV, only: solveZHEGV, &
         & estimateComplexRcond => estimateOverlapRcond
   use O_LAPACKDSYGV, only: solveDSYGV, &
         & estimateRealRcond => estimateOverlapRcond

   ! Make sure that no funny variables are defined.
   implicit none

   ! The description of the test read from standard input.
   integer :: arithmetic  ! 1 = complex routines; 2 = real routines.
   integer :: matrixDim   ! N, the dimension of the matrices.
   integer :: kPointIndex ! Only carried into a failure message.
   real (kind=double) :: pairOverlap ! a, the overlap of two functions.

   ! The matrices. The solver destroys both, and the estimate destroys
   !   the overlap, so the overlap is built once for each use.
   complex (kind=double), allocatable, dimension (:,:) :: complexHam
   complex (kind=double), allocatable, dimension (:,:) :: complexOverlap
   real (kind=double), allocatable, dimension (:,:) :: realHam
   real (kind=double), allocatable, dimension (:,:) :: realOverlap

   ! What the routines return.
   real (kind=double), allocatable, dimension (:) :: eigenValues
   real (kind=double) :: overlapNorm
   real (kind=double) :: overlapRcond

   read (5,*) arithmetic, matrixDim, pairOverlap, kPointIndex

   allocate (eigenValues (matrixDim))

   ! The solvers take the size of their work space from this module
   !   value, which the engine sets once from the valence dimension.
   call setBlockSize (matrixDim)

   if (arithmetic == 1) then

      allocate (complexHam     (matrixDim,matrixDim))
      allocate (complexOverlap (matrixDim,matrixDim))

      call buildComplexOverlap (complexOverlap)
      call estimateComplexRcond (matrixDim,complexOverlap,overlapNorm,&
            & overlapRcond)
      call printPair ('estimate',overlapNorm,overlapRcond)

      call buildComplexOverlap (complexOverlap)
      complexHam(:,:) = 2.0_double * complexOverlap(:,:)
      call solveZHEGV (matrixDim,matrixDim,complexHam,complexOverlap,&
            & eigenValues,kPointIndex,overlapNorm,overlapRcond)
      call printPair ('solve',overlapNorm,overlapRcond)

   else

      allocate (realHam     (matrixDim,matrixDim))
      allocate (realOverlap (matrixDim,matrixDim))

      call buildRealOverlap (realOverlap)
      call estimateRealRcond (matrixDim,realOverlap,overlapNorm,&
            & overlapRcond)
      call printPair ('estimate',overlapNorm,overlapRcond)

      call buildRealOverlap (realOverlap)
      realHam(:,:) = 2.0_double * realOverlap(:,:)
      call solveDSYGV (matrixDim,matrixDim,realHam,realOverlap,&
            & eigenValues,kPointIndex,overlapNorm,overlapRcond)
      call printPair ('solve',overlapNorm,overlapRcond)

   endif

   call printPair ('eigenvalues',eigenValues(1),eigenValues(matrixDim))

   contains

! Fill the whole of S = (1 - a) I + a J, real.
subroutine buildRealOverlap (overlap)

   implicit none

   real (kind=double), dimension (:,:), intent(out) :: overlap
   integer :: row

   overlap(:,:) = pairOverlap
   do row = 1, matrixDim
      overlap(row,row) = 1.0_double
   enddo

end subroutine buildRealOverlap

! Fill the whole of the complex S: element (row,col) of the real matrix
!   times phase(row) * conjg(phase(col)), each phase of unit magnitude.
!   The diagonal stays exactly 1.
subroutine buildComplexOverlap (overlap)

   implicit none

   complex (kind=double), dimension (:,:), intent(out) :: overlap
   integer :: row, col
   real (kind=double) :: angle

   do col = 1, matrixDim
      do row = 1, matrixDim
         if (row == col) then
            overlap(row,col) = cmplx (1.0_double,0.0_double,double)
         else
            angle = 0.7_double * real (row - col,double)
            overlap(row,col) = pairOverlap * &
                  & cmplx (cos (angle),sin (angle),double)
         endif
      enddo
   enddo

end subroutine buildComplexOverlap

! Print one block: a label line, then two values, one per line, with
!   every digit a double holds.
subroutine printPair (label,firstValue,secondValue)

   implicit none

   character (len=*), intent(in) :: label
   real (kind=double), intent(in) :: firstValue
   real (kind=double), intent(in) :: secondValue

   write (6,fmt="(a)") label
   write (6,fmt="(es24.16)") firstValue
   write (6,fmt="(es24.16)") secondValue

end subroutine printPair

end program overlapRcondTest
