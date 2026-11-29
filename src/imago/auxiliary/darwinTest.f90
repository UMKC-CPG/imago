!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the Darwin correction module, O_Darwin, for one potential type
!   (PSEUDOCODE 42.10; DESIGN 16.13 checks 4 and 5).
!
! The Darwin term is one of the two scalar-relativistic corrections to the
!   Hamiltonian (see the head of darwin.f90 for the physics). Inside the
!   engine it is built in the middle of the self-consistent cycle, from
!   quantities that exist only there. The arithmetic itself, however, needs
!   nothing but the Gaussian exponents of one potential type and a few lists
!   of coefficients, and O_Darwin was written to take exactly those as
!   arguments. This program supplies them from standard input, so that the
!   arithmetic can be checked against known answers with no crystal, no
!   files and no self-consistent cycle.
!
! This program judges nothing. It prints what the module returned, and the
!   companion test (test_darwin.py in src/tests) compares that with
!   references computed independently.
!
! INPUT, read list-directed from standard input:
!
!!   numTerms  nucCharge  numSpin
!!   alphas(1..numTerms)             exponents, increasing
!!   coreRhoCoeffs(1..numTerms)      fitted core electron density
!!   valeRhoCoeffs(1..numTerms)      fitted valence electron density
!!   exchCorrCoeffs(1..numTerms)     exch-corr potential, once per spin
!
! OUTPUT, to standard output. Each block is a label line followed by its
!   values, one per line:
!
!!   darwinNuc             numTerms values
!!   darwinCore            numTerms values
!!   darwinVale            numTerms values
!!   darwinExch <spin>     numTerms values     (once per spin)
!!   projectionMismatch <spin>   one value     (once per spin)
!!   info <spin>                 one integer   (once per spin)
!
!****************************************************************************
program darwinTest

   ! Import necessary modules.
   use O_Kinds
   use O_Darwin

   ! Make sure that no funny variables are defined.
   implicit none

   ! The description of the potential type read from standard input.
   integer :: numTerms ! Number of Gaussians of the type.
   integer :: numSpin  ! 1 = not spin polarized; 2 = spin polarized.
   real (kind=double) :: nucCharge ! Charge of one nucleus of the type.
   real (kind=double), allocatable, dimension (:) :: alphas
   real (kind=double), allocatable, dimension (:) :: coreRhoCoeffs
   real (kind=double), allocatable, dimension (:) :: valeRhoCoeffs
   real (kind=double), allocatable, dimension (:,:) :: exchCorrCoeffs

   ! The parts of the Darwin correction returned by the module.
   real (kind=double), allocatable, dimension (:) :: darwinNuc
   real (kind=double), allocatable, dimension (:) :: darwinCore
   real (kind=double), allocatable, dimension (:) :: darwinVale
   real (kind=double), allocatable, dimension (:,:) :: darwinExch
   real (kind=double), allocatable, dimension (:) :: projectionMismatch
   integer, allocatable, dimension (:) :: solveInfo

   ! Loop indices.
   integer :: spinIndex, term

   ! Read the description of the potential type.
   read (5,*) numTerms, nucCharge, numSpin

   allocate (alphas (numTerms))
   allocate (coreRhoCoeffs (numTerms))
   allocate (valeRhoCoeffs (numTerms))
   allocate (exchCorrCoeffs (numTerms,numSpin))
   allocate (darwinNuc (numTerms))
   allocate (darwinCore (numTerms))
   allocate (darwinVale (numTerms))
   allocate (darwinExch (numTerms,numSpin))
   allocate (projectionMismatch (numSpin))
   allocate (solveInfo (numSpin))

   read (5,*) alphas(:)
   read (5,*) coreRhoCoeffs(:)
   read (5,*) valeRhoCoeffs(:)
   do spinIndex = 1, numSpin
      read (5,*) exchCorrCoeffs(:,spinIndex)
   enddo

   ! Build each part exactly as the engine does: the nuclear part once, the
   !   Coulomb part once for the core density and once for the valence
   !   density, and the exchange-correlation part once per spin direction.
   call darwinNuclearPart (numTerms, alphas, nucCharge, darwinNuc)
   call darwinCoulombPart (numTerms, coreRhoCoeffs, darwinCore)
   call darwinCoulombPart (numTerms, valeRhoCoeffs, darwinVale)
   do spinIndex = 1, numSpin
      call darwinExchCorrPart (numTerms, alphas, &
            & exchCorrCoeffs(:,spinIndex), darwinExch(:,spinIndex), &
            & projectionMismatch(spinIndex), solveInfo(spinIndex))
   enddo

   ! Write the results.
   write (6,fmt="(a)") "darwinNuc"
   do term = 1, numTerms
      write (6,fmt="(es26.16e3)") darwinNuc(term)
   enddo

   write (6,fmt="(a)") "darwinCore"
   do term = 1, numTerms
      write (6,fmt="(es26.16e3)") darwinCore(term)
   enddo

   write (6,fmt="(a)") "darwinVale"
   do term = 1, numTerms
      write (6,fmt="(es26.16e3)") darwinVale(term)
   enddo

   do spinIndex = 1, numSpin
      write (6,fmt="(a,i2)") "darwinExch", spinIndex
      do term = 1, numTerms
         write (6,fmt="(es26.16e3)") darwinExch(term,spinIndex)
      enddo
   enddo

   do spinIndex = 1, numSpin
      write (6,fmt="(a,i2)") "projectionMismatch", spinIndex
      write (6,fmt="(es26.16e3)") projectionMismatch(spinIndex)
   enddo

   do spinIndex = 1, numSpin
      write (6,fmt="(a,i2)") "info", spinIndex
      write (6,fmt="(i8)") solveInfo(spinIndex)
   enddo

   deallocate (alphas)
   deallocate (coreRhoCoeffs)
   deallocate (valeRhoCoeffs)
   deallocate (exchCorrCoeffs)
   deallocate (darwinNuc)
   deallocate (darwinCore)
   deallocate (darwinVale)
   deallocate (darwinExch)
   deallocate (projectionMismatch)
   deallocate (solveInfo)

end program darwinTest
