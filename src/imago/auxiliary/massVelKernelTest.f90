!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the mass-velocity integral kernel (PSEUDOCODE 42.4; DESIGN 16.3).
!
! The scalar-relativistic Hamiltonian contains the mass-velocity term
!   -(alpha^2/8) del^4, the leading relativistic correction to the kinetic
!   energy. Its matrix element between two atom-centred Gaussian orbitals is
!   computed by massVel2CIntg in the Gaussian integral library, which returns
!   +(alpha^2/8) <A| del^4 |B>. (The minus sign of the Hamiltonian is applied
!   later, where the engine accumulates the integral.)
!
! This program takes no input. It calls the kernel for a fixed set of
!   geometries and for every combination of angular momentum shells, and
!   writes every matrix element it asked for to standard output, one per
!   line. It judges nothing. The companion test, test_massvel_kernel.py in
!   src/tests, recomputes each element by an independent numerical
!   integration and makes the comparison. Keeping the judgment out of this
!   program means that the reference values are never produced by the same
!   compiler and the same arithmetic as the values being checked.
!
! Each output line holds: geometry number, switch value, row, column, value.
!
! The "switch" is the integer that tells the kernel which shells to compute.
!   Its low four bits select the highest shell of the first function and the
!   next four bits select the highest shell of the second function, with
!   bit 0 = s, bit 1 = p, bit 2 = d, bit 3 = f. Asking for a shell returns
!   that shell and all the lower ones, so that (for example) the switch for
!   d with p returns a block of 9 rows by 4 columns.
!
!****************************************************************************
program massVelKernelTest

   ! Import necessary modules.
   use O_Kinds
   use O_GaussianIntegrals, only: massVel2CIntg

   ! Make sure that no funny variables are defined.
   implicit none

   ! The number of test geometries, and the number of shells (s, p, d, f).
   integer, parameter :: numGeometries = 4
   integer, parameter :: numShells = 4

   ! The number of real solid harmonics from s up to and including each
   !   shell: 1 for s; 1+3 for p; 1+3+5 for d; 1+3+5+7 for f.
   integer, dimension (numShells), parameter :: &
         & numHarmonics = (/ 1, 4, 9, 16 /)

   ! The description of one geometry: the Gaussian exponent and the position
   !   of each of the two functions.
   real (kind=double), dimension (numGeometries) :: alphaA, alphaB
   real (kind=double), dimension (3,numGeometries) :: siteA, siteB

   ! The matrix returned by the kernel. It is always 16 by 16; only the
   !   leading block selected by the switch is filled in.
   real (kind=double), dimension (16,16) :: massVelMatrix

   ! Loop indices and the switch value for the current pair of shells.
   integer :: geometry, shellA, shellB, rowIndex, colIndex
   integer :: shellSwitch

   ! Geometry 1: two sites in general position. No component of either
   !   position, and no component of their difference, is zero, so that no
   !   matrix element vanishes by an accident of symmetry and hides an error.
   alphaA(1)  = 0.9_double
   alphaB(1)  = 1.7_double
   siteA(:,1) = (/  0.10_double, -0.25_double, 0.30_double /)
   siteB(:,1) = (/ -0.40_double,  0.35_double, 0.55_double /)

   ! Geometry 2: geometry 1 with the two functions exchanged. The operator
   !   del^4 is Hermitian, so this matrix must be the transpose of the
   !   matrix of geometry 1.
   alphaA(2)  = alphaB(1)
   alphaB(2)  = alphaA(1)
   siteA(:,2) = siteB(:,1)
   siteB(:,2) = siteA(:,1)

   ! Geometry 3: both functions on one site. This is the case that gives
   !   the largest contributions in a real calculation.
   alphaA(3)  = 0.9_double
   alphaB(3)  = 1.7_double
   siteA(:,3) = siteA(:,1)
   siteB(:,3) = siteA(:,1)

   ! Geometry 4: one very narrow and one broad Gaussian on two sites. The
   !   basis of a heavy element pairs exponents this far apart routinely.
   alphaA(4)  = 1.0e6_double
   alphaB(4)  = 0.2_double
   siteA(:,4) = siteA(:,1)
   siteB(:,4) = siteB(:,1)

   do geometry = 1, numGeometries
      do shellA = 1, numShells
         do shellB = 1, numShells

            ! Build the switch for this pair of shells: one bit for the
            !   first function in the low four bits and one bit for the
            !   second function in the next four.
            shellSwitch = ishft(1,shellA-1) + ishft(16,shellB-1)

            ! Clear the whole matrix so that an element the kernel fails to
            !   compute is written as zero and cannot inherit a value from
            !   the previous call.
            massVelMatrix(:,:) = 0.0_double

            call massVel2CIntg (alphaA(geometry), alphaB(geometry), &
                  & siteA(:,geometry), siteB(:,geometry), shellSwitch, &
                  & massVelMatrix)

            ! Write the block that this switch asked for.
            do rowIndex = 1, numHarmonics(shellA)
               do colIndex = 1, numHarmonics(shellB)
                  write (6,fmt="(4i5,es26.16e3)") geometry, shellSwitch, &
                        & rowIndex, colIndex, massVelMatrix(rowIndex,colIndex)
               enddo
            enddo
         enddo
      enddo
   enddo

end program massVelKernelTest
