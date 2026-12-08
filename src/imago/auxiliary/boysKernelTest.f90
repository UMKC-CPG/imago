!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the Boys function routine (PSEUDOCODE 50.9 check 2; DESIGN 24).
!
! The Boys function of order N,
!
!!    F_N(T) = integral from 0 to 1 of t**(2N) exp(-T t**2) dt
!
!   is needed by every integral that contains a 1/r potential: in the engine,
!   the nuclear potential integral and its derivative with respect to the
!   position of an atom. The routine "boys" of the Gaussian integral library
!   returns the orders 0 to 7 for one argument T. It is written by the
!   generator osrecurintg.py, which can produce it by either of two methods
!   (a table of exact values with a short power expansion, or a series with
!   a downward relation). This program does not know which method the
!   library was generated with, and the same checks apply to both.
!
! This program takes no input. It calls the routine for a fixed list of
!   chosen arguments and then for a fixed sequence of scattered arguments,
!   and writes every value it receives to standard output, one per line. It
!   judges nothing. The companion test, test_boys.py in src/tests, recomputes
!   each value in fifty-digit arithmetic and makes the comparison. Keeping
!   the judgment out of this program means that the reference values are
!   never produced by the same compiler and the same arithmetic as the
!   values being checked.
!
! Each output line holds: the argument T, the order N, and F_N(T). Both real
!   numbers are written with seventeen significant digits, which is enough
!   for the test to recover exactly the double-precision numbers used here.
!
!****************************************************************************
program boysKernelTest

   ! Import necessary modules.
   use O_Kinds
   use O_GaussianIntegrals, only: boys

   ! Make sure that no funny variables are defined.
   implicit none

   ! The number of orders the routine returns: two f functions need the
   !   orders 0 to 6 and the derivative of the integral needs order 7.
   integer, parameter :: numOrders = 8

   ! The number of chosen arguments and of scattered arguments.
   integer, parameter :: numChosen = 24
   integer, parameter :: numScattered = 600

   ! The arguments, and the values returned for one argument.
   real (kind=double), dimension (numChosen) :: chosenT
   real (kind=double), dimension (numOrders) :: boysValues
   real (kind=double) :: scatteredT

   ! The state of the small generator of scattered arguments below. It
   !   needs an integer of at least eighteen digits, because one step
   !   multiplies a number below 2**31 by one of ten digits.
   integer, parameter :: longInt = selected_int_kind(18)
   integer (kind=longInt) :: sequenceState

   ! Loop indices.
   integer :: argument

   ! The chosen arguments. With the generator's default table (spacing 0.05,
   !   ending at 36) they are, in order: zero, where a pair of functions and
   !   a nucleus share one site; arguments so small that they are nearly
   !   zero; tabulated arguments; arguments midway between two tabulated
   !   ones, where the expansion reaches farthest; arguments either side of
   !   0.1, 4 and 12, where other forms of the routine change their method;
   !   arguments just either side of the end of the table; and large
   !   arguments, to which the nuclear integral of two narrow functions far
   !   from a nucleus leads.
   chosenT = (/ 0.0_double, 1.0e-300_double, 1.0e-12_double, &
         & 1.0e-6_double, 0.05_double, 0.5_double, 7.35_double, &
         & 0.025_double, 0.075_double, 3.125_double, 20.475_double, &
         & 0.0999999_double, 0.1_double, 0.1000001_double, &
         & 3.9999999_double, 4.0000001_double, &
         & 11.9999999_double, 12.0000001_double, &
         & 35.975_double, 35.9999999_double, 36.0_double, &
         & 36.0000001_double, 150.0_double, 700.0_double /)

   do argument = 1, numChosen
      call writeOneArgument (chosenT(argument))
   enddo

   ! The scattered arguments: a fixed sequence spread over 0 to 100, made by
   !   a linear congruential generator written out here so that the sequence
   !   is the same with every compiler. (The intrinsic random_number is not.)
   !   Each step is state = (a*state + c) mod 2**31 with the constants of
   !   the C library's generator; the state divided by 2**31 lies in [0,1).
   sequenceState = 20261208
   do argument = 1, numScattered
      sequenceState = mod(1103515245_longInt * sequenceState &
            & + 12345_longInt, 2147483648_longInt)
      scatteredT = 100.0_double * real(sequenceState,double) / &
            & 2147483648.0_double
      call writeOneArgument (scatteredT)
   enddo

contains

   ! Call the routine for one argument and write a line for each order.
   subroutine writeOneArgument (T)

      real (kind=double), intent (in) :: T
      integer :: order

      ! Fill the values with a number no Boys function can equal, so that
      !   an order the routine fails to set is written as that number and
      !   cannot inherit a value from the previous call.
      boysValues(:) = -1.0_double

      call boys (T, boysValues)

      do order = 1, numOrders
         write (6,fmt="(es26.16e3,i4,es26.16e3)") T, order - 1, &
               & boysValues(order)
      enddo

   end subroutine writeOneArgument

end program boysKernelTest
