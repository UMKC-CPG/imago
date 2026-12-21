!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! The one integral that every matrix element of the atom reduces to.
!
! Every radial function that the programs of src/atomicBasis work with is a
!   sum of terms, each a number times a whole power of r times a Gaussian,
!   exp(-alpha r^2). The potential of the atom is likewise a sum of
!   Gaussians (one of them divided by r). The product of two functions and
!   one piece of the potential is therefore a sum of terms of the form
!
!!    (number) * r^n * exp(-p r^2)
!
!   where n is the sum of the powers and p is the sum of the exponents.
!   The integral of such a term over r from zero to infinity is known in
!   closed form for every whole number n >= 0 and every p > 0:
!
!!    M(n, p) = integral from 0 to infinity of  r^n exp(-p r^2) dr
!!
!!    n even, n = 2k   :  M = (2k-1)!! sqrt(pi/p) / (2^(k+1) p^k)
!!    n odd,  n = 2k+1 :  M = k! / (2 p^(k+1))
!
!   Here (2k-1)!! is the product of the odd numbers up to 2k-1, and is 1
!   when k = 0. This quantity is called a moment of the Gaussian, hence the
!   name of the routine.
!
! Both closed forms follow from the two lowest moments and one relation
!   between a moment and the one two powers below it (found by integrating
!   by parts):
!
!!    M(0, p) = sqrt(pi/p) / 2
!!    M(1, p) = 1 / (2 p)
!!    M(n, p) = M(n-2, p) * (n-1) / (2 p)
!
!   The routine below uses that relation directly. It gives the same
!   numbers as the closed forms and never builds a large factorial.
!
! DESIGN 25.6 explains why the programs are built on this one routine;
!   PSEUDOCODE 51.3 specifies it.
module O_RadialMoments

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: gaussMoment

contains


! Return M(power, expSum), the integral from zero to infinity of
!   r^power * exp(-expSum * r^2).
!
! Inputs:
!   power   The whole-number power of r. It must not be negative: for a
!           negative power the integral does not exist, because the
!           integrand grows without limit at r = 0.
!   expSum  The exponent of the Gaussian, in inverse Bohr squared. It must
!           be positive, or the integrand does not fall off at large r.
!
! The program stops with a message if either condition is broken. A broken
!   condition means that a caller has asked for an integral that has no
!   value, and a number returned for it would be wrong without warning.
function gaussMoment (power, expSum)

   ! Import the necessary modules.
   use O_Kinds
   use O_Constants, only: pi

   implicit none

   ! Define the passed parameters and the result.
   integer, intent (in) :: power
   real (kind=double), intent (in) :: expSum
   real (kind=double) :: gaussMoment

   ! Define local variables.
   integer :: currentPower ! The power the running moment belongs to.

   ! Refuse the two cases in which the integral has no value.
   if (power < 0) then
      write (0,*) "O_RadialMoments, gaussMoment: negative power of r."
      write (0,*) "power = ",power
      stop 1
   endif
   if (expSum <= 0.0_double) then
      write (0,*) "O_RadialMoments, gaussMoment: the Gaussian exponent"
      write (0,*) "is not positive.  exponent = ",expSum
      stop 1
   endif

   ! Start from the lowest moment that has the same parity as the power
   !   that was asked for: M(0,p) for an even power, M(1,p) for an odd one.
   if (mod(power,2) == 0) then
      currentPower = 0
      gaussMoment = 0.5_double * sqrt(pi / expSum)
   else
      currentPower = 1
      gaussMoment = 0.5_double / expSum
   endif

   ! Climb two powers at a time with M(n) = M(n-2) * (n-1) / (2p) until the
   !   power that was asked for is reached.
   do while (currentPower < power)
      currentPower = currentPower + 2
      gaussMoment = gaussMoment * real(currentPower - 1,double) / &
            & (2.0_double * expSum)
   enddo

end function gaussMoment


end module O_RadialMoments
