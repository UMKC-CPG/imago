!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The exchange-correlation functionals of atomRSCF (PSEUDOCODE 54.5, 55.4
!   and 67.5; DESIGN 28.8, 30.6 and 40.5).
!
! WHAT THIS MODULE IS FOR. atomRSCF solves an atom in the local density
!   approximation: at each radius the electrons are given the
!   exchange-correlation energy that a uniform electron gas of the same
!   density would have. A "functional" is one published formula for that
!   energy. The head of ../xcFunctionals.f90 explains this at more length
!   and states the contract that every functional subroutine keeps; read
!   it first.
!
! The rest of atomRSCF calls ONE subroutine of this module, evaluateXC,
!   with the name of a functional and the density at every point of the
!   radial grid, and receives the exchange-correlation energy for each
!   electron and the potential at every point. Nothing else in the
!   program knows which functional is in use.
!
! WHICH FUNCTIONALS, AND WHERE EACH IS CODED. The names are those of the
!   engine's list of functionals, xc_code.dat, so that an atom and the
!   solid its basis set is used in can be held to the same functional.
!
!!   "ceperley-alder"     All four are in O_XCFunctionals
!!   "wigner"             (../xcFunctionals.f90), the module the engine
!!   "hedin-lundqvist"    also compiles. One coding of each serves both
!!   "von-barth-hedin"    programs. Nothing of them is coded here, and
!!                        they are not listed here either: this module
!!                        offers every functional of that module that
!!                        uses the density alone, whatever they are. (At
!!                        equal spin populations, which is all atomRSCF
!!                        has, von Barth-Hedin gives what Hedin-Lundqvist
!!                        gives.)
!!   "pbe"                NOT offered. It is a functional of the
!!                        gradient of the density, and atomRSCF forms no
!!                        gradient.
!!   "vosko-wilk-nusair"  Coded here and nowhere else. The engine does
!!                        not have it. It is a REFERENCE functional: it
!!                        is the one published tables of atomic energies
!!                        were computed with, and it is here so that
!!                        atomRSCF can be checked against those tables.
!!                        No basis set is to be made with it until the
!!                        engine offers it too.
!
! The relativistic correction to exchange is likewise in O_XCFunctionals
!   and is only called from here.
!
! EQUAL SPIN POPULATIONS ONLY. The one functional coded here takes the
!   same arguments as the functionals of O_XCFunctionals, including a
!   spin difference and a potential for each spin direction, so that it
!   can be moved into that module without a change to its arguments.
!   But its formula is that of the unpolarized gas: it is valid for a
!   spin difference of zero ONLY, it does not look at the spin
!   difference it is given, and it returns the same potential for both
!   directions. atomRSCF has no spin polarization.
!
! Everything is in Hartree atomic units.
!
!****************************************************************************
module O_AtomXC

   ! Import the precision variables.
   use O_Kinds

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Everything is private except what is named here.
   private
   public :: evaluateXC
   public :: isKnownFunctional
   public :: isReferenceOnly
   public :: voskoWilkNusair
   public :: nameVoskoWilkNusair

   ! The name of the one functional coded here, as an input file writes
   !   it. The names of the others are constants of O_XCFunctionals.
   character (len=*), parameter :: nameVoskoWilkNusair = "vosko-wilk-nusair"

   ! THE CONSTANTS OF VOSKO, WILK AND NUSAIR'S CORRELATION (S. H. Vosko, L.
   !   Wilk and M. Nusair, Can. J. Phys. 58, 1200 (1980)), for the
   !   unpolarized gas, in Hartree. See voskoWilkNusair for the formula.
   !   NOTE: these four numbers were written from memory and are to be
   !   compared with the paper before the functional is relied on.
   real (kind=double), parameter :: vwnStrength = 0.0310907_double ! A
   real (kind=double), parameter :: vwnRoot     = -0.10498_double  ! x0
   real (kind=double), parameter :: vwnLinear   = 3.72744_double   ! b
   real (kind=double), parameter :: vwnConstant = 12.9352_double   ! c

   contains


! The exchange-correlation energy for each electron, and the potential, at
!   every point of a grid, for the functional the caller names. This is
!   the one subroutine of the module that the rest of atomRSCF calls.
!
!!   in:   functionalName    a name the head of the module offers
!!         useExchangeRel    .true. to add the relativistic correction
!!                           to exchange
!!         lightSpeed        the speed of light, in atomic units, that
!!                           the caller solves its equation with (used
!!                           only for the correction)
!!         numPoints         how many points
!!         totalRho          the density of all the electrons at each
!!                           point, in electrons per cubic Bohr
!!   out:  exchCorrEnergy    exchange-correlation energy for each
!!                           electron at each point, in Hartree
!!         exchCorrPot       exchange-correlation potential at each
!!                           point, in Hartree
!
! ALL THE POINTS AT ONCE, because that is how O_XCFunctionals is called
!   (see evaluateFunctional there): the functional is chosen once for the
!   grid and not once for each point.
!
! The functional is called with a spin difference of zero, and the
!   potential of a spin-up electron (which then equals that of a spin-down
!   electron) is the potential returned.
!
! THE RELATIVISTIC CORRECTION TO EXCHANGE weakens the exchange where the
!   density is so high that the fastest electrons move at a good fraction
!   of the speed of light, which is close to a heavy nucleus (see
!   exchangeRelCorrection in ../xcFunctionals.f90). Every functional
!   offered here has the same exchange, so the correction is the same
!   addition whichever of them is in use, and it is made here, after the
!   functional, and not inside each one.
!
! Like every functional, this subroutine writes no message. If the name is
!   not one it can evaluate, it returns zeros. A caller that reads the
!   name from a file asks isKnownFunctional first and stops with its own
!   message.
!
! WHAT IS LEFT TO CHOOSE HERE. The choice among the functionals of
!   O_XCFunctionals is made inside that module, by its evaluateFunctional.
!   This subroutine only decides between that module and the one
!   reference functional coded in this file, and adds the relativistic
!   correction, which the engine does not offer.
subroutine evaluateXC (functionalName, useExchangeRel, lightSpeed, &
      & numPoints, totalRho, exchCorrEnergy, exchCorrPot)

   ! Import the one call of the functionals that the engine shares, what
   !   is asked of a functional before calling it, and the correction.
   use O_XCFunctionals, only: functionalIndex, functionalUnknown, &
         & functionalUsesGradient, evaluateFunctional, &
         & exchangeRelCorrection

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   character (len=*), intent (in)   :: functionalName
   logical, intent (in)             :: useExchangeRel
   real (kind=double), intent (in)  :: lightSpeed     ! In atomic units.
   integer, intent (in)             :: numPoints
   real (kind=double), dimension (numPoints), intent (in)  :: totalRho
   real (kind=double), dimension (numPoints), intent (out) :: &
         & exchCorrEnergy ! For each electron.
   real (kind=double), dimension (numPoints), intent (out) :: &
         & exchCorrPot    ! The potential.

   ! Define the local variables.
   integer :: point
   integer :: functional ! The number O_XCFunctionals gives the name.
   real (kind=double) :: unusedPotDown ! Potential of a spin-down electron
         ! at one point, from the functional coded here: the same number
         ! as that of a spin-up electron, and not kept.
   real (kind=double) :: addedEnergy ! What the correction adds, energy.
   real (kind=double) :: addedPot    ! What the correction adds, potential.
   ! For the call of O_XCFunctionals: a spin difference of zero at every
   !   point, and a place for the potential of a spin-down electron, which
   !   equals that of a spin-up electron and is not kept.
   real (kind=double), allocatable, dimension (:) :: noSpinDiff
   real (kind=double), allocatable, dimension (:) :: potDown

   if (trim(functionalName) == nameVoskoWilkNusair) then

      ! The reference functional, coded in this file, one point at a
      !   time. The potential of a spin-up electron is the potential.
      do point = 1, numPoints
         call voskoWilkNusair (totalRho(point), 0.0_double, &
               & exchCorrEnergy(point), exchCorrPot(point), unusedPotDown)
      enddo

   else

      ! A functional of O_XCFunctionals. A name that module does not
      !   know, or one whose functional uses the gradient of the density
      !   (which atomRSCF does not form), cannot be evaluated here.
      functional = functionalIndex (functionalName)
      if ((functional == functionalUnknown) .or. &
            & functionalUsesGradient (functional)) then
         exchCorrEnergy(:) = 0.0_double
         exchCorrPot(:)    = 0.0_double
         return
      endif

      allocate (noSpinDiff(numPoints))
      allocate (potDown(numPoints))
      noSpinDiff(:) = 0.0_double
      call evaluateFunctional (functional, numPoints, totalRho, &
            & noSpinDiff, exchCorrEnergy, potUp=exchCorrPot, &
            & potDown=potDown)
      deallocate (noSpinDiff)
      deallocate (potDown)

   endif

   if (useExchangeRel) then
      do point = 1, numPoints
         call exchangeRelCorrection (totalRho(point), lightSpeed, &
               & addedEnergy, addedPot)
         exchCorrEnergy(point) = exchCorrEnergy(point) + addedEnergy
         exchCorrPot(point)    = exchCorrPot(point)    + addedPot
      enddo
   endif

end subroutine evaluateXC


! Is this the name of a functional that evaluateXC can evaluate? It is if
!   it names the reference functional coded in this file, or a functional
!   of O_XCFunctionals that uses the density alone. No name is listed
!   here: a functional of that kind added to that module is offered by
!   atomRSCF with no change to this file.
function isKnownFunctional (functionalName)

   ! Import what is asked of the module the engine shares.
   use O_XCFunctionals, only: functionalIndex, functionalUnknown, &
         & functionalUsesGradient

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variable passed to this function, and its result.
   character (len=*), intent (in) :: functionalName
   logical :: isKnownFunctional

   ! Define the local variable.
   integer :: functional ! The number O_XCFunctionals gives the name.

   if (trim(functionalName) == nameVoskoWilkNusair) then
      isKnownFunctional = .true.
   else
      functional = functionalIndex (functionalName)
      isKnownFunctional = ((functional /= functionalUnknown) .and. &
            & .not. functionalUsesGradient (functional))
   endif

end function isKnownFunctional


! Is this functional one that the engine does not offer, so that an atom
!   solved with it is good for comparison with published tables and not
!   for making a basis set? atomRSCF writes the answer in its record.
function isReferenceOnly (functionalName)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variable passed to this function, and its result.
   character (len=*), intent (in) :: functionalName
   logical :: isReferenceOnly

   isReferenceOnly = (trim(functionalName) == nameVoskoWilkNusair)

end function isReferenceOnly


! The functional of Vosko, Wilk and Nusair: the exchange of the uniform
!   electron gas plus their fit to the correlation energies that Ceperley
!   and Alder computed, for the unpolarized gas. It fits the same numbers
!   as the Perdew-Zunger formula behind "ceperley-alder", with one smooth
!   formula in place of two joined at r_s = 1.
!
! THIS IS A REFERENCE FUNCTIONAL (see the head of the module).
!
! With r_s the density parameter and x = sqrt(r_s), and with
!
!!   X(x) = x^2 + b x + c         Q = sqrt(4 c - b^2)
!
!   the correlation energy for each electron is, in Hartree,
!
!!   e_c = A { ln(x^2 / X(x)) + (2 b / Q) atan(Q / (2 x + b))
!!             - (b x0 / X(x0)) [ ln((x - x0)^2 / X(x))
!!                                + (2 (b + 2 x0) / Q)
!!                                  atan(Q / (2 x + b)) ] }
!
!   Its derivative with respect to x is
!
!!   de_c/dx = A [ 2/x - (2 x + b)/X - 4 b / (Q^2 + (2 x + b)^2)
!!                 - (b x0 / X(x0)) ( 2/(x - x0) - (2 x + b)/X
!!                     - 4 (b + 2 x0) / (Q^2 + (2 x + b)^2) ) ]
!
!   and the potential, the derivative of rho * e_c with respect to rho, is
!
!!   v_c = e_c - (x / 6) de_c/dx
!
!   (The usual rule v = e - (r_s / 3) de/dr_s, with r_s = x^2.) The symbol
!   c in X(x) is a constant of the fit; it is not the speed of light.
!
! Valid for a spin difference of zero only: spinDiffRho is not used, and
!   potUp and potDown are returned equal.
subroutine voskoWilkNusair (totalRho, spinDiffRho, exchCorrEnergy, potUp, &
      & potDown)

   ! Import the constants and the shared exchange.
   use O_Constants, only: pi, smallThresh
   use O_MathSubs, only: cubeRoot
   use O_XCFunctionals, only: exchangeUnpol

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), intent (in)  :: totalRho    ! Density of all electrons.
   real (kind=double), intent (in)  :: spinDiffRho ! Not used; see above.
   real (kind=double), intent (out) :: exchCorrEnergy ! For each electron.
   real (kind=double), intent (out) :: potUp       ! Potential, spin up.
   real (kind=double), intent (out) :: potDown     ! Potential, spin down.

   ! Define the local variables.
   real (kind=double) :: densityParam ! r_s.
   real (kind=double) :: rootParam    ! x = sqrt(r_s).
   real (kind=double) :: quadratic    ! X(x).
   real (kind=double) :: quadraticAtRoot ! X(x0).
   real (kind=double) :: discriminant ! Q.
   real (kind=double) :: slopeTerm    ! 2 x + b.
   real (kind=double) :: arcTangent   ! atan(Q / (2 x + b)).
   real (kind=double) :: rootWeight   ! b x0 / X(x0).
   real (kind=double) :: energySlope  ! de_c/dx.
   real (kind=double) :: exchEnergy   ! Exchange energy for each electron.
   real (kind=double) :: exchPot      ! Exchange potential.
   real (kind=double) :: corrEnergy   ! Correlation energy for each electron.
   real (kind=double) :: corrPot      ! Correlation potential.

   ! Where there are (almost) no electrons there is nothing to compute.
   if (totalRho < smallThresh) then
      exchCorrEnergy = 0.0_double
      potUp          = 0.0_double
      potDown        = 0.0_double
      return
   endif

   call exchangeUnpol (totalRho, exchEnergy, exchPot)
   densityParam = cubeRoot(3.0_double / (4.0_double * pi * totalRho))
   rootParam    = sqrt(densityParam)

   ! The pieces of the formula.
   quadratic       = rootParam**2 + vwnLinear * rootParam + vwnConstant
   quadraticAtRoot = vwnRoot**2 + vwnLinear * vwnRoot + vwnConstant
   discriminant    = sqrt(4.0_double * vwnConstant - vwnLinear**2)
   slopeTerm       = 2.0_double * rootParam + vwnLinear
   arcTangent      = atan(discriminant / slopeTerm)
   rootWeight      = vwnLinear * vwnRoot / quadraticAtRoot

   corrEnergy = vwnStrength * (log(rootParam**2 / quadratic) &
         & + (2.0_double * vwnLinear / discriminant) * arcTangent &
         & - rootWeight * (log((rootParam - vwnRoot)**2 / quadratic) &
         & + (2.0_double * (vwnLinear + 2.0_double * vwnRoot) &
         & / discriminant) * arcTangent))

   energySlope = vwnStrength * (2.0_double / rootParam &
         & - slopeTerm / quadratic &
         & - 4.0_double * vwnLinear / (discriminant**2 + slopeTerm**2) &
         & - rootWeight * (2.0_double / (rootParam - vwnRoot) &
         & - slopeTerm / quadratic &
         & - 4.0_double * (vwnLinear + 2.0_double * vwnRoot) &
         & / (discriminant**2 + slopeTerm**2)))

   corrPot = corrEnergy - (rootParam / 6.0_double) * energySlope

   exchCorrEnergy = exchEnergy + corrEnergy
   potUp          = exchPot + corrPot
   potDown        = potUp

end subroutine voskoWilkNusair


end module O_AtomXC
