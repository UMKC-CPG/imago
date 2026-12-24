!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The exchange-correlation functionals of atomRSCF (PSEUDOCODE 54.5;
!   DESIGN 28.8).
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
!   with the name of a functional and a density, and receives the
!   exchange-correlation energy for each electron and the potential.
!   Nothing else in the program knows which functional is in use.
!
! WHICH FUNCTIONALS, AND WHERE EACH IS CODED. The names are those of the
!   engine's list of functionals, xc_code.dat, so that an atom and the
!   solid its basis set is used in can be held to the same functional.
!
!!   "ceperley-alder"     In O_XCFunctionals (../xcFunctionals.f90), the
!!                        module the engine also compiles. One coding
!!                        serves both programs. Nothing is coded here.
!!   "wigner"             Coded HERE, a second time. See below.
!!   "hedin-lundqvist"    Coded HERE, a second time. See below.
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
! *** DUPLICATED CODE: READ THIS BEFORE CHANGING wigner OR hedinLundqvist.
!   The engine has its own coding of these two functionals, in
!   src/imago/potentialUpdate.F90: the subroutines wignerXC,
!   wignerXCEnergy, hedinLundqvistXC and hedinLundqvistXCEnergy. Each pair
!   is to become ONE subroutine of ../xcFunctionals.f90, used by both
!   programs, and on that day the copy here is deleted. Until then:
!     - a change to either coding must be made to the other as well;
!     - src/tests/test_atom_rscf.py compares the two over a wide range of
!       densities and says how far apart they are;
!     - the two Wigner codings differ ON PURPOSE by about 0.1 %. The
!       engine's has two constants rounded to three figures (0.738 and
!       0.984). The one here is not rounded, and the engine is to follow.
!
! EQUAL SPIN POPULATIONS ONLY. The three functionals coded here take the
!   same arguments as the functionals of O_XCFunctionals, including a
!   spin difference and a potential for each spin direction, so that they
!   can be moved into that module without a change to their arguments.
!   But their formulas are those of the unpolarized gas: they are valid
!   for a spin difference of zero ONLY, they do not look at the spin
!   difference they are given, and they return the same potential for
!   both directions. atomRSCF has no spin polarization.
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
   public :: wigner
   public :: hedinLundqvist
   public :: voskoWilkNusair
   public :: nameCeperleyAlder, nameWigner, nameHedinLundqvist
   public :: nameVoskoWilkNusair

   ! The names of the functionals, as an input file writes them. The first
   !   three are names of xc_code.dat.
   character (len=*), parameter :: nameCeperleyAlder   = "ceperley-alder"
   character (len=*), parameter :: nameWigner          = "wigner"
   character (len=*), parameter :: nameHedinLundqvist  = "hedin-lundqvist"
   character (len=*), parameter :: nameVoskoWilkNusair = "vosko-wilk-nusair"

   ! THE CONSTANTS OF WIGNER'S CORRELATION (E. Wigner, Phys. Rev. 46, 1002
   !   (1934)), in the form long used with this method:
   !!   e_c = -0.44 / (r_s + 7.8)   Hartree
   real (kind=double), parameter :: wignerStrength = 0.44_double
   real (kind=double), parameter :: wignerOffset   = 7.8_double

   ! THE CONSTANTS OF HEDIN AND LUNDQVIST'S CORRELATION (L. Hedin and B. I.
   !   Lundqvist, J. Phys. C 4, 2064 (1971)). The strength is 0.045
   !   Rydberg, which is 0.0225 Hartree; the density parameter is measured
   !   in units of 21 Bohr.
   real (kind=double), parameter :: hedinLundqvistStrength = 0.0225_double
   real (kind=double), parameter :: hedinLundqvistRadius   = 21.0_double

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
!   one point, for the functional the caller names. This is the one
!   subroutine of the module that the rest of atomRSCF calls.
!
!!   in:   functionalName    one of the four names at the head of the
!!                           module
!!         useExchangeRel    .true. to add the relativistic correction
!!                           to exchange
!!         lightSpeed        the speed of light, in atomic units, that
!!                           the caller solves its equation with (used
!!                           only for the correction)
!!         totalRho          the density of all the electrons at the
!!                           point, in electrons per cubic Bohr
!!   out:  exchCorrEnergy    exchange-correlation energy for each
!!                           electron, in Hartree
!!         exchCorrPot       exchange-correlation potential, in Hartree
!
! The functional is called with a spin difference of zero, and the
!   potential of a spin-up electron (which then equals that of a spin-down
!   electron) is the potential returned.
!
! THE RELATIVISTIC CORRECTION TO EXCHANGE weakens the exchange where the
!   density is so high that the fastest electrons move at a good fraction
!   of the speed of light, which is close to a heavy nucleus (see
!   exchangeRelCorrection in ../xcFunctionals.f90). All four functionals
!   here have the same exchange, so the correction is the same addition
!   whichever of them is in use, and it is made here, after the
!   functional, and not inside each one.
!
! Like every functional, this subroutine writes no message. If the name is
!   not one of the four, it returns two zeros. A caller that reads the
!   name from a file asks isKnownFunctional first and stops with its own
!   message.
!
! The choice by name lives here only until O_XCFunctionals holds more
!   than one functional and gains a subroutine that chooses.
subroutine evaluateXC (functionalName, useExchangeRel, lightSpeed, &
      & totalRho, exchCorrEnergy, exchCorrPot)

   ! Import the functional and the correction that have one coding.
   use O_XCFunctionals, only: ceperleyAlder, exchangeRelCorrection

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   character (len=*), intent (in)   :: functionalName
   logical, intent (in)             :: useExchangeRel
   real (kind=double), intent (in)  :: lightSpeed     ! In atomic units.
   real (kind=double), intent (in)  :: totalRho       ! Density at the point.
   real (kind=double), intent (out) :: exchCorrEnergy ! For each electron.
   real (kind=double), intent (out) :: exchCorrPot    ! The potential.

   ! Define the local variables.
   real (kind=double), parameter :: noSpinDiff = 0.0_double
   real (kind=double) :: potUp       ! Potential of a spin-up electron.
   real (kind=double) :: potDown     ! The same number, for spin down.
   real (kind=double) :: addedEnergy ! What the correction adds, energy.
   real (kind=double) :: addedPot    ! What the correction adds, potential.

   select case (trim(functionalName))
   case (nameCeperleyAlder)
      call ceperleyAlder (totalRho, noSpinDiff, exchCorrEnergy, potUp, &
            & potDown)
   case (nameWigner)
      call wigner (totalRho, noSpinDiff, exchCorrEnergy, potUp, potDown)
   case (nameHedinLundqvist)
      call hedinLundqvist (totalRho, noSpinDiff, exchCorrEnergy, potUp, &
            & potDown)
   case (nameVoskoWilkNusair)
      call voskoWilkNusair (totalRho, noSpinDiff, exchCorrEnergy, potUp, &
            & potDown)
   case default
      exchCorrEnergy = 0.0_double
      exchCorrPot    = 0.0_double
      return
   end select

   exchCorrPot = potUp

   if (useExchangeRel) then
      call exchangeRelCorrection (totalRho, lightSpeed, addedEnergy, &
            & addedPot)
      exchCorrEnergy = exchCorrEnergy + addedEnergy
      exchCorrPot    = exchCorrPot    + addedPot
   endif

end subroutine evaluateXC


! Is this the name of a functional that evaluateXC can evaluate?
function isKnownFunctional (functionalName)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variable passed to this function, and its result.
   character (len=*), intent (in) :: functionalName
   logical :: isKnownFunctional

   select case (trim(functionalName))
   case (nameCeperleyAlder, nameWigner, nameHedinLundqvist, &
         & nameVoskoWilkNusair)
      isKnownFunctional = .true.
   case default
      isKnownFunctional = .false.
   end select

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


! Wigner's functional: the exchange of the uniform electron gas plus
!   Wigner's interpolation formula for its correlation energy. With r_s
!   the density parameter, (3 / (4 pi rho))^(1/3), in Bohr:
!
!!   e_c = -0.44 / (r_s + 7.8)
!!   v_c = -0.44 (4 r_s / 3 + 7.8) / (r_s + 7.8)^2
!
!   in Hartree. The potential follows from the energy as it does for any
!   functional: v_c is the derivative of rho * e_c with respect to rho,
!   which in terms of r_s is e_c - (r_s / 3) d(e_c)/d(r_s).
!
! THE ENGINE HAS ITS OWN CODING OF THIS FUNCTIONAL (wignerXC and
!   wignerXCEnergy in src/imago/potentialUpdate.F90). See the head of the
!   module before changing anything here.
!
! Valid for a spin difference of zero only: spinDiffRho is not used, and
!   potUp and potDown are returned equal.
subroutine wigner (totalRho, spinDiffRho, exchCorrEnergy, potUp, potDown)

   ! Import the constants and the shared exchange.
   use O_Constants, only: pi, smallThresh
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
   densityParam = (3.0_double / (4.0_double * pi * totalRho)) &
         & **(1.0_double / 3.0_double)

   corrEnergy = -wignerStrength / (densityParam + wignerOffset)
   corrPot    = -wignerStrength &
         & * (4.0_double * densityParam / 3.0_double + wignerOffset) &
         & / (densityParam + wignerOffset)**2

   exchCorrEnergy = exchEnergy + corrEnergy
   potUp          = exchPot + corrPot
   potDown        = potUp

end subroutine wigner


! The functional of Hedin and Lundqvist: the exchange of the uniform
!   electron gas plus their formula for its correlation. With r_s the
!   density parameter and x = r_s / 21:
!
!!   e_c = -0.0225 [ (1 + x^3) ln(1 + 1/x) + x/2 - x^2 - 1/3 ]
!!   v_c = -0.0225 ln(1 + 1/x)
!
!   in Hartree, with v_c the derivative of rho * e_c with respect to rho.
!
! A NOTE ON PRECISION. For large x (a very low density) the bracket of
!   e_c is a small difference of large numbers: its value approaches
!   (3/4)/x while its terms grow as x^2. No special care is taken here,
!   because the lowest density this subroutine works at, smallThresh,
!   is r_s = 288 and x = 13.7, where the bracket has lost about four of
!   its sixteen digits and no more. Whoever lowers that threshold by many
!   orders of magnitude should change over, above x of a few hundred, to
!   the expansion
!
!!   [ ... ] = (3/4)/x - (3/10)/x^2 + (1/6)/x^3
!
! THE ENGINE HAS ITS OWN CODING OF THIS FUNCTIONAL (hedinLundqvistXC and
!   hedinLundqvistXCEnergy in src/imago/potentialUpdate.F90). See the
!   head of the module before changing anything here.
!
! Valid for a spin difference of zero only: spinDiffRho is not used, and
!   potUp and potDown are returned equal.
subroutine hedinLundqvist (totalRho, spinDiffRho, exchCorrEnergy, potUp, &
      & potDown)

   ! Import the constants and the shared exchange.
   use O_Constants, only: pi, smallThresh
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
   real (kind=double) :: scaledParam  ! x = r_s / 21.
   real (kind=double) :: logTerm      ! ln(1 + 1/x).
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
   densityParam = (3.0_double / (4.0_double * pi * totalRho)) &
         & **(1.0_double / 3.0_double)
   scaledParam  = densityParam / hedinLundqvistRadius
   logTerm      = log(1.0_double + 1.0_double / scaledParam)

   corrPot    = -hedinLundqvistStrength * logTerm
   corrEnergy = -hedinLundqvistStrength &
         & * ((1.0_double + scaledParam**3) * logTerm &
         & + scaledParam / 2.0_double - scaledParam**2 &
         & - 1.0_double / 3.0_double)

   exchCorrEnergy = exchEnergy + corrEnergy
   potUp          = exchPot + corrPot
   potDown        = potUp

end subroutine hedinLundqvist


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
   densityParam = (3.0_double / (4.0_double * pi * totalRho)) &
         & **(1.0_double / 3.0_double)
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
