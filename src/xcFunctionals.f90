!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The exchange-correlation functionals (ARCHITECTURE 18; DESIGN 29, 30, 38,
!   39, 40 and 41; PSEUDOCODE 53.2, 55.2, 64.2, 65.2, 66.2 and 67.2).
!
! WHAT A FUNCTIONAL IS. In density functional theory the many-body part of
!   the energy of the electrons (everything beyond their classical
!   electrostatic repulsion and the kinetic energy of independent
!   particles) is written as a functional of the electron density. In the
!   local density approximation that energy is built up point by point: at
!   each point in space the electrons are taken to have the
!   exchange-correlation energy that a uniform electron gas of the same
!   density would have. A "functional" in this module is one published
!   formula for that energy of the uniform gas, together with the
!   potential that follows from it.
!
!   The density of an atom or a solid is not uniform, and a functional of
!   the gradient corrects for that. It still starts from the uniform gas
!   at the density of the point, and it then changes that energy by an
!   amount that depends on how fast the density changes from place to
!   place there. Where the density does not change at all it gives the
!   answer of the uniform gas. One functional here is of that kind, the
!   one of Perdew, Burke and Ernzerhof.
!
! THE CONTRACT EVERY FUNCTIONAL IN THIS MODULE KEEPS. A functional is one
!   subroutine, and the subroutine answers one question: at a point where
!   the electron density is this, what is the exchange-correlation energy
!   for each electron and what potential does an electron of each spin
!   direction feel?
!
!!   in:   totalRho        density of all the electrons at the point
!!         spinDiffRho     density of spin-up electrons less that of
!!                         spin-down electrons at the point
!!   out:  exchCorrEnergy  exchange-correlation energy for each electron
!!         potUp           potential felt by a spin-up electron
!!         potDown         potential felt by a spin-down electron
!
!   A FUNCTIONAL OF THE GRADIENT takes three more numbers in, after the
!   two densities, and gives three more out, after the three results.
!   The three in are made from the gradient of the density (grad rho)
!   and the gradient of the spin difference (grad s) at the point:
!
!!   in:   gradSqTotal       (grad rho) dot (grad rho): the square of
!!                           the size of the gradient of the density
!!         gradTotalDotSpin  (grad rho) dot (grad s)
!!         gradSqSpin        (grad s) dot (grad s)
!
!   None of the three depends on how the x, y and z axes are chosen, so
!   the functional needs to know nothing about the axes of the caller.
!   Without spin polarization the last two are zero.
!
!   Such a functional does NOT return a finished potential, and this is
!   the one place where it differs from a functional of the density
!   alone. With f = rho * e the energy in a unit volume, it returns
!
!!   out:  potUp, potDown    the derivative of f with respect to the
!!                           density of each spin direction, the three
!!                           numbers above held fixed
!!         energyByGradSqTotal, energyByGradTotalDotSpin,
!!         energyByGradSqSpin
!!                           the derivative of f with respect to each
!!                           of the three numbers, the densities held
!!                           fixed
!
!   The reason is that the true potential of such a functional contains
!   the divergence of a vector, and so second derivatives of the
!   density, which a caller may not have or may not wish to form. For
!   equal spin populations, writing f_sigma for energyByGradSqTotal,
!
!!   v = potUp - 2 div( f_sigma grad rho )
!
!   A caller that needs the potential at a point takes that divergence
!   itself. A caller that needs the integral of the potential against
!   some function G (which is what a program working in Gaussians
!   needs) never takes it at all: moving the derivative onto G gives
!
!!   integral of v G
!!      = integral of [ potUp G + 2 f_sigma (grad rho) dot (grad G) ]
!
!   in which nothing is differentiated twice. This is the form used by
!   the libxc library of functionals (https://libxc.gitlab.io/), adopted
!   so that the library can later stand behind this module with no
!   change to a caller (ARCHITECTURE 18.10). The library works with the
!   gradients of the two spin densities; this module works with the
!   total and the spin difference, as every functional here does, and
!   the two sets carry the same information.
!
!   - Everything is in Hartree atomic units, in and out: densities in
!     electrons per cubic Bohr, energies and potentials in Hartree.
!   - A calculation that is not spin polarized calls the same subroutine
!     with a spin difference of zero. There is no second coding of a
!     functional for that case, so the two cannot drift apart.
!   - The subroutine keeps nothing and reads nothing. It has no data that
!     changes, opens no file and writes no message. The same arguments
!     give the same answer on every process and in every program. (One
!     exception to "writes no message": the subroutine pbe has no formula
!     for unequal spin populations, and if it is given a spin difference
!     that is not zero it stops the program with a message. A silent
!     answer there would be a wrong answer.)
!   - The subroutine knows the physics of the functional and no more. It
!     does not know the code numbers of xc_code.dat, the mesh of points,
!     the Gaussians of the potential, or which electrons are core
!     electrons. All of that stays with the caller.
!   - The potential is the derivative of the energy. With e the energy for
!     each electron, the energy in a unit volume is rho * e, and the
!     potential of a spin direction is the derivative of rho * e with
!     respect to the density of electrons of that spin direction. (For a
!     functional of the gradient that derivative is only the first part
!     of the potential; see above.)
!
! WHAT IS HERE. Five functionals:
!
!!   ceperleyAlder    Ceperley-Alder, for any degree of spin
!!                    polarization.
!!   wigner           Wigner, for equal spin populations only.
!!   hedinLundqvist   Hedin-Lundqvist, for equal spin populations only.
!!   vonBarthHedin    von Barth-Hedin, for any degree of spin
!!                    polarization.
!!   pbe              Perdew, Burke and Ernzerhof, a functional of the
!!                    gradient, for equal spin populations only. Its two
!!                    parts can be called alone: pbeExchange and
!!                    pbeCorrelation.
!
!   and one correction that can be added to any functional of the density
!   alone, the relativistic correction to exchange (the subroutine
!   exchangeRelCorrection). The exchange of the unpolarized electron gas,
!   which all of them need and which every local functional shares, is the
!   subroutine exchangeUnpol.
!
! HOW A PROGRAM CALLS A FUNCTIONAL. A program does not choose among the
!   five subroutines itself. It has the NAME of a functional, the word
!   that the table xc_code.dat or an input file uses for it, and it calls
!   two routines of this module:
!
!!   functionalIndex      once, when the name is read: turns the name
!!                        into a number that stands for the functional
!!   evaluateFunctional   whenever the functional is wanted: given that
!!                        number and the densities at ALL the points of
!!                        a mesh, as arrays, returns arrays of results
!
!   and it may ask two questions of the number: functionalUsesGradient
!   (must the three gradient numbers be supplied?) and
!   functionalAllowsSpin (is there a coding for unequal spin
!   populations?). The choice among the functionals is therefore made in
!   exactly one place, inside evaluateFunctional. A functional added to
!   this module is added there and is at once available to every program
!   that compiles the module. The five subroutines stay public all the
!   same, because the test of a functional against the numbers of its
!   paper is clearest when it calls that functional by itself.
!
! A FUNCTIONAL FOR EQUAL SPIN POPULATIONS ONLY. Neither Wigner's formula
!   nor Hedin and Lundqvist's has a form for a gas with more electrons of
!   one spin direction than of the other. Their subroutines take the same
!   arguments as every other functional, so that all functionals are
!   called alike, but they are valid for a spin difference of zero ONLY:
!   they do not look at the spin difference they are given, and they
!   return the same potential for both spin directions. A calculation
!   with spin polarization must choose a functional that has it. (The
!   functional of Perdew, Burke and Ernzerhof does have a published form
!   for unequal spin populations; it is the coding here that covers equal
!   populations only, and that is why pbe refuses a spin difference
!   rather than ignoring it.)
!
! WHO USES THIS MODULE. The engine (imago, through makeExchCorrPot of
!   scfExchCorrPot.F90) and the atomic program atomRSCF both compile this
!   file, so that the atom that makes a basis set and the solid that uses
!   it are held to one coding of each functional. The module uses nothing
!   but the precision kinds and two constants, so a test program can link
!   it with no crystal, no files and no self-consistent cycle
!   (imago/auxiliary/xcFunctionalTest.f90; tests/test_xc_functionals.py).
!
!****************************************************************************
module O_XCFunctionals

   ! Import the precision variables.
   use O_Kinds

   ! Import pi, for the constants declared below that are made from it,
   !   and the cube root, which almost every functional takes of the
   !   density (O_MathSubs explains why a cube root is not written as a
   !   power).
   use O_Constants, only: pi
   use O_MathSubs, only: cubeRoot

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Everything is private except what is named here: the nine subroutines
   !   of the functionals and their parts, then what a program uses to
   !   choose a functional by its name and to call it.
   private
   public :: ceperleyAlder
   public :: wigner
   public :: hedinLundqvist
   public :: vonBarthHedin
   public :: pbe
   public :: pbeExchange
   public :: pbeCorrelation
   public :: exchangeRelCorrection
   public :: exchangeUnpol
   public :: nameWigner, nameCeperleyAlder, nameHedinLundqvist
   public :: nameVonBarthHedin, namePbe
   public :: functionalUnknown
   public :: functionalIndex
   public :: functionalUsesGradient, functionalAllowsSpin
   public :: evaluateFunctional

   ! THE NAMES OF THE FUNCTIONALS, as the first column of the table
   !   xc_code.dat and the input of the atomic program write them. They
   !   are constants here so that no program types one of these words a
   !   second time.
   character (len=*), parameter :: nameWigner         = "wigner"
   character (len=*), parameter :: nameCeperleyAlder  = "ceperley-alder"
   character (len=*), parameter :: nameHedinLundqvist = "hedin-lundqvist"
   character (len=*), parameter :: nameVonBarthHedin  = "von-barth-hedin"
   character (len=*), parameter :: namePbe            = "pbe"

   ! THE NUMBER THAT STANDS FOR A FUNCTIONAL. Comparing words at every
   !   point of every mesh would be wasted work, so a program turns the
   !   name into one of the numbers below once, with functionalIndex, and
   !   keeps it. The numbers mean nothing outside this module and are
   !   written in no file. That is why the five are private: a program
   !   compares the number it was given with functionalUnknown (the answer
   !   for a word that is the name of no functional here) and with nothing
   !   else, and learns what it needs to know about the functional from
   !   functionalUsesGradient and functionalAllowsSpin.
   integer, parameter :: functionalUnknown   = 0
   integer, parameter :: indexWigner         = 1
   integer, parameter :: indexCeperleyAlder  = 2
   integer, parameter :: indexHedinLundqvist = 3
   integer, parameter :: indexVonBarthHedin  = 4
   integer, parameter :: indexPbe            = 5

   ! THE CONSTANTS OF WIGNER'S CORRELATION (E. Wigner, Phys. Rev. 46, 1002
   !   (1934)), in the form long used with this method:
   !!   e_c = -0.44 / (r_s + 7.8)   Hartree
   real (kind=double), parameter :: wignerStrength = 0.44_double
   real (kind=double), parameter :: wignerOffset   = 7.8_double

   ! THE CONSTANTS OF HEDIN AND LUNDQVIST'S CORRELATION (L. Hedin and B. I.
   !   Lundqvist, J. Phys. C 4, 2064 (1971)). The strength is 0.045
   !   Rydberg, which is 0.0225 Hartree; the density parameter is measured
   !   in units of 21 Bohr.
   !
   ! The functional of von Barth and Hedin (the subroutine vonBarthHedin)
   !   uses these same two constants for its gas with equal spin
   !   populations, and forms the two of its fully polarized gas from them
   !   (half the strength; 2^(4/3) times the radius). The constants are
   !   written once, here, so that the two functionals cannot drift apart.
   real (kind=double), parameter :: hedinLundqvistStrength = 0.0225_double
   real (kind=double), parameter :: hedinLundqvistRadius   = 21.0_double

   ! THE CONSTANTS OF THE CEPERLEY-ALDER FUNCTIONAL.
   !
   ! Ceperley and Alder (1980) computed the energy of the uniform electron
   !   gas numerically at a number of densities. Perdew and Zunger (1981)
   !   fitted a formula to those energies, and it is their fit that is
   !   coded here (see perdewZungerCorr below for the formula). Two states
   !   of the gas are fitted, each with its own seven constants:
   !
   !!   Unpol   the unpolarized gas: as many spin-up as spin-down
   !!           electrons at every point (zeta = 0).
   !!   Pol     the fully polarized gas: every electron has the same
   !!           spin direction (zeta = +1 or -1).
   !
   ! A NOTE ON NAMES. Older Imago routines called these two states
   !   "paramagnetic" (with the letter P) and "ferromagnetic" (with the
   !   letter F). Perdew and Zunger call them U and P. The letter P
   !   therefore means opposite things in the two conventions, and the
   !   names here use neither letter.
   !
   ! THE CONSTANTS ARE IN HARTREE. This matters, because the electron gas
   !   literature often works in Rydberg (1 Hartree = 2 Rydberg) and a
   !   mistaken unit halves or doubles the correlation. Three facts show
   !   the unit (DESIGN 29.2):
   !!   1. At high density the correlation energy is A ln(r_s) + ..., and
   !!      A is known exactly: (1 - ln 2) / pi^2 = 0.031091 Hartree. The
   !!      fitted A of the unpolarized gas is 0.0311.
   !!   2. The fit has one formula for r_s >= 1 and another for r_s < 1.
   !!      The two meet at r_s = 1 only if both are in the same unit, and
   !!      they do meet: -0.059632 against B + D = -0.0596.
   !!   3. The same holds for the polarized gas: -0.031701 against
   !!      B + D = -0.0317.
   !
   ! The first three constants serve r_s >= 1 and the last four r_s < 1.
   real (kind=double), parameter :: gammaUnpol      = -0.1423_double
   real (kind=double), parameter :: beta1Unpol      =  1.0529_double
   real (kind=double), parameter :: beta2Unpol      =  0.3334_double
   real (kind=double), parameter :: logCoeffUnpol   =  0.0311_double ! A
   real (kind=double), parameter :: constCoeffUnpol = -0.0480_double ! B
   real (kind=double), parameter :: rsLogCoeffUnpol =  0.0020_double ! C
   real (kind=double), parameter :: rsCoeffUnpol    = -0.0116_double ! D

   real (kind=double), parameter :: gammaPol        = -0.0843_double
   real (kind=double), parameter :: beta1Pol        =  1.3981_double
   real (kind=double), parameter :: beta2Pol        =  0.2611_double
   real (kind=double), parameter :: logCoeffPol     =  0.01555_double ! A
   real (kind=double), parameter :: constCoeffPol   = -0.0269_double  ! B
   real (kind=double), parameter :: rsLogCoeffPol   =  0.0007_double  ! C
   real (kind=double), parameter :: rsCoeffPol      = -0.0048_double  ! D

   ! THE CONSTANTS OF THE FUNCTIONAL OF PERDEW, BURKE AND ERNZERHOF (J. P.
   !   Perdew, K. Burke and M. Ernzerhof, Phys. Rev. Lett. 77, 3865
   !   (1996)). The functional has no fitted constant: each of these
   !   follows from a condition that the exact functional is known to
   !   obey.
   !
   !!   pbeKappa   sets the largest factor by which exchange can exceed
   !!              that of the uniform gas, 1 + kappa = 1.804 (their
   !!              equation 14 and the bound discussed below it).
   !!   pbeBeta    the coefficient of the first gradient correction to the
   !!              correlation of the uniform gas at high density (below
   !!              their equation 4).
   !
   !   Two more constants of the paper are each defined by a formula, and
   !   are computed where they are used so that no digits are lost to
   !   typing:
   !
   !!   gamma = (1 - ln 2) / pi^2      = 0.031091   (below equation 4)
   !!   mu    = beta pi^2 / 3          = 0.21951    (below equation 12)
   real (kind=double), parameter :: pbeKappa = 0.804_double
   real (kind=double), parameter :: pbeBeta  = 0.0667245506031492_double

   ! THE CONSTANTS OF PERDEW AND WANG'S FIT TO THE CORRELATION ENERGY OF THE
   !   UNIFORM GAS (J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244
   !   (1992)), which is the uniform gas that the functional above starts
   !   from. These are the six of their table I in the column for equal
   !   spin populations; the formula is with the subroutine perdewWangCorr.
   !
   ! perdewWangStrength is their A, which they print as 0.031091. It is the
   !   same quantity as gamma above, (1 - ln 2) / pi^2 =
   !   0.0310906908..., held here to the seven figures that the routines
   !   distributed by the authors of the functional carry. The two differ
   !   by three parts in ten million.
   real (kind=double), parameter :: perdewWangStrength = 0.0310907_double
   real (kind=double), parameter :: perdewWangAlpha1   = 0.21370_double
   real (kind=double), parameter :: perdewWangBeta1    = 7.5957_double
   real (kind=double), parameter :: perdewWangBeta2    = 3.5876_double
   real (kind=double), parameter :: perdewWangBeta3    = 1.6382_double
   real (kind=double), parameter :: perdewWangBeta4    = 0.49294_double

   ! NUMBERS THAT SEVERAL FUNCTIONALS SHARE. None depends on the density,
   !   so each is fixed here once and not worked out again at every point
   !   of the mesh.
   !
   ! The two fractions are formed by division so that they carry the full
   !   precision of a double. (Written as a decimal, 0.33333333 has only
   !   the digits that were typed.)
   !
   ! The cube roots of constants are written as powers, which the rest of
   !   this module avoids. A parameter must be given by an expression that
   !   the compiler can evaluate, and a call to cubeRoot is not one. There
   !   is no cost: the compiler works each number out once, when this file
   !   is compiled, and no power is computed when the program runs.
   !
   !!   cubeRootOfTwo             2^(1/3): the exchange of the fully
   !!                             polarized gas is this times that of the
   !!                             unpolarized gas.
   !!   spinWeightNorm            2^(4/3) - 2: the divisor of the weight
   !!                             f(zeta) between the two states.
   !!   cubeRootOfThreeOverPi     (3/pi)^(1/3), of the exchange energy.
   !!   densityParamFactor        (3/(4 pi))^(1/3): the density parameter
   !!                             r_s is this over the cube root of rho.
   !!   cubeRootOfNinePiOverFour  (9 pi/4)^(1/3): the Fermi wave number
   !!                             times r_s, whatever the density.
   real (kind=double), parameter :: oneThird   = 1.0_double / 3.0_double
   real (kind=double), parameter :: fourThirds = 4.0_double / 3.0_double
   real (kind=double), parameter :: cubeRootOfTwo = 2.0_double**oneThird
   real (kind=double), parameter :: spinWeightNorm = &
         & 2.0_double * cubeRootOfTwo - 2.0_double
   real (kind=double), parameter :: cubeRootOfThreeOverPi = &
         & (3.0_double / pi)**oneThird
   real (kind=double), parameter :: densityParamFactor = &
         & (3.0_double / (4.0_double * pi))**oneThird
   real (kind=double), parameter :: cubeRootOfNinePiOverFour = &
         & (9.0_double * pi / 4.0_double)**oneThird

   contains


! The Ceperley-Alder local density functional: the exchange of the uniform
!   electron gas, plus the correlation energy that Ceperley and Alder
!   computed for it as fitted by Perdew and Zunger, for any degree of spin
!   polarization (DESIGN 29.3).
!
! THE TWO VARIABLES. The functional is written in terms of
!
!!   r_s  = (3 / (4 pi rho))^(1/3)    the radius, in Bohr, of the sphere
!!                                    that holds one electron on average
!!   zeta = s / rho                   the spin fraction, from -1 to 1
!
!   with rho the total density and s the spin difference. A high density
!   is a small r_s.
!
! THE TWO STATES. Exchange and correlation are each known for the
!   unpolarized gas (zeta = 0) and for the fully polarized gas (zeta = 1
!   or -1). With e the energy for each electron and v the potential of
!   each state (exchange and correlation added together):
!
!!   e_Unpol = e_x_Unpol + e_c_Unpol      v_Unpol = v_x_Unpol + v_c_Unpol
!!   e_Pol   = e_x_Pol   + e_c_Pol        v_Pol   = v_x_Pol   + v_c_Pol
!
!   The exchange of the polarized gas is 2^(1/3) times that of the
!   unpolarized gas at the same total density, and in each state the
!   exchange potential is 4/3 of the exchange energy.
!
! BETWEEN THE TWO STATES. A gas that is partly polarized is given an
!   energy between those of the two states, weighted by a function f of
!   the spin fraction that is 0 at zeta = 0 and 1 at zeta = 1 or -1:
!
!!   f(zeta)  = [ (1 + zeta)^(4/3) + (1 - zeta)^(4/3) - 2 ]
!!              / (2^(4/3) - 2)
!!   f'(zeta) = (4/3) [ (1 + zeta)^(1/3) - (1 - zeta)^(1/3) ]
!!              / (2^(4/3) - 2)
!!
!!   e_xc   = e_Unpol + f (e_Pol - e_Unpol)
!!   v_up   = v_Unpol + f (v_Pol - v_Unpol)
!!            + (e_Pol - e_Unpol) ( 1 - zeta) f'
!!   v_down = v_Unpol + f (v_Pol - v_Unpol)
!!            + (e_Pol - e_Unpol) (-1 - zeta) f'
!
!   For exchange this weighting is exact. For correlation it is the
!   approximation that Perdew and Zunger adopt.
!
! WHY THE POTENTIALS HAVE THE EXTRA TERM IN f'. A potential is the change
!   of the energy when a little density of one spin direction is added.
!   Adding spin-up density raises the total density, which is what the
!   first two terms account for, and it also raises the spin fraction,
!   which moves the gas toward the polarized state. The last term is the
!   energy of that move. Adding spin-down density lowers the spin
!   fraction instead, which is why the term has the opposite sense for
!   the spin-down potential.
!
! A calculation with no spin polarization passes spinDiffRho = 0. Then
!   zeta, f and f' are all exactly zero (the cube root of 1 is exactly
!   1 in floating point arithmetic), the results are those of the
!   unpolarized gas, and the two potentials are equal. No separate branch
!   is needed for that case.
subroutine ceperleyAlder (totalRho, spinDiffRho, exchCorrEnergy, potUp, &
      & potDown)

   ! Import the constants needed here.
   use O_Constants, only: pi, smallThresh

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), intent (in)  :: totalRho    ! Density of all electrons.
   real (kind=double), intent (in)  :: spinDiffRho ! Spin up less spin down.
   real (kind=double), intent (out) :: exchCorrEnergy ! For each electron.
   real (kind=double), intent (out) :: potUp       ! Potential, spin up.
   real (kind=double), intent (out) :: potDown     ! Potential, spin down.

   ! Define the local variables.
   real (kind=double) :: densityParam ! r_s.
   real (kind=double) :: spinFraction ! zeta.
   real (kind=double) :: rootUp       ! Cube root of 1 + zeta.
   real (kind=double) :: rootDown     ! Cube root of 1 - zeta.
   real (kind=double) :: exchUnpol    ! Exchange energy, unpolarized gas.
   real (kind=double) :: exchPotUnpol ! Exchange potential, unpolarized gas.
   real (kind=double) :: exchPol      ! Exchange energy, polarized gas.
   real (kind=double) :: corrUnpol    ! Correlation energy, unpolarized.
   real (kind=double) :: corrPotUnpol ! Correlation potential, unpolarized.
   real (kind=double) :: corrPol      ! Correlation energy, polarized.
   real (kind=double) :: corrPotPol   ! Correlation potential, polarized.
   real (kind=double) :: energyUnpol  ! e_Unpol of the comment above.
   real (kind=double) :: energyPol    ! e_Pol.
   real (kind=double) :: potUnpol     ! v_Unpol.
   real (kind=double) :: potPol       ! v_Pol.
   real (kind=double) :: spinWeight   ! f(zeta).
   real (kind=double) :: spinWeightSlope ! f'(zeta).
   real (kind=double) :: potBoth      ! The part common to both potentials.

   ! Where there are (almost) no electrons there is nothing to compute,
   !   and r_s would overflow.
   if (totalRho < smallThresh) then
      exchCorrEnergy = 0.0_double
      potUp          = 0.0_double
      potDown        = 0.0_double
      return
   endif


   ! The density parameter r_s and the spin fraction zeta. The spin
   !   fraction is confined to the range -1 to 1, on which the weight
   !   f(zeta) is defined: one unit of rounding beyond it would put a
   !   negative number under a cube root below.
   densityParam = densityParamFactor / cubeRoot(totalRho)
   spinFraction = spinDiffRho / totalRho
   spinFraction = max(-1.0_double, min(1.0_double, spinFraction))

   ! Exchange of the two states, as an energy for each electron.
   call exchangeUnpol (totalRho, exchUnpol, exchPotUnpol)
   exchPol = cubeRootOfTwo * exchUnpol

   ! Correlation of the two states: the same formula with each state's
   !   own seven constants.
   call perdewZungerCorr (densityParam, gammaUnpol, beta1Unpol, &
         & beta2Unpol, logCoeffUnpol, constCoeffUnpol, rsLogCoeffUnpol, &
         & rsCoeffUnpol, corrUnpol, corrPotUnpol)
   call perdewZungerCorr (densityParam, gammaPol, beta1Pol, beta2Pol, &
         & logCoeffPol, constCoeffPol, rsLogCoeffPol, rsCoeffPol, &
         & corrPol, corrPotPol)

   ! Exchange and correlation together, for each state.
   energyUnpol = exchUnpol + corrUnpol
   energyPol   = exchPol   + corrPol
   potUnpol    = exchPotUnpol         + corrPotUnpol
   potPol      = fourThirds * exchPol + corrPotPol

   ! The weight between the two states, f(zeta), and its slope.
   !   Both are made from the cube roots of 1 + zeta and 1 - zeta: the
   !   power 4/3 of a number is the number times its cube root.
   rootUp   = cubeRoot(1.0_double + spinFraction)
   rootDown = cubeRoot(1.0_double - spinFraction)
   spinWeight = ((1.0_double + spinFraction) * rootUp &
         & + (1.0_double - spinFraction) * rootDown - 2.0_double) &
         & / spinWeightNorm
   spinWeightSlope = fourThirds * (rootUp - rootDown) / spinWeightNorm

   ! The energy for each electron, and the potential of each direction.
   exchCorrEnergy = energyUnpol + spinWeight * (energyPol - energyUnpol)
   potBoth = potUnpol + spinWeight * (potPol - potUnpol)
   potUp   = potBoth + (energyPol - energyUnpol) &
         & * ( 1.0_double - spinFraction) * spinWeightSlope
   potDown = potBoth + (energyPol - energyUnpol) &
         & * (-1.0_double - spinFraction) * spinWeightSlope

end subroutine ceperleyAlder


! The correlation energy for each electron, and the correlation potential,
!   of one state of the uniform electron gas (unpolarized or fully
!   polarized) in the fit of Perdew and Zunger. The caller says which
!   state by passing that state's seven constants.
!
! The fit has one formula for low density and another for high density,
!   with r_s the density parameter (see ceperleyAlder):
!
!!   r_s >= 1  (low density):
!!     e_c = gamma / (1 + beta1 sqrt(r_s) + beta2 r_s)
!!     v_c = e_c (1 + (7/6) beta1 sqrt(r_s) + (4/3) beta2 r_s)
!!               / (1 + beta1 sqrt(r_s) + beta2 r_s)
!!
!!   r_s < 1   (high density):
!!     e_c = A ln(r_s) + B + C r_s ln(r_s) + D r_s
!!     v_c = A ln(r_s) + (B - A/3) + (2/3) C r_s ln(r_s)
!!           + (2 D - C) r_s / 3
!
!   In both, v_c is the derivative of rho * e_c with respect to rho, which
!   in terms of r_s is e_c - (r_s / 3) d(e_c)/d(r_s). The logarithm is the
!   natural logarithm. The arguments logCoeff, constCoeff, rsLogCoeff and
!   rsCoeff are the A, B, C and D of the formula.
!
! r_s = 1 exactly takes the formula for low density. The two formulas
!   differ there by about 3e-5 Hartree for the unpolarized gas, because
!   the published constants are rounded to four figures. That small step
!   is a property of the functional as published and is left as it is.
!
! This is one subroutine, called twice, so that the formula is typed in
!   one place only.
subroutine perdewZungerCorr (densityParam, gamma, beta1, beta2, logCoeff, &
      & constCoeff, rsLogCoeff, rsCoeff, corrEnergy, corrPot)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), intent (in)  :: densityParam ! r_s.
   real (kind=double), intent (in)  :: gamma, beta1, beta2 ! For r_s >= 1.
   real (kind=double), intent (in)  :: logCoeff     ! A, for r_s < 1.
   real (kind=double), intent (in)  :: constCoeff   ! B, for r_s < 1.
   real (kind=double), intent (in)  :: rsLogCoeff   ! C, for r_s < 1.
   real (kind=double), intent (in)  :: rsCoeff      ! D, for r_s < 1.
   real (kind=double), intent (out) :: corrEnergy   ! For each electron.
   real (kind=double), intent (out) :: corrPot      ! Correlation potential.

   ! Define the local variables.
   real (kind=double) :: rootParam   ! sqrt(r_s).
   real (kind=double) :: denominator ! 1 + beta1 sqrt(r_s) + beta2 r_s.
   real (kind=double) :: logParam    ! ln(r_s).

   if (densityParam >= 1.0_double) then
      rootParam   = sqrt(densityParam)
      denominator = 1.0_double + beta1 * rootParam + beta2 * densityParam
      corrEnergy  = gamma / denominator
      corrPot     = corrEnergy * (1.0_double &
            & + (7.0_double / 6.0_double) * beta1 * rootParam &
            & + (4.0_double / 3.0_double) * beta2 * densityParam) &
            & / denominator
   else
      logParam   = log(densityParam)
      corrEnergy = logCoeff * logParam + constCoeff &
            & + rsLogCoeff * densityParam * logParam &
            & + rsCoeff * densityParam
      corrPot    = logCoeff * logParam &
            & + (constCoeff - logCoeff / 3.0_double) &
            & + (2.0_double / 3.0_double) * rsLogCoeff * densityParam &
            & * logParam &
            & + (2.0_double * rsCoeff - rsLogCoeff) * densityParam &
            & / 3.0_double
   endif

end subroutine perdewZungerCorr


! The exchange energy for each electron, and the exchange potential, of
!   the unpolarized uniform electron gas (Dirac's exchange):
!
!!   e_x = -(3/4) (3/pi)^(1/3) rho^(1/3)   =  -0.458165 / r_s
!!   v_x = (4/3) e_x
!
!   Exchange is the lowering of the energy that comes from the rule that
!   two electrons of the same spin cannot be at the same place: each
!   electron is surrounded by a region that other electrons of its spin
!   avoid, and so it is repelled less than the classical electrostatic
!   energy supposes. Every local functional has this same exchange and
!   differs only in its correlation.
!
! It is written once, here, because every functional of this module and
!   exchangeRelCorrection need it, as will every functional that is
!   moved into this module. It is public for two callers outside the
!   module: the test program, and atomRSCF, for the reference functional
!   that program codes for itself (atomicBasis/atomXC.f90).
!
! Unlike the functionals, this subroutine does not test for a density
!   near zero; its callers do. At a density of zero it returns two zeros.
subroutine exchangeUnpol (totalRho, exchEnergy, exchPot)

   ! Import the constants needed here.
   use O_Constants, only: pi

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), intent (in)  :: totalRho   ! Density of all electrons.
   real (kind=double), intent (out) :: exchEnergy ! For each electron.
   real (kind=double), intent (out) :: exchPot    ! Exchange potential.

   exchEnergy = -0.75_double * cubeRootOfThreeOverPi * cubeRoot(totalRho)
   exchPot    = fourThirds * exchEnergy

end subroutine exchangeUnpol


! The relativistic correction to exchange of MacDonald and Vosko (1979),
!   for a density with no spin difference (DESIGN 29.12).
!
! WHAT IT IS. The exchange of exchangeUnpol is that of electrons moving
!   slowly compared with light. Where the density is very high, which in
!   practice means close to a heavy nucleus, the fastest electrons of the
!   local gas move at a good fraction of the speed of light and their
!   exchange is weaker. The correction multiplies the exchange energy and
!   the exchange potential each by a factor that depends on the density
!   alone. With c the speed of light:
!
!!   beta = (3 pi^2 rho)^(1/3) / c      (0.0140 / r_s for the true c)
!!   eta  = sqrt(1 + beta^2)
!!   xi   = ln(beta + eta)
!!
!!   energy factor     =  1 - (3/2) [ (beta eta - xi) / beta^2 ]^2
!!   potential factor  = -1/2 + (3/2) xi / (beta eta)
!
!   beta is the speed of the fastest electrons of the gas, in units of c,
!   as it would be without relativity. Both factors are 1 at low density.
!   They fall as the density rises, pass through zero, and approach -1/2
!   at densities far above any found in an atom:
!
!!     r_s      beta       energy factor   potential factor
!!     100      0.00014    0.99999999      0.99999998
!!     1        0.0140     0.999869        0.999804
!!     0.01     1.40       0.369           0.208
!!     0.001    14.0      -0.457          -0.475
!
! WHAT IS RETURNED. Not the factors, but what the correction ADDS to the
!   energy for each electron and to the potential:
!
!!   addedEnergy = e_x (energy factor - 1)
!!   addedPot    = v_x (potential factor - 1)
!
!   with e_x and v_x from exchangeUnpol. A caller that wants the
!   correction calls a functional, calls this subroutine, and adds the
!   two results to the energy and to the potential the functional
!   returned.
!
! WHY IT CAN BE ADDED FROM OUTSIDE A FUNCTIONAL. Every functional that
!   uses the density alone has the same exchange, so what the correction
!   adds is the same whichever of them is in use. This is not true of a
!   functional that also uses the gradient of the density, and the
!   correction is not offered for one.
!
! NO SPIN DIFFERENCE. The subroutine takes the total density and has no
!   argument for a spin difference. It is for a density with as many
!   spin-up as spin-down electrons.
!
! WHO CALLS IT. The atomic program atomRSCF, when its input asks for the
!   correction. The engine does not call it: the engine has no
!   relativistic correction to exchange.
!
! WHY THE SPEED OF LIGHT IS AN ARGUMENT. atomRSCF can be run with the
!   speed of light multiplied by a factor, to test that its relativistic
!   equations approach the Schroedinger equation as light is made faster.
!   The correction must then use the same changed value, so the caller
!   supplies it.
!
! SMALL beta. The energy factor as written divides a difference of two
!   nearly equal numbers by beta^2, and loses its digits when beta is
!   small. Below beta = 1e-4 the first terms of the expansion in beta are
!   used instead:
!
!!   energy factor     =  1 - (2/3) beta^2
!!   potential factor  =  1 - beta^2
!
!   They differ from the exact factors there by less than 1e-16. The two
!   are consistent as an energy and its potential: beta^2 goes as
!   rho^(2/3), and the derivative with respect to rho of
!   rho^(4/3) (1 - (2/3) k rho^(2/3)) is (4/3) rho^(1/3) (1 - k rho^(2/3)).
subroutine exchangeRelCorrection (totalRho, lightSpeed, addedEnergy, &
      & addedPot)

   ! Import the constants needed here. (O_Constants also holds a speed of
   !   light, in metres per second. It is not the one wanted here and is
   !   deliberately not imported.)
   use O_Constants, only: pi, smallThresh

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), intent (in)  :: totalRho    ! Density of all electrons.
   real (kind=double), intent (in)  :: lightSpeed  ! In atomic units.
   real (kind=double), intent (out) :: addedEnergy ! Added to the energy.
   real (kind=double), intent (out) :: addedPot    ! Added to the potential.

   ! Define the local variables.
   real (kind=double) :: fermiSpeedRatio ! beta of the comment above.
   real (kind=double) :: rootTerm        ! eta.
   real (kind=double) :: logTerm         ! xi.
   real (kind=double) :: energyFactor
   real (kind=double) :: potFactor
   real (kind=double) :: exchEnergy      ! Uncorrected exchange energy.
   real (kind=double) :: exchPot         ! Uncorrected exchange potential.

   ! Where there are (almost) no electrons there is nothing to correct.
   if (totalRho < smallThresh) then
      addedEnergy = 0.0_double
      addedPot    = 0.0_double
      return
   endif

   ! The speed of the fastest electrons of the gas, in units of the speed
   !   of light, as it would be without relativity.
   fermiSpeedRatio = cubeRoot(3.0_double * pi**2 * totalRho) / lightSpeed

   if (fermiSpeedRatio < 1.0e-4_double) then
      energyFactor = 1.0_double &
            & - (2.0_double / 3.0_double) * fermiSpeedRatio**2
      potFactor    = 1.0_double - fermiSpeedRatio**2
   else
      rootTerm = sqrt(1.0_double + fermiSpeedRatio**2)
      logTerm  = log(fermiSpeedRatio + rootTerm)
      energyFactor = 1.0_double - 1.5_double &
            & * ((fermiSpeedRatio * rootTerm - logTerm) &
            & / fermiSpeedRatio**2)**2
      potFactor    = -0.5_double &
            & + 1.5_double * logTerm / (fermiSpeedRatio * rootTerm)
   endif

   call exchangeUnpol (totalRho, exchEnergy, exchPot)
   addedEnergy = exchEnergy * (energyFactor - 1.0_double)
   addedPot    = exchPot    * (potFactor    - 1.0_double)

end subroutine exchangeRelCorrection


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
! THE EXCHANGE IS NOT ROUNDED. An older coding of this functional in the
!   engine wrote the two constants of the exchange with three figures:
!
!!   0.738 for (3/4) (3/pi)^(1/3) = 0.738559   in the energy
!!   0.984 for       (3/pi)^(1/3) = 0.984745   in the potential
!
!   and folded the correlation into the same expression in powers of
!   rho^(1/3), about 0.2 % short of the formula above. Here the exchange
!   comes from exchangeUnpol, which carries the constants in full, and
!   the correlation is the formula as written. Results differ from the
!   older coding by about one part in a thousand (DESIGN 30.4).
!
! Valid for a spin difference of zero only: spinDiffRho is not used, and
!   potUp and potDown are returned equal.
subroutine wigner (totalRho, spinDiffRho, exchCorrEnergy, potUp, potDown)

   ! Import the constants needed here.
   use O_Constants, only: pi, smallThresh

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
   densityParam = densityParamFactor / cubeRoot(totalRho)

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
!   The two formulas are evaluated by the subroutine hedinLundqvistCorr,
!   below, which the functional of von Barth and Hedin also calls; the
!   note on the precision of e_c at very low density is at its head.
!
! Valid for a spin difference of zero only: spinDiffRho is not used, and
!   potUp and potDown are returned equal.
subroutine hedinLundqvist (totalRho, spinDiffRho, exchCorrEnergy, potUp, &
      & potDown)

   ! Import the constants needed here.
   use O_Constants, only: pi, smallThresh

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
   densityParam = densityParamFactor / cubeRoot(totalRho)

   ! The correlation, with Hedin and Lundqvist's own two constants.
   call hedinLundqvistCorr (densityParam, hedinLundqvistStrength, &
         & hedinLundqvistRadius, corrEnergy, corrPot)

   exchCorrEnergy = exchEnergy + corrEnergy
   potUp          = exchPot + corrPot
   potDown        = potUp

end subroutine hedinLundqvist


! The correlation of one state of the uniform electron gas in the form
!   that Hedin and Lundqvist gave it (J. Phys. C 4, 2064 (1971)), for
!   whatever strength and radius the caller names. With r_s the density
!   parameter, c the strength and r the radius, and z = r_s / r:
!
!!   e_c = -c [ (1 + z^3) ln(1 + 1/z) + z/2 - z^2 - 1/3 ]
!!   v_c = -c ln(1 + 1/z)
!
!   e_c is the correlation energy for each electron and v_c the
!   correlation potential, which is the derivative of rho * e_c with
!   respect to the density rho.
!
! WHY THE CONSTANTS ARE ARGUMENTS. The same form serves more than one
!   state of the gas. Hedin and Lundqvist fitted it to the gas with equal
!   spin populations (c = 0.0225 Hartree, r = 21 Bohr). von Barth and
!   Hedin (J. Phys. C 5, 1629 (1972), equations 5.10 and 5.11) use it a
!   second time, with another c and r, for the gas in which every electron
!   has the same spin direction. Each caller passes the constants of the
!   state it wants.
!
! A NOTE ON PRECISION. For large z (a very low density) the bracket of
!   e_c is a small difference of large numbers: its value approaches
!   (3/4)/z while its terms grow as z^2. No special care is taken here,
!   because the lowest density any functional of this module works at,
!   smallThresh, is r_s = 288, and the largest z a caller reaches there
!   is 288 / 21 = 13.7, where the bracket has lost about four of its
!   sixteen digits and no more. Whoever lowers that threshold by many
!   orders of magnitude should change over, above z of a few hundred, to
!   the expansion
!
!!   [ ... ] = (3/4)/z - (3/10)/z^2 + (1/6)/z^3
subroutine hedinLundqvistCorr (densityParam, strength, radius, &
      & corrEnergy, corrPot)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), intent (in)  :: densityParam ! r_s, in Bohr.
   real (kind=double), intent (in)  :: strength     ! c, in Hartree.
   real (kind=double), intent (in)  :: radius       ! r, in Bohr.
   real (kind=double), intent (out) :: corrEnergy   ! e_c, each electron.
   real (kind=double), intent (out) :: corrPot      ! v_c.

   ! Define the local variables.
   real (kind=double) :: scaledParam  ! z = r_s / r.
   real (kind=double) :: logTerm      ! ln(1 + 1/z).

   scaledParam  = densityParam / radius
   logTerm      = log(1.0_double + 1.0_double / scaledParam)

   corrPot    = -strength * logTerm
   corrEnergy = -strength &
         & * ((1.0_double + scaledParam**3) * logTerm &
         & + scaledParam / 2.0_double - scaledParam**2 &
         & - 1.0_double / 3.0_double)

end subroutine hedinLundqvistCorr


! The functional of von Barth and Hedin for a gas with any degree of spin
!   polarization (U. von Barth and L. Hedin, "A local exchange-correlation
!   potential for the spin polarized case: I," J. Phys. C: Solid State
!   Phys. 5, 1629 (1972)). Equation numbers below are those of the paper.
!
! THE TWO VARIABLES are those of ceperleyAlder above: the density
!   parameter r_s = (3 / (4 pi rho))^(1/3) and the spin fraction
!   zeta = s / rho, with rho the total density and s the spin difference.
!   (The paper writes x for the fraction of electrons that are spin up;
!   x = (1 + zeta) / 2, so the paper's 2x is 1 + zeta here.)
!
! THE TWO STATES, AND BETWEEN THEM. As in ceperleyAlder, whose comment
!   explains both, exchange and correlation are each known for the gas
!   with equal spin populations (Unpol; the paper calls it paramagnetic,
!   P) and for the gas with every electron of one spin direction (Pol;
!   the paper's ferromagnetic, F), and a partly polarized gas is given an
!   energy between the two, weighted by the same function f of the spin
!   fraction (equations 5.3 to 5.6):
!
!!   f(zeta) = [ (1 + zeta)^(4/3) + (1 - zeta)^(4/3) - 2 ] / (2^(4/3) - 2)
!!   e_xc    = e_x_Unpol + e_c_Unpol
!!             + f (e_x_Pol - e_x_Unpol + e_c_Pol - e_c_Unpol)
!
!   The exchange is that of the uniform gas (exchangeUnpol), with
!   e_x_Pol = 2^(1/3) e_x_Unpol. The correlation of each state has the
!   form of Hedin and Lundqvist (hedinLundqvistCorr; equations 5.10 and
!   5.11) with that state's own strength c and radius r.
!
! WHOSE CONSTANTS THESE ARE. For equal spin populations they are Hedin
!   and Lundqvist's: 0.0225 Hartree (0.045 Rydberg) and 21 Bohr. For the
!   polarized state they follow from those by the two relations that von
!   Barth and Hedin give as equation 5.14:
!
!!   c_Pol = c_Unpol / 2          r_Pol = 2^(4/3) r_Unpol
!
!   The paper's own fit has four other constants (equation 5.12: 0.0504
!   Rydberg and 30 Bohr; 0.0254 Rydberg and 75 Bohr). They are NOT the
!   ones used here, and they give a different functional: its energy for
!   each electron is lower by about 0.01 Hartree. The paper itself says
!   (after 5.14) that its formulas may be used with better energies of
!   the two states, and that is the use made of them here. A consequence
!   worth knowing: with a spin difference of zero this subroutine returns
!   exactly what hedinLundqvist returns.
!
! THE POTENTIALS (equations 6.2 and 6.3). With
!
!!   gamma = (4/3) a / (1 - a),   a = 2^(-1/3)
!!   nu_c  = gamma (e_c_Pol - e_c_Unpol)
!!   tau_c = v_c_Pol - v_c_Unpol - (4/3) (e_c_Pol - e_c_Unpol)
!
!   the potential that an electron of each spin direction feels is
!
!!   v_up   = v_x_Unpol + v_c_Unpol
!!            + (v_x_Unpol + nu_c) [ (1 + zeta)^(1/3) - 1 ]
!!            + tau_c f
!!   v_down = the same with (1 - zeta) in place of (1 + zeta)
!
!   The paper writes (v_x + nu_c) (2x)^(1/3) + v_c - nu_c + tau_c f, which
!   is the same thing with the terms grouped differently. It is written
!   with the bracket [ ... - 1 ] here because at zeta = 0 the bracket and
!   f are then exactly zero in floating point arithmetic (1 raised to any
!   power is exactly 1), so a calculation with no spin difference gets
!   precisely the potential of Hedin and Lundqvist, the same for both
!   directions, with no rounding left over from adding and subtracting
!   nu_c.
!
! WHY THE REMAINDER TERM tau_c IS KEPT. The paper remarks that tau_c is
!   small and gives a simpler potential without it (equation 6.4). It is
!   kept here because only with it is the potential exactly the derivative
!   of rho * e_xc with respect to the density of one spin direction, which
!   is what the contract at the head of this module promises and what the
!   tests check. Without it the energy and the potential would not belong
!   to each other.
!
! WHERE THE FORMULA IS NOT TO BE TRUSTED. von Barth and Hedin warn that
!   the weighting between the two states is inaccurate where fewer than
!   one electron in ten has the minority spin direction, which is a spin
!   fraction above 0.8 in size. The formula is evaluated there all the
!   same; the warning is the user's to weigh.
subroutine vonBarthHedin (totalRho, spinDiffRho, exchCorrEnergy, potUp, &
      & potDown)

   ! Import the constants needed here.
   use O_Constants, only: pi, smallThresh

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), intent (in)  :: totalRho    ! Density of all electrons.
   real (kind=double), intent (in)  :: spinDiffRho ! Spin up less spin down.
   real (kind=double), intent (out) :: exchCorrEnergy ! For each electron.
   real (kind=double), intent (out) :: potUp       ! Potential, spin up.
   real (kind=double), intent (out) :: potDown     ! Potential, spin down.

   ! Define the local variables.
   real (kind=double) :: densityParam  ! r_s.
   real (kind=double) :: spinFraction  ! zeta.
   real (kind=double) :: rootUp        ! Cube root of 1 + zeta.
   real (kind=double) :: rootDown      ! Cube root of 1 - zeta.
   real (kind=double) :: exchUnpol     ! Exchange energy, unpolarized gas.
   real (kind=double) :: exchPotUnpol  ! Exchange potential, unpolarized.
   real (kind=double) :: exchPol       ! Exchange energy, polarized gas.
   real (kind=double) :: strengthPol   ! c of the polarized gas.
   real (kind=double) :: radiusPol     ! r of the polarized gas.
   real (kind=double) :: corrUnpol     ! Correlation energy, unpolarized.
   real (kind=double) :: corrPotUnpol  ! Correlation potential, unpolarized.
   real (kind=double) :: corrPol       ! Correlation energy, polarized.
   real (kind=double) :: corrPotPol    ! Correlation potential, polarized.
   real (kind=double) :: spinWeight    ! f(zeta).
   real (kind=double) :: halfCubeRoot  ! a = 2^(-1/3).
   real (kind=double) :: spinCoupling  ! gamma.
   real (kind=double) :: corrSpinShift ! nu_c.
   real (kind=double) :: corrRemainder ! tau_c.
   real (kind=double) :: potBoth       ! The part common to both potentials.

   ! Where there are (almost) no electrons there is nothing to compute,
   !   and r_s would overflow.
   if (totalRho < smallThresh) then
      exchCorrEnergy = 0.0_double
      potUp          = 0.0_double
      potDown        = 0.0_double
      return
   endif


   ! The density parameter r_s and the spin fraction zeta. The spin
   !   fraction is confined to the range -1 to 1, on which the weight
   !   f(zeta) is defined: one unit of rounding beyond it would put a
   !   negative number under a cube root below.
   densityParam = densityParamFactor / cubeRoot(totalRho)
   spinFraction = spinDiffRho / totalRho
   spinFraction = max(-1.0_double, min(1.0_double, spinFraction))

   ! Exchange of the two states, as an energy for each electron.
   call exchangeUnpol (totalRho, exchUnpol, exchPotUnpol)
   exchPol = cubeRootOfTwo * exchUnpol

   ! Correlation of the two states: the same formula with each state's
   !   own strength and radius. Those of the polarized gas follow from
   !   those of the unpolarized gas (equation 5.14 of the paper).
   strengthPol = hedinLundqvistStrength / 2.0_double
   radiusPol   = 2.0_double * cubeRootOfTwo * hedinLundqvistRadius
   call hedinLundqvistCorr (densityParam, hedinLundqvistStrength, &
         & hedinLundqvistRadius, corrUnpol, corrPotUnpol)
   call hedinLundqvistCorr (densityParam, strengthPol, radiusPol, &
         & corrPol, corrPotPol)

   ! The weight between the two states, f(zeta).
   !   It is made from the cube roots of 1 + zeta and 1 - zeta, which the
   !   potentials below use again: the power 4/3 of a number is the number
   !   times its cube root.
   rootUp   = cubeRoot(1.0_double + spinFraction)
   rootDown = cubeRoot(1.0_double - spinFraction)
   spinWeight = ((1.0_double + spinFraction) * rootUp &
         & + (1.0_double - spinFraction) * rootDown - 2.0_double) &
         & / spinWeightNorm

   ! The energy for each electron.
   exchCorrEnergy = exchUnpol + corrUnpol &
         & + spinWeight * (exchPol - exchUnpol + corrPol - corrUnpol)

   ! The three quantities of the potential: gamma, nu_c and tau_c.
   halfCubeRoot  = 1.0_double / cubeRootOfTwo
   spinCoupling  = fourThirds * halfCubeRoot / (1.0_double - halfCubeRoot)
   corrSpinShift = spinCoupling * (corrPol - corrUnpol)
   corrRemainder = corrPotPol - corrPotUnpol &
         & - fourThirds * (corrPol - corrUnpol)

   ! The potential of each direction. The two differ only in the sign of
   !   the spin fraction inside the bracket.
   potBoth = exchPotUnpol + corrPotUnpol + corrRemainder * spinWeight
   potUp   = potBoth + (exchPotUnpol + corrSpinShift) &
         & * (rootUp - 1.0_double)
   potDown = potBoth + (exchPotUnpol + corrSpinShift) &
         & * (rootDown - 1.0_double)

end subroutine vonBarthHedin


! The functional of Perdew, Burke and Ernzerhof (Phys. Rev. Lett. 77, 3865
!   (1996)), for equal spin populations (DESIGN 39.2 and 41.3, 41.4).
!
! This subroutine is the functional as a caller sees it, to the contract
!   at the head of this module. The physics is in the two subroutines it
!   calls, pbeExchange and pbeCorrelation, whose results it adds. Read
!   their comments for the formulas.
!
! THE THREE NUMBERS ABOUT THE GRADIENT, and the three derivatives that
!   are returned for them, are defined at the head of this module, with
!   the equation by which a caller turns what is returned here into a
!   potential. NO FINISHED POTENTIAL IS RETURNED: potUp and potDown are
!   the part of it that needs no derivative of anything returned.
!
! WHAT IS READ AND WHAT IS NOT. The argument list is the one that a
!   functional of the gradient has for any spin polarization, so that it
!   need not change when unequal spin populations are coded. For equal
!   populations only gradSqTotal is read. gradTotalDotSpin and
!   gradSqSpin are the gradient of a spin difference that is zero
!   everywhere, so they are zero, and they are not looked at. The two
!   derivatives returned for them are set to zero. For the first of the
!   two that is the true value, because exchanging the two spin
!   directions cannot change the energy. For the second it is NOT the
!   true value: the energy does change when a gradient of the spin
!   difference appears. It is simply not formed here, and a caller with
!   equal spin populations multiplies it by a gradient that is zero.
!
! EQUAL SPIN POPULATIONS ONLY, AND ENFORCED. The paper gives the
!   functional for any spin polarization, but what is coded here is its
!   form for a spin difference of zero. A spin difference that is not
!   zero cannot be answered correctly, so the subroutine stops the
!   program with a message rather than return a number that looks like an
!   answer. The test is made before anything else, so that a wrong call
!   is refused whatever the density is. Both potentials are returned and
!   they are equal.
!
! A density below smallThresh returns zeros, as for every functional of
!   this module (each part returns zeros there).
subroutine pbe (totalRho, spinDiffRho, gradSqTotal, gradTotalDotSpin, &
      & gradSqSpin, exchCorrEnergy, potUp, potDown, energyByGradSqTotal, &
      & energyByGradTotalDotSpin, energyByGradSqSpin)

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters.
   real (kind=double), intent (in)  :: totalRho    ! Density of all electrons.
   real (kind=double), intent (in)  :: spinDiffRho ! Must be zero.
   real (kind=double), intent (in)  :: gradSqTotal ! (grad rho).(grad rho).
   real (kind=double), intent (in)  :: gradTotalDotSpin ! (grad rho) dot
         ! (grad of the spin difference). Not read.
   real (kind=double), intent (in)  :: gradSqSpin  ! (grad of the spin
         ! difference) dot itself. Not read.
   real (kind=double), intent (out) :: exchCorrEnergy ! For each electron.
   real (kind=double), intent (out) :: potUp   ! Derivative of the energy
         ! in a unit volume with respect to the spin-up density.
   real (kind=double), intent (out) :: potDown ! The same, spin down.
   real (kind=double), intent (out) :: energyByGradSqTotal ! Derivative of
         ! the energy in a unit volume with respect to gradSqTotal.
   real (kind=double), intent (out) :: energyByGradTotalDotSpin ! Zero.
   real (kind=double), intent (out) :: energyByGradSqSpin ! Returned as
         ! zero; not formed (see above).

   ! Define the local variables.
   real (kind=double) :: exchEnergy   ! Exchange energy for each electron.
   real (kind=double) :: exchPot      ! Exchange part of the potentials.
   real (kind=double) :: exchByGradSq ! Exchange part of the derivative
         ! with respect to gradSqTotal.
   real (kind=double) :: corrEnergy   ! Correlation energy for each
         ! electron.
   real (kind=double) :: corrPot      ! Correlation part of the potentials.
   real (kind=double) :: corrByGradSq ! Correlation part of the derivative
         ! with respect to gradSqTotal.

   ! Refuse a spin difference. The comparison with zero is exact on
   !   purpose: a caller with equal spin populations passes a literal zero.
   if (spinDiffRho /= 0.0_double) then
      write (0,fmt="(a)") "pbe (O_XCFunctionals): this functional is " &
            & // "coded for equal spin populations only,"
      write (0,fmt="(a,es16.8)") "   and it was given a spin " &
            & // "difference of ", spinDiffRho
      stop 1
   endif

   call pbeExchange (totalRho, gradSqTotal, exchEnergy, exchPot, &
         & exchByGradSq)
   call pbeCorrelation (totalRho, gradSqTotal, corrEnergy, corrPot, &
         & corrByGradSq)

   exchCorrEnergy      = exchEnergy + corrEnergy
   potUp               = exchPot + corrPot
   potDown             = potUp
   energyByGradSqTotal = exchByGradSq + corrByGradSq

   ! The two that belong to the gradient of the spin difference.
   energyByGradTotalDotSpin = 0.0_double
   energyByGradSqSpin       = 0.0_double

end subroutine pbe


! The exchange of Perdew, Burke and Ernzerhof for equal spin populations:
!   the exchange of the uniform gas multiplied by a factor that grows with
!   the gradient (their equations 10 and 14).
!
! THE VARIABLES. With rho the density and sigma the gradient of the
!   density dotted with itself (gradSqTotal), so that the size of the
!   gradient is g = sqrt(sigma):
!
!!   k_F = (3 pi^2 rho)^(1/3)            the Fermi wave number: the
!!                                       largest wave number occupied in
!!                                       a uniform gas of this density
!!   s   = g / (2 k_F rho)               the gradient, made dimensionless;
!!                                       how much the density changes
!!                                       over the distance 1 / (2 k_F)
!
!   Only s^2 = sigma / (2 k_F rho)^2 ever appears, so no square root is
!   taken.
!
! THE ENERGY for each electron:
!
!!   e_x     = e_xUnif F(s)
!!   e_xUnif = -3 k_F / (4 pi)           exchange of the uniform gas
!!   F(s)    = 1 + kappa - kappa / (1 + mu s^2 / kappa)
!
!   F is 1 where the density is uniform (s = 0), grows as mu s^2 for a
!   small gradient, and never exceeds 1 + kappa = 1.804 however large the
!   gradient.
!
! THE TWO DERIVATIVES of the energy in a unit volume, f = rho e_x (see
!   the head of this module for what a caller does with them):
!
!!   exchPot      = df/d(rho) at a fixed sigma
!!                = (4/3) e_xUnif ( F - s^2 F1 )
!!   exchByGradSq = df/d(sigma) at a fixed rho
!!                = e_xUnif F1 / (8 k_F^2 rho)
!!   F1 = (1/s) dF/ds = 2 mu / (1 + mu s^2 / kappa)^2
!
!   In the first, (4/3) e_xUnif F is the potential of the uniform gas
!   with the factor F; the term in F1 is there because s falls as the
!   density rises with the gradient held fixed (s^2 goes as
!   rho^(-8/3)). In the second, F1 is twice the derivative of F with
!   respect to s^2, and s^2 is sigma over (2 k_F rho)^2. (F1 is also
!   equation 7 of Phys. Rev. B 75, 195108 (2007), "Functional form of
!   the generalized gradient approximation for exchange: The PBEalpha
!   functional".) The papers of the functional do not print these two
!   formulas; they were tested as derivatives of the energy before they
!   were coded (DESIGN 41.3) and are tested again by
!   tests/test_xc_functionals.py.
!
! NOTHING HERE DIVIDES BY THE GRADIENT. At a gradient of zero s is zero
!   and every quantity is finite.
!
! A density below smallThresh returns three zeros.
subroutine pbeExchange (totalRho, gradSqTotal, exchEnergy, exchPot, &
      & exchByGradSq)

   ! Import the constants needed here.
   use O_Constants, only: pi, smallThresh

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters.
   real (kind=double), intent (in)  :: totalRho    ! Density of all electrons.
   real (kind=double), intent (in)  :: gradSqTotal ! (grad rho).(grad rho).
   real (kind=double), intent (out) :: exchEnergy  ! For each electron.
   real (kind=double), intent (out) :: exchPot     ! Derivative of the
         ! exchange energy in a unit volume with respect to the density.
   real (kind=double), intent (out) :: exchByGradSq ! Its derivative with
         ! respect to gradSqTotal.

   ! Define the local variables.
   real (kind=double) :: pbeMu         ! mu = beta pi^2 / 3.
   real (kind=double) :: fermiWave     ! k_F.
   real (kind=double) :: scaledGradSq  ! s^2.
   real (kind=double) :: denominator   ! 1 + mu s^2 / kappa.
   real (kind=double) :: enhancement   ! F(s).
   real (kind=double) :: enhanceSlope  ! F1 = (1/s) dF/ds.
   real (kind=double) :: exchUniform   ! Exchange of the uniform gas.

   ! Where there are no electrons there is no exchange.
   if (totalRho < smallThresh) then
      exchEnergy   = 0.0_double
      exchPot      = 0.0_double
      exchByGradSq = 0.0_double
      return
   endif

   pbeMu     = pbeBeta * pi**2 / 3.0_double
   fermiWave = cubeRoot(3.0_double * pi**2 * totalRho)

   ! The square of the gradient, made dimensionless with the Fermi wave
   !   number.
   scaledGradSq = gradSqTotal / (2.0_double * fermiWave * totalRho)**2

   ! The factor by which exchange exceeds that of the uniform gas, and the
   !   derivative of it that the two results below need.
   denominator  = 1.0_double + pbeMu * scaledGradSq / pbeKappa
   enhancement  = 1.0_double + pbeKappa - pbeKappa / denominator
   enhanceSlope = 2.0_double * pbeMu / denominator**2

   exchUniform = -3.0_double * fermiWave / (4.0_double * pi)

   exchEnergy   = exchUniform * enhancement
   exchPot      = fourThirds * exchUniform &
         & * (enhancement - scaledGradSq * enhanceSlope)
   exchByGradSq = exchUniform * enhanceSlope &
         & / (8.0_double * fermiWave**2 * totalRho)

end subroutine pbeExchange


! The correlation of Perdew, Burke and Ernzerhof for equal spin
!   populations: the correlation of the uniform gas plus a term H that
!   depends on the gradient (their equations 3, 7 and 8).
!
! THE VARIABLES. With rho the density and sigma the gradient of the
!   density dotted with itself (gradSqTotal), so that the size of the
!   gradient is g = sqrt(sigma):
!
!!   r_s = (3 / (4 pi rho))^(1/3)        the radius, in Bohr, of the
!!                                       sphere that holds one electron
!!   k_F = (3 pi^2 rho)^(1/3)            the Fermi wave number
!!   k_s = (4 k_F / pi)^(1/2)            the screening wave number: one
!!                                       over the distance within which
!!                                       the gas screens a charge
!!   t   = g / (2 k_s rho)               the gradient, made dimensionless
!!                                       with the screening distance
!
!   Exchange measures the gradient against 1 / k_F and correlation
!   against 1 / k_s, which is why the two parts have different scaled
!   variables. Only t^2 = sigma / (2 k_s rho)^2 ever appears.
!
! THE ENERGY for each electron:
!
!!   e_c = e_cUnif(r_s) + H(r_s, t)
!!   H   = gamma ln{ 1 + (beta / gamma) t^2 (1 + A t^2)
!!                                         / (1 + A t^2 + A^2 t^4) }
!!   A   = (beta / gamma) / [ exp(-e_cUnif / gamma) - 1 ]
!
!   with e_cUnif from perdewWangCorr. H is zero where the density is
!   uniform (t = 0), grows as beta t^2 for a small gradient, and for a
!   very large gradient tends to -e_cUnif, so that the correlation
!   vanishes there.
!
! THE TWO DERIVATIVES of the energy in a unit volume, f = rho e_c (see
!   the head of this module for what a caller does with them), with
!   H1 = (1/t) dH/dt:
!
!!   corrPot = df/d(rho) at a fixed sigma
!!       = e_cUnif - (r_s / 3) de_cUnif/dr_s          the uniform gas
!!       + H - (r_s / 3) dH/dr_s                      H changing with
!!                                                    the density at a
!!                                                    fixed t
!!       - (7/6) t^2 H1                               t changing with
!!                                                    the density at a
!!                                                    fixed gradient
!!   corrByGradSq = df/d(sigma) at a fixed rho
!!       = H1 / (8 k_s^2 rho)
!
!   H depends on r_s only through A, and A only through e_cUnif, so
!   dH/dr_s is (dH/dA) (dA/de_cUnif) (de_cUnif/dr_s); the code names
!   that piece densityChange. The factor 7/6 is there because t^2 goes
!   as rho^(-7/3) when the gradient is held fixed, and H1 is twice the
!   derivative of H with respect to t^2. The papers do not print these
!   formulas. They were tested as derivatives of the energy before they
!   were coded (DESIGN 41.3) and are tested again by
!   tests/test_xc_functionals.py.
!
! EXCHANGE AND CORRELATION CANCEL AT A GRADIENT OF ZERO. There H1 is
!   2 beta, so corrByGradSq is beta pi / (16 k_F rho), and exchByGradSq
!   of pbeExchange is -3 mu / (16 pi k_F rho). The authors of the
!   functional chose mu = beta pi^2 / 3 so that these two are equal and
!   opposite (the text after their equation 12): the first correction
!   for a slowly changing density then vanishes, as it does in the
!   local density approximation, which responds well to such changes.
!   So the sum that pbe returns is zero at a gradient of zero and small
!   near it, and a test of it must not divide by it.
!
! WHAT UNEQUAL SPIN POPULATIONS WOULD NEED (not coded; TODO R59). The
!   paper's H carries a factor that depends on the spin fraction zeta,
!
!!   phi(zeta) = [ (1 + zeta)^(2/3) + (1 - zeta)^(2/3) ] / 2
!
!   as phi^3 in front of H and inside A and t, and e_cUnif becomes the
!   uniform gas at that zeta (Perdew and Wang's interpolation between
!   their three fits, of which only the first is here). phi is 1 at
!   zeta = 0, and because exchanging the two spin directions cannot
!   change the energy its derivative with respect to zeta is zero there,
!   as is that of e_cUnif; that is why no term in zeta appears above. The
!   derivative of phi grows without limit at complete polarization (zeta
!   = 1 or -1), and the routine distributed by the authors adds a small
!   number (1e-12) to 1 + zeta and 1 - zeta to keep it finite.
!
! NOTHING HERE DIVIDES BY THE GRADIENT. At a gradient of zero t is zero
!   and every quantity is finite.
!
! A density below smallThresh returns three zeros.
subroutine pbeCorrelation (totalRho, gradSqTotal, corrEnergy, corrPot, &
      & corrByGradSq)

   ! Import the constants needed here.
   use O_Constants, only: pi, smallThresh

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters.
   real (kind=double), intent (in)  :: totalRho    ! Density of all electrons.
   real (kind=double), intent (in)  :: gradSqTotal ! (grad rho).(grad rho).
   real (kind=double), intent (out) :: corrEnergy  ! For each electron.
   real (kind=double), intent (out) :: corrPot     ! Derivative of the
         ! correlation energy in a unit volume with respect to the density.
   real (kind=double), intent (out) :: corrByGradSq ! Its derivative with
         ! respect to gradSqTotal.

   ! Define the local variables.
   real (kind=double) :: pbeGamma       ! gamma = (1 - ln 2) / pi^2.
   real (kind=double) :: ratio          ! beta / gamma.
   real (kind=double) :: fermiWave      ! k_F.
   real (kind=double) :: densityParam   ! r_s.
   real (kind=double) :: screenWave     ! k_s.
   real (kind=double) :: gradSquared    ! t^2.
   real (kind=double) :: uniformEnergy  ! e_cUnif.
   real (kind=double) :: uniformSlope   ! de_cUnif/dr_s.
   real (kind=double) :: strengthA      ! A of equation 8.
   real (kind=double) :: numerPoly      ! 1 + A t^2.
   real (kind=double) :: denomPoly      ! 1 + A t^2 + A^2 t^4.
   real (kind=double) :: gradEnergy     ! H.
   real (kind=double) :: slopeAOfEnergy ! dA/de_cUnif.
   real (kind=double) :: commonDenom    ! Denominator shared by all the
         ! derivatives of H.
   real (kind=double) :: onePlusTwo     ! 1 + 2 A t^2.
   real (kind=double) :: gradEnergyByA  ! dH/dA.
   real (kind=double) :: gradEnergySlope ! H1 = (1/t) dH/dt.
   real (kind=double) :: densityChange  ! -(r_s/3) dH/dr_s, through dH/dA.

   ! Where there are no electrons there is no correlation.
   if (totalRho < smallThresh) then
      corrEnergy   = 0.0_double
      corrPot      = 0.0_double
      corrByGradSq = 0.0_double
      return
   endif

   pbeGamma = (1.0_double - log(2.0_double)) / pi**2
   ratio    = pbeBeta / pbeGamma

   ! The Fermi wave number and the density parameter. Their product is the
   !   same number at every density, (9 pi / 4)^(1/3), so one cube root
   !   gives both.
   fermiWave    = cubeRoot(3.0_double * pi**2 * totalRho)
   densityParam = cubeRootOfNinePiOverFour / fermiWave
   screenWave   = sqrt(4.0_double * fermiWave / pi)

   ! The square of the gradient, made dimensionless with the screening
   !   wave number.
   gradSquared = gradSqTotal / (2.0_double * screenWave * totalRho)**2

   ! The uniform gas at this density.
   call perdewWangCorr (densityParam, uniformEnergy, uniformSlope)

   ! A of equation 8, the two polynomials of equation 7, and H.
   strengthA  = ratio / (exp(-uniformEnergy / pbeGamma) - 1.0_double)
   numerPoly  = 1.0_double + strengthA * gradSquared
   denomPoly  = 1.0_double + strengthA * gradSquared &
         & + strengthA**2 * gradSquared**2
   gradEnergy = pbeGamma &
         & * log(1.0_double + ratio * numerPoly * gradSquared / denomPoly)

   corrEnergy = uniformEnergy + gradEnergy

   ! How A changes with the energy of the uniform gas.
   slopeAOfEnergy = strengthA**2 * (ratio / strengthA + 1.0_double) / pbeBeta

   ! The derivatives of H. All share one denominator.
   commonDenom = denomPoly**2 + ratio * numerPoly * denomPoly * gradSquared
   onePlusTwo  = 1.0_double + 2.0_double * strengthA * gradSquared

   gradEnergyByA = -pbeBeta * strengthA * gradSquared**3 &
         & * (2.0_double + strengthA * gradSquared) / commonDenom

   gradEnergySlope = 2.0_double * pbeBeta * onePlusTwo / commonDenom

   ! H changing with the density at a fixed t.
   densityChange = -(densityParam / 3.0_double) * gradEnergyByA &
         & * slopeAOfEnergy * uniformSlope

   ! The derivative with respect to the density, group by group as in the
   !   comment above, and the derivative with respect to the square of the
   !   gradient.
   corrPot = uniformEnergy - densityParam * uniformSlope / 3.0_double &
         & + gradEnergy + densityChange &
         & - 7.0_double * gradSquared * gradEnergySlope / 6.0_double
   corrByGradSq = gradEnergySlope &
         & / (8.0_double * screenWave**2 * totalRho)

end subroutine pbeCorrelation


! The correlation energy for each electron of the uniform electron gas
!   with equal spin populations, in the form that Perdew and Wang fitted
!   (Phys. Rev. B 45, 13244 (1992), equation 10), and its derivative with
!   respect to the density parameter r_s (their equations A5 to A8):
!
!!   e_c = -2 A (1 + alpha1 r_s) ln[ 1 + 1 / Q ]
!!   Q   = 2 A (beta1 r_s^(1/2) + beta2 r_s + beta3 r_s^(3/2)
!!              + beta4 r_s^2)
!!
!!   de_c/dr_s = -2 A alpha1 ln[ 1 + 1 / Q ]
!!               + 2 A (1 + alpha1 r_s) Q' / (Q (1 + Q))
!!   Q'        = A (beta1 r_s^(-1/2) + 2 beta2 + 3 beta3 r_s^(1/2)
!!                  + 4 beta4 r_s)
!
!   in Hartree, with the constants at the head of this module. It is the
!   same uniform gas that perdewZungerCorr above describes, fitted by a
!   different formula to the same computed energies; the functional of
!   Perdew, Burke and Ernzerhof is defined with this one.
subroutine perdewWangCorr (densityParam, corrEnergy, corrEnergySlope)

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters.
   real (kind=double), intent (in)  :: densityParam    ! r_s, in Bohr.
   real (kind=double), intent (out) :: corrEnergy      ! e_c, Hartree.
   real (kind=double), intent (out) :: corrEnergySlope ! de_c/dr_s.

   ! Define the local variables.
   real (kind=double) :: rootParam   ! r_s^(1/2).
   real (kind=double) :: prefactor   ! -2 A (1 + alpha1 r_s).
   real (kind=double) :: series      ! Q.
   real (kind=double) :: logTerm     ! ln(1 + 1/Q).
   real (kind=double) :: seriesSlope ! Q'.

   rootParam = sqrt(densityParam)
   prefactor = -2.0_double * perdewWangStrength &
         & * (1.0_double + perdewWangAlpha1 * densityParam)
   series    = 2.0_double * perdewWangStrength &
         & * (perdewWangBeta1 * rootParam + perdewWangBeta2 * densityParam &
         & + perdewWangBeta3 * densityParam * rootParam &
         & + perdewWangBeta4 * densityParam**2)
   logTerm   = log(1.0_double + 1.0_double / series)

   corrEnergy = prefactor * logTerm

   seriesSlope = perdewWangStrength * (perdewWangBeta1 / rootParam &
         & + 2.0_double * perdewWangBeta2 &
         & + 3.0_double * perdewWangBeta3 * rootParam &
         & + 4.0_double * perdewWangBeta4 * densityParam)
   corrEnergySlope = -2.0_double * perdewWangStrength * perdewWangAlpha1 &
         & * logTerm &
         & - prefactor * seriesSlope / (series * (1.0_double + series))

end subroutine perdewWangCorr


! Turn the name of a functional into the number that stands for it in this
!   module (see "THE NUMBER THAT STANDS FOR A FUNCTIONAL" at the head of
!   the module). A program calls this once, when it has read the name, and
!   keeps the answer.
!
!!   in:      functionalName   the word that names the functional
!!   result:  the functional's number, or functionalUnknown when the word
!!            is the name of no functional of this module
!
! The comparison is exact. A name written with other capitals, or with
!   anything before or after it other than trailing blanks, is not known.
pure function functionalIndex (functionalName)

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the dummy variable passed to this function, and its result.
   character (len=*), intent (in) :: functionalName
   integer :: functionalIndex

   select case (trim(functionalName))
   case (nameWigner)
      functionalIndex = indexWigner
   case (nameCeperleyAlder)
      functionalIndex = indexCeperleyAlder
   case (nameHedinLundqvist)
      functionalIndex = indexHedinLundqvist
   case (nameVonBarthHedin)
      functionalIndex = indexVonBarthHedin
   case (namePbe)
      functionalIndex = indexPbe
   case default
      functionalIndex = functionalUnknown
   end select

end function functionalIndex


! Does this functional use the gradient of the density as well as the
!   density? If it does, a caller of evaluateFunctional must supply the
!   three gradient numbers, and what comes back is not a finished
!   potential (see the head of the module).
!
!!   in:      functional   a number from functionalIndex
!!   result:  true for the functional of Perdew, Burke and Ernzerhof;
!!            false for every other number, known or not
pure function functionalUsesGradient (functional)

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the dummy variable passed to this function, and its result.
   integer, intent (in) :: functional
   logical :: functionalUsesGradient

   functionalUsesGradient = (functional == indexPbe)

end function functionalUsesGradient


! Is this functional CODED HERE for unequal spin populations, so that a
!   spin polarized calculation may use it?
!
!!   in:      functional   a number from functionalIndex
!!   result:  true for Ceperley-Alder and von Barth-Hedin; false for
!!            every other number, known or not
!
! The answer describes this module and not the physics. Wigner's formula
!   and Hedin and Lundqvist's have no form for unequal spin populations
!   at all. The functional of Perdew, Burke and Ernzerhof does have one
!   in its paper; it is not coded here yet (TODO R59), and the answer
!   for it becomes true when it is.
pure function functionalAllowsSpin (functional)

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the dummy variable passed to this function, and its result.
   integer, intent (in) :: functional
   logical :: functionalAllowsSpin

   functionalAllowsSpin = ((functional == indexCeperleyAlder) .or. &
         & (functional == indexVonBarthHedin))

end function functionalAllowsSpin


! Evaluate a functional at all the points of a mesh. This is the one
!   routine through which a program calls a functional, and the one place
!   where the choice among the functionals is made.
!
! WHY ONE ROUTINE. Before it existed each program had a chain of tests of
!   its own, one branch for each functional, and a functional added to
!   this module had to be added to every chain. Now a functional is added
!   here. This is also where a library of functionals (libxc, TODO R39)
!   will stand: a case below would hand the arrays to the library whole,
!   and no program that calls this routine would change.
!
! WHY ARRAYS. A caller always has many points: the engine a mesh around
!   an atom, the atomic program a radial grid. Taking them all at once
!   lets the choice be made once for the mesh and not once for each
!   point, and it is the form a library expects. A functional written in
!   this module remains a subroutine for ONE point, which is the easiest
!   thing to write, to read and to test against a paper; the loop over
!   the points is here.
!
! THE ARGUMENTS are those of the contract at the head of the module, each
!   an array with one value for each point. The first five are always
!   given. The rest are optional and are passed by name; they form three
!   groups, and each group is given whole or not at all:
!
!!   in:   functional        the number from functionalIndex
!!         numPoints         how many points
!!         totalRho          density of all the electrons
!!         spinDiffRho       spin difference; zeros without spin
!!   out:  exchCorrEnergy    energy for each electron
!!
!!   optional, out:   potUp, potDown
!!      Left out by a caller that wants the energy alone.
!!   optional, in:    gradSqTotal, gradTotalDotSpin, gradSqSpin
!!      Required for a functional that uses the gradient
!!      (functionalUsesGradient). A functional of the density alone
!!      does not look at them.
!!   optional, out:   energyByGradSqTotal, energyByGradTotalDotSpin,
!!                    energyByGradSqSpin
!!      Only a functional that uses the gradient has them.
!
!   Every array is declared with the length numPoints, so a caller may
!   pass a longer array and have its first numPoints elements used.
!
! THIS ROUTINE STOPS THE PROGRAM, with a message, when it is called in a
!   way that could only give a wrong answer silently: with a number that
!   is no functional's; with part of a group; without gradients for a
!   functional that uses them; or asking a functional of the density
!   alone for derivatives it does not have. A program that took its
!   number from functionalIndex and checked it never meets these.
!
! TO ADD A FUNCTIONAL OF YOUR OWN: write its subroutine for one point,
!   to the contract at the head of the module, with its formulas and
!   their source in its comment; give it a name and a number among the
!   constants; add a case to functionalIndex and one below; and make
!   functionalUsesGradient and functionalAllowsSpin answer for it.
subroutine evaluateFunctional (functional, numPoints, totalRho, &
      & spinDiffRho, exchCorrEnergy, potUp, potDown, gradSqTotal, &
      & gradTotalDotSpin, gradSqSpin, energyByGradSqTotal, &
      & energyByGradTotalDotSpin, energyByGradSqSpin)

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters (see the comment above for each).
   integer, intent (in) :: functional
   integer, intent (in) :: numPoints
   real (kind=double), dimension (numPoints), intent (in)  :: totalRho
   real (kind=double), dimension (numPoints), intent (in)  :: spinDiffRho
   real (kind=double), dimension (numPoints), intent (out) :: &
         & exchCorrEnergy
   real (kind=double), dimension (numPoints), intent (out), optional :: &
         & potUp, potDown
   real (kind=double), dimension (numPoints), intent (in), optional :: &
         & gradSqTotal, gradTotalDotSpin, gradSqSpin
   real (kind=double), dimension (numPoints), intent (out), optional :: &
         & energyByGradSqTotal, energyByGradTotalDotSpin, &
         & energyByGradSqSpin

   ! Define the local variables.
   integer :: point
   logical :: wantPotentials  ! The caller gave potUp and potDown.
   logical :: haveGradients   ! The caller gave the three gradient numbers.
   logical :: wantDerivatives ! The caller gave the three derivatives.
   ! What a one-point subroutine returns, before it is stored in whichever
   !   of the arrays the caller gave.
   real (kind=double) :: pointEnergy
   real (kind=double) :: pointPotUp
   real (kind=double) :: pointPotDown
   real (kind=double) :: pointBySqTotal
   real (kind=double) :: pointByDot
   real (kind=double) :: pointBySqSpin

   ! Which of the three optional groups were given, and that each was
   !   given whole.
   wantPotentials  = present(potUp)
   haveGradients   = present(gradSqTotal)
   wantDerivatives = present(energyByGradSqTotal)
   if (present(potDown) .neqv. wantPotentials) then
      stop "evaluateFunctional: potUp and potDown are given together."
   endif
   if ((present(gradTotalDotSpin) .neqv. haveGradients) .or. &
         & (present(gradSqSpin) .neqv. haveGradients)) then
      stop "evaluateFunctional: the three gradients are given together."
   endif
   if ((present(energyByGradTotalDotSpin) .neqv. wantDerivatives) .or. &
         & (present(energyByGradSqSpin) .neqv. wantDerivatives)) then
      stop "evaluateFunctional: the three derivatives are given together."
   endif

   ! That what was given suits the functional.
   if (functionalUsesGradient(functional) .and. .not. haveGradients) then
      stop "evaluateFunctional: this functional needs the gradients."
   endif
   if (wantDerivatives .and. .not. functionalUsesGradient(functional)) then
      stop "evaluateFunctional: this functional has no gradient derivatives."
   endif

   ! The choice, made once for the mesh. Each case is a loop over the
   !   points that calls the functional's own subroutine and stores what
   !   the caller asked for. No formula is here.
   select case (functional)

   case (indexWigner)
      do point = 1, numPoints
         call wigner (totalRho(point), spinDiffRho(point), pointEnergy, &
               & pointPotUp, pointPotDown)
         exchCorrEnergy(point) = pointEnergy
         if (wantPotentials) then
            potUp(point)   = pointPotUp
            potDown(point) = pointPotDown
         endif
      enddo

   case (indexCeperleyAlder)
      do point = 1, numPoints
         call ceperleyAlder (totalRho(point), spinDiffRho(point), &
               & pointEnergy, pointPotUp, pointPotDown)
         exchCorrEnergy(point) = pointEnergy
         if (wantPotentials) then
            potUp(point)   = pointPotUp
            potDown(point) = pointPotDown
         endif
      enddo

   case (indexHedinLundqvist)
      do point = 1, numPoints
         call hedinLundqvist (totalRho(point), spinDiffRho(point), &
               & pointEnergy, pointPotUp, pointPotDown)
         exchCorrEnergy(point) = pointEnergy
         if (wantPotentials) then
            potUp(point)   = pointPotUp
            potDown(point) = pointPotDown
         endif
      enddo

   case (indexVonBarthHedin)
      do point = 1, numPoints
         call vonBarthHedin (totalRho(point), spinDiffRho(point), &
               & pointEnergy, pointPotUp, pointPotDown)
         exchCorrEnergy(point) = pointEnergy
         if (wantPotentials) then
            potUp(point)   = pointPotUp
            potDown(point) = pointPotDown
         endif
      enddo

   case (indexPbe)
      do point = 1, numPoints
         call pbe (totalRho(point), spinDiffRho(point), &
               & gradSqTotal(point), gradTotalDotSpin(point), &
               & gradSqSpin(point), pointEnergy, pointPotUp, &
               & pointPotDown, pointBySqTotal, pointByDot, pointBySqSpin)
         exchCorrEnergy(point) = pointEnergy
         if (wantPotentials) then
            potUp(point)   = pointPotUp
            potDown(point) = pointPotDown
         endif
         if (wantDerivatives) then
            energyByGradSqTotal(point)      = pointBySqTotal
            energyByGradTotalDotSpin(point) = pointByDot
            energyByGradSqSpin(point)       = pointBySqSpin
         endif
      enddo

   case default
      stop "evaluateFunctional: not a functional of O_XCFunctionals."

   end select

end subroutine evaluateFunctional


end module O_XCFunctionals
