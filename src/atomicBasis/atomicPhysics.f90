!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! The statements of physics that the programs of src/atomicBasis must agree
!   on word for word (PSEUDOCODE 54.2).
!
! A basis set is made in a chain of steps. atomRSCF solves the atom on a
!   radial grid and writes its potential; that potential is fitted with
!   Gaussians; basisContract solves the atom again in a list of Gaussians,
!   in the fitted potential. The result is only meaningful if both
!   programs solve the SAME equation, for the SAME model of the nucleus,
!   with the SAME speed of light. If each program spelled those choices
!   for itself, a difference in one letter or one digit would go unseen.
!   They are therefore declared once, here, and both programs compile this
!   file, so that their agreement is a property of the build and not of
!   anyone's care.
!
! THE EQUATIONS. An atomic orbital can be found at three levels of
!   relativity (the middle one in two forms), named as the input files
!   of both programs name them:
!
!!   "schroedinger"   No relativity. One radial function for each
!!                    orbital (n, l).
!!   "scalar"         The scalar-relativistic equation: the Dirac
!!                    equation with its dependence on the direction of
!!                    the electron's spin averaged out. It keeps the
!!                    effects that change the size and energy of an
!!                    orbital (the mass of a fast electron, and the
!!                    Darwin term) and drops spin-orbit coupling. Still
!!                    one radial function for each (n, l). In both
!!                    programs it is the Dirac problem with its
!!                    matrices averaged over the two j.
!!   "koelling_harmon" The scalar-relativistic equation of Koelling and
!!                    Harmon (J. Phys. C 10, 3107 (1977)), which makes
!!                    the same average in another way. It agrees with
!!                    "scalar" for l = 0 and differs from it for l > 0
!!                    in the fourth order of Z/c. Published tables of
!!                    atoms use it, so atomRSCF offers it as a
!!                    REFERENCE to compare with them, and writes no
!!                    potential with it. basisContract does not solve
!!                    it: a basis is made with "scalar".
!!   "dirac"          The Dirac equation. Each orbital (n, l) with l > 0
!!                    becomes two, one for each total angular momentum
!!                    j = l - 1/2 and j = l + 1/2, with different
!!                    energies and radial shapes.
!!   "dirac_high_j"   Not a fourth equation: the Dirac equation, with
!!                    only the j = l + 1/2 function of each pair kept in
!!                    the output. It is a choice of what basisContract
!!                    writes, and atomRSCF refuses it.
!
! THE NUCLEUS. "point": all the nuclear charge at one point, so that the
!   potential of the nucleus is -Z/r. It is the only model so far.
!
! THE SPEED OF LIGHT, in Hartree atomic units, is one over the
!   fine-structure constant, about 137.036. Both programs accept a
!   multiplier on it, which is 1 in every real use and exists to test
!   that the relativistic equations approach the Schroedinger equation as
!   light is made faster.
!
! Nothing here refers to a Gaussian basis, to a radial grid or to the
!   input of any one program.
module O_AtomicPhysics

   ! Import the precision variables.
   use O_Kinds

   ! Make sure that there are not accidental variable declarations.
   implicit none

   public

   ! The names of the equations, as they are written in an input file and
   !   in the record a program leaves of its run.
   character (len=*), parameter :: equationSchroedinger = "schroedinger"
   character (len=*), parameter :: equationScalar       = "scalar"
   character (len=*), parameter :: equationDirac        = "dirac"
   character (len=*), parameter :: equationDiracHighJ   = "dirac_high_j"
   character (len=*), parameter :: equationKoellingHarmon = &
         & "koelling_harmon"

   ! The name of the one model of the nucleus.
   character (len=*), parameter :: nucleusPoint = "point"

   contains


! The speed of light in Hartree atomic units, multiplied by the factor the
!   caller read from its input.
!
! In atomic units the speed of light is one over the fine-structure
!   constant. O_Constants stores that constant multiplied by 1000 (as
!   7.297...), hence the 1000 here.
function lightSpeedOf (lightSpeedFactor)

   ! Import the constants needed here. (O_Constants also holds a speed of
   !   light, in metres per second. It is not the one wanted here and is
   !   deliberately not imported.)
   use O_Constants, only: fineStructure

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variable passed to this function, and its result.
   real (kind=double), intent (in) :: lightSpeedFactor ! 1 in real use.
   real (kind=double) :: lightSpeedOf

   lightSpeedOf = lightSpeedFactor * 1000.0_double / fineStructure

end function lightSpeedOf


end module O_AtomicPhysics
