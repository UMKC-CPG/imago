!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! The data of the program basisContract (PSEUDOCODE 51.5).
!
! Names follow src/contract/dataModules.f90 wherever the meaning is the
!   same, so that the two programs can be read side by side.
!
! Throughout the program the four orbital angular momenta s, p, d, f are
!   indexed 1 to 4 in arrays, as they are in contract. Where the quantum
!   number itself is needed it is called orbitalAngMom and runs 0 to 3, so
!   that array index = orbitalAngMom + 1.
module O_ContractData

   ! Import the necessary modules. O_AtomicPhysics holds the names of the
   !   equations (equationSchroedinger, equationScalar, equationDirac,
   !   equationDiracHighJ), the name of the nucleus model (nucleusPoint)
   !   and the function lightSpeedOf. They are declared there, and not
   !   here, so that atomRSCF and this program cannot disagree on them.
   !   Because everything in this module is public, a file that uses
   !   O_ContractData sees those names as well.
   use O_Kinds
   use O_AtomicPhysics

   ! Make sure that there are not accidental variable declarations.
   implicit none

   public

   ! ------------------------------------------------------------------
   ! File unit numbers and file names, fixed for the whole program.
   ! ------------------------------------------------------------------
   integer, parameter :: inputUnit  = 15 ! basisContract.dat
   integer, parameter :: logUnit    = 20 ! basisContract.out
   integer, parameter :: fitUnit    = 44 ! gauss.fit
   integer, parameter :: waveFnUnit = 70 ! waveFn.dat
   integer, parameter :: recordUnit = 71 ! basisContract.toml
   character (len=*), parameter :: inputFileName  = "basisContract.dat"
   character (len=*), parameter :: logFileName    = "basisContract.out"
   character (len=*), parameter :: fitFileName    = "gauss.fit"
   character (len=*), parameter :: waveFnFileName = "waveFn.dat"
   character (len=*), parameter :: recordFileName = "basisContract.toml"

   ! ------------------------------------------------------------------
   ! The input, as read from basisContract.dat (DESIGN 25.7).
   ! ------------------------------------------------------------------

   ! The symbol of the element, such as "si".
   character (len=2) :: elementName

   ! Which equation to solve. One of the four names that O_AtomicPhysics
   !   declares: "schroedinger", "scalar", "dirac" or "dirac_high_j".
   character (len=16) :: equation

   ! The model of the nucleus. Only a point nucleus exists so far, under
   !   the name that O_AtomicPhysics declares: "point".
   character (len=16) :: nucleusModel

   ! A multiplier on the speed of light. It is 1 in every real use; other
   !   values exist only to test that the relativistic equations approach
   !   the Schroedinger equation as light is made faster.
   real (kind=double) :: lightSpeedFactor

   ! How many orbitals of each of s, p, d, f are core orbitals, and how
   !   many valence orbitals each of the three basis sizes adds: column 1
   !   is the minimal basis, column 2 what the full basis adds to it, and
   !   column 3 what the extended basis adds to that.
   integer, dimension (4)   :: numCoreOrbitals
   integer, dimension (4,3) :: numValeOrbitalsPerBasis

   ! The list of Gaussian exponents: its length, and its smallest and
   !   largest member. The members between are spaced by a constant ratio.
   integer :: maxNumBasisGaussians
   real (kind=double) :: minBasisAlpha
   real (kind=double) :: maxBasisAlpha

   ! The nuclear charge Z and the exponent of the Gaussian factor that
   !   cuts off the nuclear attraction at long range (DESIGN 25.5).
   real (kind=double) :: atomicNumber
   real (kind=double) :: nuclearAlpha

   ! Which members of the exponent list each of s, p, d, f uses: 1 for
   !   used, 0 for not. Dim1 = maxNumBasisGaussians; Dim2 = 4.
   integer, allocatable, dimension (:,:) :: selectGaussians

   ! The fitted potential of the atom, from gauss.fit: a sum of Gaussians
   !   potCoeffs(k) * exp(-potAlphas(k) r^2), in Hartree. The nuclear term
   !   is NOT in this list; it is built from atomicNumber and nuclearAlpha.
   integer :: numPotGaussians
   real (kind=double), allocatable, dimension (:) :: potCoeffs
   real (kind=double), allocatable, dimension (:) :: potAlphas

   ! ------------------------------------------------------------------
   ! Values derived from the input (PSEUDOCODE 51.6).
   ! ------------------------------------------------------------------

   ! Valence and total orbital counts for each of s, p, d, f.
   integer, dimension (4) :: numValeOrbitals
   integer, dimension (4) :: numTotalOrbitals

   ! The exponents themselves, in increasing order.
   real (kind=double), allocatable, dimension (:) :: basisAlphas

   ! For each of s, p, d, f: how many exponents it uses, and the index of
   !   the last one it uses. The second is the number of coefficients that
   !   are written for a function of that l, since unused exponents below
   !   the last used one are written as zeros.
   integer, dimension (4) :: numBasisGaussians
   integer, dimension (4) :: numBasisTerms

   ! For each valence orbital of each l, in order of energy: 1 if it is in
   !   the minimal basis (and so in all three), 2 if it first appears in
   !   the full basis, 3 if only in the extended basis.
   !   Dim1 = the largest number of valence orbitals of any l; Dim2 = 4.
   integer, allocatable, dimension (:,:) :: basisID

   ! The speed of light in atomic units (1 / fine-structure constant, about
   !   137.036), multiplied by lightSpeedFactor.
   real (kind=double) :: lightSpeed

   ! ------------------------------------------------------------------
   ! The solutions that are kept (PSEUDOCODE 51.8 and 51.9).
   ! ------------------------------------------------------------------

   ! Every orbital the program keeps is stored as one of these records,
   !   whatever equation produced it. The record always holds the large and
   !   the small coefficients with the l and j they belong to, so that a
   !   basis file of any kind (one, two or four components) can be written
   !   from the records alone (DESIGN 25.8).
   type solutionType

      ! Orbital angular momentum (0 to 3) and principal quantum number.
      integer :: orbitalAngMom
      integer :: principalQN

      ! The Dirac quantum number of the block the solution came from, or
      !   zero when the equation has no j ("schroedinger" and "scalar").
      integer :: kappa

      ! 0 for a core orbital; 1, 2 or 3 for a valence orbital of the
      !   minimal, full or extended basis.
      integer :: role

      ! Energy in Hartree, measured from the rest energy of the electron.
      real (kind=double) :: energy

      ! The mean value of r, in Bohr, over the whole solution: its large
      !   and its small component together.
      real (kind=double) :: meanRadius

      ! The mean value of r, in Bohr, over the large component alone
      !   (scaled so that it is the mean of a distribution of one
      !   electron). The basis file holds the large component only, so
      !   this is the radius of the function that the engine will use.
      !   The same number as meanRadius for the Schroedinger equation.
      real (kind=double) :: meanRadiusLarge

      ! The share of the electron held by the small component. Zero for
      !   the Schroedinger equation.
      real (kind=double) :: smallWeight

      ! Coefficients on the plain functions of DESIGN 25.3, one for each
      !   member of the exponent list (zero where l does not use it):
      !   largeCoeffs multiply  r^(l+1) exp(-a r^2)  in P(r), and
      !   smallCoeffs multiply  F(r) / (2c)  in the small component.
      real (kind=double), allocatable, dimension (:) :: largeCoeffs
      real (kind=double), allocatable, dimension (:) :: smallCoeffs

      ! Coefficients as written to waveFn.dat: on  r^l exp(-a r^2)  in
      !   R(r) = P(r)/r, with the large component alone scaled to hold one
      !   electron.
      real (kind=double), allocatable, dimension (:) :: fileCoeffs

   end type solutionType

   integer :: numSolutions
   type (solutionType), allocatable, dimension (:) :: solutions

contains


! Stop the program with a message. The message goes to the log file, if it
!   is open, and to standard error, and the program ends with a return code
!   of 1 so that a script that started it can tell that it failed.
subroutine abortRun (message)

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: message

   ! Define local variables.
   logical :: logIsOpen

   inquire (unit=logUnit, opened=logIsOpen)
   if (logIsOpen) then
      write (logUnit,fmt="(a)") "basisContract STOPPED: " // trim(message)
      close (logUnit)
   endif
   write (0,fmt="(a)") "basisContract STOPPED: " // trim(message)
   stop 1

end subroutine abortRun


end module O_ContractData
