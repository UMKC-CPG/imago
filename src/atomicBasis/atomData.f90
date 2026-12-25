!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The data of atomRSCF (PSEUDOCODE 54.3; DESIGN 28).
!
! atomRSCF solves one atom, alone and spherical, on a radial grid. Every
!   quantity that more than one part of the program needs is declared
!   here: what was read from the input, what follows from it, the list
!   of orbitals, the functions of the radius that are stored on the
!   grid, and the results. The other modules hold the steps of the
!   calculation and almost no data of their own.
!
! UNITS. Hartree atomic units throughout: energies in Hartree, lengths in
!   Bohr.
!
! THE GRID. "Point i" is point number i of the radial grid of
!   ../radialGrid.f90, counted from 1. POINT 1 IS THE NUCLEUS, r = 0.
!   Every array on the grid holds a defined number at point 1, so that
!   nothing uninitialized is ever printed, but no equation reads it:
!   everything that divides by r starts at point 2.
!
! THE TWO RADIAL FUNCTIONS OF AN ORBITAL. Each orbital is stored as two
!   functions of the radius. The first, called P or the "large"
!   function here, is r times the radial part of the wave function. What
!   the second is depends on the equation (atomRadialEq.f90 explains):
!
!!   "schroedinger"   G = dP/dr - P/r
!!   "scalar" and "koelling_harmon"
!!                    Q, the second function of the Koelling-Harmon pair
!!   "dirac"          Q, r times the radial part of the small component
!
! THE RADIAL DENSITY. radialDensity(i) is the number of electrons per
!   Bohr of radius at point i, n(r) = 4 pi r^2 rho(r), where rho is the
!   number of electrons per cubic Bohr. Its integral over r is the number
!   of electrons.
!
! SPIN. This version of the program gives the two spin directions equal
!   populations. The arrays that would differ between the directions
!   carry a second index, the spin direction, whose only value is 1, so
!   that a second direction can be added without changing their shape.
!
!****************************************************************************
module O_AtomRSCFData

   ! Import the precision variables.
   use O_Kinds

   ! The names of the equations and of the nucleus model, which
   !   basisContract shares. They are public in that module and therefore
   !   visible to everything that uses this one.
   use O_AtomicPhysics

   ! Make sure that there are not accidental variable declarations.
   implicit none

   public

   ! ------------------------------------------------------------------
   ! Units and file names.
   ! ------------------------------------------------------------------
   integer, parameter :: inputUnit  = 31
   integer, parameter :: logUnit    = 32
   integer, parameter :: potUnit    = 33
   integer, parameter :: rhoUnit    = 34
   integer, parameter :: orbUnit    = 35
   integer, parameter :: recordUnit = 36
   character (len=*), parameter :: inputFileName  = "atomRSCF.dat"
   character (len=*), parameter :: logFileName    = "atomRSCF.out"
   character (len=*), parameter :: potFileName    = "numericalPot.dat"
   character (len=*), parameter :: rhoFileName    = "numericalRho.dat"
   character (len=*), parameter :: orbFileName    = "numericalOrbitals.dat"
   character (len=*), parameter :: recordFileName = "atomRSCF.toml"

   ! ------------------------------------------------------------------
   ! The input, in the order it is read (atomInput.f90 describes each
   !   label at more length).
   ! ------------------------------------------------------------------
   character (len=32) :: elementName      ! For the record; not used.
   real (kind=double) :: atomicNumber     ! Z, the charge of the nucleus.
   character (len=32) :: equation         ! One of the names of
                                          !   O_AtomicPhysics.
   character (len=32) :: nucleusModel     ! "point" is the one choice.
   real (kind=double) :: nuclearAlpha     ! Exponent of the Gaussian that
         ! stands for the nucleus in the potential handed to the fit.
   real (kind=double) :: lightSpeedFactor ! Multiplies the speed of
         ! light. Anything other than 1 is a test, and no potential file
         ! is written.
   integer :: bareNucleusTest             ! 1: the electrons do not repel
         ! one another. A test, and no potential file is written.
   character (len=32) :: functionalName   ! One of the names of O_AtomXC.
   integer :: exchangeRelativistic        ! 1: add the relativistic
                                          !   correction to exchange.
   real (kind=double) :: shellCharge      ! Charge of a spherical shell
   real (kind=double) :: shellRadius      !   around the atom and its
         ! radius. A shell of positive charge binds the electrons of a
         ! negative ion, which a bare atom may not hold.
   real (kind=double) :: gridMaxRadius      ! R_max of the radial grid.
   real (kind=double) :: gridInnerFineness  ! A of the radial grid.
   real (kind=double) :: gridPointsPerEfold ! B of the radial grid.
   integer :: maxIteration                ! Most self-consistency cycles.
   real (kind=double) :: convgTolerance   ! Largest change of the
         ! potential, in Hartree, at which the cycle is converged.
   real (kind=double) :: mixingStart      ! First mixing factor;
   real (kind=double) :: mixingReduction  !   what it is multiplied by
   real (kind=double) :: mixingFloor      !   when the cycle gets worse;
                                          !   and its smallest value.
   real (kind=double) :: initialDensityDecay ! Decay rate of the density
                                          !   the cycle starts from.
   integer :: fitNumTerms                 ! Passed on to gaussFit in the
   real (kind=double) :: fitMinAlpha      !   head of the potential file:
   real (kind=double) :: fitMaxAlpha      !   how many Gaussians, and the
                                          !   smallest and largest exponent.
   integer :: numInputOrbitals            ! Number of orbital lines.
   integer, allocatable, dimension (:) :: inputQNn  ! n of each line.
   integer, allocatable, dimension (:) :: inputQNl  ! l of each line.
   real (kind=double), allocatable, dimension (:) :: inputElectrons
   logical, allocatable, dimension (:) :: inputIsCore ! core or valence.

   ! ------------------------------------------------------------------
   ! What follows from the input.
   ! ------------------------------------------------------------------
   real (kind=double) :: lightSpeed   ! In atomic units, factor included.
   real (kind=double) :: numElectrons ! Sum of inputElectrons.
   integer, parameter :: numSpin = 1  ! The one value of this version.
   logical :: isReferenceEquation     ! True for "koelling_harmon", the
         ! equation that is solved only to compare with published tables.
   logical :: writePotential          ! False for either kind of test run
         ! and for the reference equation: no basis is made from those.

   ! ------------------------------------------------------------------
   ! Numbers of the method. They are not physics and are not input; each
   !   is used in atomOrbital.f90 (except the last), where its purpose is
   !   explained in place.
   ! ------------------------------------------------------------------
   ! The solution is started at this fraction of the radius of grid point
   !   2, where the leading behaviour at the nucleus is all there is.
   real (kind=double), parameter :: startShrink = 1.0e-6_double
   ! Largest step in ln(r) of the method that carries the solution from
   !   there to the first grid points.
   real (kind=double), parameter :: startLogStep = 0.005_double
   ! An orbital is taken to have died away ("practical infinity") where
   !   its decaying exponential has fallen by exp(-tailExponent) from the
   !   outer turning point.
   real (kind=double), parameter :: tailExponent = 40.0_double
   ! Fewest grid points between the turning point and practical infinity.
   integer, parameter :: minTailPoints = 8
   ! A turning point closer to the nucleus than this point is not usable.
   integer, parameter :: minTurnPoint = 10
   ! The upper end of every search for an energy: just below zero.
   real (kind=double), parameter :: energyCeiling = -1.0e-9_double
   ! An orbital's energy is converged when the next correction is below
   !   this fraction of the energy (or of 1 Hartree if that is larger).
   real (kind=double), parameter :: energyTolerance = 1.0e-12_double
   ! Most trial energies spent on one orbital.
   integer, parameter :: maxOrbitalTrials = 200
   ! Largest l of an orbital in the input: 3, an f orbital. Nothing later
   !   in the chain of programs holds a g orbital. The solver itself does
   !   not depend on this number.
   integer, parameter :: maxOrbitalAngMom = 3

   ! The numbers of the second stage of a "scalar" orbital with l > 0
   !   (refineScalar of atomOrbital.f90), which carries two solutions of
   !   four equations along the grid from each side.
   ! Every this many grid points the two solutions are made unlike each
   !   other again, before rounding can turn one into a copy of the other.
   integer, parameter :: separateEvery = 10
   ! The search starts at the energy the first stage found and looks to
   !   both sides of it in steps that double, the first of them this
   !   fraction of the energy ...
   real (kind=double), parameter :: refineFirstStep = 1.0e-6_double
   ! ... and gives up when a step would exceed this fraction of it.
   real (kind=double), parameter :: refineLimit = 0.05_double
   ! The two pieces of the finished orbital must agree where they are
   !   joined to within this fraction of their size there.
   real (kind=double), parameter :: joinTolerance = 1.0e-6_double
   ! A change of sign of P is counted as a zero crossing of the orbital
   !   only between points at which |P| is above this fraction of its
   !   largest value. A change of sign below it, in the far tail, is
   !   recorded apart, as a crossing of the tail (atomMeasures.f90). Where
   !   such a crossing has been seen (uranium, "scalar"), P beyond it
   !   reaches 5e-12 of its largest value at most, 40 times below this.
   real (kind=double), parameter :: nodeFloor = 2.0e-10_double

   ! ------------------------------------------------------------------
   ! The orbitals. For "schroedinger" and "scalar" there is one for each
   !   input line. For "dirac" an input line with l > 0 makes two: one
   !   for each value of the total angular momentum j (atomInput.f90).
   ! ------------------------------------------------------------------
   type orbital
      integer :: n       ! Principal quantum number.
      integer :: l       ! Orbital angular momentum (of the large part).
      integer :: kappa   ! Dirac's kappa; 0 unless the equation is "dirac".
      integer :: twoJ    ! Twice j; 0 unless the equation is "dirac".
      real (kind=double) :: electrons ! How many electrons it holds.
      logical :: isCore
      real (kind=double) :: energy
      logical :: hasEnergy         ! False until first solved.
      logical :: isBound
      integer :: practicalInfinity ! Grid point beyond which it is zero.
      logical :: cutByGrid         ! True if that is the last grid point:
                                   !   the grid ended before the orbital.
      real (kind=double), allocatable, dimension (:) :: largeFn   ! P.
      real (kind=double), allocatable, dimension (:) :: secondFn  ! Q or G.
      real (kind=double), allocatable, dimension (:) :: pseudoFn
            ! For "scalar" only (not allocated otherwise): F, the
            ! function that the small part of an orbital with l > 0 is
            ! made from (atomRadialEq.f90). Zero for l = 0.
      real (kind=double), allocatable, dimension (:) :: probability
            ! Probability per Bohr of radius of finding the electron at
            ! each point; its integral is 1.

      ! The measures of reach (atomMeasures.f90).
      integer :: numNodes
      real (kind=double), allocatable, dimension (:) :: nodeRadii
      integer :: numTailNodes ! Changes of sign of P where it is too
            ! small to be part of the orbital's shape, and their radii.
      real (kind=double), allocatable, dimension (:) :: tailNodeRadii
      real (kind=double) :: peakRadius ! Where the probability is largest.
      real (kind=double) :: meanRadius ! Average of r.
      real (kind=double) :: rmsRadius  ! Root of the average of r^2.
      real (kind=double) :: radius50   ! The radii inside which half, 90%
      real (kind=double) :: radius90   !   and 99% of the probability
      real (kind=double) :: radius99   !   lies.
      real (kind=double) :: smallWeight ! Share of the electron that is
            ! in the small component. Zero for "schroedinger". Set by
            ! solveOrbital (atomOrbital.f90).
   end type orbital

   integer :: numOrbitals
   type (orbital), allocatable, dimension (:), target :: orbitals

   ! ------------------------------------------------------------------
   ! Functions of the radius, on the grid. A second index is the spin
   !   direction.
   ! ------------------------------------------------------------------
   real (kind=double), allocatable, dimension (:,:) :: radialDensity ! n(r).
   real (kind=double), allocatable, dimension (:) :: coreDensity
   real (kind=double), allocatable, dimension (:) :: valeDensity
   real (kind=double), allocatable, dimension (:) :: nucleusPot ! -Z/r.
   real (kind=double), allocatable, dimension (:) :: shellPot   ! The shell.
   real (kind=double), allocatable, dimension (:) :: hartreePot ! Repulsion
         ! of the electrons, V_H.
   real (kind=double), allocatable, dimension (:,:) :: xcPot    ! v_xc.
   real (kind=double), allocatable, dimension (:) :: xcEnergy   ! e_xc, the
         ! exchange-correlation energy for each electron.
   ! V_H + v_xc twice over: the one the orbitals are solved in, and the
   !   one their density then makes. The cycle is converged when the two
   !   agree.
   real (kind=double), allocatable, dimension (:,:) :: elecPotIn
   real (kind=double), allocatable, dimension (:,:) :: elecPotOut

   ! ------------------------------------------------------------------
   ! Progress and results.
   ! ------------------------------------------------------------------
   integer :: iteration
   logical :: converged
   real (kind=double) :: mixingFactor
   real (kind=double) :: potChange        ! Largest |out - in|, this cycle.
   real (kind=double) :: lastPotChange    ! The same, the cycle before.
   real (kind=double) :: integratedCharge ! Integral of radialDensity.
   real (kind=double) :: energyEigenSum   ! Sum of electrons * energy.
   real (kind=double) :: energyHartree    ! (1/2) integral of n V_H.
   real (kind=double) :: energyXCPot      ! Integral of n v_xc.
   real (kind=double) :: energyXC         ! Integral of n e_xc.
   real (kind=double) :: energyTotal

contains


! Stop the program with a message, written to the log (if it is open) and
!   to the terminal, and with a return code that is not zero so that a
!   script that started the program can tell.
subroutine abortRun (message)

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: message

   ! Define local variables.
   logical :: logIsOpen

   inquire (unit=logUnit, opened=logIsOpen)
   if (logIsOpen) then
      write (logUnit,fmt="(a)") "atomRSCF STOPPED: " // trim(message)
      close (logUnit)
   endif
   write (0,fmt="(a)") "atomRSCF STOPPED: " // trim(message)
   stop 1

end subroutine abortRun


! A short name for an orbital, for messages and tables: "2p" for
!   "schroedinger" and "scalar", "2p(3/2)" for "dirac".
function orbitalLabel (orb)

   implicit none

   ! Define the passed parameters and the result.
   type (orbital), intent (in) :: orb
   character (len=8) :: orbitalLabel

   ! Define local variables.
   character (len=*), parameter :: angMomLetters = "spdfghik"

   if (orb%twoJ > 0) then
      write (orbitalLabel,fmt="(i0,a1,a1,i0,a3)") orb%n, &
            & angMomLetters(orb%l+1:orb%l+1), "(", orb%twoJ, "/2)"
   else
      write (orbitalLabel,fmt="(i0,a1)") orb%n, &
            & angMomLetters(orb%l+1:orb%l+1)
   endif

end function orbitalLabel


end module O_AtomRSCFData
