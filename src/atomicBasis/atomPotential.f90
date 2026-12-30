!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The density of the atom, the potential it makes, and the total energy
!   (PSEUDOCODE 54.9; DESIGN 28.7, 28.9 and 28.10).
!
! THE POTENTIAL an electron feels has four parts:
!
!!   nucleus     -Z / r, a point charge
!!   shell       the charged spherical shell of the input, if any:
!!               constant inside its radius, -charge / r outside
!!   Hartree     V_H, the repulsion of all the electrons, from their
!!               density by electrostatics
!!   xc          v_xc, exchange and correlation, from the density at
!!               the point by the functional (atomXC.f90)
!
!   The first two never change. The last two depend on the density, the
!   density depends on the orbitals, and the orbitals depend on the
!   potential: hence the self-consistency cycle of the main program.
!
! THE RADIAL DENSITY n(r) is the number of electrons per Bohr of radius:
!   the sum over the orbitals of the electrons each holds times its
!   probability. The density per volume is rho = n / (4 pi r^2).
!
! THE HARTREE POTENTIAL of a spherical density follows from Gauss's law.
!   The charge inside the radius r acts as if it were at the centre, and
!   each shell of charge outside r contributes its charge divided by its
!   own radius:
!
!!   V_H(r) = (1/r) integral from 0 to r of n(s) ds
!!            + integral from r to infinity of n(s) / s ds
!
! THE TOTAL ENERGY. The sum of the orbital energies counts the repulsion
!   of every pair of electrons twice and holds the potential v_xc where
!   the energy e_xc belongs. Correcting both gives
!
!!   E = sum of (electrons * orbital energy)
!!       - (1/2) integral of n V_H
!!       - integral of n v_xc  +  integral of n e_xc
!
!   (W. Kohn and L. J. Sham, Phys. Rev. 140, A1133 (1965)).
!
! Everything is in Hartree atomic units, and every integral is made by
!   the routines of atomGrid.f90.
!
!****************************************************************************
module O_AtomPotential

   ! Import the precision variables.
   use O_Kinds

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: allocateGridArrays
   public :: fixedPotentials
   public :: startingDensity
   public :: densityFromOrbitals
   public :: electronPotential
   public :: totalEnergy
   public :: kineticAndNuclearEnergy

contains


! Allocate every array of the data module that lives on the grid, and
!   set each to zero.
subroutine allocateGridArrays

   use O_RadialGrid, only: numRadialPoints
   use O_AtomRSCFData

   implicit none

   allocate (radialDensity(numRadialPoints,numSpin))
   allocate (coreDensity(numRadialPoints))
   allocate (valeDensity(numRadialPoints))
   allocate (nucleusPot(numRadialPoints))
   allocate (shellPot(numRadialPoints))
   allocate (hartreePot(numRadialPoints))
   allocate (xcPot(numRadialPoints,numSpin))
   allocate (xcEnergy(numRadialPoints))
   allocate (elecPotIn(numRadialPoints,numSpin))
   allocate (elecPotOut(numRadialPoints,numSpin))
   radialDensity(:,:) = 0.0_double
   coreDensity(:)     = 0.0_double
   valeDensity(:)     = 0.0_double
   nucleusPot(:)      = 0.0_double
   shellPot(:)        = 0.0_double
   hartreePot(:)      = 0.0_double
   xcPot(:,:)         = 0.0_double
   xcEnergy(:)        = 0.0_double
   elecPotIn(:,:)     = 0.0_double
   elecPotOut(:,:)    = 0.0_double

end subroutine allocateGridArrays


! The two parts of the potential that never change: the nucleus and the
!   charged shell. Called once.
!
! THE SHELL. A thin spherical shell of charge q and radius R makes, for an
!   electron, the potential -q / R everywhere inside it and -q / r
!   outside. A shell of positive charge therefore lowers the energy of
!   every orbital of the atom by the same amount without changing the
!   shape of anything that lies inside it, which is how an orbital that
!   a neutral atom or a negative ion does not bind can be held.
!
!   Point 1 is the nucleus, where -Z / r is infinite. Both arrays are
!   given their value at point 2 there, so that no array holds an
!   undefined number; no equation reads point 1.
subroutine fixedPotentials

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData

   implicit none

   ! Define local variables.
   integer :: i

   do i = 2, numRadialPoints
      nucleusPot(i) = -atomicNumber / radialPoints(i)
      shellPot(i)   = -shellCharge / max(radialPoints(i), shellRadius)
   enddo
   nucleusPot(1) = nucleusPot(2)
   shellPot(1)   = shellPot(2)

end subroutine fixedPotentials


! The density the self-consistency cycle starts from. Any reasonable
!   density will do, since the cycle forgets it; this one is
!
!!   n(r) = N (d^3 / 2) r^2 exp(-d r)
!
!   with N the number of electrons and d the input value
!   INITIAL_DENSITY_DECAY. It is the radial density of electrons spread
!   as exp(-d r) per volume, and its integral is exactly N.
subroutine startingDensity

   use O_RadialGrid, only: radialPoints
   use O_AtomRSCFData

   implicit none

   radialDensity(:,1) = numElectrons * (initialDensityDecay**3 &
         & / 2.0_double) * radialPoints(:)**2 &
         & * exp(-initialDensityDecay * radialPoints(:))

end subroutine startingDensity


! The density of the orbitals as they now stand: all of them, and the
!   core and the valence orbitals separately. Also the integrated
!   charge, which the main program reports in every cycle and never
!   corrects: a charge that drifts from the number of electrons is a
!   sign of trouble that renormalizing would hide.
subroutine densityFromOrbitals

   use O_AtomRSCFData
   use O_AtomGrid, only: gridIntegral

   implicit none

   ! Define local variables.
   integer :: orbitalIndex

   radialDensity(:,1) = 0.0_double
   coreDensity(:)     = 0.0_double
   valeDensity(:)     = 0.0_double
   do orbitalIndex = 1, numOrbitals
      if (orbitals(orbitalIndex)%electrons <= 0.0_double) cycle
      if (.not. orbitals(orbitalIndex)%isBound) cycle
      radialDensity(:,1) = radialDensity(:,1) &
            & + orbitals(orbitalIndex)%electrons &
            & * orbitals(orbitalIndex)%probability(:)
      if (orbitals(orbitalIndex)%isCore) then
         coreDensity(:) = coreDensity(:) &
               & + orbitals(orbitalIndex)%electrons &
               & * orbitals(orbitalIndex)%probability(:)
      else
         valeDensity(:) = valeDensity(:) &
               & + orbitals(orbitalIndex)%electrons &
               & * orbitals(orbitalIndex)%probability(:)
      endif
   enddo

   integratedCharge = gridIntegral(radialDensity(:,1))

end subroutine densityFromOrbitals


! The potential that a density makes: the Hartree potential, the
!   exchange-correlation potential and energy, and their sum. The
!   formulas are at the head of the module.
!
!   With BARE_NUCLEUS_TEST set the electrons do not act on one another
!   and all four results are zero: the atom is then one for which the
!   answers are known in closed form.
subroutine electronPotential (density, elecPot)

   use O_Constants, only: pi
   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData
   use O_AtomGrid, only: runningIntegral
   use O_AtomXC, only: evaluateXC

   implicit none

   ! Define the passed parameters.
   real (kind=double), dimension (:,:), intent (in)  :: density ! n(r).
   real (kind=double), dimension (:,:), intent (out) :: elecPot ! V_H + v_xc.

   ! Define local variables.
   integer :: i
   real (kind=double), allocatable, dimension (:) :: volumeDensity ! rho,
         ! electrons per cubic Bohr, at each radial point.
   real (kind=double), allocatable, dimension (:) :: chargeInside
   real (kind=double), allocatable, dimension (:) :: densityOverR
   real (kind=double), allocatable, dimension (:) :: outerIntegral

   if (bareNucleusTest == 1) then
      hartreePot(:) = 0.0_double
      xcPot(:,:)    = 0.0_double
      xcEnergy(:)   = 0.0_double
      elecPot(:,:)  = 0.0_double
      return
   endif

   allocate (volumeDensity(numRadialPoints))
   allocate (chargeInside(numRadialPoints))
   allocate (densityOverR(numRadialPoints))
   allocate (outerIntegral(numRadialPoints))

   ! The charge inside each radius, and the running integral of n / r.
   !   At the nucleus n / r is zero: n falls there as r^2 (as a slightly
   !   lower power for a relativistic s orbital, but always faster than
   !   r).
   call runningIntegral (density(:,1), chargeInside)
   densityOverR(1) = 0.0_double
   densityOverR(2:numRadialPoints) = density(2:numRadialPoints,1) &
         & / radialPoints(2:numRadialPoints)
   call runningIntegral (densityOverR, outerIntegral)

   do i = 2, numRadialPoints
      hartreePot(i) = chargeInside(i) / radialPoints(i) &
            & + outerIntegral(numRadialPoints) - outerIntegral(i)
      volumeDensity(i) = density(i,1) &
            & / (4.0_double * pi * radialPoints(i)**2)
   enddo

   ! The exchange-correlation energy and potential, at every point from
   !   the second on in one call: the functional is chosen once for the
   !   grid (see evaluateXC). Point 1 is the nucleus, where the density in
   !   a unit volume above would be zero divided by zero; it is given the
   !   value of point 2 below.
   call evaluateXC (functionalName, exchangeRelativistic == 1, &
         & lightSpeed, numRadialPoints - 1, &
         & volumeDensity(2:numRadialPoints), xcEnergy(2:numRadialPoints), &
         & xcPot(2:numRadialPoints,1))
   elecPot(2:numRadialPoints,1) = hartreePot(2:numRadialPoints) &
         & + xcPot(2:numRadialPoints,1)

   ! Point 1 takes the value of point 2 (see fixedPotentials).
   hartreePot(1) = hartreePot(2)
   xcPot(1,1)    = xcPot(2,1)
   xcEnergy(1)   = xcEnergy(2)
   elecPot(1,1)  = elecPot(2,1)

   deallocate (volumeDensity)
   deallocate (chargeInside)
   deallocate (densityOverR)
   deallocate (outerIntegral)

end subroutine electronPotential


! The total energy and its parts, from the density and the potentials of
!   the final pass of the main program. The formula is at the head of
!   the module.
subroutine totalEnergy

   use O_AtomRSCFData
   use O_AtomGrid, only: gridIntegral

   implicit none

   ! Define local variables.
   integer :: orbitalIndex

   energyEigenSum = 0.0_double
   do orbitalIndex = 1, numOrbitals
      if (orbitals(orbitalIndex)%electrons <= 0.0_double) cycle
      energyEigenSum = energyEigenSum + orbitals(orbitalIndex)%electrons &
            & * orbitals(orbitalIndex)%energy
   enddo

   energyHartree = 0.5_double &
         & * gridIntegral(radialDensity(:,1) * hartreePot(:))
   energyXCPot   = gridIntegral(radialDensity(:,1) * xcPot(:,1))
   energyXC      = gridIntegral(radialDensity(:,1) * xcEnergy(:))
   energyTotal   = energyEigenSum - energyHartree - energyXCPot + energyXC

end subroutine totalEnergy


! For EQUATION schroedinger only: the kinetic energy of one orbital and
!   its potential energy in the field of the nucleus and the shell, as
!   atomSCF prints them.
!
!   The kinetic energy is (1/2) integral of [ P'^2 + l(l+1) P^2 / r^2 ].
!   The program stores G = P' - P/r and not P', so P' = G + P/r, and
!
!!   P'^2 + l(l+1) P^2 / r^2 = G^2 + 2 P G / r + (l(l+1) + 1) P^2 / r^2
subroutine kineticAndNuclearEnergy (orb, kineticEnergy, nuclearEnergy)

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData
   use O_AtomGrid, only: gridIntegral

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (in) :: orb
   real (kind=double), intent (out) :: kineticEnergy
   real (kind=double), intent (out) :: nuclearEnergy

   ! Define local variables.
   integer :: i
   real (kind=double), allocatable, dimension (:) :: integrand

   allocate (integrand(numRadialPoints))

   integrand(1) = 0.0_double
   do i = 2, numRadialPoints
      integrand(i) = orb%secondFn(i)**2 + 2.0_double * orb%largeFn(i) &
            & * orb%secondFn(i) / radialPoints(i) &
            & + real(orb%l * (orb%l + 1) + 1,double) * orb%largeFn(i)**2 &
            & / radialPoints(i)**2
   enddo
   ! For an s orbital the integrand does not vanish at the nucleus: P is
   !   proportional to r there, so P' tends to a constant. Point 1 is
   !   given the value that a straight line through points 2 and 3 has
   !   at r = 0.
   if (orb%l == 0) then
      integrand(1) = integrand(2) - (integrand(3) - integrand(2)) &
            & * radialPoints(2) / (radialPoints(3) - radialPoints(2))
   endif
   kineticEnergy = 0.5_double * gridIntegral(integrand)

   integrand(1) = 0.0_double
   do i = 2, numRadialPoints
      integrand(i) = orb%largeFn(i)**2 * (nucleusPot(i) + shellPot(i))
   enddo
   nuclearEnergy = gridIntegral(integrand)

   deallocate (integrand)

end subroutine kineticAndNuclearEnergy


end module O_AtomPotential
