!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The output of atomRSCF (PSEUDOCODE 54.12; DESIGN 28.13).
!
! The program writes five files into the directory it is started in, and
!   refuses to write over any of them.
!
!!   atomRSCF.out            The log, for a person: the input as read,
!!                           one line for each self-consistency cycle,
!!                           and tables of the results.
!!   atomRSCF.toml           The record, for programs: the physics that
!!                           was asked for, the grid, how the cycle
!!                           ended, the energies, and the measures of
!!                           reach of every orbital and of the density.
!!                           TOML is a plain format of "name = value"
!!                           lines under headings in square brackets,
!!                           which Python reads with its tomllib.
!!   numericalPot.dat        The potential, for gaussFit, which fits it
!!                           with Gaussians for the programs that follow.
!!                           Written only by a converged run that is not
!!                           a test.
!!   numericalRho.dat        The radial density, in the layout atomSCF
!!                           writes.
!!   numericalOrbitals.dat   The two radial functions of every bound
!!                           orbital, for plotting and for comparison.
!
! THE POTENTIAL FILE has a head of seven labelled values that gaussFit
!   reads, then one line for each grid point from point 2 outward:
!
!!   r     potential to be fitted     whole potential
!
!   The whole potential is that of the nucleus, the shell and the
!   electrons. It cannot be fitted with Gaussians as it stands, because
!   of the -Z/r of the nucleus. The potential to be fitted is therefore
!   the whole one with the potential of a Gaussian-shaped stand-in for
!   the nucleus added back,
!
!!   fitted = whole + Z exp(-alpha r^2) / r
!
!   with alpha the input value NUCLEAR_ALPHA. It is finite at the
!   nucleus and smooth, and the programs that use the fit put the true
!   nucleus back themselves.
!
!****************************************************************************
module O_AtomOutput

   ! Import the precision variables.
   use O_Kinds

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: writeTestNote
   public :: writeIterationHeader
   public :: writeIterationLine
   public :: writeLogTables
   public :: writeRecordFile
   public :: writePotentialFile
   public :: writeDensityFile
   public :: writeOrbitalsFile

   ! The values in the head of the potential file that this program does
   !   not take from its input. Each is an instruction to gaussFit.
   ! COEFFS0_ALPHAS1 = 1: gaussFit lays its starting exponents out evenly
   !    in ratio between the smallest and the largest, then varies each
   !    exponent in turn, solving for the coefficients at every trial.
   !    With 0 it would keep the starting exponents and fit only the
   !    coefficients.
   integer, parameter :: fitChoosesAlphas = 1
   ! RMS_RADIAL_WEIGHT = 0: the misfit that gaussFit reports and reduces
   !    counts every stretch of radius alike; a positive value would
   !    weight it by that power of the radius.
   integer, parameter :: fitRadialWeight = 0
   ! RADIAL_COEFF = 0: the function fitted is a plain sum of Gaussians.
   !    gaussFit can also fit a radial wave function of angular momentum
   !    l, which is r^l times such a sum, and this value is that l. A
   !    potential has none.
   integer, parameter :: fitRadialCoeff = 0

contains


! Say, in the log, that a run is a test, if it is one. A test run has a
!   changed speed of light or no repulsion between the electrons; its
!   numbers are for checking the program and are not those of an atom.
!   A run with the reference equation is said to be one here too.
subroutine writeTestNote

   use O_AtomRSCFData

   implicit none

   if (lightSpeedFactor /= 1.0_double) then
      write (logUnit,fmt="(a)") "NOTE: LIGHT_SPEED_FACTOR is not 1. " // &
            & "This is a test result, not an atom."
   endif
   if (bareNucleusTest == 1) then
      write (logUnit,fmt="(a)") "NOTE: BARE_NUCLEUS_TEST is 1. " // &
            & "This is a test result, not an atom."
   endif
   if (isReferenceEquation) then
      write (logUnit,fmt="(a)") "NOTE: EQUATION koelling_harmon is a " // &
            & "reference, for comparison with published tables. No " // &
            & "potential file is written;"
      write (logUnit,fmt="(a)") "      a basis is made with EQUATION " // &
            & "scalar."
   endif

end subroutine writeTestNote


! The heading of the table of self-consistency cycles in the log.
subroutine writeIterationHeader

   use O_RadialGrid, only: numRadialPoints
   use O_AtomRSCFData

   implicit none

   write (logUnit,fmt="(a)") ""
   write (logUnit,fmt="(a,i0,a)") "The radial grid has ", &
         & numRadialPoints, " points."
   write (logUnit,fmt="(a)") ""
   write (logUnit,fmt="(a)") "Self-consistency cycles. The change is " // &
         & "the largest difference, in Hartree,"
   write (logUnit,fmt="(a)") "between the potential the orbitals were " // &
         & "solved in and the one their"
   write (logUnit,fmt="(a)") "density makes. The charge is the " // &
         & "integral of the density; it is reported"
   write (logUnit,fmt="(a)") "and never corrected."
   write (logUnit,fmt="(a)") ""
   write (logUnit,fmt="(a)") " cycle         change    mixing" // &
         & "                charge   charge - electrons"

end subroutine writeIterationHeader


! One line of that table.
subroutine writeIterationLine

   use O_AtomRSCFData

   implicit none

   write (logUnit,fmt="(i6,es15.5,f10.5,f22.14,es21.5)") iteration, &
         & potChange, mixingFactor, integratedCharge, &
         & integratedCharge - numElectrons
   call flush (logUnit)

end subroutine writeIterationLine


! The tables of results in the log: the orbitals, the energy and the
!   densities. haveMeasures says whether the final pass was made, so
!   that the measures and the energy exist.
subroutine writeLogTables (haveMeasures)

   use O_AtomRSCFData
   use O_AtomMeasures
   use O_AtomPotential, only: kineticAndNuclearEnergy

   implicit none

   ! Define the passed parameters.
   logical, intent (in) :: haveMeasures

   ! Define local variables.
   integer :: orbitalIndex
   real (kind=double) :: kineticEnergy
   real (kind=double) :: nuclearEnergy

   write (logUnit,fmt="(a)") ""
   if (converged) then
      write (logUnit,fmt="(a,i0,a)") "Converged in ", iteration, &
            & " cycles."
   else
      write (logUnit,fmt="(a,i0,a)") "NOT CONVERGED after ", iteration, &
            & " cycles. What follows is not a result."
   endif

   write (logUnit,fmt="(a)") ""
   write (logUnit,fmt="(a)") "Orbitals (Hartree and Bohr). r99 is the " // &
         & "radius that encloses 99% of the orbital."
   write (logUnit,fmt="(a)") " orbital    electrons               " // &
         & "energy     mean radius             r99"
   do orbitalIndex = 1, numOrbitals
      if (.not. orbitals(orbitalIndex)%isBound) then
         write (logUnit,fmt="(1x,a8,f13.6,a)") &
               & orbitalLabel(orbitals(orbitalIndex)), &
               & orbitals(orbitalIndex)%electrons, "   not bound"
      elseif (haveMeasures) then
         write (logUnit,fmt="(1x,a8,f13.6,f21.10,2f16.8)") &
               & orbitalLabel(orbitals(orbitalIndex)), &
               & orbitals(orbitalIndex)%electrons, &
               & orbitals(orbitalIndex)%energy, &
               & orbitals(orbitalIndex)%meanRadius, &
               & orbitals(orbitalIndex)%radius99
      else
         write (logUnit,fmt="(1x,a8,f13.6,f21.10)") &
               & orbitalLabel(orbitals(orbitalIndex)), &
               & orbitals(orbitalIndex)%electrons, &
               & orbitals(orbitalIndex)%energy
      endif
   enddo

   if (.not. haveMeasures) return

   write (logUnit,fmt="(a)") ""
   write (logUnit,fmt="(a)") "Energy (Hartree)."
   write (logUnit,fmt="(a,f22.10)") " sum of orbital energies        ", &
         & energyEigenSum
   write (logUnit,fmt="(a,f22.10)") " Hartree energy                 ", &
         & energyHartree
   write (logUnit,fmt="(a,f22.10)") " integral of n v_xc             ", &
         & energyXCPot
   write (logUnit,fmt="(a,f22.10)") " exchange-correlation energy    ", &
         & energyXC
   write (logUnit,fmt="(a,f22.10)") " total energy                   ", &
         & energyTotal

   write (logUnit,fmt="(a)") ""
   write (logUnit,fmt="(a)") "Densities (electrons and Bohr). r50 to " // &
         & "r99.9 enclose that percentage of the charge."
   write (logUnit,fmt="(a)") " density          charge   mean radius" // &
         & "           r50           r90           r99         r99.9"
   call writeDensityLine ("all     ", densityAll)
   call writeDensityLine ("core    ", densityCore)
   call writeDensityLine ("valence ", densityVale)

   ! For the non-relativistic equation, the kinetic energy of each
   !   orbital and its energy in the field of the nucleus (and shell).
   if (trim(equation) == equationSchroedinger) then
      write (logUnit,fmt="(a)") ""
      write (logUnit,fmt="(a)") "Kinetic energy of each orbital and " // &
            & "its energy in the field of the nucleus (Hartree)."
      write (logUnit,fmt="(a)") " orbital              kinetic" // &
            & "              nucleus"
      do orbitalIndex = 1, numOrbitals
         if (.not. orbitals(orbitalIndex)%isBound) cycle
         call kineticAndNuclearEnergy (orbitals(orbitalIndex), &
               & kineticEnergy, nuclearEnergy)
         write (logUnit,fmt="(1x,a8,2f21.10)") &
               & orbitalLabel(orbitals(orbitalIndex)), kineticEnergy, &
               & nuclearEnergy
      enddo
   endif

   call flush (logUnit)

contains

   ! One line of the table of densities.
   subroutine writeDensityLine (densityName, measure)

      implicit none

      character (len=*), intent (in) :: densityName
      type (densityMeasure), intent (in) :: measure

      if (measure%hasRadii) then
         write (logUnit,fmt="(1x,a8,f15.10,5f14.8)") densityName, &
               & measure%charge, measure%meanRadius, measure%radius50, &
               & measure%radius90, measure%radius99, measure%radius999
      else
         write (logUnit,fmt="(1x,a8,f15.10,a)") densityName, &
               & measure%charge, "   no charge, no radii"
      endif

   end subroutine writeDensityLine

end subroutine writeLogTables


! The record of the run, atomRSCF.toml. haveMeasures is as for
!   writeLogTables.
subroutine writeRecordFile (haveMeasures)

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData
   use O_AtomMeasures
   use O_AtomXC, only: isReferenceOnly

   implicit none

   ! Define the passed parameters.
   logical, intent (in) :: haveMeasures

   ! Define local variables.
   integer :: ioStatus
   integer :: line
   integer :: orbitalIndex

   open (unit=recordUnit, file=recordFileName, status='new', &
         & form='formatted', iostat=ioStatus)
   if (ioStatus /= 0) then
      call abortRun ("cannot create " // recordFileName // &
            & " (does it already exist?)")
   endif

   ! A test run is marked as one on the first line.
   if (lightSpeedFactor /= 1.0_double) then
      write (recordUnit,fmt="(a)") "# NOTE: light_speed_factor is not " // &
            & "1. This is a test result, not an atom."
   endif
   if (bareNucleusTest == 1) then
      write (recordUnit,fmt="(a)") "# NOTE: bare_nucleus_test is 1. " // &
            & "This is a test result, not an atom."
   endif
   if (isReferenceEquation) then
      write (recordUnit,fmt="(a)") "# NOTE: equation koelling_harmon " // &
            & "is a reference. No potential file; a basis uses scalar."
   endif

   ! ------------------------------------------------------------------
   ! The physics that was asked for. basisContract and the engine are to
   !   be run with the same choices; this table is what states them.
   ! ------------------------------------------------------------------
   write (recordUnit,fmt="(a)") "[physics]"
   call writeWordEntry ("element", elementName)
   call writeRealEntry ("atomic_number", atomicNumber)
   call writeWordEntry ("equation", equation)
   call writeWordEntry ("functional", functionalName)
   ! True for a functional the engine does not offer, and for the
   !   reference equation: an atom solved with either is for comparison
   !   with published tables, not for a basis set. reference_equation
   !   says whether the equation is the reason.
   call writeLogicalEntry ("reference_only", &
         & isReferenceOnly(functionalName) .or. isReferenceEquation)
   call writeLogicalEntry ("reference_equation", isReferenceEquation)
   call writeIntEntry ("exchange_relativistic", exchangeRelativistic)
   call writeWordEntry ("spin_treatment", "equal")
   call writeWordEntry ("nucleus_model", nucleusModel)
   call writeRealEntry ("nuclear_alpha", nuclearAlpha)
   call writeRealEntry ("light_speed_factor", lightSpeedFactor)
   call writeRealEntry ("light_speed", lightSpeed)
   call writeIntEntry ("bare_nucleus_test", bareNucleusTest)
   call writeRealEntry ("shell_charge", shellCharge)
   call writeRealEntry ("shell_radius", shellRadius)
   call writeRealEntry ("num_electrons", numElectrons)

   ! The orbital lines of the input, one table for each.
   do line = 1, numInputOrbitals
      write (recordUnit,fmt="(a)") ""
      write (recordUnit,fmt="(a)") "[[physics.orbital]]"
      call writeIntEntry ("n", inputQNn(line))
      call writeIntEntry ("l", inputQNl(line))
      call writeRealEntry ("electrons", inputElectrons(line))
      if (inputIsCore(line)) then
         call writeWordEntry ("kind", "core")
      else
         call writeWordEntry ("kind", "valence")
      endif
   enddo

   write (recordUnit,fmt="(a)") ""
   write (recordUnit,fmt="(a)") "[grid]"
   call writeRealEntry ("max_radius", gridMaxRadius)
   call writeRealEntry ("inner_fineness", gridInnerFineness)
   call writeRealEntry ("points_per_efold", gridPointsPerEfold)
   call writeIntEntry ("num_points", numRadialPoints)

   write (recordUnit,fmt="(a)") ""
   write (recordUnit,fmt="(a)") "[fit]"
   call writeIntEntry ("num_terms", fitNumTerms)
   call writeRealEntry ("min_alpha", fitMinAlpha)
   call writeRealEntry ("max_alpha", fitMaxAlpha)
   call writeLogicalEntry ("potential_written", &
         & converged .and. writePotential)

   write (recordUnit,fmt="(a)") ""
   write (recordUnit,fmt="(a)") "[convergence]"
   call writeLogicalEntry ("converged", converged)
   call writeIntEntry ("iterations", iteration)
   call writeRealEntry ("potential_change", potChange)
   call writeRealEntry ("tolerance", convgTolerance)
   call writeRealEntry ("mixing_factor_last", mixingFactor)
   call writeRealEntry ("integrated_charge", integratedCharge)
   call writeRealEntry ("charge_difference", &
         & integratedCharge - numElectrons)

   if (haveMeasures) then
      write (recordUnit,fmt="(a)") ""
      write (recordUnit,fmt="(a)") "[energy]"
      call writeRealEntry ("eigenvalue_sum", energyEigenSum)
      call writeRealEntry ("hartree", energyHartree)
      call writeRealEntry ("xc_potential", energyXCPot)
      call writeRealEntry ("xc", energyXC)
      call writeRealEntry ("total", energyTotal)
   endif

   ! What "probability" means in the measures below. basisQuality.py
   !   reports the same measures for basis functions from P^2 alone.
   write (recordUnit,fmt="(a)") ""
   write (recordUnit,fmt="(a)") "[measures]"
   if (trim(equation) == equationDirac) then
      call writeWordEntry ("probability", "large and small parts together")
   else
      call writeWordEntry ("probability", "large part alone")
   endif

   ! ------------------------------------------------------------------
   ! The orbitals that were solved, one table for each. For "dirac"
   !   there are more of these than orbital lines.
   ! ------------------------------------------------------------------
   do orbitalIndex = 1, numOrbitals
      write (recordUnit,fmt="(a)") ""
      write (recordUnit,fmt="(a)") "[[orbital]]"
      call writeIntEntry ("n", orbitals(orbitalIndex)%n)
      call writeIntEntry ("l", orbitals(orbitalIndex)%l)
      call writeIntEntry ("two_j", orbitals(orbitalIndex)%twoJ)
      call writeIntEntry ("kappa", orbitals(orbitalIndex)%kappa)
      call writeRealEntry ("electrons", orbitals(orbitalIndex)%electrons)
      if (orbitals(orbitalIndex)%isCore) then
         call writeWordEntry ("kind", "core")
      else
         call writeWordEntry ("kind", "valence")
      endif
      call writeLogicalEntry ("bound", orbitals(orbitalIndex)%isBound)
      if (.not. orbitals(orbitalIndex)%isBound) cycle
      call writeRealEntry ("energy", orbitals(orbitalIndex)%energy)
      if (.not. haveMeasures) cycle
      call writeIntEntry ("num_nodes", orbitals(orbitalIndex)%numNodes)
      call writeRealArray ("node_radii", orbitals(orbitalIndex)%numNodes, &
            & orbitals(orbitalIndex)%nodeRadii)
      ! Changes of sign of P where it is too small to be part of the
      !   orbital's shape (atomMeasures.f90).
      call writeIntEntry ("num_tail_nodes", &
            & orbitals(orbitalIndex)%numTailNodes)
      call writeRealArray ("tail_node_radii", &
            & orbitals(orbitalIndex)%numTailNodes, &
            & orbitals(orbitalIndex)%tailNodeRadii)
      call writeRealEntry ("peak_radius", &
            & orbitals(orbitalIndex)%peakRadius)
      call writeRealEntry ("mean_radius", &
            & orbitals(orbitalIndex)%meanRadius)
      call writeRealEntry ("rms_radius", orbitals(orbitalIndex)%rmsRadius)
      call writeRealEntry ("radius_50", orbitals(orbitalIndex)%radius50)
      call writeRealEntry ("radius_90", orbitals(orbitalIndex)%radius90)
      call writeRealEntry ("radius_99", orbitals(orbitalIndex)%radius99)
      call writeRealEntry ("small_weight", &
            & orbitals(orbitalIndex)%smallWeight)
      call writeRealEntry ("practical_infinity_radius", &
            & radialPoints(orbitals(orbitalIndex)%practicalInfinity))
      ! True if the grid ended before the orbital had died away: R_max
      !   is then too small for this orbital.
      call writeLogicalEntry ("cut_by_grid", &
            & orbitals(orbitalIndex)%cutByGrid)
   enddo

   if (haveMeasures) then
      call writeDensityTable ("[density.all]", densityAll)
      call writeDensityTable ("[density.core]", densityCore)
      call writeDensityTable ("[density.valence]", densityVale)
   endif

   close (recordUnit)

contains

   ! The table of one density.
   subroutine writeDensityTable (tableHeading, measure)

      implicit none

      character (len=*), intent (in) :: tableHeading
      type (densityMeasure), intent (in) :: measure

      write (recordUnit,fmt="(a)") ""
      write (recordUnit,fmt="(a)") tableHeading
      call writeRealEntry ("charge", measure%charge)
      if (.not. measure%hasRadii) return
      call writeRealEntry ("mean_radius", measure%meanRadius)
      call writeRealEntry ("radius_50", measure%radius50)
      call writeRealEntry ("radius_90", measure%radius90)
      call writeRealEntry ("radius_99", measure%radius99)
      call writeRealEntry ("radius_999", measure%radius999)

   end subroutine writeDensityTable

end subroutine writeRecordFile


! Write one real "name = value" line of the record, with seventeen
!   significant figures, which is enough to recover a double precision
!   number exactly.
subroutine writeRealEntry (entryName, entryValue)

   use O_AtomRSCFData, only: recordUnit

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: entryName
   real (kind=double), intent (in) :: entryValue

   write (recordUnit,fmt="(a,a,es24.16e3)") entryName, " = ", entryValue

end subroutine writeRealEntry


! Write one whole-number line of the record.
subroutine writeIntEntry (entryName, entryValue)

   use O_AtomRSCFData, only: recordUnit

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: entryName
   integer, intent (in) :: entryValue

   write (recordUnit,fmt="(a,a,i0)") entryName, " = ", entryValue

end subroutine writeIntEntry


! Write one true-or-false line of the record, in the words TOML uses.
subroutine writeLogicalEntry (entryName, entryValue)

   use O_AtomRSCFData, only: recordUnit

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: entryName
   logical, intent (in) :: entryValue

   if (entryValue) then
      write (recordUnit,fmt="(a,a)") entryName, " = true"
   else
      write (recordUnit,fmt="(a,a)") entryName, " = false"
   endif

end subroutine writeLogicalEntry


! Write one line of the record whose value is text, between double
!   quotes. Some of the text comes from the input file (the name of the
!   element), and a quote mark or a backslash in it would break the
!   file for whatever reads it. The value written is therefore REBUILT
!   from the characters that are certainly harmless (letters, digits,
!   the space, the hyphen and the underscore); any other character is
!   left out.
subroutine writeWordEntry (entryName, entryValue)

   use O_AtomRSCFData, only: recordUnit

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: entryName
   character (len=*), intent (in) :: entryValue

   ! Define local variables.
   character (len=*), parameter :: safeCharacters = &
         & "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ" // &
         & "0123456789 -_"
   character (len=len(entryValue)) :: safeValue
   integer :: position
   integer :: safeLength

   safeValue  = ""
   safeLength = 0
   do position = 1, len_trim(entryValue)
      if (index(safeCharacters, entryValue(position:position)) > 0) then
         safeLength = safeLength + 1
         safeValue(safeLength:safeLength) = entryValue(position:position)
      endif
   enddo

   write (recordUnit,fmt="(a,a,a,a)") entryName, ' = "', &
         & safeValue(1:safeLength), '"'

end subroutine writeWordEntry


! Write a list of reals of the record on one line: name = [ v, v, ... ].
!   An empty list is written as [].
subroutine writeRealArray (entryName, numValues, entryValues)

   use O_AtomRSCFData, only: recordUnit

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: entryName
   integer, intent (in) :: numValues
   real (kind=double), dimension (:), intent (in) :: entryValues

   ! Define local variables.
   integer :: valueIndex

   write (recordUnit,fmt="(a,a)",advance="no") entryName, " = ["
   do valueIndex = 1, numValues
      if (valueIndex > 1) write (recordUnit,fmt="(a)",advance="no") ","
      write (recordUnit,fmt="(es24.16e3)",advance="no") &
            & entryValues(valueIndex)
   enddo
   write (recordUnit,fmt="(a)") "]"

end subroutine writeRealArray


! The potential file for gaussFit. Its layout is described at the head of
!   the module. The head is written list-directed, as atomSCF writes it,
!   because gaussFit reads it list-directed.
!
!   The potential written is the one the orbitals of the final pass were
!   solved in.
subroutine writePotentialFile

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData

   implicit none

   ! Define local variables.
   integer :: ioStatus
   integer :: i
   real (kind=double) :: wholePot ! Nucleus, shell and electrons.
   real (kind=double) :: fitPot   ! With the Gaussian nucleus added back.

   open (unit=potUnit, file=potFileName, status='new', form='formatted', &
         & iostat=ioStatus)
   if (ioStatus /= 0) then
      call abortRun ("cannot create " // potFileName // &
            & " (does it already exist?)")
   endif

   write (potUnit,fmt="(a)") "COEFFS0_ALPHAS1"
   write (potUnit,*) fitChoosesAlphas
   write (potUnit,fmt="(a)") "NUM_GAUSSIAN_TERMS"
   write (potUnit,*) fitNumTerms
   write (potUnit,fmt="(a)") "MIN_GAUSSIAN_ALPHA"
   write (potUnit,*) fitMinAlpha
   write (potUnit,fmt="(a)") "MAX_GAUSSIAN_ALPHA"
   write (potUnit,*) fitMaxAlpha
   write (potUnit,fmt="(a)") "NUM_NUMERICAL_POINTS"
   write (potUnit,*) numRadialPoints - 1
   write (potUnit,fmt="(a)") "RMS_RADIAL_WEIGHT"
   write (potUnit,*) fitRadialWeight
   write (potUnit,fmt="(a)") "RADIAL_COEFF"
   write (potUnit,*) fitRadialCoeff

   do i = 2, numRadialPoints
      wholePot = nucleusPot(i) + shellPot(i) + elecPotIn(i,1)
      fitPot   = wholePot + atomicNumber &
            & * exp(-nuclearAlpha * radialPoints(i)**2) / radialPoints(i)
      write (potUnit,*) radialPoints(i), fitPot, wholePot
   enddo

   close (potUnit)

end subroutine writePotentialFile


! The density file, in the layout of atomSCF: for each point from point 2
!   outward, the radius, the density of the electrons of one spin
!   direction, that of the other, and the total. With equal spin
!   populations each direction holds half.
subroutine writeDensityFile

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData

   implicit none

   ! Define local variables.
   integer :: ioStatus
   integer :: i

   open (unit=rhoUnit, file=rhoFileName, status='new', form='formatted', &
         & iostat=ioStatus)
   if (ioStatus /= 0) then
      call abortRun ("cannot create " // rhoFileName // &
            & " (does it already exist?)")
   endif

   do i = 2, numRadialPoints
      write (rhoUnit,*) radialPoints(i), 0.5_double * radialDensity(i,1), &
            & 0.5_double * radialDensity(i,1), radialDensity(i,1)
   enddo

   close (rhoUnit)

end subroutine writeDensityFile


! The orbitals file. For each bound orbital: a line that begins with #
!   and holds n, l, twice j (0 unless the equation is "dirac"), the
!   electrons and the energy; then one line for each grid point with the
!   radius, P and the second function; then a blank line.
subroutine writeOrbitalsFile

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomRSCFData

   implicit none

   ! Define local variables.
   integer :: ioStatus
   integer :: orbitalIndex
   integer :: i

   open (unit=orbUnit, file=orbFileName, status='new', form='formatted', &
         & iostat=ioStatus)
   if (ioStatus /= 0) then
      call abortRun ("cannot create " // orbFileName // &
            & " (does it already exist?)")
   endif

   do orbitalIndex = 1, numOrbitals
      if (.not. orbitals(orbitalIndex)%isBound) cycle
      write (orbUnit,fmt="(a,3i4,f12.6,es26.16e3)") "#", &
            & orbitals(orbitalIndex)%n, orbitals(orbitalIndex)%l, &
            & orbitals(orbitalIndex)%twoJ, &
            & orbitals(orbitalIndex)%electrons, &
            & orbitals(orbitalIndex)%energy
      do i = 1, numRadialPoints
         write (orbUnit,fmt="(3es26.16e3)") radialPoints(i), &
               & orbitals(orbitalIndex)%largeFn(i), &
               & orbitals(orbitalIndex)%secondFn(i)
      enddo
      write (orbUnit,fmt="(a)") ""
   enddo

   close (orbUnit)

end subroutine writeOrbitalsFile


end module O_AtomOutput
