!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Read and check the input of atomRSCF (PSEUDOCODE 54.4; DESIGN 28.3).
!
! THE INPUT FILE is atomRSCF.dat in the directory the program is started
!   in. It begins with one title line. After it, every value has a label
!   on a line of its own, followed by the value on the next line. Every
!   label is required, and in this order: the program has no hidden
!   default, so that a reader of an input file sees every choice that
!   was made.
!
!!   ELEMENT_NAME           one word, for the record
!!   ATOMIC_NUMBER          Z, the charge of the nucleus
!!   EQUATION               schroedinger, scalar or dirac; or
!!                          koelling_harmon, a reference equation with
!!                          which no potential file is written
!!   NUCLEUS_MODEL          point
!!   NUCLEAR_ALPHA          exponent of the Gaussian that stands for the
!!                          nucleus in the potential handed to gaussFit
!!   LIGHT_SPEED_FACTOR     1 for physics; another value multiplies the
!!                          speed of light, as a test
!!   BARE_NUCLEUS_TEST      0 for physics; 1 removes the repulsion of the
!!                          electrons, as a test
!!   FUNCTIONAL             ceperley-alder, wigner, hedin-lundqvist or
!!                          vosko-wilk-nusair
!!   EXCHANGE_RELATIVISTIC  0 or 1: the relativistic correction to
!!                          exchange
!!   SHELL_CHARGE           charge of a spherical shell around the atom
!!   SHELL_RADIUS           its radius, in Bohr
!!   RADIAL_GRID            R_max, A and B of the radial grid
!!   MAX_ITERATION          most self-consistency cycles
!!   CONVG_TOLERANCE        change of the potential, in Hartree, at which
!!                          the cycle is converged
!!   MIXING                 the first mixing factor, what it is multiplied
!!                          by when a cycle is worse than the one before,
!!                          and its smallest value
!!   INITIAL_DENSITY_DECAY  decay rate of the starting density, per Bohr
!!   FIT_SETTINGS           for gaussFit: the number of Gaussians, and
!!                          the smallest and largest exponent
!!   NUM_ORBITALS           the number of orbital lines that follow
!!   n  l  electrons  core|valence        one line for each orbital
!
! CHOOSING THE GRID. The head of ../radialGrid.f90 explains what R_max, A
!   and B do. The values 80, 5 and 50 are the ones the shipped atoms
!   were made with. R_max must lie beyond the place where the outermost
!   orbital has died away; the record says, for each orbital, whether
!   the grid ended first ("cut_by_grid"). Doubling B is the test of
!   whether the grid is fine enough.
!
! THE TWO TEST SWITCHES. LIGHT_SPEED_FACTOR and BARE_NUCLEUS_TEST exist so
!   that the program can be checked against known answers: with a larger
!   speed of light a relativistic energy must approach the
!   non-relativistic one in a known way, and one electron around a bare
!   nucleus has energies known in closed form. A run with either switch
!   set writes its record and no potential file, so that a test result
!   cannot be mistaken for an atom.
!
! Every value is checked as soon as the whole file is read. A value that
!   cannot be used stops the program with a message that names its label.
!
!****************************************************************************
module O_AtomInput

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: readAtomInput

contains


! Open the files, read every value, check it, and build the list of
!   orbitals to be solved.
subroutine readAtomInput

   ! Import the necessary modules.
   use O_Kinds
   use O_ReadDataSubs
   use O_AtomXC, only: isKnownFunctional, nameVoskoWilkNusair
   use O_XCFunctionals, only: nameCeperleyAlder, nameWigner, &
         & nameHedinLundqvist, nameVonBarthHedin
   use O_AtomRSCFData

   implicit none

   ! Define local variables.
   integer :: ioStatus
   integer :: line                  ! Index over the orbital lines.
   integer :: otherLine             ! A second index over them.
   logical :: fileExists
   logical :: isRelativistic
   character (len=16) :: kindWord   ! "core" or "valence".
   character (len=16) :: lineNumber ! An orbital line's number, as text.

   ! Open the log first, as a new file, so that every later message has
   !   somewhere to go. The program refuses to write over an earlier log.
   open (unit=logUnit, file=logFileName, status='new', form='formatted', &
         & iostat=ioStatus)
   if (ioStatus /= 0) then
      write (0,fmt="(a)") "atomRSCF STOPPED: cannot create " // &
            & logFileName // " (does it already exist?)"
      stop 1
   endif

   ! Nor does it write over any other result of an earlier run. This is
   !   tested now, before anything is computed, and not at the end, where
   !   a refusal would throw the whole calculation away.
   inquire (file=potFileName, exist=fileExists)
   if (fileExists) call abortRun (potFileName // " already exists")
   inquire (file=rhoFileName, exist=fileExists)
   if (fileExists) call abortRun (rhoFileName // " already exists")
   inquire (file=orbFileName, exist=fileExists)
   if (fileExists) call abortRun (orbFileName // " already exists")
   inquire (file=recordFileName, exist=fileExists)
   if (fileExists) call abortRun (recordFileName // " already exists")

   open (unit=inputUnit, file=inputFileName, status='old', &
         & form='formatted', iostat=ioStatus)
   if (ioStatus /= 0) call abortRun ("cannot open " // inputFileName)

   ! ------------------------------------------------------------------
   ! The title line and the labelled values. The reader echoes each to
   !   the log and stops if a label is not the one expected.
   ! ------------------------------------------------------------------
   call readLabel (inputUnit, logUnit)

   call readData (inputUnit, logUnit, len(elementName), elementName, &
         & len('ELEMENT_NAME'), 'ELEMENT_NAME')
   call readData (inputUnit, logUnit, atomicNumber, len('ATOMIC_NUMBER'), &
         & 'ATOMIC_NUMBER')
   call readData (inputUnit, logUnit, len(equation), equation, &
         & len('EQUATION'), 'EQUATION')
   call readData (inputUnit, logUnit, len(nucleusModel), nucleusModel, &
         & len('NUCLEUS_MODEL'), 'NUCLEUS_MODEL')
   call readData (inputUnit, logUnit, nuclearAlpha, len('NUCLEAR_ALPHA'), &
         & 'NUCLEAR_ALPHA')
   call readData (inputUnit, logUnit, lightSpeedFactor, &
         & len('LIGHT_SPEED_FACTOR'), 'LIGHT_SPEED_FACTOR')
   call readData (inputUnit, logUnit, bareNucleusTest, &
         & len('BARE_NUCLEUS_TEST'), 'BARE_NUCLEUS_TEST')
   call readData (inputUnit, logUnit, len(functionalName), &
         & functionalName, len('FUNCTIONAL'), 'FUNCTIONAL')
   call readData (inputUnit, logUnit, exchangeRelativistic, &
         & len('EXCHANGE_RELATIVISTIC'), 'EXCHANGE_RELATIVISTIC')
   call readData (inputUnit, logUnit, shellCharge, len('SHELL_CHARGE'), &
         & 'SHELL_CHARGE')
   call readData (inputUnit, logUnit, shellRadius, len('SHELL_RADIUS'), &
         & 'SHELL_RADIUS')
   call readData (inputUnit, logUnit, gridMaxRadius, gridInnerFineness, &
         & gridPointsPerEfold, len('RADIAL_GRID'), 'RADIAL_GRID')
   call readData (inputUnit, logUnit, maxIteration, len('MAX_ITERATION'), &
         & 'MAX_ITERATION')
   call readData (inputUnit, logUnit, convgTolerance, &
         & len('CONVG_TOLERANCE'), 'CONVG_TOLERANCE')
   call readData (inputUnit, logUnit, mixingStart, mixingReduction, &
         & mixingFloor, len('MIXING'), 'MIXING')
   call readData (inputUnit, logUnit, initialDensityDecay, &
         & len('INITIAL_DENSITY_DECAY'), 'INITIAL_DENSITY_DECAY')
   call readData (inputUnit, logUnit, fitNumTerms, fitMinAlpha, &
         & fitMaxAlpha, len('FIT_SETTINGS'), 'FIT_SETTINGS')
   call readData (inputUnit, logUnit, numInputOrbitals, &
         & len('NUM_ORBITALS'), 'NUM_ORBITALS')
   if (numInputOrbitals < 1) then
      call abortRun ("NUM_ORBITALS must be at least 1")
   endif

   ! The orbital lines: n, l, the number of electrons, and one word.
   allocate (inputQNn(numInputOrbitals))
   allocate (inputQNl(numInputOrbitals))
   allocate (inputElectrons(numInputOrbitals))
   allocate (inputIsCore(numInputOrbitals))
   do line = 1, numInputOrbitals
      write (lineNumber,fmt="(i0)") line
      read (inputUnit,*,iostat=ioStatus) inputQNn(line), inputQNl(line), &
            & inputElectrons(line), kindWord
      if (ioStatus /= 0) then
         call abortRun ("NUM_ORBITALS: orbital line " // &
               & trim(lineNumber) // " cannot be read; it must hold " // &
               & "n, l, the electrons, and core or valence")
      endif
      write (logUnit,fmt="(2i5,f12.6,2x,a)") inputQNn(line), &
            & inputQNl(line), inputElectrons(line), trim(kindWord)
      if (trim(kindWord) == "core") then
         inputIsCore(line) = .true.
      elseif (trim(kindWord) == "valence") then
         inputIsCore(line) = .false.
      else
         call abortRun ("NUM_ORBITALS: orbital line " // &
               & trim(lineNumber) // ": the fourth word must be core " // &
               & "or valence; found " // trim(kindWord))
      endif
   enddo
   close (inputUnit)

   ! ------------------------------------------------------------------
   ! The checks, in the order of the labels.
   ! ------------------------------------------------------------------
   if (atomicNumber <= 0.0_double) then
      call abortRun ("ATOMIC_NUMBER must be greater than zero")
   endif

   ! "dirac_high_j" is a choice of basisContract alone: the potential for
   !   such a basis is that of a "dirac" atom.
   if ((trim(equation) /= equationSchroedinger) .and. &
         & (trim(equation) /= equationScalar) .and. &
         & (trim(equation) /= equationKoellingHarmon) .and. &
         & (trim(equation) /= equationDirac)) then
      call abortRun ("EQUATION must be one of schroedinger, scalar, " // &
            & "koelling_harmon, dirac; found " // trim(equation))
   endif
   isRelativistic = (trim(equation) /= equationSchroedinger)

   ! "koelling_harmon" is solved to compare with published tables of
   !   atoms, which use it. A basis is made with "scalar", the equation
   !   that basisContract solves too.
   isReferenceEquation = (trim(equation) == equationKoellingHarmon)

   if (trim(nucleusModel) /= nucleusPoint) then
      call abortRun ("NUCLEUS_MODEL must be point; found " // &
            & trim(nucleusModel))
   endif
   if (nuclearAlpha < 0.0_double) then
      call abortRun ("NUCLEAR_ALPHA must not be negative")
   endif
   if (lightSpeedFactor <= 0.0_double) then
      call abortRun ("LIGHT_SPEED_FACTOR must be greater than zero")
   endif
   if ((bareNucleusTest /= 0) .and. (bareNucleusTest /= 1)) then
      call abortRun ("BARE_NUCLEUS_TEST must be 0 or 1")
   endif
   ! The functional must be one that O_AtomXC can evaluate. The message
   !   lists the names, taken from the constants of the two modules that
   !   hold the functionals, so that no name is typed here.
   if (.not. isKnownFunctional(functionalName)) then
      call abortRun ("FUNCTIONAL must be one of " // &
            & nameCeperleyAlder // ", " // nameWigner // ", " // &
            & nameHedinLundqvist // ", " // nameVonBarthHedin // ", " // &
            & nameVoskoWilkNusair // "; found " // trim(functionalName))
   endif
   if ((exchangeRelativistic /= 0) .and. (exchangeRelativistic /= 1)) then
      call abortRun ("EXCHANGE_RELATIVISTIC must be 0 or 1")
   endif
   ! A non-relativistic atom with a relativistic exchange would be an
   !   inconsistent statement of the physics.
   if ((exchangeRelativistic == 1) .and. (.not. isRelativistic)) then
      call abortRun ("EXCHANGE_RELATIVISTIC must be 0 when EQUATION " // &
            & "is schroedinger")
   endif
   if ((shellCharge /= 0.0_double) .and. (shellRadius <= 0.0_double)) then
      call abortRun ("SHELL_RADIUS must be greater than zero when " // &
            & "SHELL_CHARGE is not zero")
   endif
   if (gridMaxRadius <= 0.0_double) then
      call abortRun ("RADIAL_GRID: the first value, R_max, must be " // &
            & "greater than zero")
   endif
   if (gridPointsPerEfold <= 0.0_double) then
      call abortRun ("RADIAL_GRID: the third value, B, must be " // &
            & "greater than zero")
   endif
   if (maxIteration < 1) then
      call abortRun ("MAX_ITERATION must be at least 1")
   endif
   if (convgTolerance <= 0.0_double) then
      call abortRun ("CONVG_TOLERANCE must be greater than zero")
   endif
   if ((mixingFloor <= 0.0_double) .or. (mixingFloor > mixingStart) .or. &
         & (mixingStart > 1.0_double)) then
      call abortRun ("MIXING: the first value (start) and the third " // &
            & "(floor) must satisfy 0 < floor <= start <= 1")
   endif
   if ((mixingReduction <= 0.0_double) .or. &
         & (mixingReduction >= 1.0_double)) then
      call abortRun ("MIXING: the second value (reduction) must lie " // &
            & "between 0 and 1")
   endif
   if (initialDensityDecay <= 0.0_double) then
      call abortRun ("INITIAL_DENSITY_DECAY must be greater than zero")
   endif
   if (fitNumTerms < 2) then
      call abortRun ("FIT_SETTINGS: the number of terms must be at " // &
            & "least 2")
   endif
   if ((fitMinAlpha <= 0.0_double) .or. (fitMaxAlpha <= fitMinAlpha)) then
      call abortRun ("FIT_SETTINGS must hold two positive exponents, " // &
            & "the smaller first")
   endif

   do line = 1, numInputOrbitals
      write (lineNumber,fmt="(i0)") line
      if (inputQNn(line) < 1) then
         call abortRun ("NUM_ORBITALS: orbital line " // &
               & trim(lineNumber) // ": n must be at least 1")
      endif
      if ((inputQNl(line) < 0) .or. (inputQNl(line) >= inputQNn(line))) then
         call abortRun ("NUM_ORBITALS: orbital line " // &
               & trim(lineNumber) // ": l must be at least 0 and less " // &
               & "than n")
      endif
      if (inputQNl(line) > maxOrbitalAngMom) then
         call abortRun ("NUM_ORBITALS: orbital line " // &
               & trim(lineNumber) // ": l must not exceed 3 (an f " // &
               & "orbital); no later program holds a g orbital")
      endif
      ! A shell of angular momentum l holds 2 (2l + 1) electrons.
      if ((inputElectrons(line) < 0.0_double) .or. (inputElectrons(line) &
            & > 2.0_double * (2*inputQNl(line) + 1))) then
         call abortRun ("NUM_ORBITALS: orbital line " // &
               & trim(lineNumber) // ": the electrons must lie between " // &
               & "0 and 2 (2l + 1)")
      endif
      do otherLine = 1, line - 1
         if ((inputQNn(otherLine) == inputQNn(line)) .and. &
               & (inputQNl(otherLine) == inputQNl(line))) then
            call abortRun ("NUM_ORBITALS: orbital line " // &
                  & trim(lineNumber) // " repeats the n and l of an " // &
                  & "earlier line")
         endif
      enddo
   enddo

   numElectrons = sum(inputElectrons(:))
   if (numElectrons <= 0.0_double) then
      call abortRun ("NUM_ORBITALS: the orbital lines hold no " // &
            & "electrons at all")
   endif

   ! ------------------------------------------------------------------
   ! What follows from the input.
   ! ------------------------------------------------------------------
   lightSpeed = lightSpeedOf(lightSpeedFactor)

   ! Close to a point nucleus a relativistic orbital behaves as a power
   !   of r, and that power is the square root of a number that is
   !   negative once Z exceeds the speed of light (137 for the true one).
   !   No such atom exists, but a small LIGHT_SPEED_FACTOR can ask for it.
   if (isRelativistic .and. (atomicNumber / lightSpeed >= 1.0_double)) then
      call abortRun ("ATOMIC_NUMBER divided by the speed of light " // &
            & "(137.036 times LIGHT_SPEED_FACTOR) must be less than 1 " // &
            & "for a relativistic EQUATION")
   endif

   ! A potential file is the start of a basis, so none is written by a
   !   run whose numbers are not those of an atom that a basis may be
   !   made for: the two kinds of test, and the reference equation.
   writePotential = ((lightSpeedFactor == 1.0_double) .and. &
         & (bareNucleusTest == 0) .and. (.not. isReferenceEquation))

   call buildOrbitalList

end subroutine readAtomInput


! Make the list of orbitals to be solved from the orbital lines.
!
! For "schroedinger" and "scalar" an orbital is labelled by n and l, and
!   there is one for each line.
!
! The Dirac equation couples the spin of the electron to its motion
!   around the nucleus, and an orbital is labelled by n, l and the total
!   angular momentum j, which is l - 1/2 or l + 1/2 (only l + 1/2 for an
!   s orbital). The two have different energies and different radial
!   functions. So for "dirac" a line with l > 0 makes two orbitals, and
!   the electrons of the line are divided between them in proportion to
!   the number of states each has, 2j + 1:
!
!!   j = l - 1/2:   2l states       electrons * l / (2l + 1)
!!   j = l + 1/2:   2l + 2 states   electrons * (l + 1) / (2l + 1)
!
!   A full p shell of 6 becomes 2 and 4. This division keeps the atom
!   spherical for a shell that is not full.
!
! The order of the input lines is kept, with j = l - 1/2 before
!   j = l + 1/2, and is the order of every table the program writes.
subroutine buildOrbitalList

   ! Import the necessary modules.
   use O_Kinds
   use O_AtomicLabels, only: kappaOf, twoJOfKappa, numStatesOfKappa
   use O_AtomRSCFData

   implicit none

   ! Define local variables.
   integer :: line
   integer :: orbitalCount
   integer :: twoJ
   integer :: kappa
   integer :: statesInShell ! 2 (2l + 1).
   logical :: isDirac

   isDirac = (trim(equation) == equationDirac)

   ! Count first, then fill.
   numOrbitals = numInputOrbitals
   if (isDirac) numOrbitals = numOrbitals + count(inputQNl(:) > 0)
   allocate (orbitals(numOrbitals))

   orbitalCount = 0
   do line = 1, numInputOrbitals
      if (.not. isDirac) then
         orbitalCount = orbitalCount + 1
         call startOrbital (orbitals(orbitalCount), line, 0, 0, &
               & inputElectrons(line))
      else
         statesInShell = 2 * (2*inputQNl(line) + 1)
         do twoJ = 2*inputQNl(line) - 1, 2*inputQNl(line) + 1, 2
            if (twoJ < 1) cycle ! An s orbital has no j = l - 1/2.
            kappa = kappaOf(inputQNl(line), twoJ)
            orbitalCount = orbitalCount + 1
            call startOrbital (orbitals(orbitalCount), line, kappa, &
                  & twoJOfKappa(kappa), inputElectrons(line) &
                  & * real(numStatesOfKappa(kappa),double) &
                  & / real(statesInShell,double))
         enddo
      endif
   enddo

end subroutine buildOrbitalList


! Fill in one entry of the list of orbitals before anything is solved.
subroutine startOrbital (orb, line, kappa, twoJ, electrons)

   ! Import the necessary modules.
   use O_Kinds
   use O_AtomRSCFData

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (inout) :: orb
   integer, intent (in) :: line  ! The input line it comes from.
   integer, intent (in) :: kappa
   integer, intent (in) :: twoJ
   real (kind=double), intent (in) :: electrons

   orb%n         = inputQNn(line)
   orb%l         = inputQNl(line)
   orb%kappa     = kappa
   orb%twoJ      = twoJ
   orb%electrons = electrons
   orb%isCore    = inputIsCore(line)
   orb%energy    = 0.0_double
   orb%hasEnergy = .false.
   orb%isBound   = .false.
   orb%practicalInfinity = 0
   orb%cutByGrid   = .false.
   orb%numNodes    = 0
   orb%numTailNodes = 0
   orb%peakRadius  = 0.0_double
   orb%meanRadius  = 0.0_double
   orb%rmsRadius   = 0.0_double
   orb%radius50    = 0.0_double
   orb%radius90    = 0.0_double
   orb%radius99    = 0.0_double
   orb%smallWeight = 0.0_double

end subroutine startOrbital


end module O_AtomInput
