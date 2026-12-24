!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! Reading and checking the input of basisContract (PSEUDOCODE 51.6).
!
! Two files are read from the directory the program is started in:
!
!   basisContract.dat  Labelled values, in a fixed order. Each label is on
!                      a line of its own and its value follows on the next
!                      line. The shared reader (O_ReadDataSubs) echoes each
!                      label and value to the log file and stops the
!                      program if a label is not the one expected, so every
!                      label is required.
!   gauss.fit          The fitted potential of the atom, as the program
!                      gaussFit writes it: a count, then one line for each
!                      Gaussian holding its COEFFICIENT and then its
!                      EXPONENT.
!
! Every value is checked after it is read. A value that cannot be right
!   stops the program with a message that names its label; nothing is
!   silently repaired.
module O_ContractInput

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: readContractInput

contains


! Open the files, read every value, check it, and compute the values that
!   follow from the input.
subroutine readContractInput

   ! Import the necessary modules.
   use O_Kinds
   use O_ReadDataSubs
   use O_ContractData

   implicit none

   ! Define local variables.
   integer :: ioStatus
   integer :: angMomIndex   ! 1 to 4 for s, p, d, f.
   integer :: gaussian      ! Index into the exponent list.
   integer :: basisSize     ! 1 to 3 for minimal, full, extended.
   integer :: orbital       ! Index over the orbitals added by one basis.
   integer :: valeOrbitalCount
   integer :: potTerm
   real (kind=double) :: alphaRatio

   ! Open the log first, as a new file, so that every later message has
   !   somewhere to go. The program refuses to write over an earlier log.
   open (unit=logUnit, file=logFileName, status='new', form='formatted', &
         & iostat=ioStatus)
   if (ioStatus /= 0) then
      write (0,fmt="(a)") "basisContract STOPPED: cannot create " // &
            & logFileName // " (does it already exist?)"
      stop 1
   endif

   ! Open the two input files.
   open (unit=inputUnit, file=inputFileName, status='old', &
         & form='formatted', iostat=ioStatus)
   if (ioStatus /= 0) call abortRun ("cannot open " // inputFileName)
   open (unit=fitUnit, file=fitFileName, status='old', form='formatted', &
         & iostat=ioStatus)
   if (ioStatus /= 0) call abortRun ("cannot open " // fitFileName)

   ! ------------------------------------------------------------------
   ! The labelled values, in the order PSEUDOCODE 51.6 lists them.
   ! ------------------------------------------------------------------

   call readData (inputUnit, logUnit, len(elementName), elementName, &
         & len('ELEMENT_NAME'), 'ELEMENT_NAME')

   call readData (inputUnit, logUnit, len(equation), equation, &
         & len('EQUATION'), 'EQUATION')
   if ((trim(equation) /= equationSchroedinger) .and. &
         & (trim(equation) /= equationScalar) .and. &
         & (trim(equation) /= equationDirac) .and. &
         & (trim(equation) /= equationDiracHighJ)) then
      call abortRun ("EQUATION must be one of schroedinger, scalar, " // &
            & "dirac, dirac_high_j; found " // trim(equation))
   endif

   call readData (inputUnit, logUnit, len(nucleusModel), nucleusModel, &
         & len('NUCLEUS_MODEL'), 'NUCLEUS_MODEL')
   if (trim(nucleusModel) /= nucleusPoint) then
      call abortRun ("NUCLEUS_MODEL must be point; found " // &
            & trim(nucleusModel))
   endif

   call readData (inputUnit, logUnit, lightSpeedFactor, &
         & len('LIGHT_SPEED_FACTOR'), 'LIGHT_SPEED_FACTOR')
   if (lightSpeedFactor <= 0.0_double) then
      call abortRun ("LIGHT_SPEED_FACTOR must be greater than zero")
   endif

   numCoreOrbitals(:) = 0
   numValeOrbitalsPerBasis(:,:) = 0
   call readData (inputUnit, logUnit, 4, numCoreOrbitals(:), &
         & len('NUM_CORE_ORBITALS'), 'NUM_CORE_ORBITALS')
   call readData (inputUnit, logUnit, 4, numValeOrbitalsPerBasis(:,1), &
         & len('NUM_VALE_ORBITALS_MB'), 'NUM_VALE_ORBITALS_MB')
   call readData (inputUnit, logUnit, 4, numValeOrbitalsPerBasis(:,2), &
         & len('NUM_VALE_ORBITALS_FB'), 'NUM_VALE_ORBITALS_FB')
   call readData (inputUnit, logUnit, 4, numValeOrbitalsPerBasis(:,3), &
         & len('NUM_VALE_ORBITALS_EB'), 'NUM_VALE_ORBITALS_EB')
   if (any(numCoreOrbitals(:) < 0)) then
      call abortRun ("NUM_CORE_ORBITALS holds a negative count")
   endif
   if (any(numValeOrbitalsPerBasis(:,:) < 0)) then
      call abortRun ("a NUM_VALE_ORBITALS line holds a negative count")
   endif

   ! The totals for each l follow from the counts just read. They are
   !   needed already here, because a Gaussian list is present in the file
   !   only for an l that has at least one orbital.
   do angMomIndex = 1, 4
      numValeOrbitals(angMomIndex) = &
            & sum(numValeOrbitalsPerBasis(angMomIndex,:))
   enddo
   numTotalOrbitals(:) = numCoreOrbitals(:) + numValeOrbitals(:)
   if (sum(numTotalOrbitals(:)) == 0) then
      call abortRun ("the input asks for no orbitals at all")
   endif

   call readData (inputUnit, logUnit, maxNumBasisGaussians, &
         & len('MAX_NUM_GAUSSIANS'), 'MAX_NUM_GAUSSIANS')
   if (maxNumBasisGaussians < 2) then
      call abortRun ("MAX_NUM_GAUSSIANS must be at least 2")
   endif

   call readData (inputUnit, logUnit, minBasisAlpha, maxBasisAlpha, &
         & len('MIN_MAX_ALPHAS'), 'MIN_MAX_ALPHAS')
   if ((minBasisAlpha <= 0.0_double) .or. &
         & (maxBasisAlpha <= minBasisAlpha)) then
      call abortRun ("MIN_MAX_ALPHAS must hold two positive exponents, " // &
            & "the smaller first")
   endif

   call readData (inputUnit, logUnit, atomicNumber, len('ATOMIC_NUMBER'), &
         & 'ATOMIC_NUMBER')
   if (atomicNumber <= 0.0_double) then
      call abortRun ("ATOMIC_NUMBER must be greater than zero")
   endif

   call readData (inputUnit, logUnit, nuclearAlpha, len('NUCLEAR_ALPHA'), &
         & 'NUCLEAR_ALPHA')
   if (nuclearAlpha < 0.0_double) then
      call abortRun ("NUCLEAR_ALPHA must not be negative")
   endif

   ! Which exponents each l uses. As in contract, the list of an l is in
   !   the file only if that l has an orbital.
   allocate (selectGaussians(maxNumBasisGaussians,4))
   selectGaussians(:,:) = 0
   call readGaussianList (1, 'S_GAUSSIAN_LIST')
   call readGaussianList (2, 'P_GAUSSIAN_LIST')
   call readGaussianList (3, 'D_GAUSSIAN_LIST')
   call readGaussianList (4, 'F_GAUSSIAN_LIST')

   close (inputUnit)

   ! ------------------------------------------------------------------
   ! The fitted potential. Note the order on each line: the coefficient
   !   first and the exponent second.
   ! ------------------------------------------------------------------
   read (fitUnit,*,iostat=ioStatus) numPotGaussians
   if (ioStatus /= 0) call abortRun ("cannot read the count in gauss.fit")
   if (numPotGaussians < 0) then
      call abortRun ("the count in gauss.fit is negative")
   endif
   allocate (potCoeffs(numPotGaussians))
   allocate (potAlphas(numPotGaussians))
   do potTerm = 1, numPotGaussians
      read (fitUnit,*,iostat=ioStatus) potCoeffs(potTerm), potAlphas(potTerm)
      if (ioStatus /= 0) then
         call abortRun ("gauss.fit ends before its count of terms is read")
      endif
      if (potAlphas(potTerm) <= 0.0_double) then
         call abortRun ("gauss.fit holds an exponent that is not positive")
      endif
   enddo
   close (fitUnit)

   ! ------------------------------------------------------------------
   ! Values that follow from the input.
   ! ------------------------------------------------------------------

   ! The exponents, spaced by a constant ratio from the smallest to the
   !   largest (a so-called even-tempered list), exactly as in contract.
   allocate (basisAlphas(maxNumBasisGaussians))
   alphaRatio = (maxBasisAlpha / minBasisAlpha) ** &
         & (1.0_double / real(maxNumBasisGaussians - 1,double))
   do gaussian = 1, maxNumBasisGaussians
      basisAlphas(gaussian) = minBasisAlpha * alphaRatio**(gaussian - 1)
   enddo

   ! How many exponents each l uses, and the index of the last one.
   numBasisGaussians(:) = 0
   numBasisTerms(:) = 0
   do angMomIndex = 1, 4
      do gaussian = 1, maxNumBasisGaussians
         if (selectGaussians(gaussian,angMomIndex) == 1) then
            numBasisGaussians(angMomIndex) = &
                  & numBasisGaussians(angMomIndex) + 1
            numBasisTerms(angMomIndex) = gaussian
         endif
      enddo
   enddo

   ! Refuse a list with a gap, such as 1 0 1 1. The engine reads, for a
   !   function of angular momentum l, as many coefficients as l has
   !   exponents and takes them to belong to the FIRST that many
   !   exponents of the list (readRadialFns in src/imago/atomicTypes.f90).
   !   That is true only if the ones of the list form one unbroken run
   !   starting at the smallest exponent, in which case the index of the
   !   last exponent used equals the number used. With a gap the two
   !   differ, and the engine would read the function wrongly and give no
   !   message. (The older program contract makes no such check.)
   do angMomIndex = 1, 4
      if (numBasisTerms(angMomIndex) /= numBasisGaussians(angMomIndex)) then
         call abortRun ("a Gaussian list has a gap, for one of s, p, " // &
               & "d, f: its ones must come first, in one unbroken run " // &
               & "from the smallest exponent")
      endif
   enddo

   ! An l cannot yield more orbitals than it has Gaussians.
   do angMomIndex = 1, 4
      if (numTotalOrbitals(angMomIndex) > &
            & numBasisGaussians(angMomIndex)) then
         call abortRun ("more orbitals are asked for than there are " // &
               & "Gaussians, for one of s, p, d, f")
      endif
   enddo

   ! Which basis size each valence orbital first appears in.
   allocate (basisID(max(1,maxval(numValeOrbitals(:))),4))
   basisID(:,:) = 0
   do angMomIndex = 1, 4
      valeOrbitalCount = 0
      do basisSize = 1, 3
         do orbital = 1, numValeOrbitalsPerBasis(angMomIndex,basisSize)
            valeOrbitalCount = valeOrbitalCount + 1
            basisID(valeOrbitalCount,angMomIndex) = basisSize
         enddo
      enddo
   enddo

   ! The speed of light in atomic units is one over the fine-structure
   !   constant, multiplied by the factor from the input. The arithmetic
   !   is in O_AtomicPhysics, which atomRSCF also compiles, so that the
   !   two programs use the same number.
   lightSpeed = lightSpeedOf(lightSpeedFactor)

   ! Say plainly in the log when the speed of light has been changed.
   if (lightSpeedFactor /= 1.0_double) then
      write (logUnit,fmt="(a)") "NOTE: LIGHT_SPEED_FACTOR is not 1. " // &
            & "This run is a test and writes no basis file."
   endif
   write (logUnit,fmt="(a,es24.16)") "Speed of light used (atomic " // &
         & "units): ",lightSpeed

end subroutine readContractInput


! Read the list that says which exponents one l uses, if that l has any
!   orbital, and check that it holds only zeros and ones.
subroutine readGaussianList (angMomIndex, listLabel)

   ! Import the necessary modules.
   use O_ReadDataSubs
   use O_ContractData

   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: angMomIndex
   character (len=15), intent (in) :: listLabel

   if (numTotalOrbitals(angMomIndex) == 0) return

   call readData (inputUnit, logUnit, maxNumBasisGaussians, &
         & selectGaussians(:,angMomIndex), len(listLabel), listLabel)

   if (any((selectGaussians(:,angMomIndex) /= 0) .and. &
         & (selectGaussians(:,angMomIndex) /= 1))) then
      call abortRun (listLabel // " may hold only 0 and 1")
   endif

end subroutine readGaussianList


end module O_ContractInput
