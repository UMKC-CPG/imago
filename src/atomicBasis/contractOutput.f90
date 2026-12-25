!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! The output files of basisContract (PSEUDOCODE 51.10; DESIGN 25.8).
!
!   waveFn.dat          The basis functions, in the layout that the
!                       program contract writes and the engine reads (the
!                       body of a .wf basis file). It holds one radial
!                       function for each orbital (n, l), so it can be
!                       written only for an equation that gives one
!                       function per orbital.
!   basisContract.toml  The record of the solve: the input as it was read,
!                       and for every kept solution its labels, energy,
!                       mean radius and small-component weight. For the
!                       Dirac equation it also holds every coefficient of
!                       the large and the small component. The file is
!                       TOML so that a script can read it with a standard
!                       reader and nothing in it can be executed.
!
! Both writers take everything from the solution records of
!   O_ContractData and nothing from the solver's own arrays, so that a
!   writer for a two-component or four-component basis file can later be
!   added beside them without touching the solve (DESIGN 25.8).
!
! Both files are opened as new files. The program refuses to write over
!   the results of an earlier run.
module O_ContractOutput

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: writeWaveFnFile, writeRecordFile

contains


! Write waveFn.dat. The order of everything in the file is that of
!   printWaveFns in src/contract/printResults.f90, because the engine's
!   reader (readRadialFns in src/imago/atomicTypes.f90) depends on it.
!
! Each radial function is preceded by two lines of whole numbers:
!
!!    (number of components)  (basis tag)
!!    n   l   2j   (number of states)   (component number)
!
!   The basis tag is 1 for a function present in all three basis sizes
!   (every core function, and the valence functions of the minimal basis),
!   2 for one that first appears in the full basis, 3 for one of the
!   extended basis only. This file always has one component per function.
!   The third and fourth numbers are written as 2l and 2(2l+1), the values
!   of a function that stands for every state of its orbital, whichever
!   equation the function came from; the true j of a "dirac_high_j"
!   function is in the record file.
subroutine writeWaveFnFile

   ! Import the necessary modules.
   use O_Kinds
   use O_WriteDataSubs
   use O_ContractData

   implicit none

   ! Define local variables.
   integer :: ioStatus
   integer :: orbitalAngMom
   integer :: solutionIndex
   integer, dimension (3) :: numOrbitalsPerBasis

   open (unit=waveFnUnit, file=waveFnFileName, status='new', &
         & form='formatted', iostat=ioStatus)
   if (ioStatus /= 0) then
      call abortRun ("cannot create " // waveFnFileName // &
            & " (does it already exist?)")
   endif

   ! How many exponents each of s, p, d, f uses, and the whole list.
   call writeLabel ("NUM_ALPHA_S_P_D_F", waveFnUnit)
   call writeData (4, numBasisGaussians(:), waveFnUnit)
   call writeLabel ("ALPHAS", waveFnUnit)
   call writeData (maxNumBasisGaussians, basisAlphas, waveFnUnit)

   ! The core functions. Every basis size has the same core, so the count
   !   is written three times.
   numOrbitalsPerBasis(:) = sum(numCoreOrbitals(:))
   call writeLabel ("NUM_CORE_RADIAL_FNS", waveFnUnit)
   call writeData (3, numOrbitalsPerBasis(:), waveFnUnit)
   if (sum(numCoreOrbitals(:)) > 0) then
      call writeLabel ("NL_RADIAL_FUNCTIONS", waveFnUnit)
      do orbitalAngMom = 0, 3
         do solutionIndex = 1, numSolutions
            if ((solutions(solutionIndex)%orbitalAngMom == orbitalAngMom) &
                  & .and. (solutions(solutionIndex)%role == 0)) then
               call writeOneFunction (solutions(solutionIndex))
            endif
         enddo
      enddo
   endif

   ! The valence functions: how many the minimal, the full and the
   !   extended basis hold, then the functions themselves.
   numOrbitalsPerBasis(1) = sum(numValeOrbitalsPerBasis(:,1))
   numOrbitalsPerBasis(2) = sum(numValeOrbitalsPerBasis(:,1:2))
   numOrbitalsPerBasis(3) = sum(numValeOrbitalsPerBasis(:,1:3))
   call writeLabel ("NUM_VALE_RADIAL_FNS", waveFnUnit)
   call writeData (3, numOrbitalsPerBasis(:), waveFnUnit)
   call writeLabel ("NL_RADIAL_FUNCTIONS", waveFnUnit)
   do orbitalAngMom = 0, 3
      do solutionIndex = 1, numSolutions
         if ((solutions(solutionIndex)%orbitalAngMom == orbitalAngMom) &
               & .and. (solutions(solutionIndex)%role > 0)) then
            call writeOneFunction (solutions(solutionIndex))
         endif
      enddo
   enddo

   close (waveFnUnit)

end subroutine writeWaveFnFile


! Write the two lines of labels and the coefficients of one function of
!   waveFn.dat. The records of one l are stored in order of energy, so
!   writing them in stored order gives the order of n.
subroutine writeOneFunction (solution)

   ! Import the necessary modules.
   use O_Kinds
   use O_WriteDataSubs
   use O_ContractData

   implicit none

   ! Define the passed parameters.
   type (solutionType), intent (in) :: solution

   ! Define local variables.
   integer :: angMomIndex
   integer, dimension (2) :: orbitalIDNumbers
   integer, dimension (5) :: componentIDNumbers

   angMomIndex = solution%orbitalAngMom + 1

   orbitalIDNumbers(1) = 1 ! One component.
   if (solution%role == 0) then
      orbitalIDNumbers(2) = 1 ! A core function is in every basis size.
   else
      orbitalIDNumbers(2) = solution%role
   endif
   call writeData (2, orbitalIDNumbers(:), waveFnUnit)

   componentIDNumbers(1) = solution%principalQN
   componentIDNumbers(2) = solution%orbitalAngMom
   componentIDNumbers(3) = 2 * solution%orbitalAngMom
   componentIDNumbers(4) = 2 * (2*solution%orbitalAngMom + 1)
   componentIDNumbers(5) = 1
   call writeData (5, componentIDNumbers(:), waveFnUnit)

   ! Coefficients up to the last exponent this l uses.
   call writeData (numBasisTerms(angMomIndex), &
         & solution%fileCoeffs(1:numBasisTerms(angMomIndex)), waveFnUnit)

end subroutine writeOneFunction


! Write basisContract.toml.
subroutine writeRecordFile

   ! Import the necessary modules.
   use O_Kinds
   use O_AtomicLabels, only: twoJOfKappa
   use O_ContractData

   implicit none

   ! Define local variables.
   integer :: ioStatus
   integer :: solutionIndex
   integer :: twoJ
   character (len=8) :: roleName

   open (unit=recordUnit, file=recordFileName, status='new', &
         & form='formatted', iostat=ioStatus)
   if (ioStatus /= 0) then
      call abortRun ("cannot create " // recordFileName // &
            & " (does it already exist?)")
   endif

   ! A changed speed of light marks the whole file as a test result.
   if (lightSpeedFactor /= 1.0_double) then
      write (recordUnit,fmt="(a)") "# NOTE: light_speed_factor is not " // &
            & "1. This is a test result, not a basis."
   endif

   ! The input as it was read, and the speed of light that was used.
   write (recordUnit,fmt="(a)") 'program = "basisContract"'
   write (recordUnit,fmt="(a)") 'element = "' // trim(elementName) // '"'
   write (recordUnit,fmt="(a)") 'equation = "' // trim(equation) // '"'
   write (recordUnit,fmt="(a)") 'nucleus_model = "' // &
         & trim(nucleusModel) // '"'
   call writeRealEntry ("light_speed_factor", lightSpeedFactor)
   call writeRealEntry ("light_speed", lightSpeed)
   call writeRealEntry ("atomic_number", atomicNumber)
   call writeRealEntry ("nuclear_alpha", nuclearAlpha)
   write (recordUnit,fmt="(a,i0)") "num_potential_gaussians = ", &
         & numPotGaussians
   write (recordUnit,fmt="(a,i0)") "max_num_gaussians = ", &
         & maxNumBasisGaussians
   call writeRealEntry ("min_alpha", minBasisAlpha)
   call writeRealEntry ("max_alpha", maxBasisAlpha)
   call writeRealArray ("alphas", maxNumBasisGaussians, basisAlphas)
   call writeIntArrayEntry ("num_core_orbitals", numCoreOrbitals(:))
   call writeIntArrayEntry ("num_vale_orbitals_mb", &
         & numValeOrbitalsPerBasis(:,1))
   call writeIntArrayEntry ("num_vale_orbitals_fb", &
         & numValeOrbitalsPerBasis(:,2))
   call writeIntArrayEntry ("num_vale_orbitals_eb", &
         & numValeOrbitalsPerBasis(:,3))

   ! One table for each kept solution, in stored order: by l, then by
   !   kappa (lower j first), then by energy.
   do solutionIndex = 1, numSolutions

      ! Twice j, or zero for an equation that has no j.
      if (solutions(solutionIndex)%kappa == 0) then
         twoJ = 0
      else
         twoJ = twoJOfKappa(solutions(solutionIndex)%kappa)
      endif

      select case (solutions(solutionIndex)%role)
         case (0)
            roleName = "core"
         case (1)
            roleName = "minimal"
         case (2)
            roleName = "full"
         case default
            roleName = "extended"
      end select

      write (recordUnit,fmt="(a)") ""
      write (recordUnit,fmt="(a)") "[[solution]]"
      write (recordUnit,fmt="(a,i0)") "n = ", &
            & solutions(solutionIndex)%principalQN
      write (recordUnit,fmt="(a,i0)") "l = ", &
            & solutions(solutionIndex)%orbitalAngMom
      write (recordUnit,fmt="(a,i0)") "two_j = ",twoJ
      write (recordUnit,fmt="(a)") 'role = "' // trim(roleName) // '"'
      call writeRealEntry ("energy", solutions(solutionIndex)%energy)
      ! The mean radius twice: of the large and small components
      !   together, and of the large component alone.
      call writeRealEntry ("mean_radius", &
            & solutions(solutionIndex)%meanRadius)
      call writeRealEntry ("mean_radius_large", &
            & solutions(solutionIndex)%meanRadiusLarge)
      call writeRealEntry ("small_weight", &
            & solutions(solutionIndex)%smallWeight)

      ! The full coefficients, for the equation that keeps the two j
      !   apart. They are what a two-component or four-component basis
      !   file will be written from.
      if (trim(equation) == equationDirac) then
         call writeRealArray ("large_coeffs", maxNumBasisGaussians, &
               & solutions(solutionIndex)%largeCoeffs)
         call writeRealArray ("small_coeffs", maxNumBasisGaussians, &
               & solutions(solutionIndex)%smallCoeffs)
      endif
   enddo

   close (recordUnit)

end subroutine writeRecordFile


! Write one line  "name = value"  for a real number, with sixteen digits
!   after the first so that nothing of a double precision number is lost.
subroutine writeRealEntry (entryName, entryValue)

   use O_Kinds
   use O_ContractData, only: recordUnit

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: entryName
   real (kind=double), intent (in) :: entryValue

   write (recordUnit,fmt="(a,a,es24.16e3)") entryName," = ",entryValue

end subroutine writeRealEntry


! Write a list of real numbers as  "name = [ v1, v2, ... ]",  three to a
!   line.
subroutine writeRealArray (entryName, numValues, entryValues)

   use O_Kinds
   use O_ContractData, only: recordUnit

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: entryName
   integer, intent (in) :: numValues
   real (kind=double), dimension (numValues), intent (in) :: entryValues

   ! Define local variables.
   integer :: valueIndex

   write (recordUnit,fmt="(a,a)") entryName," = ["
   do valueIndex = 1, numValues
      write (recordUnit,fmt="(es24.16e3,a)",advance="no") &
            & entryValues(valueIndex),","
      if ((mod(valueIndex,3) == 0) .or. (valueIndex == numValues)) then
         write (recordUnit,fmt="(a)") ""
      endif
   enddo
   write (recordUnit,fmt="(a)") "]"

end subroutine writeRealArray


! Write four whole numbers (one for each of s, p, d, f) as
!   "name = [ a, b, c, d ]".
subroutine writeIntArrayEntry (entryName, entryValues)

   use O_ContractData, only: recordUnit

   implicit none

   ! Define the passed parameters.
   character (len=*), intent (in) :: entryName
   integer, dimension (4), intent (in) :: entryValues

   write (recordUnit,fmt="(a,a,i0,a,i0,a,i0,a,i0,a)") entryName," = [", &
         & entryValues(1),", ",entryValues(2),", ",entryValues(3),", ", &
         & entryValues(4),"]"

end subroutine writeIntArrayEntry


end module O_ContractOutput
