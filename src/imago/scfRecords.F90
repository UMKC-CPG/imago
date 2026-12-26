!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! WHAT ONE ITERATION OF THE SELF-CONSISTENT CYCLE LEAVES ON DISK.
!
! Each iteration of the self-consistent (SCF) cycle ends by writing down
!   what it found, so that the calculation can be followed while it runs,
!   judged when it has ended, and continued later from where it stopped.
!   This module holds the two steps of makeSCFPot (potentialUpdate.F90)
!   that do that writing, and nothing else: no physics is computed here.
!
!!    writePotentialFile      Step 13. The potential for the next
!!                            iteration, with the charges of this one, in
!!                            the file a calculation is restarted from.
!!    writeIterationRecords   Step 14. One line of the iteration file; the
!!                            measures of convergence and the energies in
!!                            the main output; the energies in the energy
!!                            file.
!
! Both are called from the list of calls of makeSCFPot, once in every
!   iteration, after the potential has been mixed (mixPotential of
!   O_SCFMixing) and before the cycle is told whether it has converged.
!
! WHERE THE NUMBERS COME FROM. What this iteration computed is handed in
!   as arguments, in the types of the module O_SCFData (the charges, the
!   energies, the Darwin correction) and of O_SCFConvergence (the measures
!   and their limits). What does not change during the cycle, or belongs
!   to another part of the program (the number of spin directions, the
!   potential types, the exponents, the band gap), each routine takes from
!   the module that owns it with a "use" statement at its head.
!
! THE FILES are Fortran units that the program opened before the cycle
!   began: 7 the iteration file, 8 the potential file, 14 the energy file,
!   20 the main output.
module O_SCFRecords

   ! Import the precision of a real number.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Only the two steps are for the use of other modules.
   private
   public :: writePotentialFile, writeIterationRecords

contains


! STEP 13. Write the potential file.
!
! The file (Fortran unit 8) is rewritten from its beginning in every
!   iteration. It holds, for each potential type and each term of the type,
!   the coefficient of the potential for the NEXT iteration (mixPotential
!   has already run), the exponent of the Gaussian, and the coefficients of
!   the total charge, the valence charge and the spin difference found in
!   this iteration. A calculation can be restarted or continued from this
!   file. It ends with the terms of the "plus U" correction, for the atoms
!   that have one.
!
!! Arguments (in):
!!    charges             Its members total, valence and spinDifference:
!!                        the total, valence and spin charges (the last is
!!                        read only in a spin polarized calculation).
!! Reads from other modules:
!!    potCoeffs           The potential for the next iteration.
!!    potAlphas           Exponents of the potential's Gaussians.
!!    numPotTypes, potTypes   The number of terms of each potential type.
!!    numPlusUJAtoms, plusUJAtomID, plusUJ, numKPoints   The plus U terms.
subroutine writePotentialFile (charges)

   ! Import necessary modules.
   use O_Potential, only: spin, potCoeffs, potAlphas, numPlusUJAtoms, &
         & plusUJAtomID, plusUJ
   use O_PotTypes, only: numPotTypes, potTypes
   use O_KPoints, only: numKPoints
   use O_SCFData, only: scfCharges

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (in) :: charges

   ! Define the loop index variables of this routine.
   integer :: i, j, k

   ! Define the other local variables of this routine.
   integer :: potTermCount ! A running count of potential terms.

   ! Record the potential terms (alphas), potential coefficients, total charge
   !   density (core+valence), and valence charge density (up+down), and for
   !   spin polarized cases the difference (up-down).
   rewind (8)

   ! Write the file header that says the total number of types.
   write (8,fmt="(a9,i5)") "NUM_TYPES",numPotTypes

   ! Normally, one would expect this type of loop to go from 1 to spin.
   !   However, in this case we need to go from 1 to 2. For the spin==2 case,
   !   the reason is obvious: we need to write the spin up and spin down
   !   potential coefficients and other data. For the spin==1 case, we should
   !   only need to write one set of coefficients because there is no spin up
   !   or spin down concept here, the system is spin degenerate. However, to
   !   maintain consistency in the structure of the file we will repeat the
   !   same potential coefficients and they will have a "SPIN_DN" label. Do not
   !   be confused though, the coefficients for the SPIN_DN section are not used
   !   by a spin non-polarized calculation at all. They are just cruft that is
   !   kept around to maintain file format consistency.
   do i = 1, 2

      ! Initialize the counter for the number of terms.
      potTermCount = 0

      if (i == 1) then
         write (8,fmt="(a18)") "TOTAL__OR__SPIN_UP"
      else
         write (8,fmt="(a7)") "SPIN_DN"
      endif

      do j = 1, numPotTypes

         ! Write the type header that says the number of terms for this type.
         write (8,fmt="(i5)") potTypes(j)%numAlphas

         do k = 1, potTypes(j)%numAlphas

            ! Increment the counter.
            potTermCount = potTermCount + 1

            ! Write the term. Note that the spin==1 case always writes a
            !   potCoeffs term from index 1 while the spin==2 case can write a
            !   potCoeffs term from index i==1 or i==2.
            if (spin == 1) then
               write (8,fmt="(2(1x,e17.10),3(1x,e13.6))") &
                     & potCoeffs(potTermCount,1),potAlphas(potTermCount),&
                     & charges%total(potTermCount),&
                     & charges%valence(potTermCount),&
                     & 0.0_double
            else
               write (8,fmt="(2(1x,e17.10),3(1x,e13.6))") &
                     & potCoeffs(potTermCount,i),potAlphas(potTermCount),&
                     & charges%total(potTermCount),&
                     & charges%valence(potTermCount),&
                     & charges%spinDifference(potTermCount)
            endif
         enddo
      enddo
   enddo
   call flush (8)

   ! Record the potential information for any plusUJ terms.
   write (8,fmt="(a18)") "NUM__PLUSUJ__TERMS"
   write (8,fmt="(i5)") numPlusUJAtoms
   do i = 1, 2 ! Spin up and down.

      ! Write the header tag for this block of data.
      if (i == 1) then
         write (8,fmt="(a18)") "TOTAL__OR__SPIN_UP"
      else
         write (8,fmt="(a7)") "SPIN_DN"
      endif

      do j = 1, numKPoints

         ! Write the atom ID numbers followed by the plusUJ terms for each of
         !   the numPlusUJAtoms. Note again that the spin==1 case will produce
         !   redundent data in the i==2 iteration.
         do k = 1, numPlusUJAtoms
            !do k = 1, 7 ! Temp. comment until I decide to do 5x5 or 7x7 blocks.
            if (spin == 1) then
               write (8,fmt="(i5)") plusUJAtomID(k)
               write (8,fmt="(4e18.10)") plusUJ(1:4,k,1,j)
               write (8,fmt="(3e18.10)") plusUJ(5:7,k,1,j)
            else
               write (8,fmt="(i5)") plusUJAtomID(k)
               write (8,fmt="(4e18.10)") plusUJ(1:4,k,i,j)
               write (8,fmt="(3e18.10)") plusUJ(5:7,k,i,j)
            endif
         enddo
      enddo
   enddo
   call flush (8)

end subroutine writePotentialFile


! STEP 14. Write the records of this iteration.
!
! Three places receive them. The iteration file (Fortran unit 7) gets one
!   line of fourteen columns:
!
!!    1  the iteration number
!!    2  the energy of the highest occupied state
!!    3  the error of the charge fit
!!    4  the change of the potential (the first measure of convergence)
!!    5  the total energy
!!    6  the magnetic moment of the cell
!!    7  the band gap                 8  the kind of gap (a code)
!!    9  the change of the total energy since the previous iteration
!!   10  the change of the valence density on the meshes
!!   11  the largest change of the valence charge of a site
!!   12  the change of the magnetic moment of the cell
!!   13  the largest change of the magnetic moment of a site
!!   14  the verdict: 1 if this iteration met the limits, 0 if not
!
!   Columns 9 to 13 are -1 in the first iteration, which has no previous
!   one (12 and 13 are 0 in a calculation that is not spin polarized).
!   Columns are only ever added at the end: imago.py reads this file by
!   column number.
!
!   The main output (unit 20) gets each measure of convergence on a
!   labelled line with its limit, and then each energy on a labelled line.
!   In a spin polarized calculation the energies of each spin direction
!   come between the two, with a note on which of them add up to the
!   energy of the cell. The energy file (unit 14) gets the energies of the
!   cell on one line. All of them carry the number of the iteration that
!   has just been done, which is why this step comes before
!   decideConvergence.
!
!! Arguments (in):
!!    energies            Every member: kinetic, massVelocity, darwin and
!!                        its four parts, elecStat, exchCorr, total; and in
!!                        a spin polarized calculation the five for each
!!                        spin direction. From sumElecStatEnergy and
!!                        sumTotalEnergy.
!!    darwin              Its member projectionMismatch, from makeDarwinPot
!!                        (for the "detail" output; read only in a scalar
!!                        relativistic calculation).
!!    electronDiff        The error of the charge fit, from
!!                        fitValenceCharge.
!!    cellMoment          The magnetic moment of the cell, from
!!                        sumMagneticMoments (read only in a spin
!!                        polarized calculation).
!!    convergence, limits, iterationConverged
!!                        The measures of convergence, their limits, and
!!                        the verdict, from measureConvergence.
!! Reads from other modules:
!!    currIteration, rel, spin, numPotTypes
!!    occupiedEnergy, bandGap, gapKindCode   From the population of the
!!                        electron levels in this iteration.
subroutine writeIterationRecords (energies, darwin, electronDiff, &
      & cellMoment, convergence, limits, iterationConverged)

   ! Import necessary modules.
   use O_Potential, only: currIteration, rel, spin
   use O_PotTypes, only: numPotTypes
   use O_Populate, only: occupiedEnergy, bandGap, gapKindCode
   use O_Verboseness, only: isVerbose, VERB_DETAIL
   use O_SCFData, only: scfEnergies, scfDarwinPot
   use O_SCFConvergence, only: convergenceRecord, convergenceLimits

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfEnergies), intent (in) :: energies
   type (scfDarwinPot), intent (in) :: darwin
   real (kind=double), intent (in) :: electronDiff
   real (kind=double), intent (in) :: cellMoment
   type (convergenceRecord), intent (in) :: convergence
   type (convergenceLimits), intent (in) :: limits
   logical, intent (in) :: iterationConverged

   ! Define the loop index variables of this routine.
   integer :: i, j

   ! Define the other local variables of this routine.
   integer :: verdictCode ! The verdict as a digit: 1 converged, 0 not.
   real (kind=double) :: shownMoment ! The cell's magnetic moment as it is
         ! printed: zero in a calculation that is not spin polarized.
   character (len=*), parameter :: bySpinFormat = "(1x,a25,2(1x,f20.8))"
         ! One line of the energies of each spin direction: a label of 25
         ! characters, then the spin up and the spin down number.

   ! Record the key iteration information to a seperate file.  Each
   !   field is preceded by an explicit "1x" blank so that adjacent
   !   numbers can never abut even when a value fills its entire field
   !   width (e.g. a very large total energy filling all of f17.8).
   !   This guarantees the whitespace-delimited columns that the
   !   downstream imago.py iteration-file parser relies on.
   !   The first eight fields and their widths are fixed. The five measures
   !   that follow are written with an exponent because they become very
   !   small, and the verdict is a single digit.
   if (iterationConverged) then
      verdictCode = 1
   else
      verdictCode = 0
   endif
   if (spin == 1) then
      shownMoment = 0.0_double
   else
      shownMoment = cellMoment
   endif
   write (7,fmt="(i5,3(1x,f13.8),3(1x,f17.8),1x,i3,5(1x,es13.5),1x,i1)") &
         & currIteration, occupiedEnergy, electronDiff, &
         & convergence%potentialChange, &
         & energies%total, shownMoment, bandGap, gapKindCode, &
         & convergence%energyChange, convergence%densityChange, &
         & convergence%siteChargeChange, convergence%momentChange, &
         & convergence%typeMomentChange, verdictCode
   call flush (7)

   ! Record each measure of convergence, with its limit, in the main output.
   !   These lines come before the energies because the TOTAL ENERGY line
   !   must stay the last of this iteration's block (see below).
   call writeMeasureLine ('potential (Hartree):      ', &
         & convergence%potentialChange, limits%potential, .true.)
   call writeMeasureLine ('total energy (Hartree):   ', &
         & convergence%energyChange, limits%energy, .true.)
   call writeMeasureLine ('density (el/Bohr^3):      ', &
         & convergence%densityChange, limits%density, .true.)
   call writeMeasureLine ('site charge (electrons):  ', &
         & convergence%siteChargeChange, 0.0_double, .false.)
   if (spin == 2) then
      call writeMeasureLine ('cell moment:              ', &
            & convergence%momentChange, limits%spin, .true.)
      call writeMeasureLine ('type moment:              ', &
            & convergence%typeMomentChange, limits%spin, .true.)
   endif


   ! In a spin polarized calculation, show each energy for each spin
   !   direction: spin up first, spin down second. The kinetic, mass
   !   velocity and exchange-correlation numbers add up to the energies of
   !   the cell printed below. The Darwin numbers and the sums do not,
   !   because a part that does not depend on the spin (the electrostatic
   !   energy; three of the four parts of the Darwin correction) is given to
   !   each direction in full. The four lines of text say so in the output.
   !   None of these labels may contain the words "TOTAL ENERGY": see the
   !   note on that line below.
   if (spin == 2) then
      write (20,fmt="(a)") &
            & ' Energies of each spin direction (up, down). A part'
      write (20,fmt="(a)") &
            & ' that does not depend on the spin is counted in full'
      write (20,fmt="(a)") &
            & ' in both, so the Darwin lines and the sums do not add'
      write (20,fmt="(a)") &
            & ' up to the energy of the cell.'
      write (20,fmt=bySpinFormat) 'Kinetic, by spin:        ', &
            & energies%kineticSpin(:)
      if (rel == 1) then
         write (20,fmt=bySpinFormat) 'Mass velocity, by spin:  ', &
               & energies%massVelocitySpin(:)
         write (20,fmt=bySpinFormat) 'Darwin, by spin:         ', &
               & energies%darwinSpin(:)
      endif
      write (20,fmt=bySpinFormat) 'Exch-corr, by spin:      ', &
            & energies%exchCorrSpin(:)
      write (20,fmt=bySpinFormat) 'Sum, by spin:            ', &
            & energies%sumSpin(:)
   endif

   ! Record the key iteration information to the main output file and a
   !   separate file for easier plotting.
   write (20,*) 'KINETIC ENERGY:        ',energies%kinetic
   if (rel == 1) then
      write (20,*) 'MASS VELOCITY ENERGY:  ', energies%massVelocity
      write (20,*) 'DARWIN ENERGY:         ', energies%darwin
   endif
   write (20,*) 'ELECTROSTATIC ENERGY:  ',energies%elecStat
   write (20,*) 'EXCH-CORR ENERGY:      ',energies%exchCorr
   ! The TOTAL ENERGY line must keep this label and stay the last line of
   !   this block: imago.py searches the output for it to form core
   !   excitation energies as the difference of two calculations.
   write (20,*) 'TOTAL ENERGY:          ',energies%total

   ! On request ("detail"), show how the Darwin energy is assembled from its
   !   four parts, and the built-in check on the exchange-correlation part
   !   for every potential type. The four numbers add up to the DARWIN ENERGY
   !   line above. The exchange-correlation part should be small beside the
   !   nuclear part; if it is not, look at the mismatch of each type (a few
   !   hundredths is what a finely spaced potential gives, a few tenths marks
   !   a type whose exchange-correlation part is inaccurate).
   if ((rel == 1) .and. isVerbose(VERB_DETAIL)) then
      write (20,*) 'Darwin energy, nuclear part:         ', &
            & energies%darwinNuclear
      write (20,*) 'Darwin energy, core Coulomb part:    ', &
            & energies%darwinCore
      write (20,*) 'Darwin energy, valence Coulomb part: ', &
            & energies%darwinValence
      write (20,*) 'Darwin energy, exch-corr part:       ', &
            & energies%darwinExchCorr
      do i = 1, numPotTypes
         do j = 1, spin
            write (20,fmt="(a43,i5,a7,i2,a2,e12.4)") &
                  & 'Darwin exch-corr projection mismatch, type ', i, &
                  & ', spin ', j, ': ', darwin%projectionMismatch(i,j)
         enddo
      enddo
   endif

   ! In a scalar relativistic calculation the file has two more columns
   !   than otherwise: the mass velocity and Darwin energies.
   if (rel == 0) then
      write (14,fmt="(i5,4e15.7)") currIteration, energies%kinetic, &
            & energies%elecStat, energies%exchCorr, energies%total
   else
      write (14,fmt="(i5,6e15.7)") currIteration, energies%kinetic, &
            & energies%massVelocity, energies%darwin, energies%elecStat, &
            & energies%exchCorr, energies%total
   endif

end subroutine writeIterationRecords


! Part of STEP 14, called once for each measure of convergence: write one
!   line of the main output (unit 20) that gives the measure, its limit,
!   and whether the limit is required of the calculation or the measure is
!   only reported. For example:
!
!!  CONVERGENCE, potential (Hartree):        1.2345E-04  limit  1.0000E-04
!!       required
!
!   (on one line). A measure that could not be made, because this is the
!   first iteration, is shown by the words "first iteration" in place of
!   the number.
!
!! Arguments (in):
!!    measureName         What the measure is, with its unit (26 characters).
!!    measure             Its value in this iteration.
!!    limit               Its limit from the input. Zero: nothing required.
!!    hasLimit            False for a measure that has no limit at all (the
!!                        site charge); nothing is then said about a limit.
subroutine writeMeasureLine (measureName, measure, limit, hasLimit)

   ! Import necessary modules.
   use O_SCFConvergence, only: notMeasured

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   character (len=26), intent (in) :: measureName
   real (kind=double), intent (in) :: measure
   real (kind=double), intent (in) :: limit
   logical, intent (in) :: hasLimit

   ! Define the local variables of this routine.
   character (len=15) :: shownMeasure ! The number, or words in its place.
   character (len=8)  :: requirement  ! "required" or "reported".

   if (measure == notMeasured) then
      shownMeasure = 'first iteration'
   else
      write (shownMeasure,fmt="(es15.4)") measure
   endif

   if (limit > 0.0_double) then
      requirement = 'required'
   else
      requirement = 'reported'
   endif

   if (hasLimit) then
      write (20,fmt="(1x,a13,a26,a15,a8,es11.4,2x,a8)") 'CONVERGENCE, ', &
            & measureName, shownMeasure, '  limit ', limit, requirement
   else
      write (20,fmt="(1x,a13,a26,a15,21x,a8)") 'CONVERGENCE, ', &
            & measureName, shownMeasure, requirement
   endif

end subroutine writeMeasureLine

end module O_SCFRecords
