!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_PotentialUpdate

   ! Import necessary modules.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! This module keeps no data of its own from one call to the next. The one
   !   thing the update of the potential must remember between SCF
   !   iterations, the potentials of earlier iterations that the mixing
   !   uses, is kept by the mixing module O_SCFMixing (scfMixing.F90).

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


! Turn the valence charge density of the current SCF iteration into the
!   potential for the next iteration and into the total energy, and decide
!   whether the self-consistent cycle has converged. The cycle (imago.F90)
!   calls this once in every iteration, right after makeValenceRho has
!   formed the valence charge density from the occupied wave functions.
!
! Everything here is expressed as coefficients of one fixed set of Gaussian
!   functions centered on the potential sites: the charge density is fitted
!   to them, each piece of the potential is fitted to them, and the
!   potential that goes back into the Hamiltonian is nothing but a new list
!   of those coefficients (potCoeffs).
!
! The work is done by sixteen steps, each a subroutine, called in this
!   order. This subroutine is the list of those calls: read it to see what
!   an iteration does, and go to the file of a step to see how. Twelve of
!   the steps are routines of a module of their own, named in the list;
!   each is handed what it reads and what it sets in the argument list of
!   its call. Four steps (9, 11, 15 and 16) are found below, in this file.
!   They are the ones that only assemble, compare and release what the
!   other steps have made, and so need to see all of it. A seventeenth
!   step, 15a, is found below as well. It runs only on the iteration that
!   converges, and only in a run that asked for the force on the atoms.
!
!!    1  fitValenceCharge       Fit the valence charge to the Gaussians.
!!                              (In O_SCFChargeFit, scfChargeFit.F90.)
!!    2  divideCharge           Split it: neutral, residual, nuclear.
!!                              (In O_SCFChargeFit.)
!!    3  makeElecStatPot        Six electrostatic potentials from it.
!!                              (In O_SCFElecStatPot, scfElecStatPot.F90.)
!!    4  sumElecStatEnergy      The electrostatic energy.
!!                              (In O_SCFEnergy, scfEnergy.F90.)
!!    5  fitElecStatPot         The electrostatic potential, fitted.
!!                              (In O_SCFElecStatPot.)
!!    6  makeExchCorrPot        Exchange-correlation potential, fitted.
!!                              (In O_SCFExchCorrPot, scfExchCorrPot.F90.)
!!    7  makeDarwinPot          Darwin correction (scalar relativistic).
!!                              (In O_SCFDarwinPot, scfDarwinPot.F90.)
!!    8  sumTotalEnergy         All the energies and the total energy.
!!                              (In O_SCFEnergy.)
!!    9  formOutputPot          The potential that this iteration produced.
!!                              (Below.)
!!   10  sumMagneticMoments     Magnetic moments (spin polarized only).
!!                              (In O_SCFChargeFit.)
!!   11  measureConvergence     How far the output potential is from the
!!                              one that was used; how much the energy, the
!!                              density and the moments changed since the
!!                              previous iteration; and whether that meets
!!                              the limits of the input. (Below. It hands
!!                              its arithmetic to the module
!!                              O_SCFConvergence, scfConvergence.F90.)
!!   12  mixPotential           Blend the two potentials: the next
!!                              iteration's potential.
!!                              (In O_SCFMixing, scfMixing.F90.)
!!   13  writePotentialFile     Write that potential to its file.
!!                              (In O_SCFRecords, scfRecords.F90.)
!!   14  writeIterationRecords  One line for this iteration; the energies.
!!                              (In O_SCFRecords.)
!!   15  decideConvergence      Converged, or go on to the next iteration.
!!                              (Below.)
!!   15a handOverToForce        On the converged iteration of a run that
!!                              asked for the force: copy out what the
!!                              force needs, before step 16 releases it.
!!                              (Below.)
!!   16  releaseUpdateArrays    Give back the memory still held. (Below.)
!
! WHAT THE STEPS HAND TO EACH OTHER. The results of one step that a later
!   step reads are held in a few variables declared just below: the fitted
!   charges (charges), the electrostatic potential (elecStat), the
!   exchange-correlation potential (exchCorr), the Darwin correction
!   (darwin) and the energies (energies). Each is of a type of the module
!   O_SCFData (scfData.F90), whose head comment says what every member
!   holds. A step in a module of its own sees only what its call hands it,
!   so the argument lists below show which step reads and which step sets
!   each of them.
!
! HOW THE FOUR STEPS FOUND BELOW SHARE THEIR DATA. They are INTERNAL
!   subroutines of this one: they are written after the "contains" statement
!   that follows the list of calls, and before "end subroutine makeSCFPot".
!   An internal subroutine can use every variable that is declared in the
!   subroutine that holds it (its "host"), and everything the host takes
!   from other modules with its "use" statements, exactly as if those
!   declarations were its own. Fortran calls this host association. It is
!   the reason that none of these four has an argument list. Because their
!   calls do not show what each reads and what it sets, the comment at the
!   head of each lists it. Read that list first.
!
! ONE RULE FOR ANYONE WHO EDITS ONE OF THE FOUR: declare nothing inside it
!   except its own loop index variables (i, j, k). A variable declared
!   inside a step with the same name as one declared here would compile
!   without any warning and would give that step a private variable of its
!   own, cut off from the one that the other steps use.
!
! THE SECOND ARGUMENT, forceInputs, is optional. The SCF cycle gives it only
!   in a run that asked for the force on the atoms. When it is given, and
!   this iteration is the one that converges, step 15a fills it (see the
!   type scfForceInputs of O_SCFData for what it holds and why). In every
!   other run it is absent and step 15a is not reached.
subroutine makeSCFPot (totalEnergy, forceInputs)

   ! Import necessary modules.
   use HDF5
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: smallThresh
   use O_PotSites, only: numPotSites, potSites
   use O_PotTypes, only: numPotTypes, potTypes
   use O_ExchangeCorrelation, only: radialWeight, exchRhoOp, numRayPoints
   use O_ElectroStatics, only: potAlphaOverlap
   use O_SCFExchCorrHDF5, only: numPoints_did, radialWeight_did, &
         & exchRhoOp_did, numPoints, points, potPoints
   use O_Potential, only: rel, spin, potDim, intgConsts, potCoeffs, &
         & currIteration, feedbackLevel, relaxFactor, converged, convgTest, &
         & convgTestEnergy, convgTestDensity, convgTestSpin
   use O_ValeCharge, only: potRho, chargeDensityTrace, nucPotTrace, &
         & kineticEnergyTrace, massVelocityTrace
   ! The mixing of potentials (step 12), and the names by which this caller
   !   says which method of mixing and which treatment of spin it wants.
   use O_SCFMixing, only: mixPotential, mixingAnderson, spinSeparate
   ! The measures of convergence and the verdict made from them (step 11):
   !   the record of what was measured, the limits it is held against, and
   !   the routines that do the arithmetic.
   use O_SCFConvergence, only: convergenceRecord, convergenceLimits, &
         & startMeasure, addSiteToMeasure, finishMeasure, isConverged
   ! The fit of the charge, its division into neutral and residual parts,
   !   and the magnetic moments (steps 1, 2 and 10).
   use O_SCFChargeFit, only: fitValenceCharge, divideCharge, &
         & sumMagneticMoments
   ! The electrostatic potential: its six pieces and their fit (steps 3
   !   and 5).
   use O_SCFElecStatPot, only: makeElecStatPot, fitElecStatPot
   ! The exchange-correlation potential and energies (step 6).
   use O_SCFExchCorrPot, only: makeExchCorrPot
   ! The Darwin correction of a scalar relativistic calculation (step 7).
   use O_SCFDarwinPot, only: makeDarwinPot
   ! The electrostatic energy and the total energy (steps 4 and 8).
   use O_SCFEnergy, only: sumElecStatEnergy, sumTotalEnergy
   ! The writing of the potential file and of this iteration's records
   !   (steps 13 and 14).
   use O_SCFRecords, only: writePotentialFile, writeIterationRecords
   ! The types that give a name to each of the charges, to each piece of the
   !   electrostatic potential, and to the exchange-correlation potential
   !   and energies, that the steps hand to each other. The head comment of
   !   the module says what every member holds.
   use O_SCFData, only: scfCharges, scfElecStatPot, scfExchCorrPot, &
         & scfDarwinPot, scfEnergies, scfForceInputs
   ! The solver of the fit of a constant function, for step 15a. It is the
   !   solver that the fit of the charge uses (step 1).
   use O_LAPACKDPOSVX, only: solveDPOSVX
   ! The way to stop a run in which other processes may be waiting.
   use O_MPI, only: stopMPI

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   real (kind=double) :: totalEnergy
   type (scfForceInputs), intent (inout), optional :: forceInputs ! What
         ! the converged iteration hands to the force (step 15a). It is
         ! intent(inout) and never intent(out), by the rule stated at the
         ! head of O_SCFData.

   ! Define the local variables used in this subroutine. Every one of them is
   !   shared with the internal subroutines below (see the note on host
   !   association above). The loop index variables are not here: each
   !   internal subroutine declares its own.

   ! What the steps hand to each other.
   type (scfCharges) :: charges ! The fitted charges of the cell: total,
         ! valence, core, neutral, residual, nuclear and spin difference
         ! (see O_SCFData for what each member holds).
   type (scfElecStatPot) :: elecStat ! The electrostatic potential: its six
         ! pieces as makeElecStatPot forms them, and the two lists of fitted
         ! coefficients that fitElecStatPot makes of them (see O_SCFData).
   type (scfExchCorrPot) :: exchCorr ! Exchange and correlation: the
         ! potential that an electron feels and the energy for each electron
         ! at the total and at the core density, each as fitted coefficients
         ! of the potential's Gaussians (see O_SCFData).
   ! The Darwin correction of a scalar relativistic calculation (DESIGN 16.4
   !   to 16.7). It is an ADDITION TO THE POTENTIAL, expressed as coefficients
   !   of the same Gaussians the potential itself uses, so that the integrals
   !   the SCF cycle already holds carry it into the Hamiltonian. It is kept
   !   as four separate parts because the total energy counts them differently
   !   (see where energies%darwin is formed, in sumTotalEnergy). Its
   !   members are allocated and used only when rel == 1.
   type (scfDarwinPot) :: darwin ! The four parts of the correction, their
         ! sum for each spin direction, and the built-in check on the
         ! exchange-correlation part (see O_SCFData for each member).
   type (scfEnergies) :: energies ! The energies of this iteration: kinetic,
         ! electrostatic, exchange-correlation, the two relativistic
         ! corrections and the total (see O_SCFData). sumElecStatEnergy sets
         ! the electrostatic member and sumTotalEnergy the rest.
   real (kind=double) :: electronDiff ! Electrons that the fit of the
         ! valence charge failed to hold before it was corrected. Set by
         ! fitValenceCharge; printed by writeIterationRecords.
   real (kind=double) :: totalMagneticMoment ! The magnetic moment of the
         ! cell (spin polarized calculations only).
   real (kind=double), allocatable, dimension (:)   :: typesMagneticMoment
         ! The magnetic moment of one site of each potential type.
   real (kind=double), allocatable, dimension (:)   :: typeCharges ! The
         ! valence charge of one site of each potential type, in electrons.

   ! The potentials at the two ends of the iteration.
   real (kind=double), allocatable, dimension (:,:) :: usedPot ! The
         ! potential that this iteration started from, for each spin.
   real (kind=double), allocatable, dimension (:,:) :: outputPot ! The
         ! potential that this iteration's charge produced, for each spin.
   real (kind=double), allocatable, dimension (:,:) :: potChange ! The
         ! second less the first: zero at self-consistency.

   ! The measures of convergence.
   type (convergenceRecord) :: convergence ! What measureConvergence found
         ! in this iteration (see O_SCFConvergence).
   type (convergenceLimits) :: limits ! The limits from the input that
         ! measureConvergence holds the record against.
   logical :: iterationConverged ! The verdict of this iteration: true when
         ! the record meets the limits. Formed by measureConvergence;
         ! printed by writeIterationRecords; acted on by decideConvergence.

   ! Work variables of measureConvergence.
   integer :: hdferr ! Status that each HDF5 read returns.
   integer :: currentType ! Potential type of the current site.
   integer :: potTypeInitIndex ! First potential term of the current type.
   integer :: potTypeFinIndex  ! Last potential term of the current type.

   ! Work variables of handOverToForce.
   real (kind=double), allocatable, dimension (:,:) :: upperOfOverlap ! A
         ! copy of the upper triangle of potAlphaOverlap, which is all the
         ! solver reads.
   real (kind=double), allocatable, dimension (:,:) :: fitOfConstant ! The
         ! right-hand side of the solve (intgConsts) going in, and the
         ! coefficients of the fit of a constant function coming out. One
         ! column.
   integer :: solverStatus ! What the solver reports: zero for success.

   ! Log the date and time we start.
   call timeStampStart (18)

   ! Allocate the two short lists that this subroutine itself owns: one
   !   number for each potential type. sumMagneticMoments fills the first
   !   and measureConvergence the second; releaseUpdateArrays releases both.
   allocate (typesMagneticMoment (numPotTypes))
   allocate (typeCharges (numPotTypes))

   ! Fit the valence charge density to the potential's Gaussians, make the
   !   fit hold exactly the right number of electrons, and add the core.
   !   This step, the next one and step 10 are routines of the module
   !   O_SCFChargeFit; the charges come back as members of charges.
   call fitValenceCharge (charges, electronDiff)

   ! Split the fitted charge of each potential type into a part that is
   !   neutral together with its nucleus, and the small residual left over.
   call divideCharge (charges)

   ! Apply the electrostatic operators to those charges. This gives the six
   !   pieces of the electrostatic potential, as members of elecStat. This
   !   step and step 5 are routines of the module O_SCFElecStatPot.
   call makeElecStatPot (charges, elecStat)

   ! Add up the electrostatic energy from the charges and those potentials.
   !   This step and step 8 are routines of the module O_SCFEnergy; the
   !   energy comes back as a member of energies.
   call sumElecStatEnergy (charges, elecStat, energies)

   ! Express the electrostatic potential that an electron feels as
   !   coefficients of the potential's Gaussians: the six pieces of
   !   elecStat are released and its two fitted members take their place.
   call fitElecStatPot (elecStat)

   ! Evaluate the exchange-correlation potential and energy density on the
   !   real-space mesh around every site, and express them as coefficients
   !   of the potential's Gaussians too. This step is a routine of the
   !   module O_SCFExchCorrPot; the fitted coefficients come back as the
   !   members of exchCorr.
   call makeExchCorrPot (charges, exchCorr)

   ! In a scalar relativistic calculation, compute the Darwin correction to
   !   the potential. (Does nothing otherwise.) This step is a routine of
   !   the module O_SCFDarwinPot; the correction comes back in darwin.
   call makeDarwinPot (charges, elecStat, exchCorr, darwin)

   ! Compute the remaining energies and add everything up to the total
   !   energy of this iteration. The fitted exchange-correlation energies
   !   and the Darwin correction go in; the energies come back.
   call sumTotalEnergy (charges, exchCorr, darwin, energies)

   ! Hand the total energy back to the SCF cycle. (totalEnergy is the
   !   argument of makeSCFPot.)
   totalEnergy = energies%total

   ! Assemble the potential that this iteration's charge produced (the
   !   "output" potential) beside the one this iteration used.
   call formOutputPot

   ! In a spin polarized calculation, compute the magnetic moments. (Does
   !   nothing otherwise.) They are needed by the next step.
   call sumMagneticMoments (charges, typesMagneticMoment, &
         & totalMagneticMoment)

   ! Measure in real space how much the output potential differs from the
   !   used one, and how much the total energy, the valence density and the
   !   magnetic moments have changed since the previous iteration. Then
   !   hold those measures against the limits of the input: the verdict.
   call measureConvergence

   ! Blend the used and the output potentials of this and of earlier
   !   iterations into the potential for the next iteration. This step is a
   !   routine of the module O_SCFMixing, which keeps the potentials of the
   !   earlier iterations itself. It is told how the size of a potential is
   !   to be measured (the overlap matrix of the potential's Gaussians,
   !   potAlphaOverlap), which iteration this is, and the settings of the
   !   mixing from the input. On return potCoeffs holds the potential that
   !   the next iteration starts from.
   call mixPotential (usedPot, outputPot, potAlphaOverlap, currIteration, &
         & mixingAnderson, spinSeparate, feedbackLevel, relaxFactor, &
         & potCoeffs)

   ! Write the potential for the next iteration to the potential file,
   !   together with the charges that this iteration found. This step and
   !   the next are routines of the module O_SCFRecords.
   call writePotentialFile (charges)

   ! Write this iteration's line to the iteration file, and the measures of
   !   convergence and the energies to the main output and to the energy
   !   file. Everything that is printed is handed over here: the energies,
   !   the check on the Darwin correction, the error of the charge fit, the
   !   magnetic moment of the cell, and what measureConvergence found.
   call writeIterationRecords (energies, darwin, electronDiff, &
         & totalMagneticMoment, convergence, limits, iterationConverged)

   ! Mark the calculation converged, or else count up to the next iteration.
   call decideConvergence

   ! If this run asked for the force on the atoms and this is the iteration
   !   that converged, copy out what the force needs. The charges, the
   !   fitted exchange-correlation lists and the output potential are all
   !   released by the next step, and the force is computed after the cycle
   !   has been left. (The test of present comes first and by itself:
   !   Fortran may evaluate both sides of an .and., and an absent optional
   !   argument must not be touched.)
   if (present (forceInputs)) then
      if (iterationConverged) then
         call handOverToForce
      endif
   endif

   ! Release the arrays that are still allocated.
   call releaseUpdateArrays

   ! Log the date and time we end.
   call timeStampEnd (18)

contains


! STEP 1, fitting the valence charge density to the potential's Gaussians,
!   is not here. It is the subroutine fitValenceCharge of the module
!   O_SCFChargeFit (scfChargeFit.F90). It allocates every member of charges
!   and the overlap matrix potAlphaOverlap, which later steps need and
!   releaseUpdateArrays below releases.


! STEP 2, splitting the charge of each potential type into a neutral part
!   and a residual part and representing the nuclei, is not here. It is the
!   subroutine divideCharge of the module O_SCFChargeFit (scfChargeFit.F90).


! STEP 3, computing the six pieces of the electrostatic potential, is not
!   here. It is the subroutine makeElecStatPot of the module
!   O_SCFElecStatPot (scfElecStatPot.F90), called from the list of calls
!   above with the charges. The head of that file says why the potential
!   is made in six pieces.


! STEP 4, adding up the electrostatic energy, is not here. It is the
!   subroutine sumElecStatEnergy of the module O_SCFEnergy (scfEnergy.F90),
!   called from the list of calls above with the charges and the six pieces
!   of the electrostatic potential. It has to run at this point, before
!   fitElecStatPot releases the six pieces.


! STEP 5, expressing the electrostatic potential as coefficients of the
!   potential's Gaussians, is not here. It is the subroutine fitElecStatPot
!   of the module O_SCFElecStatPot (scfElecStatPot.F90). It releases the
!   six pieces and leaves the two fitted members of elecStat, which
!   formOutputPot below reads and releases.


! STEP 6, computing the exchange-correlation potential and energies and
!   expressing them as coefficients of the potential's Gaussians, is not
!   here. It is the subroutine makeExchCorrPot of the module
!   O_SCFExchCorrPot (scfExchCorrPot.F90), called from the list of calls
!   above with the charges. It allocates the three members of exchCorr,
!   which releaseUpdateArrays below releases. It also leaves allocated the two
!   arrays that hold one site's mesh (radialWeight and exchRhoOp of the
!   module O_ExchangeCorrelation): measureConvergence below reads every
!   site's mesh into them again, and releases them.


! STEP 7, computing the Darwin correction to the potential, is not here. It
!   is the subroutine makeDarwinPot of the module O_SCFDarwinPot
!   (scfDarwinPot.F90), called from the list of calls above with the
!   charges and the fitted potentials. It allocates and fills the members
!   of darwin in a scalar relativistic calculation and does nothing in any
!   other.


! STEP 8, computing the remaining energies and the total energy, is not
!   here. It is the subroutine sumTotalEnergy of the module O_SCFEnergy
!   (scfEnergy.F90), called from the list of calls above with the charges,
!   the fitted exchange-correlation energies and the Darwin correction. It
!   stops the program if it finds a positive total energy.


! STEP 9. Assemble the potential that this iteration produced.
!
! An SCF iteration starts from a potential (the "used" potential, potCoeffs)
!   and ends, here, with the potential that the resulting charge density
!   produces (the "output" potential): the fitted electrostatic potential
!   plus the fitted exchange-correlation potential, plus the Darwin
!   correction in a scalar relativistic calculation. If the two were equal
!   the calculation would be self-consistent. This step stores both, for the
!   mixing step (mixPotential of O_SCFMixing), and forms their difference
!   for measureConvergence.
!
! The copy of potCoeffs is needed because the mixing step writes the next
!   iteration's potential into potCoeffs while it still reads the used one.
!
!! Reads:
!!    potCoeffs           The potential used in this iteration.
!!    elecStat%fittedRealSpace, fittedResidual   Fitted electrostatic
!!                        potential.
!!    exchCorr%potential  Fitted exchange-correlation potential.
!!    darwin%total        The Darwin correction (rel == 1 only).
!! Sets:
!!    usedPot             The used potential, for each spin.
!!    outputPot           The output potential, for each spin.
!!    potChange           outputPot - usedPot.
!! Allocates:
!!    usedPot, outputPot (released by releaseUpdateArrays) and potChange
!!    (released by measureConvergence).
!! Releases:
!!    the two fitted members of elecStat, and all the arrays of the Darwin
!!    correction except darwin%projectionMismatch, which
!!    writeIterationRecords still prints. (The members of exchCorr are
!!    read here for the last time by the cycle, but they are NOT released
!!    here: see releaseUpdateArrays.)
subroutine formOutputPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Allocate space to hold the used and the output potentials, and their
   !   difference.
   allocate (usedPot   (potDim,spin))
   allocate (outputPot (potDim,spin))
   allocate (potChange (potDim,spin))

   do i = 1, spin
      usedPot(:,i)   = potCoeffs(:,i)
      outputPot(:,i) = elecStat%fittedRealSpace(:) + &
            & elecStat%fittedResidual(:) + exchCorr%potential(:,i)
      ! If we are doing a scalar relativistic calculation, then we include the
      !   darwin correction by modifying the next potential function guess.
      !   The output potential must be complete, Darwin correction included,
      !   from the first iteration on: the mixing step remembers it and
      !   works with the CHANGE between successive output potentials.
      if (rel == 1) then
         outputPot(:,i) = outputPot(:,i) + darwin%total(:,i)
      endif

      ! Form the difference between last iteration and the current new
      !   calculation of the potential.  (Note that this calculation will be
      !   mixed later with the potential of last iteration to make the
      !   convergence more smooth.)
      potChange(:,i) = outputPot(:,i) - usedPot(:,i)
   enddo


   ! Deallocate matrices that have been copied to temporary arrays.
   deallocate (elecStat%fittedRealSpace)
   deallocate (elecStat%fittedResidual)
   if (rel == 1) then
      deallocate (darwin%nuclear)
      deallocate (darwin%core)
      deallocate (darwin%valence)
      deallocate (darwin%exchCorr)
      deallocate (darwin%total)
   endif

end subroutine formOutputPot


! STEP 10, computing the magnetic moments, is not here. It is the
!   subroutine sumMagneticMoments of the module O_SCFChargeFit
!   (scfChargeFit.F90). It is called before the measures of convergence are
!   taken, because two of those measures are the changes of the moments
!   since the previous iteration.


! STEP 11. Measure how far the calculation is from self-consistency, and
!   say whether that is near enough.
!
! The first measure is the difference between the output potential and the
!   used potential (potChange, from formOutputPot), looked at in real space.
!   For each potential site the difference is evaluated at every point of
!   the site's mesh (the same meshes that makeExchCorrPot used, read from
!   the setup file a second time), and its weighted root-mean-square value
!   over the mesh is taken. The largest such value over all sites and both
!   spin directions is the measure.
!
! Five further measures say how much this iteration differs from the
!   previous one: the change of the total energy; the change of the valence
!   density, looked at on the same meshes in the same way; the largest
!   change of the valence charge of a site; and, in a spin polarized
!   calculation, the changes of the magnetic moment of the cell and of a
!   site. In the first iteration there is nothing to compare with and they
!   are marked as not measured. The head of scfConvergence.F90 defines each
!   one and gives its unit.
!
! The valence charge of one site of a type is the sum, over the terms of
!   the type, of (coefficient of the valence charge) times (integral of the
!   Gaussian): the same sum that sumMagneticMoments forms with the spin
!   difference.
!
! Last, the measures are held against the limits of the input, giving the
!   verdict of this iteration. Only measures whose limit is above zero are
!   required to pass. The verdict is formed here, and not in
!   decideConvergence, because writeIterationRecords prints it and must run
!   before decideConvergence does.
!
! The work is shared with the module O_SCFConvergence. What needs to know
!   what a potential site is and where its mesh is kept stays here: going
!   through the sites, passing over those that have no mesh, and reading
!   each mesh from the setup file. The arithmetic on a mesh, and the
!   keeping of the largest value, is addSiteToMeasure of the module, which
!   is handed plain arrays and so can be tested with no calculation around
!   it. The head of scfConvergence.F90 gives the formula.
!
! Why the meshes are read a second time, when makeExchCorrPot has already
!   read every one of them: the difference of potentials cannot be formed
!   until the exchange-correlation potential has been fitted, and that fit
!   is one solve over all sites, made after makeExchCorrPot has finished
!   with the last mesh. Keeping every site's mesh in memory until then
!   would cost as much memory as the file holds.
!
!! Reads:
!!    potChange           Output potential minus used potential, each spin.
!!    radialWeight, exchRhoOp   Each site's mesh, read here from the file.
!!    charges%valence     Valence charge.
!!    intgConsts          Integral of each Gaussian over all space.
!!    totalEnergy         From sumTotalEnergy.
!!    typesMagneticMoment, totalMagneticMoment   From sumMagneticMoments
!!                        (spin polarized only).
!!    convgTest, convgTestEnergy, convgTestDensity, convgTestSpin
!!                        The limits of the input.
!! Sets:
!!    typeCharges         The valence charge of one site of each type.
!!    convergence         The record of what was measured. Its member
!!                        potentialChange is the measure of the potential
!!                        that the fourth column of the iteration file
!!                        prints.
!!    limits              The limits, as the module wants them.
!!    iterationConverged  The verdict of this iteration.
!! Releases:
!!    exchRhoOp, radialWeight (allocated by makeExchCorrPot) and potChange
!!    (allocated by formOutputPot).
subroutine measureConvergence

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Begin real-space self consistancy analysis

   ! Compute the valence charge of one site of each potential type.
   do i = 1, numPotTypes

      ! Identify the indices of the summation: the terms of this type.
      potTypeInitIndex = potTypes(i)%cumulAlphaSum + 1
      potTypeFinIndex  = potTypes(i)%cumulAlphaSum + potTypes(i)%numAlphas

      typeCharges(i) = sum(charges%valence(potTypeInitIndex:potTypeFinIndex) &
            & * intgConsts(potTypeInitIndex:potTypeFinIndex))
   enddo

   ! Begin the measurement: no site has been seen yet. The module is given
   !   the valence charge so that it can form its change since the previous
   !   iteration, which every site's mesh will need.
   call startMeasure (charges%valence(:))

   do i = 1, numPotSites
      currentType = potSites(i)%potTypeAssn

      ! Cycle if the covalent radius for the potential type of this potential
      !   site is sufficiently small.
      if (potTypes(currentType)%covalentRadius < smallThresh) cycle

      ! Read the mesh information for the current potential site.
      call h5dread_f (numPoints_did(i),H5T_NATIVE_INTEGER,&
            & numRayPoints,numPoints,hdferr)
      if (hdferr /= 0) stop 'Failed to read num ray points #2'
      call h5dread_f (radialWeight_did(i),H5T_NATIVE_DOUBLE,&
            & radialWeight(:),points,hdferr)
      if (hdferr /= 0) stop 'Failed to read radial weights #2'
      call h5dread_f (exchRhoOp_did(i),H5T_NATIVE_DOUBLE,&
            & exchRhoOp(:,:,:),potPoints,hdferr)
      if (hdferr /= 0) stop 'Failed to read exch rho operator #2'


      ! Take this site into the measurement. Of the values that the file
      !   holds at each mesh point, the first (index 1 of the last
      !   dimension) is the value of each Gaussian there, which is the mesh
      !   operator that the measure needs; the others are derivatives, which
      !   it does not.
      call addSiteToMeasure (exchRhoOp(:,:,1), radialWeight, numRayPoints, &
            & potChange)
   enddo

   ! End the measurement. The moments are handed over only in a spin
   !   polarized calculation; without them the module reports no change of
   !   moment.
   if (spin == 2) then
      call finishMeasure (totalEnergy, typeCharges, convergence, &
            & typesMagneticMoment, totalMagneticMoment)
   else
      call finishMeasure (totalEnergy, typeCharges, convergence)
   endif

   ! Hold the measures against the limits of the input.
   limits%potential = convgTest
   limits%energy    = convgTestEnergy
   limits%density   = convgTestDensity
   limits%spin      = convgTestSpin
   iterationConverged = isConverged (convergence, limits)

   ! Deallocate the arrays that were needed only to make the measures.
   deallocate (exchRhoOp)
   deallocate (radialWeight)
   deallocate (potChange)

end subroutine measureConvergence


! STEP 12, producing the potential for the next iteration, is not here. It
!   is the subroutine mixPotential of the module O_SCFMixing (scfMixing.F90),
!   called from the list of calls above with usedPot and outputPot. The head
!   of that file explains why potentials are mixed and how. From its return
!   on, potCoeffs is the potential for the NEXT iteration and no longer the
!   one that this iteration used.


! STEPS 13 AND 14, writing the potential file and the records of this
!   iteration, are not here either. They are the subroutines
!   writePotentialFile and writeIterationRecords of the module O_SCFRecords
!   (scfRecords.F90), called from the list of calls above with the charges,
!   the energies and the measures of convergence that the steps before them
!   have formed. The head of that file says what each one writes and where.


! STEP 15. Decide whether the SCF cycle is finished.
!
! The calculation is converged when the verdict of measureConvergence says
!   so: every measure of which the input requires something is below its
!   limit. The main program reads the flag "converged" after makeSCFPot
!   returns and leaves the SCF cycle when it is set. Otherwise the iteration
!   counter is moved on, and the main program goes round again (unless the
!   counter has passed the last iteration that the input allows).
!
!! Reads:
!!    iterationConverged  The verdict from measureConvergence.
!! Sets:
!!    converged           To 1 when the calculation is self-consistent.
!!    currIteration       Increased by one when it is not.
subroutine decideConvergence

   ! Make sure that no funny variables are defined.
   implicit none

   ! At this point we can check for the convergence of the system.  If it has
   !   converged, then we mark it so, otherwise we simply increment the
   !   iteration counter.
   if (iterationConverged) then
      converged = 1
   else
      currIteration = currIteration + 1
   endif

end subroutine decideConvergence


! STEP 15a. Hand the converged iteration to the force (DESIGN 42.12;
!   PSEUDOCODE 70.4).
!
! The force on an atom is minus the derivative of the total energy with
!   respect to the position of that atom. It is computed once, after the
!   SCF cycle has been left (computeForce of O_Force, called by mainSCF).
!   By then everything this subroutine made has been released. So on the
!   one iteration that converges, in a run that asked for the force, this
!   step copies what the force needs into forceInputs, which belongs to
!   mainSCF and outlives this subroutine.
!
! Most of the step is plain copying. Two things are computed.
!
! THE MODIFIED POTENTIAL (DESIGN 42.4). The fit of the valence charge is
!   corrected so that it holds exactly the right number of electrons
!   (fitValenceCharge). The energy is computed with the corrected charge,
!   and that changes which potential the force must use. Write S for the
!   overlap matrix of the potential's Gaussians (potAlphaOverlap), n for the
!   integral of each Gaussian over the cell (intgConsts), and v for the
!   output potential of this iteration. Let u be the fit of the constant
!   function one, the solution of S u = n. Then the potential whose
!   Hamiltonian is the derivative of the energy as it is computed is
!
!!     modifiedPot = v - u (n.v)/(n.u)
!
!   that is, v less its own average, (n.v)/(n.u), times the fit of a
!   constant. Every explicit term of the force uses modifiedPot in place of
!   v. By construction n.modifiedPot = 0, which the tests of the force
!   check.
!
! It is outputPot, not potCoeffs, that plays the part of v. By the time this
!   step runs, mixPotential (step 12) has already put the mixed potential of
!   the NEXT iteration into potCoeffs. outputPot is the potential that this
!   iteration's own charge produced.
!
! THE SUM OF THE OCCUPIED EIGENVALUES, as the cycle has it. makeValenceRho
!   prints this number in every iteration as "Electron Sum": the trace of
!   the density matrix with the Hamiltonian that the iteration solved, which
!   is the potential it started from (usedPot) against the valence charge
!   (potRho), plus the kinetic energy and the attraction to the nuclei. The
!   force stage forms the same sum from the eigenvalues it reads back from
!   file, and the two must agree: that is the check that the force is being
!   made from the wave functions of this iteration and no other.
!
!! Reads:
!!    charges             The fitted charges of this iteration.
!!    exchCorr            The fitted exchange-correlation lists.
!!    outputPot, usedPot  The output and the used potential.
!!    potAlphaOverlap, intgConsts   S and n of the note above.
!!    electronDiff, totalEnergy
!!    chargeDensityTrace, potRho, kineticEnergyTrace, nucPotTrace   (of
!!                        O_ValeCharge; set by makeValenceRho).
!! Sets and allocates:
!!    every member of forceInputs. (Released by computeForce of O_Force.)
!! Allocates and releases:
!!    upperOfOverlap, fitOfConstant.
subroutine handOverToForce

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Allocate the members that are to be filled.
   allocate (forceInputs%total          (potDim))
   allocate (forceInputs%valence        (potDim))
   allocate (forceInputs%core           (potDim))
   allocate (forceInputs%neutral        (potDim))
   allocate (forceInputs%nuclear        (potDim))
   allocate (forceInputs%residualByType (numPotTypes))
   allocate (forceInputs%modifiedPot    (potDim,spin))
   allocate (forceInputs%potAverage     (spin))
   allocate (forceInputs%xcPotential    (potDim,spin))
   allocate (forceInputs%xcEnergyTotal  (potDim))
   allocate (forceInputs%xcEnergyCore   (potDim))

   ! Copy the fitted charges.
   forceInputs%total(:)          = charges%total(:)
   forceInputs%valence(:)        = charges%valence(:)
   forceInputs%core(:)           = charges%core(:)
   forceInputs%neutral(:)        = charges%neutral(:)
   forceInputs%nuclear(:)        = charges%nuclear(:)
   forceInputs%residualByType(:) = charges%residualByType(:)

   ! Copy the lists that were fitted on the exchange-correlation mesh.
   forceInputs%xcPotential(:,:)  = exchCorr%potential(:,:)
   forceInputs%xcEnergyTotal(:)  = exchCorr%energyTotal(:)
   forceInputs%xcEnergyCore(:)   = exchCorr%energyCore(:)

   ! Copy the single numbers.
   forceInputs%electronDiff  = electronDiff
   forceInputs%electronCount = chargeDensityTrace(1)
   forceInputs%totalEnergy   = totalEnergy

   ! The sum of the occupied eigenvalues as the cycle has it (see the head
   !   comment). usedPot and not potCoeffs, which step 12 has replaced.
   forceInputs%occupiedEnergy = sum(usedPot(:,1) * potRho(:,1)) + &
         & kineticEnergyTrace(1) + nucPotTrace(1)

   ! Solve S u = n for the fit of a constant function. The solver reads only
   !   the upper triangle of the matrix it is given, so only that is
   !   copied, exactly as fitValenceCharge copies it for the same solver.
   allocate (upperOfOverlap (potDim,potDim))
   allocate (fitOfConstant  (potDim,1))
   upperOfOverlap(:,:) = 0.0_double
   do i = 1, potDim
      upperOfOverlap(1:i,i) = potAlphaOverlap(1:i,i)
   enddo
   fitOfConstant(:,1) = intgConsts(:)
   call solveDPOSVX (potDim,1,upperOfOverlap,potDim,fitOfConstant,&
         & solverStatus)

   ! A status from 1 to potDim says that the matrix is not positive definite
   !   and that there is no solution. The status potDim+1 says only that the
   !   matrix is poorly conditioned; the solution is still returned. The
   !   fits of the cycle use this solver on this matrix without looking at
   !   the status, so the second case warns and goes on: a force must not
   !   stop where the cycle itself did not.
   if ((solverStatus >= 1) .and. (solverStatus <= potDim)) then
      write (20,*) "handOverToForce: the fit of a constant function to ",&
            & "the potential Gaussians failed."
      write (20,*) "The overlap matrix of the potential Gaussians is not ",&
            & "positive definite. Solver status: ",solverStatus
      ! stopMPI and not a bare stop: the other processes of a parallel
      !   run are waiting for work, and only an abort ends them too.
      call stopMPI ("handOverToForce: no fit of a constant; see the output.")
   elseif (solverStatus /= 0) then
      write (20,*) "WARNING (force): the overlap matrix of the potential ",&
            & "Gaussians is poorly conditioned;"
      write (20,*) "the fit of a constant function used by the force may ",&
            & "be inaccurate. Solver status: ",solverStatus
   endif

   ! Form the average of the fitted potential and the modified potential,
   !   for each spin direction (one direction until a spin polarized force
   !   exists).
   do i = 1, spin
      forceInputs%potAverage(i) = sum(intgConsts(:) * outputPot(:,i)) / &
            & sum(intgConsts(:) * fitOfConstant(:,1))
      forceInputs%modifiedPot(:,i) = outputPot(:,i) - &
            & fitOfConstant(:,1) * forceInputs%potAverage(i)
   enddo

   deallocate (upperOfOverlap)
   deallocate (fitOfConstant)

   ! Everything is in place.
   forceInputs%filled = .true.

end subroutine handOverToForce


! STEP 16. Release the arrays that are still allocated.
!
! Some of these were allocated by the steps above. Others (potRho and the
!   four "trace" arrays) were allocated by makeValenceRho in the module
!   O_ValeCharge, which fills them anew in every iteration and leaves it to
!   this subroutine to release them once their values have been used.
!
!! Releases:
!!    typesMagneticMoment, typeCharges   (allocated at the head of the list
!!                        of calls of makeSCFPot).
!!    The members of charges, potAlphaOverlap   (allocated by
!!                        fitValenceCharge of O_SCFChargeFit).
!!    usedPot, outputPot  (allocated by formOutputPot).
!!    The members of exchCorr   (allocated by makeExchCorrPot of
!!                        O_SCFExchCorrPot).
!!    darwin%projectionMismatch  (allocated by makeDarwinPot; rel == 1 only).
!!    potRho, chargeDensityTrace, nucPotTrace, kineticEnergyTrace and
!!    massVelocityTrace   (allocated by makeValenceRho).
subroutine releaseUpdateArrays

   ! Make sure that no funny variables are defined.
   implicit none

   ! Release the three lists that were fitted on the exchange-correlation
   !   mesh. The cycle reads them for the last time in formOutputPot (step
   !   9). They are KEPT until here for the force on the atoms (DESIGN
   !   44.14, point 4): handOverToForce (step 15a) copies them on the
   !   iteration that converges, and which iteration that is cannot be
   !   known before measureConvergence (step 11). Keeping them costs the
   !   memory of three lists of potDim numbers for six steps.
   deallocate (exchCorr%potential)
   deallocate (exchCorr%energyTotal)
   deallocate (exchCorr%energyCore)

   ! Deallocate arrays and matrices that are not needed now.
   deallocate (typesMagneticMoment)
   deallocate (typeCharges)
   deallocate (charges%total)
   deallocate (charges%valence)
   deallocate (charges%core)
   deallocate (charges%neutral)
   deallocate (charges%residualByTerm)
   deallocate (charges%residualByType)
   deallocate (charges%nuclear)
   if (spin == 2) then
      deallocate (charges%spinDifference)
   endif
   deallocate (chargeDensityTrace)
   deallocate (nucPotTrace)
   deallocate (kineticEnergyTrace)
   if (rel == 1) then
      deallocate (massVelocityTrace)
      deallocate (darwin%projectionMismatch)
   endif

   ! Release the valence density integrated against each potential Gaussian.
   !   It was kept through the whole of this subroutine because the Darwin
   !   energy needs it (see the note in fitValenceCharge of the module
   !   O_SCFChargeFit). It is allocated afresh by makeValenceRho in the next
   !   SCF iteration.
   deallocate (potRho)
   deallocate (potAlphaOverlap)
   deallocate (usedPot)
   deallocate (outputPot)

end subroutine releaseUpdateArrays

end subroutine makeSCFPot

! WHERE THE REST IS FOUND. This module holds makeSCFPot and no other
!   routine. The steps that it calls are in these modules:
!
!!    O_SCFChargeFit    (scfChargeFit.F90)    The fit of the charge.
!!    O_SCFElecStatPot  (scfElecStatPot.F90)  The electrostatic potential.
!!    O_SCFExchCorrPot  (scfExchCorrPot.F90)  The exchange-correlation
!!                      potential. (The functionals it evaluates are in
!!                      O_XCFunctionals, ../xcFunctionals.f90.)
!!    O_SCFDarwinPot    (scfDarwinPot.F90)    The Darwin correction.
!!    O_SCFEnergy       (scfEnergy.F90)       The energies.
!!    O_SCFRecords      (scfRecords.F90)      The files that are written.
!
! The mixing of potentials is not in this file. The live method, the long
!   explanation of D. G. Anderson's paper, and the two more general forms of
!   the method that are kept without being compiled (blendPotentialsSCF and
!   blendJointPotentials) are all in the module O_SCFMixing (scfMixing.F90).


end module O_PotentialUpdate
