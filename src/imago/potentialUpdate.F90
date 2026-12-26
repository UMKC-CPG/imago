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
!   order. All but one are found below. Step 12, the mixing, is a routine of
!   its own module, O_SCFMixing (scfMixing.F90), because it needs to know
!   nothing about potentials: it blends lists of numbers. Step 11 is found
!   below, but hands its arithmetic to the module O_SCFConvergence
!   (scfConvergence.F90) for the same reason.
!
!!    1  fitValenceCharge       Fit the valence charge to the Gaussians.
!!    2  divideCharge           Split it: neutral, residual, nuclear.
!!    3  makeElecStatPot        Six electrostatic potentials from it.
!!    4  sumElecStatEnergy      The electrostatic energy.
!!    5  fitElecStatPot         The electrostatic potential, fitted.
!!    6  makeExchCorrPot        Exchange-correlation potential, fitted.
!!    7  makeDarwinPot          Darwin correction (scalar relativistic).
!!    8  sumTotalEnergy         All the energies and the total energy.
!!    9  formOutputPot          The potential that this iteration produced.
!!   10  sumMagneticMoments     Magnetic moments (spin polarized only).
!!   11  measureConvergence     How far the output potential is from the
!!                              one that was used; how much the energy, the
!!                              density and the moments changed since the
!!                              previous iteration; and whether that meets
!!                              the limits of the input.
!!   12  mixPotential           Blend the two potentials: the next
!!                              iteration's potential.
!!                              (In O_SCFMixing; called with arguments.)
!!   13  writePotentialFile     Write that potential to its file.
!!   14  writeIterationRecords  One line for this iteration; the energies.
!!   15  decideConvergence      Converged, or go on to the next iteration.
!!   16  releaseUpdateArrays    Give back the memory still held.
!
! HOW THE STEPS SHARE THEIR DATA. The fifteen found below are INTERNAL
!   subroutines of this one: they are written after the "contains" statement
!   that follows the list of calls, and before "end subroutine makeSCFPot".
!   An internal subroutine can use every variable that is declared in the
!   subroutine that holds it (its "host"), and everything the host takes
!   from other modules with its "use" statements, exactly as if those
!   declarations were its own. Fortran calls this host association. It is
!   the reason that none of these steps has an argument list: the arrays that
!   one step fills and a later step reads (the fitted charges in charges,
!   the potentials in elecStat and exchCorr, the energies) are all
!   declared once, just below, and every step sees them.
!
! Because the calls do not show what each step reads and what it sets, the
!   comment at the head of each step lists it. Read that list first.
!
! ONE RULE FOR ANYONE WHO EDITS A STEP: declare nothing inside a step except
!   its own loop index variables (i, j, k). A variable declared inside a
!   step with the same name as one declared here would compile without any
!   warning and would give that step a private variable of its own, cut off
!   from the one that the other steps use.
subroutine makeSCFPot (totalEnergy)

   ! Import necessary modules.
   use HDF5
   use O_Kinds
   use O_LAPACKDPOSVX
   use O_TimeStamps
   use O_Input, only: numElectrons
   use O_Populate, only: occupiedEnergy, bandGap, gapKindCode
   use O_KPoints, only: numKPoints
   use O_Constants, only: smallThresh
   use O_AtomicTypes, only: atomTypes
   use O_AtomicSites, only: coreDim
   use O_PotSites, only: numPotSites, potSites
   use O_PotTypes, only: numPotTypes, potTypes
   use O_ExchangeCorrelation, only: maxNumRayPoints, radialWeight, exchRhoOp, &
         & exchCorrOverlap, numRayPoints
   use O_ElectroStatics, only: nonLocalNeutQPot, localNeutQPot, &
         & nonLocalResidualQ, potAlphaOverlap
   use O_SCFExchCorrHDF5, only: numPoints_did, radialWeight_did, &
         & exchRhoOp_did, exchCorrOverlap_did, numPoints, points, potPoints
   use O_Potential, only: rel, spin, potDim, intgConsts, spinSplitFactor, &
         & potAlphas, potCoeffs, currIteration, feedbackLevel, &
         & relaxFactor, xcCode, converged, convgTest, convgTestEnergy, &
         & convgTestDensity, convgTestSpin, GGA, numPlusUJAtoms, &
         & plusUJAtomID, plusUJ
   use O_SCFElecStatHDF5, only: potAlphaOverlap_did, coreChargeDensity_did, &
         & nonLocalNeutQPot_did, localNeutQPot_did, localNucQPot_did, &
         & nonLocalNucQPot_did, nonLocalResidualQ_did, pot, potPot, potTypesPot
   use O_ValeCharge, only: potRho, chargeDensityTrace, nucPotTrace, &
         & kineticEnergyTrace, massVelocityTrace
   use O_SCFPotRhoHDF5, only: potCoeffs_did, totalRhoCoeffs_did, &
         & valeRhoCoeffs_did, spinDiffRhoCoeffs_did, alphas_did, terms
   use O_Darwin, only: darwinNuclearPart, darwinCoulombPart, &
         & darwinExchCorrPart, evaluateGaussianSum
   use O_Verboseness, only: isVerbose, VERB_DETAIL, VERB_TRACE
   ! The functionals, in the module of functionals that the atomic program
   !   atomRSCF also compiles (../xcFunctionals.f90).
   use O_XCFunctionals, only: ceperleyAlder, wigner, hedinLundqvist
   ! The mixing of potentials (step 12), and the names by which this caller
   !   says which method of mixing and which treatment of spin it wants.
   use O_SCFMixing, only: mixPotential, mixingAnderson, spinSeparate
   ! The measures of convergence and the verdict made from them (step 11):
   !   the record of what was measured, the limits it is held against, the
   !   routines that do the arithmetic, and the value that marks a measure
   !   which could not be made in the first iteration.
   use O_SCFConvergence, only: convergenceRecord, convergenceLimits, &
         & startMeasure, addSiteToMeasure, finishMeasure, isConverged, &
         & notMeasured
   ! The types that give a name to each of the charges, to each piece of the
   !   electrostatic potential, and to the exchange-correlation potential
   !   and energies, that the steps hand to each other. The head comment of
   !   the module says what every member holds.
   use O_SCFData, only: scfCharges, scfElecStatPot, scfExchCorrPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   real (kind=double) :: totalEnergy

   ! Define the local variables used in this subroutine. Every one of them is
   !   shared with the internal subroutines below (see the note on host
   !   association above). The loop index variables are not here: each
   !   internal subroutine declares its own.
   integer :: hdferr
   integer :: info
   integer :: numOpValues
   integer :: currentType
   integer :: currentNumAlphas
   integer :: currentCumulAlphaSum
   integer :: potTypeInitIndex
   integer :: potTypeFinIndex
   integer :: potTermCount
   real (kind=double) :: fittedCharge
   real (kind=double) :: fittedSpinDiffCharge
   real (kind=double) :: spinDiffDifference
   real (kind=double) :: electronDiff
   real (kind=double) :: currentNucCharge
   real (kind=double) :: sumIntegratedCharge
   real (kind=double) :: kineticEnergy
   real (kind=double) :: massVelEnergy
   real (kind=double) :: exchCorrEnergy
   real (kind=double) :: exchCorrEnergyDiff
   real (kind=double) :: elecStatEnergy
   real (kind=double) :: elecStatEnergyDiff
   real (kind=double) :: coreSum
   real (kind=double) :: totalSum
   real (kind=double) :: spinDiffSum
   real (kind=double) :: SX 
   real (kind=double) :: SY
   real (kind=double) :: SZ
   real (kind=double) :: SXX
   real (kind=double) :: SXY
   real (kind=double) :: SXZ
   real (kind=double) :: SYY 
   real (kind=double) :: SYZ
   real (kind=double) :: SZZ
   real (kind=double) :: SXC 
   real (kind=double) :: SYC
   real (kind=double) :: SZC
   real (kind=double) :: SXXC
   real (kind=double) :: SXYC
   real (kind=double) :: SXZC
   real (kind=double) :: SYYC
   real (kind=double) :: SYZC
   real (kind=double) :: SZZC
   real (kind=double) :: SXS
   real (kind=double) :: SYS
   real (kind=double) :: SZS

   real (kind=double) :: testableDelta
   type (convergenceRecord) :: convergence ! What measureConvergence found
         ! in this iteration (see O_SCFConvergence).
   type (convergenceLimits) :: limits ! The limits from the input that
         ! measureConvergence holds the record against.
   logical :: iterationConverged ! The verdict of this iteration: true when
         ! the record meets the limits. Formed by measureConvergence;
         ! printed by writeIterationRecords; acted on by decideConvergence.
   real (kind=double) :: totalMagneticMoment
   real (kind=double), dimension (4) :: currentExchCorrPot
   ! A functional of O_XCFunctionals returns an energy and the potentials
   !   of the two spin directions. Where only the energy is wanted (at the
   !   core density) the potentials are received by these two and never
   !   read. They are two variables and not one because Fortran does not
   !   allow one variable to be given to a routine in two places when the
   !   routine assigns to both.
   real (kind=double) :: unusedPotUp
   real (kind=double) :: unusedPotDown
   real (kind=double), dimension (2) :: totalEnergySpin
   real (kind=double), dimension (2) :: kineticEnergySpin
   real (kind=double), dimension (2) :: massVelEnergySpin
   real (kind=double), dimension (2) :: exchCorrEnergySpin
   type (scfCharges) :: charges ! The fitted charges of the cell: total,
         ! valence, core, neutral, residual, nuclear and spin difference
         ! (see O_SCFData for what each member holds).
   type (scfElecStatPot) :: elecStat ! The electrostatic potential: its six
         ! pieces as makeElecStatPot forms them, and the two lists of fitted
         ! coefficients that fitElecStatPot makes of them (see O_SCFData).
   ! Work space of the fits. A linear solver takes its right-hand sides side
   !   by side as the columns of one matrix and returns its solutions in the
   !   same columns; fitWork is that matrix. Each step that fits something
   !   (fitValenceCharge, fitElecStatPot, makeExchCorrPot) allocates it with
   !   the number of columns it needs and releases it again. The three
   !   arrays after it are the solutions of fitValenceCharge, each under the
   !   name of what it is.
   real (kind=double), allocatable, dimension (:,:) :: fitWork
   real (kind=double), allocatable, dimension (:) :: unconstrainedValence
         ! Fit of the valence charge, before it is corrected to hold exactly
         ! the number of valence electrons.
   real (kind=double), allocatable, dimension (:) :: correctionVector
         ! Fit of the integrals of the Gaussians. Adding a multiple of it to
         ! a fitted charge changes the number of electrons that charge holds
         ! while disturbing the fit as little as possible.
   real (kind=double), allocatable, dimension (:) :: unconstrainedSpinDiff
         ! Fit of the spin difference (up - down) of the valence charge,
         ! before it is corrected. Spin polarized calculations only.
   real (kind=double), allocatable, dimension (:,:) :: tempOverlap
   ! Exchange and correlation: the potential that an electron feels and the
   !   energy for each electron at the total and at the core density (see
   !   O_SCFData). The same three functions are held in two forms.
   type (scfExchCorrPot) :: exchCorrIntegrals ! Each function integrated
         ! against every potential Gaussian: running sums over the mesh
         ! points of all the sites, added to by evaluateFunctionalOnMesh.
   type (scfExchCorrPot) :: exchCorr ! Each function as fitted coefficients
         ! of the potential's Gaussians, which is what the steps after
         ! makeExchCorrPot read.
   real (kind=double), allocatable, dimension (:,:) :: exchCorrRho
   real (kind=double), allocatable, dimension (:,:) :: exchCorrRhoCore
   real (kind=double), allocatable, dimension (:,:) :: exchCorrRhoSpin
   real (kind=double), allocatable, dimension (:,:) :: usedPot ! The
         ! potential that this iteration started from, for each spin.
   real (kind=double), allocatable, dimension (:,:) :: outputPot ! The
         ! potential that this iteration's charge produced, for each spin.
   real (kind=double), allocatable, dimension (:,:) :: potChange ! The
         ! second less the first: zero at self-consistency.

   ! The Darwin correction of a scalar relativistic calculation (DESIGN 16.4
   !   to 16.7). It is an ADDITION TO THE POTENTIAL, expressed as coefficients
   !   of the same Gaussians the potential itself uses, so that the integrals
   !   the SCF cycle already holds carry it into the Hamiltonian. It is kept
   !   as four separate parts because the total energy counts them differently
   !   (see where darwinEnergy is formed below). All of these are used only
   !   when rel == 1.
   real (kind=double), allocatable, dimension (:) :: darwinNucPot ! From the
         ! nuclei. A narrow Gaussian standing in for a delta function.
   real (kind=double), allocatable, dimension (:) :: darwinCorePot ! From the
         ! electrostatic repulsion of the frozen core electrons.
   real (kind=double), allocatable, dimension (:) :: darwinValePot ! From the
         ! electrostatic repulsion of the valence electrons.
   real (kind=double), allocatable, dimension (:,:) :: darwinExchPot ! From
         ! the exchange-correlation potential of each spin direction.
   real (kind=double), allocatable, dimension (:,:) :: darwinPot ! The sum of
         ! the four parts above for each spin direction.
   real (kind=double), allocatable, dimension (:,:) :: projectionMismatch
         ! For each potential type and spin direction, the built-in check on
         ! the exchange-correlation part that O_Darwin returns. A few
         ! hundredths is what a finely spaced potential gives; a few tenths
         ! marks a type whose exchange-correlation Darwin part is inaccurate.
   real (kind=double), allocatable, dimension (:) :: valeRhoSpin ! Work
         ! space: the valence density of ONE spin direction integrated
         ! against each potential Gaussian.
   real (kind=double) :: darwinEnergy ! The sum of the next four numbers.
   real (kind=double) :: darwinNucEnergy  ! Valence electrons with nuclei.
   real (kind=double) :: darwinCoreEnergy ! Valence electrons with the core.
   real (kind=double) :: darwinValeEnergy ! Valence electrons with each
         ! other. This one is counted by half; see where it is formed.
   real (kind=double) :: darwinExchEnergy ! The exchange-correlation part.
   real (kind=double) :: darwinExchUp   ! Spin up share of darwinExchEnergy.
   real (kind=double) :: darwinExchDown ! Spin down share of the same.
   real (kind=double), dimension (2) :: darwinEnergySpin
   real (kind=double) :: largestMismatch ! Largest projectionMismatch found.
   integer :: mismatchType ! The potential type it was found in.
   integer :: mismatchSpin ! The spin direction it was found in.
   integer :: firstTerm ! First potential term of the current type.
   integer :: lastTerm  ! Last potential term of the current type.
   integer :: numTypeTerms ! Number of potential terms of the current type.
   integer :: radiusIndex ! Loop index over traceRadii.
   real (kind=double), dimension (7) :: traceValues ! One row of the table
         ! that the "trace" output prints for each potential type.
   real (kind=double), dimension (11), parameter :: traceRadii = (/ &
         & 0.0_double, 1.0e-4_double, 1.0e-3_double, 3.0e-3_double, &
         & 1.0e-2_double, 3.0e-2_double, 0.1_double, 0.3_double, &
         & 1.0_double, 2.0_double, 4.0_double /) ! Distances from a site (in
         ! Bohr) at which the "trace" output evaluates the correction.
   real (kind=double), allocatable, dimension (:)   :: typesMagneticMoment
   real (kind=double), allocatable, dimension (:)   :: typeCharges ! The
         ! valence charge of one site of each potential type, in electrons.

   ! Log the date and time we start.
   call timeStampStart (18)

   ! Fit the valence charge density to the potential's Gaussians, make the
   !   fit hold exactly the right number of electrons, and add the core.
   call fitValenceCharge

   ! Split the fitted charge of each potential type into a part that is
   !   neutral together with its nucleus, and the small residual left over.
   call divideCharge

   ! Apply the electrostatic operators to those charges. This gives the six
   !   pieces of the electrostatic potential.
   call makeElecStatPot

   ! Add up the electrostatic energy from the charges and those potentials.
   call sumElecStatEnergy

   ! Express the electrostatic potential that an electron feels as
   !   coefficients of the potential's Gaussians.
   call fitElecStatPot

   ! Evaluate the exchange-correlation potential and energy density on the
   !   real-space mesh around every site, and express them as coefficients
   !   of the potential's Gaussians too.
   call makeExchCorrPot

   ! In a scalar relativistic calculation, compute the Darwin correction to
   !   the potential. (Does nothing otherwise.)
   call makeDarwinPot

   ! Compute the remaining energies and add everything up to the total
   !   energy of this iteration.
   call sumTotalEnergy

   ! Assemble the potential that this iteration's charge produced (the
   !   "output" potential) beside the one this iteration used.
   call formOutputPot

   ! In a spin polarized calculation, compute the magnetic moments. (Does
   !   nothing otherwise.) They are needed by the next step.
   call sumMagneticMoments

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

   ! Write the potential for the next iteration to the potential file.
   call writePotentialFile

   ! Write this iteration's line to the iteration file, and the energies to
   !   the main output and to the energy file.
   call writeIterationRecords

   ! Mark the calculation converged, or else count up to the next iteration.
   call decideConvergence

   ! Release the arrays that are still allocated.
   call releaseUpdateArrays

   ! Log the date and time we end.
   call timeStampEnd (18)

contains


! STEP 1. Fit the valence charge density to the potential's Gaussians.
!
! makeValenceRho hands over the valence charge density in the form of its
!   integral against each Gaussian of the potential (potRho). Solving one
!   set of linear equations with the overlap matrix of those Gaussians turns
!   the integrals into fitting coefficients: the charge density is then a
!   sum of Gaussians with known coefficients, which is the form everything
!   later needs. The same equations are solved at once for the integration
!   constants of the Gaussians, and that second solution is used to correct
!   the fit so that it holds exactly the right number of electrons (and, for
!   a spin polarized calculation, exactly the right difference between the
!   number of spin up and spin down electrons). On the first iteration of a
!   spin polarized calculation there is no spin difference yet, so one is
!   created (the "kick"). Last, the charge of the frozen core electrons is
!   read from the setup file and added to give the total electronic charge.
!
!! Reads:
!!    potRho              Valence charge integrated against each Gaussian;
!!                        column 1 spin up + down, column 2 up - down.
!!    intgConsts          Integral of each Gaussian over all space.
!!    chargeDensityTrace  The up - down electron count from the wave
!!                        functions, taken as the true one.
!!    numElectrons        Number of valence electrons in the cell.
!!    spinSplitFactor     Size of the first-iteration spin kick, per term.
!!    potCoeffs           The potential used in this iteration (stored).
!! Sets:
!!    charges%total           Total electronic charge (core + valence).
!!    charges%valence         Valence charge.
!!    charges%core            Core charge.
!!    charges%spinDifference  Spin difference (up - down); spin polarized
!!                            only.
!!    electronDiff        Electrons the unconstrained fit failed to hold.
!! Allocates:
!!    tempOverlap, every member of charges (those that divideCharge sets
!!    included), typesMagneticMoment, typeCharges, and potAlphaOverlap
!!    (which it also reads from the setup file). All five are needed by
!!    later steps and are released by releaseUpdateArrays.
!! Work space (allocated and released here):
!!    fitWork             The right-hand sides given to the linear solver
!!                        and, on return, its solutions.
!!    unconstrainedValence, correctionVector, unconstrainedSpinDiff
!!                        The solutions, under names that say what each is.
!
! This step also stores in the SCF HDF5 file the potential coefficients that
!   this iteration used and the charge coefficients it found.
subroutine fitValenceCharge

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i, j

   ! Allocate space for a temporary array that will hold various incarnations
   !   of the various overlap matrices.
   allocate (tempOverlap    (potDim,potDim))

   ! Allocate space for the charges of the cell, one coefficient for each
   !   potential term. The residual charge listed by type is the exception:
   !   it has one number for each potential type. The spin difference exists
   !   only in a spin polarized calculation.
   allocate (charges%total          (potDim))
   allocate (charges%valence        (potDim))
   allocate (charges%core           (potDim))
   allocate (charges%neutral        (potDim))
   allocate (charges%residualByTerm (potDim))
   allocate (charges%residualByType (numPotTypes))
   allocate (charges%nuclear        (potDim))
   if (spin == 2) then
      allocate (charges%spinDifference (potDim))
   endif

   ! Allocate the work space of the fit: one column of right-hand sides for
   !   the valence charge, one for the integrals of the Gaussians and, in a
   !   spin polarized calculation, one for the spin difference. Then space
   !   for each solution under its own name.
   allocate (fitWork              (potDim,spin+1))
   allocate (unconstrainedValence (potDim))
   allocate (correctionVector     (potDim))
   if (spin == 2) then
      allocate (unconstrainedSpinDiff (potDim))
   endif

   ! Allocate space for the magnetic moments for each potential type.
   allocate (typesMagneticMoment (numPotTypes))

   ! Allocate space for the valence charge of one site of each type.
   allocate (typeCharges (numPotTypes))

   ! Copy the electrostatic potential constants of integration and the
   !   valence charge density potential (potRho) into the columns of the
   !   solver's work matrix: these are the right-hand sides of the fit.
   fitWork(:,1)     = potRho(:,1)  ! (Spin up + Spin down) or total
   fitWork(:,2)     = intgConsts(:)
   if (spin == 2) then
      fitWork(:,3)  = potRho(:,2)  !  Spin up - Spin down
   endif

   ! The potRho array is NOT released here, although the copy just made is
   !   all that the density fit below needs. That copy is in the solver's
   !   work matrix, where the solver puts its solutions and which is
   !   released at the end of this step, so potRho is the only lasting place
   !   that holds the valence density integrated against each potential
   !   Gaussian. The Darwin energy of a scalar relativistic calculation needs
   !   exactly that quantity (see where darwinEnergy is formed). The array is
   !   small (one number per potential term and spin), so it is simply kept
   !   until the end of this subroutine for every kind of calculation.

   ! Allocate space for the electrostatic potential overlap matrix.
   allocate (potAlphaOverlap (potDim,potDim))

   ! Read the electrostatic potential overlap matrix
   call h5dread_f (potAlphaOverlap_did,H5T_NATIVE_DOUBLE,&
         & potAlphaOverlap(:,:),potPot,hdferr)
   if (hdferr /= 0) stop 'Failed to read pot alpha overlap'

   ! Copy the upper triangle of the potAlphaOverlap matrix to prevent its
   !   destruction.
   do i = 1, potDim
      tempOverlap(1:i,i) = potAlphaOverlap(1:i,i)
   enddo

   ! Solve the linear set of equations with LAPACK to get the coefficients for
   !   total valence charge and (for spin polarized calcs.) the spin difference
   !   of the valence charge.
   call solveDPOSVX (potDim,spin+1,tempOverlap,potDim,fitWork(:,:spin+1),&
         & info)

   if (info /= 0) then
      write (20, *) 'Fitting dposvx failed. INFO= ', info
      stop
   endif

   ! Take each solution out of the work matrix under the name of what it is.
   !   None of the three is yet a charge that later steps may use: the two
   !   fits must first be corrected, which is what the rest of this step
   !   does with the help of the correction vector.
   unconstrainedValence(:) = fitWork(:,1)
   correctionVector(:)     = fitWork(:,2)
   if (spin == 2) then
      unconstrainedSpinDiff(:) = fitWork(:,3)
   endif

   ! Now we need to make sure that the spin difference is scaled in the same
   !   way as the total charge was.
   if (spin == 2) then
      ! Compute the fitted valence charge difference.  (Up - Down)
      fittedSpinDiffCharge = dot_product(intgConsts(:potDim),&
            & unconstrainedSpinDiff(:potDim))

      ! Compare the fitted charge difference to the charge difference computed
      !   from the charge density matrix (in valeCharge.f90). We will treat the
      !   earlier charge spin difference as the "real one".
      spinDiffDifference = chargeDensityTrace(2) - fittedSpinDiffCharge

      ! Start the spin (UP-DOWN) charge density coefficients from the
      !   unconstrained fit.
      charges%spinDifference(:potDim) = unconstrainedSpinDiff(:potDim)

      ! Scale the spin difference to match that computed by the charge density
      !   trace.
      charges%spinDifference(:potDim) = charges%spinDifference(:potDim) + &
            & correctionVector(:potDim) * spinDiffDifference / &
            & sum(intgConsts(:potDim)*correctionVector(:potDim))

      ! Show that the newly scaled fitted spin difference is consistent with the
      !   charge density trace.
      write (20,fmt="(a30,e16.8,a8,e16.8)") "Spin Difference Matching Error",&
            & spinDiffDifference," Out Of ", chargeDensityTrace(2)

      ! Demonstrate that the constrained fit will produce an exact spin diff.
      write (20,fmt="(a33,e16.8)") "Constrained spin difference e- = ", &
            & dot_product(intgConsts(:potDim),charges%spinDifference(:potDim))
   endif

   ! Compute the fitted valence charge.  (Up + Down for spin polarized calcs.)
   fittedCharge = dot_product(intgConsts(:potDim),&
         & unconstrainedValence(:potDim))

   ! Calculate the difference between the electron number and the fitted charge
   !   determined above.  This represents the difficulty of the Gaussians to
   !   accurately represent the true charge density.
   electronDiff = numElectrons - fittedCharge

   ! Record the electron fitting error.
   write (20,fmt="(a37,e16.8,a8,i8)") &
         & 'Unconstrained Vale Electron Fit Error',&
         & electronDiff, ' Out Of ',numElectrons
   call flush (20)

   ! Correct and store the valence charge coefficients: the unconstrained
   !   fit, plus the multiple of the correction vector that makes the result
   !   hold exactly the number of valence electrons.
   ! The commented-out line that follows is another way of making the fit
   !   hold the right number of electrons: it multiplies every coefficient
   !   by the same factor. It is not used; the live statement below it adds
   !   a correction built from the fit of the integration constants.
!charges%valence(:potDim) = unconstrainedValence(:potDim) * &
!      & numElectrons / fittedCharge
   charges%valence(:potDim) = unconstrainedValence(:potDim) + &
         & correctionVector(:potDim) * electronDiff / &
         & sum(intgConsts(:potDim)*correctionVector(:potDim))

   ! Similarly scale and store the spin difference.

   ! Demonstrate that the constrained fit will produce an exact valence charge.
   write (20,*) "Constrained fit num e- = ",dot_product(intgConsts(:potDim), &
         & charges%valence(:potDim))

   ! At this point we will apply a kick to each of the coefficients for the
   !   fitted charge for each potential type.  This is done only on the first
   !   iteration of spin polarized calculations.  On the first iteration, the
   !   spin difference is always equal to zero.  We will kick each coefficient
   !   by an amount proportional to the amount of charge represented by the
   !   Gaussian (the spinSplitFactor for each type).
   if ((currIteration == 1) .and. (spin == 2)) then
      do i = 1, numPotTypes
         do j = potTypes(i)%cumulAlphaSum+1, &
              & potTypes(i)%cumulAlphaSum+potTypes(i)%numAlphas
            charges%spinDifference(j) = charges%valence(j) * &
                  & spinSplitFactor(j)
         enddo
      enddo
   endif

   ! Read the core charge density into charges%core.
   if (coreDim /= 0) then
      call h5dread_f (coreChargeDensity_did,H5T_NATIVE_DOUBLE,&
            & charges%core(:),pot,hdferr)
      if (hdferr /= 0) stop 'Failed to read core charge density'
   else
      charges%core(:) = 0.0_double
   endif

   ! At present charges%valence holds the valence coefficients of the up+down
   !   charge for both the spin polarized and non spin polarized case.  The
   !   charges%core holds the core charge coefficients.  We will now compute
   !   the total (up+down, core+valence) and store it in charges%total.
   charges%total(:) = charges%valence(:) + charges%core(:)

   ! Now that all of the important charge coefficients have been computed, we
   !   can store them for this iteration.

   ! Store the potential coefficients that were actually used in this
   !   iteration.
   do i = 1, spin
      call h5dwrite_f (potCoeffs_did(currIteration,i),&
            & H5T_NATIVE_DOUBLE,potCoeffs(:,i),terms,hdferr)
      if (hdferr /= 0) then
         write (20,*) 'Cannot write total (or spin up) potential coefficients.'
         stop
      endif
   enddo

   ! Store the total (valence+core (up+down)) charge density coefficients.
   call h5dwrite_f (totalRhoCoeffs_did(currIteration),H5T_NATIVE_DOUBLE,&
         & charges%total(:),terms,hdferr)
   if (hdferr /= 0) stop 'Cannot write total Rho coefficients.'

   ! Store the valence (up+down) charge density coefficients.
   call h5dwrite_f (valeRhoCoeffs_did(currIteration),H5T_NATIVE_DOUBLE,&
         & charges%valence(:),terms,hdferr)
   if (hdferr /= 0) stop 'Cannot write vale Rho coefficients.'

   ! Store the spin difference charge density coefficients if necessary.
   if (spin == 2) then
      call h5dwrite_f (spinDiffRhoCoeffs_did(currIteration),H5T_NATIVE_DOUBLE,&
            & charges%spinDifference(:),terms,hdferr)
      if (hdferr /= 0) stop 'Cannot write spin difference Rho coefficients.'
   endif

   ! Store the exponential alphas (that are shared by all the above coefficient
   !   sets) on the first iteration only.
   if (currIteration == 1) then
      call h5dwrite_f (alphas_did,H5T_NATIVE_DOUBLE,potAlphas(:),&
            & terms,hdferr)
      if (hdferr /= 0) stop 'Cannot write Gaussian exponential alpahs.'
   endif

   ! Give back the work space of the fit. Everything that later steps need
   !   from it is in the members of charges.
   deallocate (fitWork)
   deallocate (unconstrainedValence)
   deallocate (correctionVector)
   if (spin == 2) then
      deallocate (unconstrainedSpinDiff)
   endif

end subroutine fitValenceCharge


! STEP 2. Split the charge of each potential type into a neutral part and a
!   residual part, and represent the nuclei.
!
! The electrostatic sums over the crystal converge quickly only for charge
!   distributions that are neutral. The fitted electronic charge at a site
!   is not exactly equal and opposite to its nuclear charge, so it is
!   divided in two: a "neutral" charge, which is the fitted charge with the
!   coefficient of its broadest Gaussian adjusted until the electrons
!   balance the nucleus, and the small "residual" that the adjustment
!   removed. The neutral part is handled in real space and the residual
!   part in reciprocal space (an Ewald-like division; see makeElecStatPot).
!   The nuclear charge of each type is represented by its sharpest Gaussian.
!
!! Reads:
!!    charges%total       Total electronic charge.
!!    intgConsts          Integral of each Gaussian over all space.
!!    potTypes            Nuclear charge, multiplicity and the range of
!!                        potential terms of each type.
!! Sets:
!!    charges%neutral         Neutral charge.
!!    charges%residualByTerm  Residual charge, in the first term of each
!!                            type.
!!    charges%residualByType  The same residuals, listed one for each type
!!                            (numPotTypes values).
!!    charges%nuclear         Nuclear charge, in the last term of each type.
subroutine divideCharge

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Divide the charge so far into neutral spherically symmetric pieces and a
   !   residual part.  The previous sentence is the original documentation, but
   !   what appears to actually be done is just sum together the core charge
   !   density (3) with the adjusted valence charge density (2) and store the
   !   result in (1).  In the case of spin polarized calculations, (2) is also
   !   the total valence charge density, and is considered to be the up+down.
   !!  charges%total          = TOTAL    CHARGE (CORE+VALENCE) and (UP+DOWN)
   !!  charges%valence        = VALENCE  CHARGE
   !!  charges%core           = CORE     CHARGE
   !!  charges%neutral        = NEUTRAL  CHARGE
   !!  charges%residualByTerm = RESIDUAL CHARGE (In first index of each type.)
   !!  charges%residualByType = RESIDUAL CHARGE (One for each type, in order.)
   !!  charges%nuclear        = NUCLEAR  CHARGE (In last index of each type.)
   !!  charges%spinDifference = DIFFERENCE CHARGE (SPIN DIFFERENCE or ABSENT)
   ! As a (possibly obvious) note: All charges are from e- except for NUCLEAR.
   charges%neutral(:)        = charges%total(:)
   charges%residualByTerm(:) = 0.0_double
   charges%residualByType(:) = 0.0_double
   charges%nuclear(:)        = 0.0_double

   ! This part is not well documented.  But later it is mentioned that the
   !   goal is to simulate the nuclear charges by affecting the shortest
   !   range potential in a way by the nuclear charge.
   ! Compute the difference between the nuclear charge and the total (up+down,
   !   core+valence) charge that is at the site associated with this type.
   !   Then, modify the first coefficient of the total (u+d,c+v) charge so that
   !   the broadest Gaussian reflects that deviation from neutral.
   do i = 1,numPotTypes

      ! Initialize variables for the current potential type
      currentNumAlphas = potTypes(i)%numAlphas
      currentNucCharge = potTypes(i)%nucCharge * potTypes(i)%multiplicity
      currentCumulAlphaSum = potTypes(i)%cumulAlphaSum

      ! Identify the beginning and ending indices of the list of potential
      !   and fitted charge density terms for this potential type (from the
      !   full list of all potential terms for the whole system).
      potTypeInitIndex = currentCumulAlphaSum + 1
      potTypeFinIndex  = currentCumulAlphaSum + currentNumAlphas

      ! Compute the total fitted charge associated with the terms of this
      !   potential type. This does not include the multiplicity of all
      !   contributions from all sites of this type. This is just one "generic"
      !   site of this current type. Note also that this is pulled from
      !   charges%total which is up+down and core+valence.
      sumIntegratedCharge = sum(intgConsts(potTypeInitIndex:potTypeFinIndex) * &
            & charges%total(potTypeInitIndex:potTypeFinIndex))

      ! Assign values to the neutral, the two residual and the nuclear charge.

      ! Store the difference between the fitted charge for this type and the
      !   nuclear charge associated with sites of this type. Note that all
      !   other terms in charges%residualByTerm except the initial index for
      !   each type are held at zero. By dividing by the integration constant
      !   for the associated term we recover a proper coefficient (like the
      !   other coefficients for the fitted charge density) that will be used
      !   subsequently.
      charges%residualByTerm(potTypeInitIndex) = &
            & (sumIntegratedCharge-currentNucCharge) &
            & / intgConsts(potTypeInitIndex)

      ! Recall that charges%neutral holds a copy of the total (up+down,
      !   core+valence) fitted charge density. Now, we modify the first
      !   coefficient of the current type (which is also the smallest
      !   coefficient of the current type and therefore also the broadest
      !   gaussian). The idea is that charges%neutral will hold the total
      !   electronic charge at the site associated with this type with a slight
      !   perturbation that represents the degree to which the charge deviates
      !   from neutral thus producing a "neutral" charge. (Recall that there is
      !   no rigid connection implying that the fitted charge at this site
      !   "belongs" to the atom at the current site.) Another way to think of
      !   it is that the charges%neutral charge starts out describing whatever
      !   charge happens to be at a site and then the difference between that
      !   and the neutral charge is subtracted off, producing a net neutral
      !   charge.
      charges%neutral(potTypeInitIndex) = charges%total(potTypeInitIndex) - &
            & charges%residualByTerm(potTypeInitIndex)

      ! This is a bit awkward, but it is somewhat useful later on. Here, we
      !   keep track of the same deviation values as computed above and stored
      !   in charges%residualByTerm [first index of each type] and instead put
      !   the quantities all together in a row starting with index #1 and
      !   going up to index #numPotTypes. (That is, for charges%residualByType
      !   in particular, the indices do not align with the indices of the
      !   other members of charges, the intgConsts, or the alphas.)
      charges%residualByType(i) = charges%residualByTerm(potTypeInitIndex)

      ! Compute a proper coefficient to describe the nuclear charge using the
      !   sharpest Gaussian of the fitted electronic charge for the current
      !   type. It may be worth noting that the Gaussian used here may not be
      !   (i.e. almost certainly isn't) the same as the Gaussian used to
      !   describe the nucleus for the electron-nucleus interaction integrals.
      !   Presently, the nuclear Guassian has an exponential coefficient that
      !   is conventionally set to 20.0 for interaction integral calculation
      !   while the sharpest Gaussian for the charge density is on the order of
      !   1e5 to 1e9. Thus, there may be some important difference that is not
      !   being accounted for.
      charges%nuclear(potTypeFinIndex) = -currentNucCharge / &
            & intgConsts(potTypeFinIndex)
   enddo

end subroutine divideCharge


! STEP 3. Compute the six pieces of the electrostatic potential.
!
! Each piece is an operator, computed once before the SCF cycle began and
!   kept in the setup file, applied to one of the charges of the two steps
!   before. An operator here is a matrix: multiplying it into the list of
!   coefficients of a charge gives the integrals, against each Gaussian of
!   the potential, of the electrostatic potential which that charge
!   produces. "Local" operators give the potential of a charge at its own
!   site; "nonlocal" ones give the potential at a site from the charges at
!   all the other sites of the crystal. The long comment at the start of the
!   body explains why the pieces are kept apart.
!
!! Reads:
!!    charges%valence         Valence charge.
!!    charges%core            Core charge.
!!    charges%neutral         Neutral charge.
!!    charges%residualByTerm  Residual charge (by term).
!!    charges%residualByType  Residual charge (by type).
!! Sets:
!!    elecStat%neutralOtherSites  From the neutral total charge of other
!!                                sites.
!!    elecStat%valenceSameSite    From the neutral valence charge of the
!!                                same site.
!!    elecStat%coreSameSite       From the core charge of the same site.
!!    elecStat%nucleiOtherSites   From the nuclei of other sites.
!!    elecStat%nucleusSameSite    From the nucleus of the same site.
!!    elecStat%residual           From the residual charge.
!! Allocates:
!!    those six (released by fitElecStatPot). Three operator matrices are
!!    allocated, read, used and released here one after the other, so that
!!    no two of them are ever in memory together.
subroutine makeElecStatPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Allocate space for holding specific components of the electrostatic
   !   potential. These electrostatic potential components will be used to
   !   produce related electrostatic contributions to the total energy of the
   !   system. The expressions for the contributions to the total energy have
   !   the form: <rho|op|rho> where the <rho| and |rho> are some kinds of
   !   fitted charge representation and the op is a real, symmetric operator.
   !   When the operator operates on a given |rho> it will produce a potential
   !   that will then be "felt" by the <rho| on the left to produce an
   !   electrostatic energy. Naturally though, because the operator is
   !   symmetric, there is no reason to not think that the operator could act
   !   toward the left <rho| creating a potential that is "felt" by the right
   !   <rho| to produce the same energetic result.

   ! Note importantly that as usual, the quantities stored here are just
   !   coefficients for the same Gaussian functions that are used in other
   !   contexts (e.g. charge).

   ! The reason to make a particular choice is that we choose to gather only
   !   specific charge-charge interactions when constructing the effective
   !   potential. For example, the potential in the Hamiltonian will already
   !   include a nuclear-electron interaction that is computed directly and thus
   !   it is not necessary to include it in the effective potential. Further,
   !   by being selective with the choice of op|rho> we can reduce the need for
   !   repetitive computations. (I.e. we can re-use one op|rho> with different
   !   values for <rho|.)

   ! There are six sets of quantities that are filled as follows:
   !!  elecStat%neutralOtherSites = Nonlocal neutralized total electronic sites.
   !!  elecStat%valenceSameSite   = Local neutralized valence electronic sites.
   !!  elecStat%coreSameSite      = Local core electronic sites.
   !!  elecStat%nucleiOtherSites  = Nonlocal nuclear sites.
   !!  elecStat%nucleusSameSite   = Local nuclear sites.
   !!  elecStat%residual          = Nonlocal residual electronic sites.

   ! Recall that "neutralized" means that the broadest Gaussian has been
   !   modified to subtract the difference between the neutral (isolated atom)
   !   charge at the potential site and the actual fitted charge at the
   !   potential site.

   ! Recall that each of these will be paired with one or more other charge
   !   descriptions to produce an electrostatic energy contribution. The
   !   nonlocal terms will describe contributions from charges on other sites
   !   affecting charges on a given site. The local terms will describe
   !   contributions from charges on the same site as charge on a given site.

   allocate (elecStat%neutralOtherSites (potDim))
   allocate (elecStat%valenceSameSite   (potDim))
   allocate (elecStat%coreSameSite      (potDim))
   allocate (elecStat%nucleiOtherSites  (potDim))
   allocate (elecStat%nucleusSameSite   (potDim))
   allocate (elecStat%residual          (potDim))


   ! Allocate space for the non-local real-space electrostatic operator matrix.
   allocate (nonLocalNeutQPot (potDim,potDim))


   ! Read the non-local real-space electrostatic operator.
   call h5dread_f (nonLocalNeutQPot_did,H5T_NATIVE_DOUBLE,&
         & nonLocalNeutQPot(:,:),potPot,hdferr)
   if (hdferr /= 0) stop 'Failed to read non local neut q pot'


   ! Operate on the spherically symmetric neutral charge. After this, the
   !   elecStat%neutralOtherSites will hold what describes the electrostatic
   !   potential due to the electronic (Q) influence of all other sites (hence
   !   "nonLocal") with residual components that cause deviations from neutral
   !   removed (hence "NeutQ") that will ultimately be "felt" by other fitted
   !   charge terms of some kind <rho|. (Side note, recall that charges%neutral
   !   holds the neutral total charge (core+valence and up+down).)
   do i = 1,potDim
      elecStat%neutralOtherSites(i) = &
            & sum (nonLocalNeutQPot(:,i) * charges%neutral(:))
   enddo

   deallocate (nonLocalNeutQPot)


   ! Allocate space for the local neutral charge potential operator matrix.
   allocate (localNeutQPot (potDim,potDim))

   ! Read the local real-space electrostatic operator.
   call h5dread_f (localNeutQPot_did,H5T_NATIVE_DOUBLE,&
         & localNeutQPot(:,:),potPot,hdferr)
   if (hdferr /= 0) stop 'Failed to read local neut q pot'


   ! Operate on the (valence - residual) and core charges seperately. Recall
   !   that charges%residualByTerm is all zeros except for the first term of
   !   each type. That first term is used to represent the deviation from
   !   neutral charge at a given site. Also recall that charges%valence is the
   !   up+down fitted valence charge (which is not typically neutral with its
   !   nucleus at a given site). Finally, recall that charges%core is the core
   !   fitted charge without any residual component removed, (obviously it is
   !   also up+down).
   ! When complete, elecStat%valenceSameSite will describe the potential
   !   due to the electrostatic influence of neutral valence electronic charge
   !   *at the same site* (hence "local") as a given other charge term (to be
   !   identified later). Note that the difference (charges%valence -
   !   charges%residualByTerm) will produce a neutral fitted valence charge as
   !   the source of the electronic charge generating the potential.
   ! Also, when complete, elecStat%coreSameSite will describe the
   !   potential due to the electrostatic influence of core electronic charge
   !   *at the same site* (hence "local") as a given other charge term (to be
   !   identified later).
   do i = 1, potDim
      elecStat%valenceSameSite(i) = sum(localNeutQPot(:,i) * &
            & (charges%valence(:) - charges%residualByTerm(:)))
      elecStat%coreSameSite(i) = sum(localNeutQPot(:,i) * charges%core(:))
   enddo

   deallocate (localNeutQPot)


   ! Read in the nonlocal nuclear integral vector (gaussian screened). This
   !   vector is basically just like the below vector except that it describes
   !   the potential at a site due to nuclei at other sites.
   call h5dread_f (nonLocalNucQPot_did,H5T_NATIVE_DOUBLE,&
         & elecStat%nucleiOtherSites(:),pot,hdferr)
   if (hdferr /= 0) stop 'Failed to read non local nuc q pot'


   ! Read in the local nuclear integral vector. This vector
   !   (elecStat%nucleusSameSite) already holds the potential at a given site
   !   due to nuclear charges at the same site as the given type (hence
   !   "NucQ" and "local"). This
   !   is a simple "read" process because the nuclei are static in position
   !   (unless forces are introduced in the future) and constant in their
   !   magnitude (unlike the electronic charge distriubutions). Because they
   !   never change during the SCF cycle, they were computed once already in
   !   setup and do not need to be computed again.
   call h5dread_f (localNucQPot_did,H5T_NATIVE_DOUBLE,&
         & elecStat%nucleusSameSite(:),pot,hdferr)
   if (hdferr /= 0) stop 'Failed to read local nuc q pot'


   ! Allocate space for the reciprocal-space potential operator.
   allocate (nonLocalResidualQ (numPotTypes,potDim))

   ! Read in the reciprocal-space potential operator.
   call h5dread_f (nonLocalResidualQ_did,H5T_NATIVE_DOUBLE,&
         & nonLocalResidualQ(:,:),potTypesPot,hdferr)
   if (hdferr /= 0) stop 'Failed to read local residual q pot'



   ! Operate on the residual charge. The residual (a.k.a. polar) charge
   !   influence converges much faster in reciprocal space than it does in real
   !   space. This is why it was separated out. Read about Ewald summation.
   ! Note that elecStat%residual = Electrostatic potential from the residual
   !   charge located on other sites.
   do i = 1,potDim
      elecStat%residual(i) = sum(nonLocalResidualQ(:numPotTypes,i) * &
            & charges%residualByType(:numPotTypes))
   enddo

   ! Deallocate space for the reciprocal-space potential operator.
   deallocate (nonLocalResidualQ)

end subroutine makeElecStatPot


! STEP 4. Add up the electrostatic energy.
!
! Every term has the form (a charge) times (the potential of another
!   charge), summed over the Gaussians. The comments in the body list which
!   charge meets which potential and which interactions are left out on
!   purpose. One correction follows the sum: the attraction between the
!   valence electrons and the nuclei is taken from the wave functions
!   directly (nucPotTrace) and not from the fitted charge, because the
!   former is the more accurate of the two.
!
!! Reads:
!!    charges%total, valence, residualByTerm, nuclear   Total, valence,
!!                        residual and nuclear charges.
!!    elecStat            Its six pieces, from makeElecStatPot.
!!    nucPotTrace         Valence electron - nucleus energy from the wave
!!                        functions.
!! Sets:
!!    elecStatEnergy      The electrostatic energy of this iteration.
subroutine sumElecStatEnergy

   ! Make sure that no funny variables are defined.
   implicit none

   ! Calculate the total electrostatic energy minus that of the isolated cores.
   !   The total charge, with the nuclear charge simulated by the shortest
   !   range gaussian on each site, is integrated against all the potentials
   !   produced by the non-local and reciprocal space operators.  Only the
   !   valence charge is integrated against the potentials produced by the
   !   local operators.

   ! 

   ! Note:
   ! TOTAL  = core+valence and up+down e- charge (inc. deviations from neut)
   ! CORE   = core and up+down e- charge (fully neutral always)
   ! VALE   = valence and up+down e- charge (not neutral)
   ! NUC    = nuclear (protonic) charge
   ! NEUT_T = neutralized modification of TOTAL e- charge
   ! NEUT_V = neutralized modification of VALE e- charge
   ! RES    = residual e- charge (i.e. the difference between TOTAL and NEUT_T)

   ! Additional IMPORTANT reminder: The electrostatic energy that is computed
   !   here excludes the nuclear-nuclear, nuclear-core, and core-core charge
   !   interactions WITHIN one site. Those are properties of the frozen atom
   !   and are the same for every structure. The same three interactions
   !   BETWEEN different sites (including a site and its own periodic images)
   !   are included, through the first two terms below. They do not change
   !   during the self-consistent cycle, but they do change when the atoms
   !   move or the cell changes size, so an energy that is to be compared
   !   between structures must contain them.
   ! A note on names: the operator behind elecStat%residual is called
   !   nonLocalResidualQ, but it also contains the potential that the
   !   residual charge of a site produces AT THAT SAME SITE (see the
   !   zero-separation branch of residualQ in elecStat.f90). Several of the
   !   same-site interactions listed below receive half of their weight from
   !   it: the residual valence charge interacting with itself, with the
   !   neutralized valence charge, with the core, and with the nucleus.

   ! The expanded formula looks like (using a <||> term #comment form):
   ! E = <TOTAL+NUC|nonlocal_neut|NEUT_T> # Neut part of e- --> other sites
   !   + <TOTAL+NUC|nonlocal_res|RES> # Residual part of e- --> other sites
   !   + <VALE|local_neut|NEUT_V> # Neut part of vale e- --> local site vale
   !   + <VALE|local_neut|CORE> # Neut core e- --> local site vale
   !   + <VALE|local_nuc|NUC> # Nuclei p --> local site vale
   !   + <NEUT_V|local_neut|CORE> # Neut core e- --> local site neut-ized vale
   !   + <NEUT_V|local_nuc|NUC> # Nuclei p --> local site neutralized vale
   elecStatEnergy = sum( &
         & 0.5_double * (charges%total(:) + charges%nuclear(:)) * & ! TOT+NUC
         & (elecStat%neutralOtherSites(:) + & ! NEUT_T (non-local)
         & elecStat%residual(:)) & ! + RES (non-local)
         & + 0.5_double * charges%valence(:) * & ! VALE, next: NEUT_V, CORE, NUC
         & (elecStat%valenceSameSite(:) + elecStat%coreSameSite(:) + &
         & elecStat%nucleusSameSite(:)) & ! all three local
         & + 0.5_double * &
         & (charges%valence(:) - charges%residualByTerm(:)) * & ! NEUT_V
         & (elecStat%coreSameSite(:) + elecStat%nucleusSameSite(:))) ! CORE+NUC

   ! Interpretation follows: The electrostatic energy is a sum of different
   !   components where each component represents the response of some part of
   !   the total charge to the potential created by some other part of the
   !   total charge (where "total" includes nuclear and electronic parts).
   ! The "first level parts" are the nuclei and the electrons.
   ! The "second level parts" are the core and valence electrons.
   ! The "third level parts" are the valence electrons that (with the help of
   !   the core electrons) would exactly cancel out the nuclear charges and
   !   the residual valence electrons representing the bit of valence charge
   !   that "goes beyond" the isolated atom neutral condition.
   ! The interactions take the form of "local" and "nonlocal". Essentially, we
   !   need to have certain parts (nuclei, core, neutral vale, residual vale)
   !   interact with other parts in a local and nonlocal way *excluding*
   !   and self interactions. Note that non-local means that charge centered
   !   on one site experiences a potential due to charges on other sites and
   !   that local refers to charge centered on one site experiencing a
   !   potential due to charges on the same site (just not with itself
   !   obviously).
   ! To get the useful electrostatic energy, we need to get the energy of the
   !   nuclei, core, neutral valence, and non-neutral (regular) valence in the
   !   potentials created by certain charge distributions. The charge "feeling"
   !   a potential is on the "left" and the charge creating a potential is on
   !   the "right" of the above set of terms in <||> format. All terms are
   !   detailed below.
   ! NUC in the potential due to ANYTHING
   !   nuclear-nonlocal_nuclear : The first term includes a NUC on the left
   !        and a NEUT_T on the right. The nonlocal operator pairs every
   !        Gaussian of NEUT_T with a point charge of equal size and opposite
   !        sign at its centre, and for a neutralized charge those point
   !        charges add up to the nucleus of that site. INCLUDED: it is fixed
   !        during the self-consistent cycle but depends on the structure.
   !   nuclear-local_nuclear: NOT INCLUDED SELF INTERACTION
   !   nuclear-nonlocal_core : The first term includes a NUC on the left and a
   !        NEUT_T on the right which itself includes the CORE and neutralized
   !        valence (NEUT_V). The operator is nonlocal. INCLUDED: it is fixed
   !        during the self-consistent cycle but depends on the structure.
   !   nuclear-local_core : NOT INCLUDED. The same for every structure.
   !   nuclear-nonlocal_neut_vale : The first term includes a NUC on the left
   !        and a NEUT_T on the right which itself includes the neutral
   !        valence. The operator is nonlocal.
   !   nuclear-nonlocal_res_vale : The second term includes a NUC on the left
   !        and a RES on the right. The operator is nonlocal.
   ! CORE in the potential due to ANYTHING
   !   core-nonlocal_core : The first term includes a TOTAL on the left which
   !        itself includes the core and a NEUT_T on the right which itself
   !        includes the CORE. The operator is nonlocal. INCLUDED: it is fixed
   !        during the self-consistent cycle but depends on the structure.
   !   core-local_core : NOT INCLUDED. The same for every structure.
   !   core-nonlocal_neut_vale : The first term includes a TOTAL on the left
   !        which itself includes the CORE and a NEUT_T on the right which
   !        itself includes the neutral valence NEUT_V. The operator is
   !        nonlocal.
   !   core-nonlocal_res_vale : The second term includes a TOTAL on the left
   !        which itself includes the CORE and a RES on the right. The operator
   !        is nonlocal.
   !   core-local_neut_vale : The sixth term includes a NEUT_V on the left and a
   !        CORE on the right. The operator is local.
   !   core-local_res_vale : The fourth term includes VALE on the left which
   !        combines NEUT_V and RES and a CORE on the right. The operator is
   !        local.
   !   


   ! Correct for the difference between the actual and fitted valence charge
   !   integrated against the gaussian screened nucleus.

   elecStatEnergyDiff = elecStatEnergy
   elecStatEnergy = elecStatEnergy - &
         & sum(charges%valence(:) * elecStat%nucleiOtherSites(:)) + &
         & nucPotTrace(1) ! UP+DOWN or Total
   elecStatEnergyDiff = elecStatEnergyDiff - elecStatEnergy


   write (20,*) 'Difference between actual and fitted charge:', &
         & elecStatEnergyDiff
   call flush (20)

end subroutine sumElecStatEnergy


! STEP 5. Express the electrostatic potential as coefficients of the
!   potential's Gaussians.
!
! The six pieces of makeElecStatPot are integrals of the potential against
!   each Gaussian, not coefficients. They are combined into two sums (the
!   real-space pieces, and the reciprocal-space piece from the residual
!   charge) and each sum is turned into coefficients by solving with the
!   overlap matrix of the Gaussians: a least squares fit.
!
!! Reads:
!!    elecStat            Its six pieces, from makeElecStatPot.
!!    potAlphaOverlap     Overlap matrix of the potential's Gaussians.
!! Sets:
!!    elecStat%fittedRealSpace  Fitted coefficients of the real-space pieces.
!!    elecStat%fittedResidual   Fitted coefficients of the residual piece.
!! Allocates:
!!    those two (released by formOutputPot).
!! Releases:
!!    the six pieces of elecStat, which nothing reads after the fit.
!! Work space (allocated and released here):
!!    fitWork             The two right-hand sides given to the linear
!!                        solver and, on return, its two solutions.
!
! After this step the electrostatic potential that an electron feels is
!   elecStat%fittedRealSpace + elecStat%fittedResidual. tempOverlap serves
!   as work space (the solver destroys the matrix it is given).
subroutine fitElecStatPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Now, we compute the effective electrostatic potential that a given
   !   electron would feel for the current fitted charge distribution. This
   !   potential will be comprised of influences from other electrons divided
   !   into local and nonlocal contributions from core and valence electrons.
   !   The valence electrons are further subdivided into neutralized and
   !   residual contributions. The nuclei into local and nonlocal contributions
   !   as well. The nonlocal contributions are
   ! The local core contribution comes from elecStat%coreSameSite.
   ! The nonlocal core contribution comes from a portion of
   !   elecStat%neutralOtherSites.
   ! The nonlocal neutralized valence come from the other portion of
   !   elecStat%neutralOtherSites.
   ! The local neutralized valence comes from elecStat%valenceSameSite.
   ! The local nuclear contribution comes from elecStat%nucleusSameSite.
   ! The nonlocal nuclear contribution comes from elecStat%nucleiOtherSites.
   ! The residual valence part comes from elecStat%residual. (I am suspecting
   !   that this is done separately for numerical accuracy reasons.)

   ! Allocate the solver's work matrix: one column of right-hand sides for
   !   the real-space pieces together and one for the residual piece.
   allocate (fitWork (potDim,2))

   ! NOW, do a least squares fit for the potential with the overlap matrix.
   !   charge located on other sites. Thus: the sum of all the pieces but
   !   elecStat%nucleiOtherSites = Total electrostatic potential. If we then
   !   subtract the gaussian screened nuclear charge
   !   (elecStat%nucleiOtherSites) from the above sum we will obtain the
   !   electrostatic contribution to the potential needed for SCF calculations.
   ! The residual piece is kept out of the first sum and fitted by itself,
   !   in the second column.
   fitWork(:,1) = elecStat%neutralOtherSites(:) + &
         &        elecStat%valenceSameSite(:) + elecStat%coreSameSite(:) - &
         &        elecStat%nucleiOtherSites(:) + elecStat%nucleusSameSite(:)
   fitWork(:,2) = elecStat%residual(:)

   ! Copy the upper triangle of the potAlphaOverlap matrix to prevent its
   !   destruction.
   do i = 1, potDim
      tempOverlap(1:i,i) = potAlphaOverlap(1:i,i)
   enddo

   ! Solve with LAPACK dposvx
   call solveDPOSVX (potDim,2,tempOverlap,potDim,fitWork(:,:2),info)

   if (info /= 0) then
      write (20, *) 'Electrostatics dposvx failed. INFO= ', info
      stop
   endif

   ! Take the two solutions out of the work matrix under the names of what
   !   they are: lists of coefficients of the potential's Gaussians.
   allocate (elecStat%fittedRealSpace (potDim))
   allocate (elecStat%fittedResidual  (potDim))
   elecStat%fittedRealSpace(:) = fitWork(:,1)
   elecStat%fittedResidual(:)  = fitWork(:,2)

   ! Give back the work matrix and the six pieces. The pieces have done
   !   their two jobs (the electrostatic energy and this fit) and no later
   !   step reads them.
   deallocate (fitWork)
   deallocate (elecStat%neutralOtherSites)
   deallocate (elecStat%valenceSameSite)
   deallocate (elecStat%coreSameSite)
   deallocate (elecStat%nucleiOtherSites)
   deallocate (elecStat%nucleusSameSite)
   deallocate (elecStat%residual)

end subroutine fitElecStatPot


! STEP 6. Compute the exchange-correlation potential and energy density and
!   express them as coefficients of the potential's Gaussians.
!
! Unlike the electrostatic potential, the exchange-correlation potential is
!   not a linear function of the charge: at each point of space it is a
!   function (the "functional" chosen by xcCode) of the charge density at
!   that point. So it has to be evaluated point by point. Before the SCF
!   cycle began, a mesh of points was laid down around every potential site,
!   and for each site the setup file holds the value of every potential
!   Gaussian at each point of its mesh (exchRhoOp) and the weight of each
!   point in an integral over the mesh (radialWeight). For each site in
!   turn this step
!
!!   (a) reads that site's mesh from the setup file,
!!   (b) forms the charge densities at the mesh points (formMeshDensities),
!!   (c) evaluates the functional at each point and adds the result, times
!!       the point's weight and each Gaussian's value there, to a running
!!       integral for each Gaussian (evaluateFunctionalOnMesh).
!
!   When every site is done the running integrals are turned into fitting
!   coefficients by solving with an overlap matrix, as in fitElecStatPot.
!
!! Reads:
!!    charges%total           Total electronic charge.
!!    charges%core            Core charge.
!!    charges%spinDifference  Spin difference (spin polarized only).
!!    xcCode, GGA, rel, spin   What kind of calculation this is.
!! Sets:
!!    exchCorr%potential    The exchange-correlation potential. In a
!!                          calculation that is not spin polarized it has
!!                          one column. In a spin polarized one, column 1
!!                          is the potential of a spin up electron and
!!                          column 2 that of a spin down electron.
!!    exchCorr%energyTotal  Energy for each electron, at the total density.
!!    exchCorr%energyCore   Energy for each electron, at the core density.
!! Work space (allocated and released here):
!!    exchCorrIntegrals   The same three, integrated against each potential
!!                        Gaussian over the meshes; what is fitted.
!!    fitWork             The right-hand sides given to the linear solver
!!                        and, on return, its solutions.
!! Allocates:
!!    exchCorrRho, exchCorrRhoCore, exchCorrRhoSpin   Densities on a mesh
!!                        (released by sumTotalEnergy).
!!    radialWeight, exchRhoOp   One site's mesh (released by
!!                        measureConvergence, which reads the meshes again).
!!    The members of exchCorr (released by formOutputPot).
!!    exchCorrOverlap     (released by sumTotalEnergy).
!!    The arrays of the Darwin correction, when rel == 1 (released by
!!                        formOutputPot and releaseUpdateArrays). They are
!!                        allocated here and used first by makeDarwinPot.
subroutine makeExchCorrPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Begin the exchange-correlation potential fitting

   ! The maxNumRayPoints was determined already in the access to the setup HDF5
   !   data.  Here we just copy the value from points(1).
   ! points comes from HDF5 and is an 8-byte integer; the explicit
   !   int() says the narrowing is intended rather than accidental.
   maxNumRayPoints = int(points(1))

   ! Allocate space to hold the charge used for computing the exchange
   !   correlation energy and potential (total and core), exchange
   !   correlation radial weights, potential Matrix Operator, and the
   !   resultant potential (and energy).
   ! If running GGA calculation space is allocated for the first and second
   !   derivatives of the exchange potential operator.
   if (GGA == 0) then
      numOpValues = 1
   else
      numOpValues = 10
   endif
   allocate (exchCorrRho     (numOpValues,maxNumRayPoints))
   allocate (exchCorrRhoCore (numOpValues,maxNumRayPoints))
   allocate (radialWeight    (maxNumRayPoints))
   allocate (exchRhoOp       (potDim,maxNumRayPoints,numOpValues))
   allocate (exchCorrIntegrals%potential   (potDim,spin))
   allocate (exchCorrIntegrals%energyTotal (potDim))
   allocate (exchCorrIntegrals%energyCore  (potDim))
   if (rel == 1) then
      allocate (darwinNucPot  (potDim))
      allocate (darwinCorePot (potDim))
      allocate (darwinValePot (potDim))
      allocate (darwinExchPot (potDim,spin))
      allocate (darwinPot     (potDim,spin))
      allocate (valeRhoSpin   (potDim))
      allocate (projectionMismatch (numPotTypes,spin))
      darwinNucPot(:)    = 0.0_double
      darwinCorePot(:)   = 0.0_double
      darwinValePot(:)   = 0.0_double
      darwinExchPot(:,:) = 0.0_double
      darwinPot(:,:)     = 0.0_double
      projectionMismatch(:,:) = 0.0_double
   endif

   if (spin == 1) then
      allocate (exchCorrRhoSpin (1,maxNumRayPoints))
   else
      allocate (exchCorrRhoSpin (4,maxNumRayPoints))
   endif



   ! Initialize the exchange-correlation potential accumulator
   exchCorrIntegrals%potential(:,:) = 0.0_double
   exchCorrIntegrals%energyTotal(:) = 0.0_double
   exchCorrIntegrals%energyCore(:)  = 0.0_double

   do i = 1, numPotSites
      currentType = potSites(i)%potTypeAssn

      ! Cycle to the next potential site if the covalent radius of the
      !   potential type for this site is too small.
      if (potTypes(currentType)%covalentRadius < smallThresh) cycle

      call h5dread_f (numPoints_did(i),H5T_NATIVE_INTEGER,&
            & numRayPoints,numPoints,hdferr)
      if (hdferr /= 0) stop 'Failed to read num ray points'

      call h5dread_f (radialWeight_did(i),H5T_NATIVE_DOUBLE,&
            & radialWeight(:),points,hdferr)
      if (hdferr /= 0) stop 'Failed to read radial weights'

      call h5dread_f (exchRhoOp_did(i),H5T_NATIVE_DOUBLE,&
            & exchRhoOp(:,:,:),potPoints,hdferr)
      if (hdferr /= 0) stop 'Failed to read exch rho operator'

      ! Form the charge densities at the points of this site's mesh.
      call formMeshDensities

      ! Evaluate the functional at those points and add this site's share
      !   to the running integrals in exchCorrIntegrals.
      call evaluateFunctionalOnMesh

   enddo ! i = 1, numPotSites

   ! Allocate space to hold the exchCorrOverlap
   allocate (exchCorrOverlap(potDim,potDim))

   ! Read the exchange correlation overlap.
   call h5dread_f (exchCorrOverlap_did,H5T_NATIVE_DOUBLE,&
         & exchCorrOverlap(:,:),potPot,hdferr)
   if (hdferr /= 0) stop 'Failed to read exch corr overlap'

   ! Put the running integrals side by side in the solver's work matrix, as
   !   its right-hand sides: first the potential of each spin direction,
   !   then the energy for each electron at the total density, then that at
   !   the core density. The integrals themselves are then finished with.
   allocate (fitWork (potDim,2+spin))
   do i = 1, spin
      fitWork(:,i) = exchCorrIntegrals%potential(:,i)
   enddo
   fitWork(:,1+spin) = exchCorrIntegrals%energyTotal(:)
   fitWork(:,2+spin) = exchCorrIntegrals%energyCore(:)
   deallocate (exchCorrIntegrals%potential)
   deallocate (exchCorrIntegrals%energyTotal)
   deallocate (exchCorrIntegrals%energyCore)

   ! Solve the linear set of equations with LAPACK
   call solveDPOSVX (potDim,2+spin,exchCorrOverlap,potDim,&
         & fitWork(:,:2+spin),info)

   if (info /= 0) then
      write (20, *) 'Exchange-correlation dposvx failed. INFO= ', info
      stop
   endif

   ! Take the solutions out of the work matrix under the names of what they
   !   are: lists of coefficients of the potential's Gaussians.
   allocate (exchCorr%potential   (potDim,spin))
   allocate (exchCorr%energyTotal (potDim))
   allocate (exchCorr%energyCore  (potDim))
   do i = 1, spin
      exchCorr%potential(:,i) = fitWork(:,i)
   enddo
   exchCorr%energyTotal(:) = fitWork(:,1+spin)
   exchCorr%energyCore(:)  = fitWork(:,2+spin)
   deallocate (fitWork)

end subroutine makeExchCorrPot


! Part of STEP 6, called once for each potential site: form the charge
!   densities at the points of the mesh that makeExchCorrPot has just read.
!
! A fitted charge is a list of coefficients of the potential's Gaussians.
!   Its density at a point is therefore the sum, over the Gaussians, of
!   (coefficient) times (value of that Gaussian at the point), and the
!   values are what exchRhoOp(:,point,1) holds. Three densities are formed
!   at every point: the total, the core alone (its exchange-correlation
!   energy is subtracted later, in sumTotalEnergy), and in a spin polarized
!   calculation the spin difference. A fit can dip slightly below zero where
!   the true density is tiny; such values are set to zero, and a spin
!   difference larger than the total density is cut back.
!
! A functional that uses the gradient of the density (GGA == 1) also needs
!   derivatives of each density, built in the same way from the derivatives
!   of the Gaussians that exchRhoOp(:,point,2) to (:,point,10) hold.
!
!! Reads:
!!    exchRhoOp           Every Gaussian (and its derivatives) at each point
!!                        of the current site's mesh.
!!    numRayPoints        Number of points in the current site's mesh.
!!    charges%total, core, spinDifference   Total, core and spin difference
!!                        charges.
!! Sets, for each point j of the mesh:
!!    exchCorrRho(1,j)        Total density.
!!    exchCorrRhoCore(1,j)    Core density.
!!    exchCorrRhoSpin(1,j)    Spin difference density.
!!    Rows 2 and above of the three arrays   Derivatives (GGA == 1 only).
subroutine formMeshDensities

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: j

   ! The exchange correlation matrix times the charge vector produces the
   !   the real space charge
   do j = 1, numRayPoints
      coreSum  = sum(exchRhoOp(:potDim,j,1) * charges%core(:potDim))
      totalSum = sum(exchRhoOp(:potDim,j,1) * charges%total(:potDim))

      if (coreSum < 0.0_double) then
         coreSum = 0.0_double
      endif
      exchCorrRhoCore (1,j) = coreSum

      if (totalSum < 0.0_double) then
         totalSum = 0.0_double
      endif
      exchCorrRho (1,j) = totalSum

      if (spin == 2) then
         spinDiffSum = sum(exchRhoOp(:potDim,j,1) * &
               & charges%spinDifference(:potDim))
         if (abs(spinDiffSum) > totalSum) then
            spinDiffSum = sign(totalSum,spinDiffSum)/10.0_double
         endif
         exchCorrRhoSpin(1,j) = spinDiffSum  ! Valence spin difference
      else
         exchCorrRhoSpin(1,j) = 0.0_double
      endif

      if (GGA == 1) then
         SX = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,2) * &
               & charges%total(:potDim))
         SY = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,3) * &
               & charges%total(:potDim))
         SZ = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,4) * &
               & charges%total(:potDim))
         SXX = sum(4.0_double * exchRhoOp(:potDim,j,5) &
               & - 2.0_double * exchRhoOp(:potDim,j,1) * &
               & charges%total(:potDim))
         SXY = sum(4.0_double * exchRhoOp(:potDim,j,6))
         SXZ = sum(4.0_double * exchRhoOp(:potDim,j,7))
         SYY = sum(4.0_double * exchRhoOp(:potDim,j,8) &
               &- 2.0_double * exchRhoOp(:potDim,j,1) * &
               & charges%total(:potDim))
         SYZ = sum(4.0_double * exchRhoOp(:potDim,j,9))
         SZZ = sum(4.0_double * exchRhoOp(:potDim,j,10) &
               &- 2.0_double * exchRhoOp(:potDim,j,1) * &
               & charges%total(:potDim))


         SXC = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,2) * &
               & charges%core(:potDim))
         SYC = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,3) * &
               & charges%core(:potDim))
         SZC = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,4) * &
               & charges%core(:potDim))
         SXXC = sum(4.0_double * exchRhoOp(:potDim,j,5) &
               & - 2.0_double * exchRhoOp(:potDim,j,1) * &
               & charges%core(:potDim))
         SXYC = sum(4.0_double * exchRhoOp(:potDim,j,6))
         SXZC = sum(4.0_double * exchRhoOp(:potDim,j,7))
         SYYC = sum(4.0_double * exchRhoOp(:potDim,j,8) &
               &- 2.0_double * exchRhoOp(:potDim,j,1) * &
               & charges%core(:potDim))
         SYZC = sum(4.0_double * exchRhoOp(:potDim,j,9))
         SZZC = sum(4.0_double * exchRhoOp(:potDim,j,10) &
               &- 2.0_double * exchRhoOp(:potDim,j,1) * &
               & charges%core(:potDim))

         if (spin == 2) then
            SXS = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,2) * &
                  & charges%spinDifference(:potDim))
            SYS = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,3) * &
                  & charges%spinDifference(:potDim))
            SZS = -1.0_double * sum(2.0_double * exchRhoOp(:potDim,j,4) * &
                  & charges%spinDifference(:potDim))
         endif
      endif

      if (GGA == 1) then
         if (SXC < smallThresh) then
            SXC = smallThresh
         endif
         if (SYC < smallThresh) then
            SYC = smallThresh
         endif
         if (SZC < smallThresh) then
            SZC = smallThresh
         endif
         ! The spin-difference sums SXS/SYS/SZS are assigned and
         !   consumed only when spin == 2, so their clamp carries
         !   the same guard.
         if (spin == 2) then
            if (SXS < smallThresh) then
               SXS = smallThresh
            endif
            if (SYS < smallThresh) then
               SYS = smallThresh
            endif
            if (SZS < smallThresh) then
               SZS = smallThresh
            endif
         endif
      endif

      ! Note that the indexing scheme has changed from the one used
      ! in exchRhoOp(:,:,10) in order to incorporate coreSum and spinDiffSum
      if (GGA == 1) then
         exchCorrRho (2,j) = SX
         exchCorrRho (3,j) = SY
         exchCorrRho (4,j) = SZ
         exchCorrRho (5,j) = SXX
         exchCorrRho (6,j) = SXY
         exchCorrRho (7,j) = SXZ
         exchCorrRho (8,j) = SYY
         exchCorrRho (9,j) = SYZ
         exchCorrRho (10,j) = SZZ

         exchCorrRhoCore (2,j) = SXC
         exchCorrRhoCore (3,j) = SYC
         exchCorrRhoCore (4,j) = SZC
         exchCorrRhoCore (5,j) = SXXC
         exchCorrRhoCore (6,j) = SXYC
         exchCorrRhoCore (7,j) = SXZC
         exchCorrRhoCore (8,j) = SYYC
         exchCorrRhoCore (9,j) = SYZC
         exchCorrRhoCore (10,j) = SZZC
         if (spin == 2) then
            exchCorrRhoSpin (2,j) = SXS
            exchCorrRhoSpin (3,j) = SYS
            exchCorrRhoSpin (4,j) = SZS
         endif
      endif
   enddo ! j = 1, numRayPoints

end subroutine formMeshDensities


! Part of STEP 6, called once for each potential site after
!   formMeshDensities: evaluate the exchange-correlation functional at every
!   point of the site's mesh and add the site's share to the integrals that
!   makeExchCorrPot is building.
!
! xcCode says which functional the calculation uses (the list is just below)
!   and each functional has its own branch. Every branch does the same two
!   things at each mesh point j. First it asks the functional for the
!   potential and for the energy of each electron at the total density, and
!   for the energy of each electron at the core density alone; the answers
!   are put in currentExchCorrPot. Then it adds each answer, multiplied by
!   the weight of the point and by the value of every potential Gaussian at
!   the point, to the matching member of exchCorrIntegrals. Summed over all
!   points of all sites, a member of exchCorrIntegrals becomes the integral
!   of that quantity against each Gaussian, which is what the fit that
!   closes makeExchCorrPot needs. What the members hold is listed at the
!   head of the module O_SCFData.
!
! Which place of currentExchCorrPot holds which answer depends on whether
!   the functional is one for a spin polarized calculation. Without spin
!   polarization: (1) the potential, (2) the energy at the total density,
!   (3) the energy at the core density. With it: (1) the potential of a
!   spin up electron, (2) that of a spin down electron, (3) and (4) the two
!   energies. The spin of a calculation is fixed by its functional (both
!   are taken from one row of the table of functionals, in O_Potential),
!   so a branch without spin always finds exchCorrIntegrals%potential with
!   one column and a branch with spin always finds it with two.
!
!! Reads:
!!    exchCorrRho, exchCorrRhoCore, exchCorrRhoSpin   The densities at the
!!                        mesh points, from formMeshDensities.
!!    radialWeight        Weight of each mesh point in an integral.
!!    exchRhoOp(:,j,1)    Value of every potential Gaussian at point j.
!!    xcCode              Which functional to use.
!! Sets:
!!    exchCorrIntegrals   Running integrals (added to, never reset here).
!!    currentExchCorrPot  Work space: the functional's answers at one point.
subroutine evaluateFunctionalOnMesh

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: j

   ! Define the exchange correlation functions
   ! 100 = Wigner LDA
   ! 101 = Ceperley-Alder LDA
   ! 102 = Hedin-Lundqvist LDA
   ! 150 = Ceperley-Alder LSDA
   ! 151 = von Barth-Hedin LSDA
   ! 152 = Unknown LSDA
   ! 200 = PBE96 (Perdew, Burke, and Enzerhof) GGA
   ! 300 = Scalar relativistic Wigner LDA
   ! 301 = Scalar relativistic Ceperley-Alder LDA
   ! 302 = Scalar relativistic Hedin-Lundqvist LDA
   ! 350 = Scalar relativistic Ceperley-Alder LSDA
   ! 351 = Scalar relativistic von Barth-Hedin LSDA
   ! 352 = Scalar relativistic unknown LSDA
   ! 400 = Scalar relativistic PBE96 GGA

   if ((xcCode == 100) .or. (xcCode == 300)) then
         ! Wigner Exchange-Correlation (LDA). This functional is
         !   defined for equal spin populations only, so it is called
         !   with a spin difference of zero and the potential of a
         !   spin-up electron (which equals that of a spin-down one)
         !   is THE potential. The results go where the three
         !   accumulations below expect them: (1) the potential and (2)
         !   the energy for each electron at the total density, (3)
         !   the energy for each electron at the core density.
         do j = 1, numRayPoints
            call wigner (exchCorrRho(1,j), 0.0_double, &
                  & currentExchCorrPot(2), currentExchCorrPot(1), &
                  & unusedPotDown)
            ! The core density is given a spin difference of zero
            !   because the core electrons are taken to have none.
            call wigner (exchCorrRhoCore(1,j), 0.0_double, &
                  & currentExchCorrPot(3), unusedPotUp, unusedPotDown)
            exchCorrIntegrals%potential(:,1) = &
                  & exchCorrIntegrals%potential(:,1) + &
                  & radialWeight(j) * currentExchCorrPot(1) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyTotal(:) = &
                  & exchCorrIntegrals%energyTotal(:) + &
                  & radialWeight(j) * currentExchCorrPot(2) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyCore(:) = &
                  & exchCorrIntegrals%energyCore(:) + &
                  & radialWeight(j) * currentExchCorrPot(3) * &
                  & exchRhoOp(:potDim,j,1)
         enddo
   elseif ((xcCode == 101) .or. (xcCode == 301)) then
         ! Ceperley and Alder Exchange-Correlation (LDA). The density
         !   has no spin difference here, so the functional is called
         !   with a spin difference of zero and the potential of a
         !   spin-up electron (which then equals that of a spin-down
         !   one) is THE potential. The results go where the three
         !   accumulations below expect them: (1) the potential and (2)
         !   the energy for each electron at the total density, (3)
         !   the energy for each electron at the core density.
         do j = 1, numRayPoints
            call ceperleyAlder (exchCorrRho(1,j), 0.0_double, &
                  & currentExchCorrPot(2), currentExchCorrPot(1), &
                  & unusedPotDown)
            ! The core density is given a spin difference of zero
            !   because the core electrons are taken to have none.
            call ceperleyAlder (exchCorrRhoCore(1,j), 0.0_double, &
                  & currentExchCorrPot(3), unusedPotUp, unusedPotDown)
            exchCorrIntegrals%potential(:,1) = &
                  & exchCorrIntegrals%potential(:,1) + &
                  & radialWeight(j) * currentExchCorrPot(1) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyTotal(:) = &
                  & exchCorrIntegrals%energyTotal(:) + &
                  & radialWeight(j) * currentExchCorrPot(2) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyCore(:) = &
                  & exchCorrIntegrals%energyCore(:) + &
                  & radialWeight(j) * currentExchCorrPot(3) * &
                  & exchRhoOp(:potDim,j,1)
         enddo
   elseif ((xcCode == 102) .or. (xcCode == 302)) then
         ! Hedin and Lundqvist Exchange-Correlation (LDA). Defined for
         !   equal spin populations only, and called as the Wigner
         !   functional is above: (1) the potential and (2) the energy
         !   for each electron at the total density, (3) the energy
         !   for each electron at the core density.
         do j = 1, numRayPoints
            call hedinLundqvist (exchCorrRho(1,j), 0.0_double, &
                  & currentExchCorrPot(2), currentExchCorrPot(1), &
                  & unusedPotDown)
            ! The core density is given a spin difference of zero
            !   because the core electrons are taken to have none.
            call hedinLundqvist (exchCorrRhoCore(1,j), 0.0_double, &
                  & currentExchCorrPot(3), unusedPotUp, unusedPotDown)
            exchCorrIntegrals%potential(:,1) = &
                  & exchCorrIntegrals%potential(:,1) + &
                  & radialWeight(j) * currentExchCorrPot(1) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyTotal(:) = &
                  & exchCorrIntegrals%energyTotal(:) + &
                  & radialWeight(j) * currentExchCorrPot(2) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyCore(:) = &
                  & exchCorrIntegrals%energyCore(:) + &
                  & radialWeight(j) * currentExchCorrPot(3) * &
                  & exchRhoOp(:potDim,j,1)
         enddo
   elseif ((xcCode == 150) .or. (xcCode == 350)) then
         ! Ceperley and Alder Exchange-Correlation (LSDA). The results
         !   go where the four accumulations below expect them: (1)
         !   the potential of a spin-up electron, (2) that of a
         !   spin-down electron, (3) the energy for each electron at
         !   the total density, (4) the energy for each electron at
         !   the core density.
         do j = 1, numRayPoints
            call ceperleyAlder (exchCorrRho(1,j), exchCorrRhoSpin(1,j), &
                  & currentExchCorrPot(3), currentExchCorrPot(1), &
                  & currentExchCorrPot(2))
            ! The core density is given a spin difference of zero
            !   because the core electrons are taken to have none.
            call ceperleyAlder (exchCorrRhoCore(1,j), 0.0_double, &
                  & currentExchCorrPot(4), unusedPotUp, unusedPotDown)
            exchCorrIntegrals%potential(:,1) = &
                  & exchCorrIntegrals%potential(:,1) + &
                  & radialWeight(j) * currentExchCorrPot(1) * &
                  & exchRhoOp(:,j,1)
            exchCorrIntegrals%potential(:,2) = &
                  & exchCorrIntegrals%potential(:,2) + &
                  & radialWeight(j) * currentExchCorrPot(2) * &
                  & exchRhoOp(:,j,1)
            exchCorrIntegrals%energyTotal(:) = &
                  & exchCorrIntegrals%energyTotal(:) + &
                  & radialWeight(j) * currentExchCorrPot(3) * &
                  & exchRhoOp(:,j,1)
            exchCorrIntegrals%energyCore(:) = &
                  & exchCorrIntegrals%energyCore(:) + &
                  & radialWeight(j) * currentExchCorrPot(4) * &
                  & exchRhoOp(:,j,1)
         enddo

   elseif ((xcCode == 151) .or. (xcCode == 351)) then
         ! von Barth and Hedin Exchange-Correlation (LSDA)
         do j = 1, numRayPoints
            call vonBarthHedin(exchCorrRho(1,j),exchCorrRhoSpin(1,j),&
                  & exchCorrRhoCore(1,j),currentExchCorrPot(:))
            exchCorrIntegrals%potential(:,1) = &
                  & exchCorrIntegrals%potential(:,1) + &
                  & radialWeight(j) * currentExchCorrPot(1) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%potential(:,2) = &
                  & exchCorrIntegrals%potential(:,2) + &
                  & radialWeight(j) * currentExchCorrPot(2) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyTotal(:) = &
                  & exchCorrIntegrals%energyTotal(:) + &
                  & radialWeight(j) * currentExchCorrPot(3) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyCore(:) = &
                  & exchCorrIntegrals%energyCore(:) + &
                  & radialWeight(j) * currentExchCorrPot(4) * &
                  & exchRhoOp(:potDim,j,1)
         enddo
   elseif ((xcCode == 152) .or. (xcCode == 352)) then
         ! Old SPmain.for Exchange Correlation (LSDA) (Should be like the
         !   von barth and Hedin above.)
         do j = 1, numRayPoints
            call oldEXCORR(exchCorrRho(1,j),exchCorrRhoSpin(1,j),&
                  & exchCorrRhoCore(1,j),currentExchCorrPot(:))
            exchCorrIntegrals%potential(:,1) = &
                  & exchCorrIntegrals%potential(:,1) + &
                  & radialWeight(j) * currentExchCorrPot(1) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%potential(:,2) = &
                  & exchCorrIntegrals%potential(:,2) + &
                  & radialWeight(j) * currentExchCorrPot(2) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyTotal(:) = &
                  & exchCorrIntegrals%energyTotal(:) + &
                  & radialWeight(j) * currentExchCorrPot(3) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyCore(:) = &
                  & exchCorrIntegrals%energyCore(:) + &
                  & radialWeight(j) * currentExchCorrPot(4) * &
                  & exchRhoOp(:potDim,j,1)
         enddo
   elseif ((xcCode == 200) .or. (xcCode == 400)) then
         ! PBE96 (Perdew, Burke, and Enzerhof), should be like
         ! GGA in old ggamain.for
         do j = 1, numRayPoints

            call pbe96(exchCorrRho(1,j),exchCorrRho(2,j), &
               & exchCorrRho(3,j),exchCorrRho(4,j), &
               & exchCorrRho(5,j),exchCorrRho(6,j),exchCorrRho(7,j),&
               & exchCorrRho(8,j), &
               & exchCorrRho(9,j),exchCorrRho(10,j),currentExchCorrPot(1:2))
            call pbe96(exchCorrRhoCore(1,j),exchCorrRhoCore(2,j), &
               & exchCorrRhoCore(3,j),exchCorrRhoCore(4,j), &
               & exchCorrRhoCore(5,j),exchCorrRhoCore(6,j), &
               & exchCorrRhoCore(7,j),exchCorrRhoCore(8,j), &
               & exchCorrRhoCore(9,j),exchCorrRho(10,j), &
               & currentExchCorrPot(3:4))
            exchCorrIntegrals%potential(:,1) = &
               & exchCorrIntegrals%potential(:,1) + &
               & radialWeight(j) * currentExchCorrPot(1) * &
               & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyTotal(:) = &
               & exchCorrIntegrals%energyTotal(:) + &
               & radialWeight(j) * currentExchCorrPot(2) * &
               & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyCore(:) = &
               & exchCorrIntegrals%energyCore(:) + &
               & radialWeight(j) * currentExchCorrPot(4) * &
               & exchRhoOp(:potDim,j,1)
         enddo
   endif

end subroutine evaluateFunctionalOnMesh


! STEP 7. Compute the Darwin correction to the potential. This is one of the
!   two corrections of a scalar relativistic calculation (the other, the
!   mass-velocity correction, is a correction to the kinetic energy and is
!   made elsewhere). The whole body is skipped unless rel == 1.
!
! The comment at the start of the body gives the formula and explains the
!   four parts of the correction. Each part is a list of coefficients of the
!   potential's Gaussians, so that the correction can simply be added to the
!   potential (which formOutputPot does).
!
!! Reads:
!!    charges%valence     Valence charge.
!!    charges%core        Core charge.
!!    exchCorr%potential  Fitted exchange-correlation potential of
!!                        each spin direction.
!!    potAlphas, potTypes Exponents of the Gaussians; the nuclear charge and
!!                        the range of potential terms of each type.
!!    elecStat%fittedRealSpace, fittedResidual   Only for the "trace" output,
!!                        which prints
!!                        the potential that is being corrected.
!! Sets:
!!    darwinNucPot        The part from the nuclei.
!!    darwinCorePot       The part from the core electrons.
!!    darwinValePot       The part from the valence electrons.
!!    darwinExchPot       The part from exchange-correlation, each spin.
!!    darwinPot           The sum of the four, each spin.
!!    projectionMismatch  A built-in check on the exchange-correlation
!!                        part, for each type and spin.
subroutine makeDarwinPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i, j

   ! At this point, the exchange correlation potential is known and if
   !   necessary, we can compute the Darwin correction associated with it.
   ! At the same time, we already know the fitted charge density and (of
   !   course) the Z number of each atom. Therefore, we have all the
   !   ingredients needed to compute the Darwin correction at this time.
   !
   ! The Darwin term of the scalar relativistic Hamiltonian is
   !
   !!   +(alpha^2/8) * Laplacian of (the potential energy of an electron)
   !
   !   and the potential energy has three sources: the nuclei, the
   !   electrostatic repulsion of all the electrons, and exchange-correlation.
   !   The O_Darwin module does the arithmetic for ONE potential type at a
   !   time and explains each part; here we only hand it each type's own
   !   stretch of the potential terms and collect what it returns.
   !
   ! Three things to notice (DESIGN 16.5 and 16.6):
   !   (1) The electrostatic part is built in two pieces, one from the core
   !       density (charges%core) and one from the valence density
   !       (charges%valence), only because the total energy below counts the
   !       two differently. The potential receives both in full.
   !   (2) Both of those densities are the densities of BOTH spin directions
   !       together, in a spin polarized calculation too. The electrostatic
   !       potential that an electron feels does not depend on its own spin,
   !       so each spin direction gets the whole nuclear part and the whole
   !       electrostatic part. Nothing is halved, and the spin difference
   !       (charges%spinDifference) is not used.
   !   (3) Only the exchange-correlation part differs between the two spin
   !       directions, and each is computed from its own potential:
   !       exchCorr%potential(:,1) for spin up and exchCorr%potential(:,2)
   !       for spin down.
   if (rel == 1) then
      do i = 1, numPotTypes

         ! Locate the stretch of potential terms that belongs to this type.
         firstTerm    = potTypes(i)%cumulAlphaSum + 1
         lastTerm     = potTypes(i)%cumulAlphaSum + potTypes(i)%numAlphas
         numTypeTerms = potTypes(i)%numAlphas

         ! The nuclear part. The charge passed is that of ONE nucleus of this
         !   type, because the coefficients describe one site.
         call darwinNuclearPart (numTypeTerms, &
               & potAlphas(firstTerm:lastTerm), potTypes(i)%nucCharge, &
               & darwinNucPot(firstTerm:lastTerm))

         ! The electrostatic part from the core electrons.
         call darwinCoulombPart (numTypeTerms, &
               & charges%core(firstTerm:lastTerm), &
               & darwinCorePot(firstTerm:lastTerm))

         ! The electrostatic part from the valence electrons.
         call darwinCoulombPart (numTypeTerms, &
               & charges%valence(firstTerm:lastTerm), &
               & darwinValePot(firstTerm:lastTerm))

         ! The exchange-correlation part of each spin direction.
         do j = 1, spin
            call darwinExchCorrPart (numTypeTerms, &
                  & potAlphas(firstTerm:lastTerm), &
                  & exchCorr%potential(firstTerm:lastTerm,j), &
                  & darwinExchPot(firstTerm:lastTerm,j), &
                  & projectionMismatch(i,j), info)

            if (info /= 0) then
               write (20,*) 'Darwin exchange-correlation dposvx failed.'
               write (20,*) 'Potential type = ', i, ' Spin = ', j
               write (20,*) 'Iteration = ', currIteration, ' INFO = ', info
               stop
            endif
         enddo
      enddo

      ! Add the four parts to make the complete correction for each spin.
      do j = 1, spin
         darwinPot(:,j) = darwinNucPot(:) + darwinCorePot(:) &
               & + darwinValePot(:) + darwinExchPot(:,j)
      enddo

      ! Report the built-in check on the exchange-correlation part: the
      !   largest value over every potential type and spin direction, and
      !   where it occurred. This number is reported and not acted on. If a
      !   relativistic result is ever in doubt it is the first thing to look
      !   at (the head of darwinExchCorrPart in O_Darwin says how to read it).
      largestMismatch = -1.0_double
      mismatchType = 0
      mismatchSpin = 0
      do i = 1, numPotTypes
         do j = 1, spin
            if (projectionMismatch(i,j) > largestMismatch) then
               largestMismatch = projectionMismatch(i,j)
               mismatchType = i
               mismatchSpin = j
            endif
         enddo
      enddo
      write (20,fmt="(a38,e12.4,a7,i5,a7,i2,a1)") &
            & 'Darwin exch-corr projection mismatch: ', largestMismatch, &
            & '  (type', mismatchType, ', spin ', mismatchSpin, ')'

      ! On request ("trace"), tabulate for every potential type each part of
      !   the correction, their sum, and the potential that is being
      !   corrected, at a short list of distances from a site of that type.
      !   This is the view to use when an element is run for the first time:
      !   the correction should look like a small addition to the potential
      !   everywhere except right at the nucleus.
      if (isVerbose(VERB_TRACE)) then
         do i = 1, numPotTypes
            firstTerm    = potTypes(i)%cumulAlphaSum + 1
            lastTerm     = potTypes(i)%cumulAlphaSum + potTypes(i)%numAlphas
            numTypeTerms = potTypes(i)%numAlphas
            do j = 1, spin
               write (20,fmt="(a37,i5,a11,a3,a8,i2)") &
                     & 'Darwin correction for potential type ', i, &
                     & '  element: ', potTypes(i)%elementName, &
                     & '  spin: ', j
               write (20,fmt="(a12,6a15)") 'Radius(Bohr)', 'Nuclear', &
                     & 'CoreCoulomb', 'ValeCoulomb', 'ExchCorr', 'Sum', &
                     & 'Potential'
               do radiusIndex = 1, size(traceRadii)
                  traceValues(1) = traceRadii(radiusIndex)
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & darwinNucPot(firstTerm:lastTerm), &
                        & traceRadii(radiusIndex), traceValues(2))
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & darwinCorePot(firstTerm:lastTerm), &
                        & traceRadii(radiusIndex), traceValues(3))
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & darwinValePot(firstTerm:lastTerm), &
                        & traceRadii(radiusIndex), traceValues(4))
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & darwinExchPot(firstTerm:lastTerm,j), &
                        & traceRadii(radiusIndex), traceValues(5))
                  traceValues(6) = sum(traceValues(2:5))
                  call evaluateGaussianSum (numTypeTerms, &
                        & potAlphas(firstTerm:lastTerm), &
                        & elecStat%fittedRealSpace(firstTerm:lastTerm) &
                        & + elecStat%fittedResidual(firstTerm:lastTerm) &
                        & + exchCorr%potential(firstTerm:lastTerm,j), &
                        & traceRadii(radiusIndex), traceValues(7))
                  write (20,fmt="(e12.4,6e15.6)") traceValues(:)
               enddo
            enddo
         enddo
      endif
   endif

end subroutine makeDarwinPot


! STEP 8. Compute the remaining energies and the total energy.
!
! The total energy of the iteration is the sum of the kinetic energy, the
!   electrostatic energy (already found by sumElecStatEnergy) and the
!   exchange-correlation energy, plus in a scalar relativistic calculation
!   the mass-velocity and Darwin energies. The kinetic and mass-velocity
!   energies were found from the wave functions by makeValenceRho and are
!   only copied here. The exchange-correlation energy is the fitted energy
!   for each electron integrated against the total charge, less the same
!   for the core charge alone, which leaves the energy of the valence
!   electrons. For a spin polarized calculation each energy is also divided
!   between the two spin directions.
!
!! Reads:
!!    exchCorr%energyTotal, energyCore   Fitted energy for each electron,
!!                        at the total and at the core density.
!!    potAlphaOverlap     Overlap matrix of the potential's Gaussians.
!!    charges%total, core, spinDifference   Total, core and spin difference
!!                        charges.
!!    kineticEnergyTrace, massVelocityTrace   From the wave functions.
!!    potRho              Valence charge integrated against each Gaussian
!!                        (for the Darwin energy).
!!    darwinNucPot, darwinCorePot, darwinValePot, darwinExchPot
!!    elecStatEnergy      From sumElecStatEnergy.
!! Sets:
!!    exchCorrEnergy, kineticEnergy, massVelEnergy, darwinEnergy (and the
!!    four parts of the last), and for each spin direction
!!    exchCorrEnergySpin, kineticEnergySpin, massVelEnergySpin,
!!    darwinEnergySpin, totalEnergySpin.
!!    totalEnergy         The argument of makeSCFPot: the result that the
!!                        SCF cycle receives.
!! Releases:
!!    exchCorrRho, exchCorrRhoCore, exchCorrRhoSpin, exchCorrOverlap.
!!    None of them is used in this step; they were last used by
!!    makeExchCorrPot and are released here, once the energy is known.
!
! A positive total energy cannot be right, so the program stops if it finds
!   one.
subroutine sumTotalEnergy

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Calculate the total exchange correlation energy minus the core exchange
   !   correlation energy to get the valence exchange correlation energy.
   exchCorrEnergy = 0.0_double
   do i = 1, potDim
      exchCorrEnergy = exchCorrEnergy + &
         & sum(potAlphaOverlap(:,i)*exchCorr%energyTotal(:)) * &
         & charges%total(i) - &
         & sum(potAlphaOverlap(:,i)*exchCorr%energyCore(:)) * charges%core(i)
   enddo

   ! Compute the spin dependent exchange correlation energy. Note that because
   !   charges%spinDifference is a charge spin difference the contribution of
   !   the core is identically zero. Therefore, nothing needs to be subtracted
   !   off.
   if (spin == 2) then
      exchCorrEnergyDiff = 0.0_double
      do i = 1, potDim
         exchCorrEnergyDiff = exchCorrEnergyDiff &
            & + sum(potAlphaOverlap(:,i)*exchCorr%energyTotal(:)) * &
            & charges%spinDifference(i)
      enddo

      ! Compute the up and then down contributions to the total exchange
      !   correlation energy. Up = (Total + Diff)/2; Down = (Total - Diff)/2
      exchCorrEnergySpin(1) = (exchCorrEnergy+exchCorrEnergyDiff) * 0.5_double
      exchCorrEnergySpin(2) = (exchCorrEnergy-exchCorrEnergyDiff) * 0.5_double
   endif


   ! Compute (copy) the kinetic energy and the spin polarized contributions to
   !   the kinetic energy.
   kineticEnergy = kineticEnergyTrace(1) ! UP + DOWN or TOTAL
   if (spin == 2) then
      kineticEnergySpin(1) = &
            & (kineticEnergyTrace(1) + kineticEnergyTrace(2)) * 0.5_double
      kineticEnergySpin(2) = &
            & (kineticEnergyTrace(1) - kineticEnergyTrace(2)) * 0.5_double
   endif

   ! If a scalar relativistic calculation is being performed, then compute
   !   (copy) the mass velocity energy and the spin polarized contributions
   !   to the mass velocity energy.
   if (rel == 1) then
      massVelEnergy = massVelocityTrace(1) ! UP + DOWN or TOTAL
      if (spin == 2) then
         ! Total + Difference = Spin Up
         massVelEnergySpin(1) = &
               & (massVelocityTrace(1) + massVelocityTrace(2)) * 0.5_double
         ! Total - Difference = Spin Down
         massVelEnergySpin(2) = &
               & (massVelocityTrace(1) - massVelocityTrace(2)) * 0.5_double
      endif
   endif

   ! If a scalar relativistic calculation is being performed, then compute
   !   the Darwin energy: the valence electron density integrated against
   !   the Darwin correction to the potential (DESIGN 16.7).
   !
   ! The density used is potRho, NOT the fitted density in charges.
   !   potRho(j,1) is the valence density (the one built from the wave
   !   functions) integrated against potential Gaussian j, and potRho(j,2)
   !   is the same for the spin difference (up - down). The Hamiltonian
   !   meets the Darwin correction through exactly these integrals, so a sum
   !   of (coefficient * potRho) is the true expectation value of the
   !   correction.
   !
   ! Each part is counted by the rule that the electrostatic energy above
   !   already follows:
   !
   !!   Part of the correction     Produced by             Counted
   !!   -----------------------    --------------------    -------
   !!   nuclear                    the fixed nuclei        in full
   !!   electrostatic, core        the frozen core         in full
   !!   electrostatic, valence     the valence electrons   by HALF
   !!   exchange-correlation       (see below)             in full
   !
   !   A part of the potential that the valence electrons did not produce is
   !   counted in full. The part that they produced themselves is counted by
   !   half, because adding up "each valence electron times the potential
   !   from all the valence electrons" visits every pair of electrons twice.
   !   That factor of one half appears in the one line below and nowhere
   !   else. In particular it is NOT applied to darwinValePot itself, which
   !   entered the potential at full weight above.
   !
   ! The exchange-correlation part has no rule that is strictly right: the
   !   exchange-correlation energy is not a potential times a density, so
   !   the Darwin correction built from that potential inherits no energy
   !   formula. Potential times density is used as the estimate. In this one
   !   part the reported energy and the potential are therefore not an
   !   exactly matched pair (DESIGN 16.14). The part is small.
   if (rel == 1) then
      darwinNucEnergy  = sum(potRho(:,1) * darwinNucPot(:))
      darwinCoreEnergy = sum(potRho(:,1) * darwinCorePot(:))
      darwinValeEnergy = sum(potRho(:,1) * darwinValePot(:)) * 0.5_double

      if (spin == 1) then
         darwinExchEnergy = sum(potRho(:,1) * darwinExchPot(:,1))
      else
         ! (Total + Difference) / 2 = Spin Up
         valeRhoSpin(:)   = 0.5_double * (potRho(:,1) + potRho(:,2))
         darwinExchUp     = sum(valeRhoSpin(:) * darwinExchPot(:,1))
         ! (Total - Difference) / 2 = Spin Down
         valeRhoSpin(:)   = 0.5_double * (potRho(:,1) - potRho(:,2))
         darwinExchDown   = sum(valeRhoSpin(:) * darwinExchPot(:,2))
         darwinExchEnergy = darwinExchUp + darwinExchDown
      endif

      darwinEnergy = darwinNucEnergy + darwinCoreEnergy + darwinValeEnergy &
            & + darwinExchEnergy

      ! The energies kept for each spin direction follow the convention of
      !   the lines below for the electrostatic energy: every piece that does
      !   not depend on the spin is given to EACH direction in full. The two
      !   numbers therefore do not add up to darwinEnergy.
      if (spin == 2) then
         darwinEnergySpin(1) = darwinNucEnergy + darwinCoreEnergy &
               & + darwinValeEnergy + darwinExchUp
         darwinEnergySpin(2) = darwinNucEnergy + darwinCoreEnergy &
               & + darwinValeEnergy + darwinExchDown
      endif
   endif


   ! Calculate the total energy and the spin polarized contributions to the
   !   total energy for the non-relativistic and scalar relativistic cases.
   if (rel == 0) then
      totalEnergy = kineticEnergy + elecStatEnergy + exchCorrEnergy
      if (spin == 2) then
         ! Total + Difference = Spin Up
         totalEnergySpin(1) = kineticEnergySpin(1) + elecStatEnergy &
               & + exchCorrEnergySpin(1)
         ! Total - Difference = Spin Down
         totalEnergySpin(2) = kineticEnergySpin(2) + elecStatEnergy &
               & + exchCorrEnergySpin(2)
      endif
   else
      ! The mass velocity and Darwin energies are the two relativistic
      !   corrections. They have opposite signs and comparable size, so
      !   neither one means much without the other.
      totalEnergy = kineticEnergy + massVelEnergy + darwinEnergy + &
            & elecStatEnergy + exchCorrEnergy
      if (spin == 2) then
         ! Total + Difference = Spin Up
         totalEnergySpin(1) = kineticEnergySpin(1) + massVelEnergySpin(1) + &
               & darwinEnergySpin(1) + elecStatEnergy + exchCorrEnergySpin(1)
         ! Total - Difference = Spin Down
         totalEnergySpin(2) = kineticEnergySpin(2) + massVelEnergySpin(2) + &
               & darwinEnergySpin(2) + elecStatEnergy + exchCorrEnergySpin(2)
      endif
   endif

   if (totalEnergy > 0.0_double) then
      write (20,*) "Kinetic energy = ", kineticEnergy
      if (rel == 1) then
         write (20,*) "Mass velocity energy = ", massVelEnergy
         write (20,*) "Darwin energy = ", darwinEnergy
      endif
      write (20,*) "Electrostatic energy = ", elecStatEnergy
      write (20,*) "Exchange correlation energy = ", exchCorrEnergy
      write (20,*) "Total energy = ", totalEnergy
      write (20,*) "Total energy is positive!"
      write (20,*) "Your structure might have a serious problem. Aborting."
      stop
   endif


   ! Deallocate exchange correlation arrays now that the total energy is known.
   deallocate (exchCorrRho)
   deallocate (exchCorrRhoCore)
   deallocate (exchCorrRhoSpin)
   deallocate (exchCorrOverlap)

end subroutine sumTotalEnergy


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
!!    darwinPot           The Darwin correction (rel == 1 only).
!! Sets:
!!    usedPot             The used potential, for each spin.
!!    outputPot           The output potential, for each spin.
!!    potChange           outputPot - usedPot.
!! Allocates:
!!    usedPot, outputPot (released by releaseUpdateArrays) and potChange
!!    (released by measureConvergence).
!! Releases:
!!    the two fitted members of elecStat, exchCorr, and all the arrays of
!!    the Darwin correction
!!    except projectionMismatch, which writeIterationRecords still prints.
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
         outputPot(:,i) = outputPot(:,i) + darwinPot(:,i)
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
   deallocate (exchCorr%potential)
   deallocate (exchCorr%energyTotal)
   deallocate (exchCorr%energyCore)
   if (rel == 1) then
      deallocate (darwinNucPot)
      deallocate (darwinCorePot)
      deallocate (darwinValePot)
      deallocate (darwinExchPot)
      deallocate (darwinPot)
      deallocate (valeRhoSpin)
   endif

end subroutine formOutputPot


! STEP 10. Compute the magnetic moments. The whole body is skipped unless
!   the calculation is spin polarized (spin == 2).
!
! The magnetic moment is the number of spin up electrons less the number of
!   spin down electrons. With the spin difference of the charge expressed in
!   the potential's Gaussians it is the sum of (coefficient) times (integral
!   of the Gaussian), taken over the terms of one potential type for the
!   moment of a site of that type, and over all types times the number of
!   sites of each for the moment of the whole cell.
!
! The step stands here, before the measures of convergence are taken,
!   because two of those measures are the changes of these moments since
!   the previous iteration.
!
!! Reads:
!!    charges%spinDifference   Spin difference charge.
!!    intgConsts          Integral of each Gaussian over all space.
!!    potTypes            Multiplicity and range of terms of each type.
!! Sets:
!!    typesMagneticMoment The moment of one site of each type; also written
!!                        to its own file (Fortran unit 13).
!!    totalMagneticMoment The moment of the cell; writeIterationRecords
!!                        prints it.
subroutine sumMagneticMoments

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i

   ! Compute the total magnetic moment of the system and of individual
   !   potential types.  (Only done for spin polarized calculations.)
   if (spin == 2) then

      ! Initialize the accumlators for the total system magnetic moment and the
      !    individual type's magnetic moment.
      totalMagneticMoment = 0.0_double
      typesMagneticMoment(:) = 0.0_double

      do i = 1, numPotTypes

         ! Initialize variables for the current potential type
         currentNumAlphas = potTypes(i)%numAlphas
         currentCumulAlphaSum = potTypes(i)%cumulAlphaSum

         ! Identify the indices of the summations.
         potTypeInitIndex = currentCumulAlphaSum + 1
         potTypeFinIndex  = currentCumulAlphaSum + currentNumAlphas

         typesMagneticMoment(i) = &
               & sum(charges%spinDifference(potTypeInitIndex:potTypeFinIndex) &
               & * intgConsts(potTypeInitIndex:potTypeFinIndex))

         totalMagneticMoment = totalMagneticMoment + typesMagneticMoment(i) * &
               & potTypes(i)%multiplicity
      enddo

      ! Record the total magnetic moment for this iteration.
      write (20,*) "Total magnetic moment (au) = ",totalMagneticMoment

      ! Record the magnetic moments for each individual type.
      rewind (13)
      do i = 1, numPotTypes
         write (13,*) i,typesMagneticMoment(i),atomTypes(i)%elementName,&
               & atomTypes(i)%speciesID,atomTypes(i)%typeID
      enddo
   endif

end subroutine sumMagneticMoments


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
!!    convergence         The record of what was measured.
!!    testableDelta       The measure of the potential (the record's
!!                        potentialChange).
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

   ! Keep the number that the fourth column of the iteration file prints.
   testableDelta = convergence%potentialChange

   ! Hold the measures against the limits of the input.
   limits%potential = convgTest
   limits%energy    = convgTestEnergy
   limits%density   = convgTestDensity
   limits%spin      = convgTestSpin
   iterationConverged = isConverged (convergence, limits)

   ! Deallocate arrays to obtain the testableDelta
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
!! Reads:
!!    potCoeffs           The potential for the next iteration.
!!    potAlphas           Exponents of the potential's Gaussians.
!!    charges%total, valence, spinDifference   Total, valence and spin
!!                        charges.
!!    numPlusUJAtoms, plusUJAtomID, plusUJ   The plus U terms.
!! Sets:
!!    potTermCount        Work space: a running count of terms.
subroutine writePotentialFile

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i, j, k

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
!   The energy file (unit 14) gets the same energies on one line. All of
!   them carry the number of the iteration that has just been done, which
!   is why this step comes before decideConvergence.
!
!! Reads:
!!    currIteration, occupiedEnergy, bandGap, gapKindCode
!!    electronDiff        From fitValenceCharge.
!!    testableDelta, convergence, limits, iterationConverged
!!                        From measureConvergence.
!!    totalMagneticMoment From sumMagneticMoments.
!!    kineticEnergy, massVelEnergy, darwinEnergy and its four parts,
!!    elecStatEnergy, exchCorrEnergy, totalEnergy
!!    projectionMismatch  From makeDarwinPot (for the "detail" output).
subroutine writeIterationRecords

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the loop index variables of this routine.
   integer :: i, j

   ! Define the other local variables of this routine.
   integer :: verdictCode ! The verdict as a digit: 1 converged, 0 not.
   real (kind=double) :: shownMoment ! The cell's magnetic moment as it is
         ! printed: zero in a calculation that is not spin polarized.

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
      shownMoment = totalMagneticMoment
   endif
   write (7,fmt="(i5,3(1x,f13.8),3(1x,f17.8),1x,i3,5(1x,es13.5),1x,i1)") &
         & currIteration, occupiedEnergy, electronDiff, testableDelta, &
         & totalEnergy, shownMoment, bandGap, gapKindCode, &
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


   ! Record the key iteration information to the main output file and a
   !   separate file for easier plotting.
   write (20,*) 'KINETIC ENERGY:        ',kineticEnergy
   if (rel == 1) then
      write (20,*) 'MASS VELOCITY ENERGY:  ', massVelEnergy
      write (20,*) 'DARWIN ENERGY:         ', darwinEnergy
   endif
   write (20,*) 'ELECTROSTATIC ENERGY:  ',elecStatEnergy
   write (20,*) 'EXCH-CORR ENERGY:      ',exchCorrEnergy
   ! The TOTAL ENERGY line must keep this label and stay the last line of
   !   this block: imago.py searches the output for it to form core
   !   excitation energies as the difference of two calculations.
   write (20,*) 'TOTAL ENERGY:          ',totalEnergy

   ! On request ("detail"), show how the Darwin energy is assembled from its
   !   four parts, and the built-in check on the exchange-correlation part
   !   for every potential type. The four numbers add up to the DARWIN ENERGY
   !   line above. The exchange-correlation part should be small beside the
   !   nuclear part; if it is not, look at the mismatch of each type (a few
   !   hundredths is what a finely spaced potential gives, a few tenths marks
   !   a type whose exchange-correlation part is inaccurate).
   if ((rel == 1) .and. isVerbose(VERB_DETAIL)) then
      write (20,*) 'Darwin energy, nuclear part:         ', darwinNucEnergy
      write (20,*) 'Darwin energy, core Coulomb part:    ', darwinCoreEnergy
      write (20,*) 'Darwin energy, valence Coulomb part: ', darwinValeEnergy
      write (20,*) 'Darwin energy, exch-corr part:       ', darwinExchEnergy
      do i = 1, numPotTypes
         do j = 1, spin
            write (20,fmt="(a43,i5,a7,i2,a2,e12.4)") &
                  & 'Darwin exch-corr projection mismatch, type ', i, &
                  & ', spin ', j, ': ', projectionMismatch(i,j)
         enddo
      enddo
   endif

   ! In a scalar relativistic calculation the file has two more columns
   !   than otherwise: the mass velocity and Darwin energies.
   if (rel == 0) then
      write (14,fmt="(i5,4e15.7)") currIteration, kineticEnergy, &
            & elecStatEnergy, exchCorrEnergy, totalEnergy
   else
      write (14,fmt="(i5,6e15.7)") currIteration, kineticEnergy, &
            & massVelEnergy, darwinEnergy, elecStatEnergy, exchCorrEnergy, &
            & totalEnergy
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


! STEP 16. Release the arrays that are still allocated.
!
! Some of these were allocated by the steps above. Others (potRho and the
!   four "trace" arrays) were allocated by makeValenceRho in the module
!   O_ValeCharge, which fills them anew in every iteration and leaves it to
!   this subroutine to release them once their values have been used.
!
!! Releases:
!!    typesMagneticMoment, typeCharges, the members of charges, tempOverlap,
!!    potAlphaOverlap     (allocated by fitValenceCharge).
!!    usedPot, outputPot  (allocated by formOutputPot).
!!    projectionMismatch  (allocated by makeExchCorrPot; rel == 1 only).
!!    potRho, chargeDensityTrace, nucPotTrace, kineticEnergyTrace and
!!    massVelocityTrace   (allocated by makeValenceRho).
subroutine releaseUpdateArrays

   ! Make sure that no funny variables are defined.
   implicit none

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
      deallocate (projectionMismatch)
   endif

   ! Release the valence density integrated against each potential Gaussian.
   !   It was kept through the whole of this subroutine because the Darwin
   !   energy needs it (see the note where it is copied into fitWork). It
   !   is allocated afresh by makeValenceRho in the next SCF iteration.
   deallocate (potRho)
   deallocate (tempOverlap)
   deallocate (potAlphaOverlap)
   deallocate (usedPot)
   deallocate (outputPot)

end subroutine releaseUpdateArrays

end subroutine makeSCFPot

! The mixing of potentials is not in this file. The live method, the long
!   explanation of D. G. Anderson's paper, and the two more general forms of
!   the method that are kept without being compiled (blendPotentialsSCF and
!   blendJointPotentials) are all in the module O_SCFMixing (scfMixing.F90).


subroutine vonBarthHedin (totalRho,spinDiffRho,coreRho,answer)

   ! Include kind definitions and the spin polarized vBH constants
   use O_Kinds
   use O_Constants, only: pi

   implicit none

   ! Define dummy variables passed to this function and the return value.
   real (kind=double) :: totalRho,spinDiffRho,coreRho
   real (kind=double), dimension (4) :: answer

   ! Define local variables used in this function
   real (kind=double) :: x ! Rho(+) / RhoTotal
 !  real (kind=double) :: rho13
   real (kind=double) :: epsxP
   real (kind=double) :: epsxF
   real (kind=double) :: muxP
   real (kind=double) :: fofx
   real (kind=double) :: epsx
!   real (kind=double) :: rsrP
!   real (kind=double) :: rsrF
   real (kind=double) :: mucP
   real (kind=double) :: mucF
   real (kind=double) :: epscP
   real (kind=double) :: epscF
 !  real (kind=double) :: epscDiff
   real (kind=double) :: epsc
 !  real (kind=double) :: coefficient
!   real (kind=double) :: factor

   real (kind=double) :: alpha
   real (kind=double) :: rs
   real (kind=double) :: gamma
   real (kind=double) :: a
   real (kind=double) :: z
   real (kind=double) :: two13
   real (kind=double) :: rP
   real (kind=double) :: rF
   real (kind=double) :: cP
   real (kind=double) :: cF
   real (kind=double) :: tauc

   ! Initialize the answer
   answer(:) = 0.0_double

   ! Initialize some variables
   alpha = (4.0_double/(9.0_double*pi))**0.33333333_double
   rs = (3.0_double/(4.0_double*pi*totalRho))**0.33333333_double
   a = 2.0_double**(-1.0_double/3.0_double)
   gamma = 4.0_double/3.0_double * a / (1.0_double - a)
   two13 = 2.0**(0.3333333333_double)

   rP = 21.0_double
   rF = 2.0_double**(4.0_double/3.0_double)*rP
   cP = 0.045_double
   cF = cP/2.0_double

   ! Abort if the incoming total charge is sufficiently large, then compute the
   !   exchange correlation for it.
   if (totalRho > 1.0d-25) then


      ! Reminder of the origin of the vBHtemp values.
      !   vBHtemp(1)  = 1/3  ! Exponent value
      !   vBHtemp(2)  = -3/(2pi (4/9 pi)^(1/3) ((3/(4 pi))^(1/3)))*0.5 (Hartree)
      !   vBHtemp(3)  = 4/3 vBHtemp(2)
      !   vBHtemp(4)  = 1/(1-a); a = 2**(-1/3)
      !   vBHtemp(5)  = 4/3  ! Exponent value
      !   vBHtemp(6)  = a = 2**(-1/3)
      !   vBHtemp(7)  = gamma = 4/3  *  a/(1-a)
      !   vBHtemp(8)  = ((3/(4 pi))**(1/3)) / 21
      !   vBHtemp(9)  = ((3/(4 pi))**(1/3)) / (2^(4/3) * 21)
      !   vBHtemp(10) = 1/(1-a) * (2*x^4/3 - a); x=1/2

      ! Prepare the necessary parameters for the calculation of epsilon sub x.
      !   Note that some of the intermediate values calculated here will be
      !   reused later.

      ! Compute the value of x = (Rho(+) / Rho)
      x = (totalRho + spinDiffRho) / (2.0_double * totalRho)
      if (x < 0.0_double) then
         x = 0.0_double
      elseif (x > 1.0_double) then
         x = 1.0_double
      endif

      epsxP = -3.0_double/(2.0_double * pi * alpha) / rs

      epsxF = two13 * epsxP

      muxP = 4.0_double/3.0_double * epsxP

!      muxF = two13 * muxP

      fofx = 1.0/(1.0 - a) * (x**(4.0/3.0) + &
            & (1.0 - x)**(4.0/3.0) - a)

      epsx = epsxP + (epsxF - epsxP) * fofx

      z = rs/rP

      epscP = -cP*((1 + (z)**3.0) * log(1.0+1.0/z) + z/2.0 - &
            & (z)**2.0 - 1.0/3.0)

      z = rs/rF

      epscF = -cF*((1 + (z)**3.0) * log(1.0+1.0/z) + z/2.0 - &
            & (z)**2.0 - 1.0/3.0)

      epsc = epscP + (epscF - epscP)*fofx

      answer(3) = epsx + epsc

      mucP = -cP * log(1.0 + rP/rs)

      mucF = -cF * log(1.0 + rF/rs)

      tauc = mucF - mucP - 4.0/3.0 * (epscF - epscP)

      ! Compute the value of mu sub xc (+).
      answer(1) = (muxP + gamma*(epscF-epscP)) * (2.0*x)**(1.0/3.0) + mucP - &
            & gamma*(epscF - epscP) + tauc * fofx

      ! Compute the value of mu sub xc (-).
      answer(2) = (muxP + gamma*(epscF-epscP)) * (2.0*(1.0-x))**(1.0/3.0)+mucP-&
            & gamma*(epscF - epscP) + tauc * fofx
   endif



   if (coreRho <= 1.0E-25) then
      answer(:) = answer(:) * 0.5
      return
   endif


   rs = (3.0_double/(4.0_double*pi*coreRho))**0.33333333
   x = 0.5_double

   epsxP = -3.0/(2.0 * pi * alpha) / rs

   epsxF = two13 * epsxP

   fofx = 1.0/(1.0 - a) * (x**(4.0/3.0) + &
         & (1.0 - x)**(4.0/3.0) - a)

   epsx = epsxP + (epsxF - epsxP) * fofx

   z = rs/rP

   epscP = -cP*((1 + (z)**3.0) * log(1.0+1.0/z) + z/2.0 - &
         & (z)**2.0 - 1.0/3.0)

   z = rs/rF

   epscF = -cF*((1 + (z)**3.0) * log(1.0+1.0/z) + z/2.0 - &
         & (z)**2.0 - 1.0/3.0)

   epsc = epscP + (epscF - epscP)*fofx


   answer(4) = epsx + epsc

   answer(:) = answer(:) * 0.5

   return

!   ! Compute Total Rho to the 1/3 power
!   rho13 = totalRho**(vBHtemp(1))
!
!   ! Compute value of epsilon sub x sup P
!   epsxP = vBHtemp(2) * rho13
!
!   ! Compute the value of mu sub x sup P
!   muxP = vBHtemp(3) * rho13
!
!   ! Compute the value of fofx.  [Read f of x, or f(x)]
!   fofx = vBHtemp(4)*(x**vBHtemp(5) + (1-x)**vBHtemp(5) - vBHtemp(6))
!
!   ! Compute the value of epsilon sub x for the total charge
!   epsx = epsxP + muxP * fofx / vBHtemp(7)
!
!
!   ! Prepare the necessary parameters for the calculation of epsilon sub c.
!   !   Note again that some of the intermediate values calculated here will be
!   !   reused later.
!
!   ! Compute the value of (r sub s) / r sup P
!   rsrP = vBHtemp(8) / rho13
!
!   ! Compute the value of (r sub s) / r sup F
!   rsrF = vBHtemp(9) / rho13
!
!   ! Compute the value of mu sub c sup P.
!   !   Using 0.045/2 (0.0225) will convert to Hartree.
!   mucF = -0.0225_double * log (1.0_double + 1.0_double/rsrP)
!
!   ! Compute the value of mu sub c sup F.
!   !   Using 0.0225/2 (0.01125) will convert to Hartree.
!   mucF = -0.01125_double * log (1.0_double + 1.0_double/rsrF)
!
!   ! Compute the value of epsilon sub c sup P
!   epscP = mucF*(1+rsrP**3.0_double) - 0.0225_double * &
!         & (rsrP/2.0_double - rsrP**2.0_double - vBHtemp(1)) ! Hartree
!
!   ! Compute the value of epsilon sub c sup F
!   epscF = mucF*(1+rsrF**3.0_double) - 0.01125_double * &
!         & (rsrF/2.0_double - rsrF**2.0_double - vBHtemp(1)) ! Hartree
!
!   ! Compute the difference between epscF and epscP with the gamma factor
!   epscDiff = vBHtemp(7) * (epscF - epscP)
!
!   ! Compute the value of epsilon sub c for the total charge
!   epsc = epscP + epscDiff * fofx / vBHtemp(7)
!
!   ! Compute the value of epsilon sub xc for the total charge
!   answer(3) = epsx + epsc
!
!
!   ! Prepare the necessary parameters for the calculation of v sub xc.  The
!   !   computation of the (+) and (-) values is very similar and so the
!   !   parameters for one will be reused again for the second.
!
!   ! Compute the coefficient for the (2x)**1/3 or (2(1-x))**1/3 terms.
!   coefficient = muxP + epscDiff
!
!   ! Compute the additive factor for the potential terms.
!   factor = mucF - epscDiff + &
!         & (mucF - mucF - epscDiff / (vBHtemp(4) * vBHtemp(6))) * fofx
!
!   ! Compute the value of mu sub xc (+).
!   answer(1) = coefficient * ((2.0_double*x)**vBHtemp(1)) + factor
!
!   ! Compute the value of mu sub xc (-).
!   answer(2) = coefficient * ((2.0_double*(1.0_double-x))**vBHtemp(1)) + factor
!
!
!
!   ! Check to see if the core charge contribution is negligable.
!   if (coreRho < 1.0d-25) then
!      return
!   endif
!
!   ! Prepare the necessary parameters for the calculation of epsilon sub c
!   !   for the core charge.  Note very importantly that in this case it is
!   !   assumed that the core charge has no spin polarization so that the spin
!   !   up charge is exactly equal to the spin down charge.  In such a case
!   !   the value of x = 1/2.
!
!
!   ! Compute Core Rho to the 1/3 power
!   rho13 = coreRho**(vBHtemp(1))
!
!   ! Compute value of epsilon sub x sup P
!   epsxP = vBHtemp(2) * rho13
!
!   ! Compute the value of mu sub x sup P
!   muxP = vBHtemp(3) * rho13
!
!   ! Compute the value of fofx.  [Read f of x, or f(x)].  In this case the
!   !   value of x=1/2 and so this is computed entirely ahead of time as
!   !   vBHtemp(10).
!   fofx = vBHtemp(4)*(2*x**vBHtemp(5) - vBHtemp(6))
!
!   ! Compute the value of epsilon sub x for the core charge
!   epsx = epsxP + muxP * vBHtemp(10) / vBHtemp(7)
!
!
!
!   ! Prepare the necessary parameters for the calculation of epsilon sub c.
!   !   Note again that some of the intermediate values calculated here will be
!   !   reused later.
!
!   ! Compute the value of (r sub s) / r sup P
!   rsrP = vBHtemp(8) / rho13
!
!   ! Compute the value of (r sub s) / r sup F
!   rsrF = vBHtemp(9) / rho13
!
!   ! Compute the value of mu sub c sup P
!   !   Using 0.045/2 (0.0225) will convert to Hartree.
!   mucF = -0.0225_double * log (1 + 1/rsrP)
!
!   ! Compute the value of mu sub c sup F
!   !   Using 0.0225/2 (0.01125) will convert to Hartree.
!   mucF = -0.01125_double * log (1 + 1/rsrF)
!
!   ! Compute the value of epsilon sub c sup P
!   epscP = mucF*(1+rsrP**3) - 0.0225_double * &
!         & (rsrP/2 - rsrP**2 - vBHtemp(1)) ! Hartree as above.
!
!   ! Compute the value of epsilon sub c sup P
!   epscF = mucF*(1+rsrF**3) - 0.01125_double * &
!         & (rsrF/2 - rsrF**2 - vBHtemp(1)) ! Hartree as above.
!
!   ! Compute the difference between epscF and epscP with the gamma factor
!   epscDiff = vBHtemp(7) * (epscF - epscP)
!
!   ! Compute the value of epsilon sub c for the total charge
!   epsc = epscP + epscDiff * fofx / vBHtemp(7)
!
!   ! Compute the value of epsilon sub xc for the core charge
!   answer(4) = epsx + epsc
!

end subroutine vonBarthHedin


subroutine oldEXCORR(rh,sold,rhc,answer)

   ! Include kind definitions and the spin polarized vBH constants
   use O_Kinds

!   implicit none
   implicit real*8(a-h,o-z)

   ! Define dummy variables passed to this function and the return value.
   ! rh=+ totalRho, sold = spinDiffRho,rhc = coreRho
   real (kind=double), intent(in) :: rh,sold,rhc
   real (kind=double), intent(out), dimension (4) :: answer

! rh = total rho (up + down)
! sold = rho difference (up - down)
! rhc = total rho from the core orbitals (up + down)

! a= 1/(2^(0.3333333333))
! t43 = 2^(4/3)
! alpha = (4/9/pi)^0.3333333333
! topia = 2/pi/alpha
! topia34 = topia * 3/4
! conv = (3/4/pi)^0.3333333333

   real (kind=double) :: vxcup,vxcdn,excrs,excrc

   data a/0.793700525984d0/,third/0.3333333333333d0/,b/0.7734d0/, &
         & c21/21.d0/,alpha/0.521061762d0/,topia/1.221774115d0/, &
         & gm/5.129762808d0/,t43/2.519842099d0/, &
         & topia34/0.916330586d0/,fthd/1.333333333333333d0/
   data conv/0.6203504d0/
   data small/1.d-25/

   answer(:) = 0.0_double

   vxcup=0.0d0
   vxcdn=0.0d0
   excrs=0.0d0
   excrc=0.0d0

   if (rh < small) return
   x=(rh + sold)/(rh*2.d0)
   if (x.lt.0.d0) x=0.d0
   if(x.gt.1.d0) x=1.d0
   xs=(2.d0*x)**third-1.d0  ! Looks like x sub 1, but not quite.
   xsd=(2.d0*(1.d0-x))**third  ! Looks like 1/(x sub 2)
   rs=conv/(rh**third)
   z=c21/rs  ! Appears to be defined in hedin-Lundqvist x = rs/A,A=21. So z=1/x
   zp=t43*z
!.....
!.....Set up correlation functionals (will get facotor of topia/rs later.)
!.....
   ecp=g1(z)
   ecf=g1(zp)/a
!.....exchange functionals
   exp=-topia34/rs
   exf=exp/a
!.....
!.....functionals for the potentials
!.....
   ucp=g2(z)
   ucf=g2(zp)/a
   exfac=1.d0+ucp
   vc=gm*(ecf-ecp)
   exfac=exfac +xs*(1.d0+vc)
   tc=ucf-ucp-fthd*(ecf-ecp)
   fx=(x**fthd + (1.d0-x)**fthd-a)/(1.d0-a)
   exfac=exfac+tc*fx
!.....
!.....potentials
!.....vxcup=(uxp+vc)*(2x)**(1/3) + uxp-vc+tc*fx
!..... Von Barth-Hedin, Equation 6.2
!.....
   vxcup=-exfac*topia/rs
   vxcdn=(-topia/rs)*((1.d0+vc)*xsd + ucp + Tc*fx-vc)
!..... convert to hartree units
   vxcup=vxcup/2.d0
   vxcdn=vxcdn/2.d0
!.....
!.....energy FUNCTIONal
!.....
   excp=exp-topia*ecp/rs
   excf=exf-topia*ecf/rs
   excrs=excp+ (excf-excp)*fx
!..... to hartrees
   excrs=excrs/2.d0
   if(rhc.lt.small) then
      answer(1) = vxcup
      answer(2) = vxcdn
      answer(3) = excrs
      return
   endif
!..... core
   rsc=conv/(rhc**third)
   zc=c21/rsc
   zpc=t43*zc
   ecpc=g1(zc)
   ecfc=g1(zpc)/a
!.....exchange functionals
   expc=-topia34/rsc
   exfc=expc/a
   fxc=(2.0*0.5**fthd-a)/(1.d0-a)
   excpc=expc-topia*ecpc/rsc
   excfc=exfc-topia*ecfc/rsc
   excrc=excpc + (excfc-excpc)*fxc
!..... to hartrees
   excrc=excrc/2.d0

   answer(1) = vxcup
   answer(2) = vxcdn
   answer(3) = excrs
   answer(4) = excrc

end subroutine oldEXCORR

subroutine pbe96(rho,rhox,rhoy,rhoz,rhoxx,rhoxy,rhoxz,rhoyy,rhoyz,rhozz,answer)
   use O_Kinds
   use O_Constants

   ! Referenced papers

   ! PhysRevLett 77.3865 "Generalized Gradient Approximation Made Simple"

   ! PhysRevB 75.195108 "Functional form of the generalized gradient 
   ! approximation for exchange: The PBEalpha functional"


   implicit none

   ! Subroutine inputs
   real (kind=double) :: rho,rhox,rhoy,rhoz,rhoxx,rhoxy,rhoxz,rhoyy,rhoyz,rhozz

   ! Subroutine outputs
   real (kind=double), dimension (2) :: answer

   ! Variables used in both exchange and correlation calculations
   real (kind=double) :: seitzRadius

   ! Variables declared for exchange energy and potential
   real (kind=double) :: AX,Mu,Kappa,u,v,EXUNIF,FXPBE,s,kf,ks,gradN,Fs,Fss
   real (kind=double) :: exchangeEnergy,exchangePotential

   ! Variables used for correlation energy and potential
   real (kind=double) :: FZZ,F,EC,ECRS,FZ,ECZET,COMM,COMM2,COMM3,VCUP
   real (kind=double) :: VCDN,DVCUP,DVCDN,G,PON,B,Q4,Q5,H,T
   real (kind=double) :: Beta,Gamm,DELT,GAM
   ! ETA belongs to the commented general GZ form in the PBE correlation
   !   potential section below; declare and set it when restoring that form.
   !real (kind=double) :: ETA
   real (kind=double) :: correlationEnergy,correlationPotential
   real (kind=double) :: BG,BEC,FAC,FACT2,Q9
   real (kind=double) :: FACT1,FACT0,FACT5,FACT3,HRST,GZ
   real (kind=double) :: HB,HBT,HRS,HT,HZT,HTT,HZ,Q8,PREF
   real (kind=double) :: VV, UU, WW
   ! GCOR2 inputs and outputs
   real (kind=double) :: EU,EURS,RTRS,EP,EPRS,ALFM,ALFRSM


   ! The local Seitz radius.
   seitzRadius = (3D0/4D0*pi*rho)**(1D0/3D0)

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!                                                                !!
   !!                             EXCHANGE                           !!
   !!                                                                !!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
   ! The local Fermi wave vector.
   kf = (3D0*(pi**2D0)*rho)**(1D0/3D0)

   ! The Thomas-Fermi screening wave number.
   ks = sqrt(4D0*kf/pi)

   gradN = sqrt(rhox*rhox+rhoy*rhoy+rhoz*rhoz)
   
   ! Dimensionless density gradient.
   s = gradN/(2D0*kf*rho)

   AX = -0.7385587663820224_double 
   Mu = 0.2195149727645171_double
   Kappa = 0.8040_double

   !
   EXUNIF = AX*rho**(1D0/3D0)

   ! Compare to eqn 14 from PhysRevLett 77.3865
   FXPBE = 1D0 + Kappa - Kappa/(1D0+(Mu/Kappa)*(s**2D0))

   ! Exchange energy
   exchangeEnergy = EXUNIF*FXPBE
   
   !!!!!!!!!!!!!!!    EXCHANGE POTENTIAL     !!!!!!!!!!!!!!!!!!!!!!

   u = ((rhox*(rhox*rhoxx+rhoy*rhoxy+rhoz*rhoxz)/gradN)+ &
      & (rhoy*(rhox*rhoxy+rhoy*rhoyy+rhoz*rhoyz)/gradN)+ &
      & (rhoz*(rhox*rhoxz+rhoy*rhoyz+rhoz*rhozz)/gradN))/ &
      & (8D0*(rho**2D0)*(kf**3D0))

   v = (rhoxx +rhoyy + rhozz)/(4D0*rho*(kf**2D0))

   ! Find first and second derivatives of FX w.r.t s.

   ! Compare to PhysRevB 75.195108 equation 7
   Fs=2D0*Kappa*(Mu/Kappa)/((1D0+(Mu/Kappa)*(s**2D0))**2D0)
   Fss=-4D0*(Mu/Kappa)*s*Fs/(1D0+(Mu/Kappa)*(s**2D0))
   exchangePotential = EXUNIF*((4D0/3D0)*FXPBE-(u-(4D0/3D0)*s**3D0)*FSS-v*FS)

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!                                                                !!
   !!                       CORRELATION                              !!
   !!                                                                !!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   RTRS=sqrt(seitzRadius)

   CALL GCOR2(0.0310907D0,0.21370D0,7.5957D0,3.5876D0,1.6382D0, &
      & 0.49294D0,RTRS,EU,EURS)
   CALL GCOR2(0.01554535D0,0.20548D0,14.1189D0,6.1977D0,3.3662D0, &
      & 0.62517D0,RTRS,EP,EPRS)
   CALL GCOR2(0.0168869D0,0.11125D0,10.357D0,3.6231D0,0.88026D0, &
      & 0.49671D0,RTRS,ALFM,ALFRSM)   

   !!!!!!!!!!!!!!!!    LSD POTENTIAL and ENERGY   !!!!!!!!!!!!!!!!!!!!!!

   GAM = 0.5198420997897463_double
   FZZ = 8D0/(9D0*GAM)
 

   F=((1D0**(4D0/3D0))+(1D0**(4D0/3D0))-2D0)/GAM
   EC=EU-ALFM*F/FZZ
   ! ECRS=dEC/dRS
   ECRS=EURS-ALFRSM*F/FZZ

   ! ECZET=dEC/dZETA
   ECZET= -(ALFM/FZZ)
 
   ! FZ=dF/dZETA
   FZ=(4D0/3D0)*((1D0**(1D0/3D0))-(1D0**(1D0/3D0)))/GAM
   COMM=EC-seitzRadius*ECRS/3
   VCUP=COMM+ECZET
   VCDN=COMM-ECZET
   DVCUP=0.0_double
   DVCDN=0.0_double

   !!!!!!!!!!!!!!!!!!!!   PBE CORRELATION ENERGY      !!!!!!!!!!!!!!!!!!!!!
     
   Beta = 0.0667245506031492_double
   Gamm = 0.0310906908696549_double
   DELT = Beta/Gamm
   T = gradN/(2D0*rho*ks)

   ! G = PHI(ZETA) from 77.3865
   G=((1D0**(2D0/3D0))+(1D0**(2D0/3D0)))/2D0

   ! Compare to terms in equation 8 from 77.3865
   PON=-EC/((G**3D0)*Gamm)

   ! Compare to equation 8 from 77.3865. A = B
   B=DELT/(DEXP(PON)-1D0)
   Q4=1D0+B*(T**2D0)
   Q5=1D0+B*(T**2D0)+(B**2D0)*(T**4D0)

   ! Compare to equation 7 from 77.3865
   H=(G**3D0)*(Beta/DELT)*DLOG(1D0+DELT*Q4*(T**2D0)/Q5)

   ! Compare to equation 3 from 77.3865
   correlationEnergy=EC+H

   !!!!!!!!!!!!!!!!!    PBE CORRELATION POTENTIAL      !!!!!!!!!!!!!!

   UU= ((rhox*(rhox*rhoxx+rhoy*rhoxy+rhoz*rhoxz)/gradN)+ &
      & (rhoy*(rhox*rhoxy+rhoy*rhoyy+rhoz*rhoyz)/gradN)+ &
      & (rhoz*(rhox*rhoxz+rhoy*rhoyz+rhoz*rhozz)/gradN))/ &
      & (8D0*(rho**2D0)*(ks**3D0))

   VV= (rhoxx+rhoyy+rhozz)/(4D0*rho*(ks**2D0))

   WW= 0D0

   ! GZ is the zeta-derivative of phi(zeta), the PBE spin-scaling function
   !!    phi(zeta) = ((1+zeta)**(2/3) + (1-zeta)**(2/3)) / 2
   ! evaluated here in the spin-restricted specialization at zeta = 0.
   ! Phi is even in zeta -- swapping the up and down spin densities cannot
   ! change the correlation energy -- so its derivative vanishes exactly
   ! by symmetry; we assign that zero directly.  The commented form below
   ! is the derivative as Burke's reference CORPBE writes it, collapsed
   ! to zeta = 0: there ETA = 1.D-12 regulates a divergence at complete
   ! polarization (|zeta| = 1), a point this path cannot reach, and the
   ! two identical terms cancel to zero for any ETA.  Restoring the general
   ! formula also means re-enabling the commented ETA declaration among the
   ! correlation locals and assigning it (ledger entry BUG-015 in
   ! dev/campaigns/debug.md).
   !GZ=((1D0+ETA)**(-1D0/6D0)- &
   !   & (1D0+ETA)**(-1/6D0))/3D0
   GZ=0D0
   FAC=DELT/B+1D0
   BG=-3D0*(B**2D0)*EC*FAC/(Beta*(G**4D0))
   BEC=(B**2D0)*FAC/(Beta*(G**3D0))
   Q8=(Q5**2D0)+DELT*Q4*Q5*(T**2D0)
   Q9=1D0+2D0*B*(T**2D0)
   HB=-Beta*(G**3D0)*B*(T**6D0)*(2D0+B*(T**2D0))/Q8
   HRS=-(seitzRadius/3D0)*HB*BEC*ECRS
   FACT0=2D0*DELT-6D0*B
   FACT1=Q5*Q9+Q4*(Q9**2D0)
   HBT=2D0*Beta*(G**3D0)*(T**4D0)*((Q4*Q5*FACT0-DELT*FACT1)/Q8)/Q8
   HRST=(seitzRadius/3D0)*(T**2D0)*HBT*BEC*ECRS
   HZ=3D0*GZ*H/G+HB*(BG*GZ+BEC*ECZET)
   HT=2D0*Beta*(G**3D0)*Q9/Q8
   HZT=3D0*GZ*HT/G+HBT*(BG*GZ+BEC*ECZET)
   FACT2=Q4*Q5+B*(T**2D0)*(Q4*Q9+Q5)
   FACT3=2D0*B*Q5*Q9+DELT*FACT2
   HTT=4D0*Beta*(G**3D0)*T*(2D0*B/Q8-(Q9*FACT3/Q8)/Q8)
   COMM2=H+HRS+HRST+(T**2D0)*HT/6D0+7D0*(T**3D0)*HTT/6D0
   PREF=HZ-GZ*(T**2D0)*HT/G
   FACT5=GZ*(2D0*HT+T*HTT)/G
   COMM3=COMM2-UU*HTT-VV*HT-WW*(HZT-FACT5)
   DVCUP=COMM3+PREF
   DVCDN=COMM3-PREF

   correlationPotential = VCUP+DVCUP

   !!!!!!!!!!!!!!    Combining Correlation and Potential    !!!!!!!!!!!!!!

   ! XC_potential.
   answer(1) = exchangePotential + correlationPotential
   ! Total XC_energy.
   answer(2) = exchangeEnergy + correlationEnergy

end subroutine pbe96

subroutine GCOR2(A,A1,B1,B2,B3,B4,RTRS,GG,GGRS)
   
   implicit none

   real (kind=double) :: A,A1,B1,B2,B3,B4,RTRS,GG,GGRS,Q0,Q1,Q2,Q3
 
   Q0=-2*A*(1+A1*(RTRS**2))
   Q1=2*A*RTRS*(B1+RTRS*(B2+RTRS*(B3+B4*RTRS)))
   Q2=DLOG(1+1/Q1)
   GG=Q0*Q2
   Q3=A*(B1/RTRS+2*B2+RTRS*(3*B3+4*B4*RTRS))
   GGRS=-2*A*A1*Q2-Q0*Q3/(Q1*(1+Q1))
   
end subroutine GCOR2

!
!*************************************************************
!
function g1(x)
   implicit real*8(a-h,o-z)
   data one/1.d0/,thd/0.33333333333333d0/,hf/0.5d0/, &
         & c0/18.d0/,c1/0.075d0/,c2/-0.107142857d0/, &
         & c3/0.166666666666666d0/, &
         & c4/-0.3d0/,c5/0.75d0/,b/0.7734d0/
   if(x.ge.0.1d0) then
      x1=one/x
      g1=(one+x1*x1*x1)*log(one+one/x1)+hf*x1-x1*x1-thd
      g1=g1*b*x1
   else
      g1=((((-x/c0+c1)*x+c2)*x+c3)*x+c4)*x+c5
      g1=g1*b
   endif
end function g1
!
!*************************************************************
!
function g2(x)
   implicit real*8(a-h,o-z)
   data one/1.d0/,b/0.7734d0/,c0/6.d0/,c1/0.2d0/,c2/-0.25d0/, &
         & c3/0.333333333333333d0/,c4/-0.5d0/
   if(x.ge.0.1d0) then
      x1=one/x
      g2=b*x1*log(one+one/x1)
   else
      g2=((((-x/c0+c1)*x+c2)*x+c3)*x+c4)*x+one
      g2=g2*b
   endif
end function g2


end module O_PotentialUpdate
