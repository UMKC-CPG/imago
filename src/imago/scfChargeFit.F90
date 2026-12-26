!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! THE CHARGE OF THE CELL, FITTED TO GAUSSIANS.
!
! The wave functions of an iteration of the self-consistent (SCF) cycle
!   give a new electronic charge density. Before a new potential can be made
!   from it, the charge has to be written as a sum of Gaussian functions
!   centred on the sites of the crystal (the same Gaussians that the
!   potential itself is written in), because every later step works with the
!   coefficients of that sum. This module holds the three steps of
!   makeSCFPot (potentialUpdate.F90) that make those coefficients and read
!   simple numbers off them.
!
!!    fitValenceCharge     Step 1. Fit the valence charge to the Gaussians,
!!                         make the fit hold exactly the right number of
!!                         electrons, and add the charge of the core.
!!    divideCharge         Step 2. Split the charge at each site into a
!!                         part that is neutral together with its nucleus
!!                         and the small residual that is left over.
!!    sumMagneticMoments   Step 10. Add up the magnetic moment of a site
!!                         of each type and of the whole cell (spin
!!                         polarized calculations only).
!
! WHY A FIT. The charge density of a crystal is a complicated function of
!   position. Fitting it to Gaussians replaces it by a short list of
!   numbers, and the electrostatic potential of a Gaussian is known in
!   closed form, so the potential of the whole charge follows from the list
!   by matrix multiplication (see O_SCFElecStatPot). The price is that the
!   fit is not exact: step 1 reports how many electrons it failed to hold
!   before it corrects the fit to hold all of them.
!
! WHERE THE NUMBERS COME FROM. The charges are handed back in an argument of
!   the type scfCharges of the module O_SCFData, whose head comment says
!   what each member holds. The valence charge to be fitted (potRho, made
!   by makeValenceRho of O_ValeCharge), the Gaussians, and the handles of
!   the datasets that are read and written, each routine takes from the
!   module that owns them with a "use" statement at its head.
module O_SCFChargeFit

   ! Import the precision of a real number.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Only the three steps are for the use of other modules.
   private
   public :: fitValenceCharge, divideCharge, sumMagneticMoments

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
!! Arguments (in and out):
!!    charges             Every member is allocated here (those that
!!                        divideCharge sets included; all are released by
!!                        releaseUpdateArrays of makeSCFPot). Set here:
!!       total            Total electronic charge (core + valence).
!!       valence          Valence charge.
!!       core             Core charge.
!!       spinDifference   Spin difference (up - down); spin polarized only.
!! Arguments (out):
!!    electronDiff        Electrons the unconstrained fit failed to hold.
!! Reads from other modules:
!!    potRho              Valence charge integrated against each Gaussian;
!!                        column 1 spin up + down, column 2 up - down.
!!    intgConsts          Integral of each Gaussian over all space.
!!    chargeDensityTrace  The up - down electron count from the wave
!!                        functions, taken as the true one.
!!    numElectrons        Number of valence electrons in the cell.
!!    spinSplitFactor     Size of the first-iteration spin kick, per term.
!!    potCoeffs           The potential used in this iteration (stored).
!! Allocates in another module (O_ElectroStatics):
!!    potAlphaOverlap     Overlap matrix of the potential's Gaussians, which
!!                        is also read from the setup file here. Later
!!                        steps need it; releaseUpdateArrays releases it.
!! Work space (allocated and released here):
!!    fitWork             The right-hand sides given to the linear solver
!!                        and, on return, its solutions.
!!    tempOverlap         A copy of the overlap matrix (the solver destroys
!!                        the matrix it is given).
!!    unconstrainedValence, correctionVector, unconstrainedSpinDiff
!!                        The solutions, under names that say what each is.
!
! This step also stores in the SCF HDF5 file the potential coefficients that
!   this iteration used and the charge coefficients it found.
subroutine fitValenceCharge (charges, electronDiff)

   ! Import necessary modules.
   use HDF5
   use O_Input, only: numElectrons
   use O_AtomicSites, only: coreDim
   use O_Potential, only: spin, potDim, intgConsts, spinSplitFactor, &
         & potAlphas, potCoeffs, currIteration
   use O_PotTypes, only: numPotTypes, potTypes
   use O_ElectroStatics, only: potAlphaOverlap
   use O_ValeCharge, only: potRho, chargeDensityTrace
   use O_SCFElecStatHDF5, only: potAlphaOverlap_did, coreChargeDensity_did, &
         & pot, potPot
   use O_SCFPotRhoHDF5, only: potCoeffs_did, totalRhoCoeffs_did, &
         & valeRhoCoeffs_did, spinDiffRhoCoeffs_did, alphas_did, terms
   use O_LAPACKDPOSVX
   use O_SCFData, only: scfCharges

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (inout) :: charges
   real (kind=double), intent (out) :: electronDiff

   ! Define the loop index variables of this routine.
   integer :: i, j

   ! Define the other local variables of this routine.
   integer :: hdferr ! Status that each HDF5 read or write returns.
   integer :: info   ! Status that the linear solver returns.
   real (kind=double) :: fittedCharge ! Number of valence electrons that
         ! the unconstrained fit holds.
   real (kind=double) :: fittedSpinDiffCharge ! Number of spin up less spin
         ! down electrons that the unconstrained fit holds.
   real (kind=double) :: spinDiffDifference ! That number, short of the one
         ! found from the wave functions.
   ! Work space of the fit. A linear solver takes its right-hand sides side
   !   by side as the columns of one matrix and returns its solutions in the
   !   same columns; fitWork is that matrix. The three arrays after it are
   !   the solutions, each under the name of what it is.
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
   real (kind=double), allocatable, dimension (:,:) :: tempOverlap ! The
         ! copy of the overlap matrix that is given to the solver.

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
   !   exactly that quantity (see where energies%darwin is formed, in
   !   sumTotalEnergy of O_SCFEnergy). The array is small (one number per
   !   potential term and spin), so it is simply kept until the end of
   !   makeSCFPot for every kind of calculation.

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
   deallocate (tempOverlap)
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
!! Arguments (in and out):
!!    charges             Read:
!!       total            Total electronic charge.
!!                        Set:
!!       neutral          Neutral charge.
!!       residualByTerm   Residual charge, in the first term of each type.
!!       residualByType   The same residuals, listed one for each type
!!                        (numPotTypes values).
!!       nuclear          Nuclear charge, in the last term of each type.
!! Reads from other modules:
!!    intgConsts          Integral of each Gaussian over all space.
!!    potTypes            Nuclear charge, multiplicity and the range of
!!                        potential terms of each type.
subroutine divideCharge (charges)

   ! Import necessary modules.
   use O_Potential, only: intgConsts
   use O_PotTypes, only: numPotTypes, potTypes
   use O_SCFData, only: scfCharges

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (inout) :: charges

   ! Define the loop index variables of this routine.
   integer :: i

   ! Define the other local variables of this routine.
   integer :: currentNumAlphas ! Number of potential terms of this type.
   integer :: currentCumulAlphaSum ! Number of terms of the types before it.
   integer :: potTypeInitIndex ! First potential term of this type.
   integer :: potTypeFinIndex  ! Last potential term of this type.
   real (kind=double) :: currentNucCharge ! Nuclear charge of all the sites
         ! of this type together.
   real (kind=double) :: sumIntegratedCharge ! Electrons that the fitted
         ! charge holds in the terms of this type.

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
! The step stands in makeSCFPot before the measures of convergence are
!   taken, because two of those measures are the changes of these moments
!   since the previous iteration.
!
!! Arguments (in):
!!    charges             Its member spinDifference, the spin difference
!!                        charge.
!! Arguments (in and out):
!!    typeMoments         The moment of one site of each type (numPotTypes
!!                        values, allocated by the caller); also written to
!!                        its own file (Fortran unit 13).
!!    cellMoment          The moment of the cell; writeIterationRecords
!!                        prints it.
!!                        Both are "in and out" and not "out" because the
!!                        routine does nothing when spin is 1, and must
!!                        then leave them as they are.
!! Reads from other modules:
!!    intgConsts          Integral of each Gaussian over all space.
!!    potTypes            Multiplicity and range of terms of each type.
!!    atomTypes           The names written beside each type's moment.
subroutine sumMagneticMoments (charges, typeMoments, cellMoment)

   ! Import necessary modules.
   use O_Potential, only: spin, intgConsts
   use O_PotTypes, only: numPotTypes, potTypes
   use O_AtomicTypes, only: atomTypes
   use O_SCFData, only: scfCharges

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (in) :: charges
   real (kind=double), dimension (:), intent (inout) :: typeMoments
   real (kind=double), intent (inout) :: cellMoment

   ! Define the loop index variables of this routine.
   integer :: i

   ! Define the other local variables of this routine.
   integer :: currentNumAlphas ! Number of potential terms of this type.
   integer :: currentCumulAlphaSum ! Number of terms of the types before it.
   integer :: potTypeInitIndex ! First potential term of this type.
   integer :: potTypeFinIndex  ! Last potential term of this type.

   ! Compute the total magnetic moment of the system and of individual
   !   potential types.  (Only done for spin polarized calculations.)
   if (spin == 2) then

      ! Initialize the accumlators for the total system magnetic moment and the
      !    individual type's magnetic moment.
      cellMoment = 0.0_double
      typeMoments(:) = 0.0_double

      do i = 1, numPotTypes

         ! Initialize variables for the current potential type
         currentNumAlphas = potTypes(i)%numAlphas
         currentCumulAlphaSum = potTypes(i)%cumulAlphaSum

         ! Identify the indices of the summations.
         potTypeInitIndex = currentCumulAlphaSum + 1
         potTypeFinIndex  = currentCumulAlphaSum + currentNumAlphas

         typeMoments(i) = &
               & sum(charges%spinDifference(potTypeInitIndex:potTypeFinIndex) &
               & * intgConsts(potTypeInitIndex:potTypeFinIndex))

         cellMoment = cellMoment + typeMoments(i) * &
               & potTypes(i)%multiplicity
      enddo

      ! Record the total magnetic moment for this iteration.
      write (20,*) "Total magnetic moment (au) = ",cellMoment

      ! Record the magnetic moments for each individual type.
      rewind (13)
      do i = 1, numPotTypes
         write (13,*) i,typeMoments(i),atomTypes(i)%elementName,&
               & atomTypes(i)%speciesID,atomTypes(i)%typeID
      enddo
   endif

end subroutine sumMagneticMoments

end module O_SCFChargeFit
