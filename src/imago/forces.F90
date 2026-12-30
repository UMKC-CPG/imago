!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! THE FORCE ON THE ATOMS.
!
! The force on an atom is minus the rate at which the total energy changes
!   as that atom is moved. This module computes it for every atom, once,
!   after the self-consistent (SCF) cycle has converged. mainSCF (imago.F90)
!   calls computeForce at that point, in a run that asked for the force.
!
! WHICH ENERGY. The force is the derivative of the energy that this program
!   computes and reports, not of an ideal one (VISION Goal 10). That energy
!   is built from basis functions that ride on the atoms, from valence
!   functions made orthogonal to core functions that also ride on the atoms,
!   from a charge density fitted to Gaussians centred on the atoms, and from
!   an exchange-correlation energy summed on a mesh attached to the atoms.
!   Each of those moves when an atom moves, and each gives a part of the
!   force. DESIGN 42 and 44 derive the parts; this file is their frame
!   (PSEUDOCODE 70).
!
! WHAT IS HELD FIXED. The wave functions and their occupations are held
!   fixed while the energy is differentiated. That is the whole derivative
!   when the Hamiltonian the wave functions solve is the derivative of the
!   energy with respect to the density matrix (DESIGN 42.4), which is why
!   the force must be made from the wave functions, the fitted charge and
!   the potential of ONE AND THE SAME iteration: the converged one.
!
! THE NINE PARTS. The force is accumulated in nine parts that are kept
!   apart, so that each can be printed, summed over the atoms, and tested
!   by itself. They are named in the output; the table shows which term of
!   DESIGN 42.5 each one is.
!
!!     kinetic        term 1   kinetic energy integrals
!!     overlap        term 2   overlap integrals of the basis functions,
!!                             weighted by the energy-weighted density
!!                             matrix (term 8, the coupling to the core,
!!                             is folded into it)
!!     nuclear        term 3   attraction to the screened nuclei
!!     potential      term 4   the fitted potential between basis functions
!!     fit-overlap    term 5   overlap of the fitting Gaussians
!!     electrostatic  term 6   electrostatics between the fitted charges
!!     xc-overlap     term 7   exchange-correlation, form 1, part A
!!     xc-mesh        term 7   exchange-correlation, form 1, parts B and C
!!     xc-exact       term 7   exchange-correlation, form 2
!
!   The exchange-correlation term exists in two forms (DESIGN 44.1). Form 1
!   follows the mesh as it moves with the atoms and is the derivative of the
!   energy as it is summed; it is xc-overlap and xc-mesh together. Form 2
!   treats the mesh as exact. They are alternatives. The total uses form 1,
!   and form 2 is printed beside it, never added to it.
!
! WHERE THE PARTS ARE COMPUTED. The derivative of a term of the energy
!   lives beside the code that makes the term (ARCHITECTURE 20.5). The
!   parts of the basis functions (terms 1 to 4) belong to this module; the
!   parts of the fitted charges to the electrostatics module; the mesh part
!   to the exchange-correlation module. computeForce calls each and adds
!   what it returns.
!
! AS OF THIS VERSION three of the nine parts are computed: fit-overlap,
!   electrostatic and xc-overlap, the parts of the fitted charges. The
!   others are absent and the output says so: a run prints the names of
!   the parts that are present and of those that are absent, so that an
!   incomplete force cannot be read as a complete one.
!
! WHAT A RUN MAY ASK FOR. Only "the plain case" so far (DESIGN 42.1): no
!   relativistic layer, no Hubbard U, no spin polarization, no excited core
!   electron, every state full or empty, and k-points that have not been
!   reduced by the symmetry of the structure. A run outside those
!   conditions is refused with a message that names the condition.
!
! THE MODULE KEEPS NOTHING BETWEEN CALLS. Its arrays are allocated and
!   released within one call of computeForce.
module O_Force

   ! Import the precision of a real number.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Only the stage itself is for the use of other modules, with the parts
   !   and their names, which the routines that compute a part will need.
   private
   public :: computeForce
   public :: forceByTerm, termPresent, numForceTerms
   public :: termKinetic, termOverlap, termNuclear, termPotential
   public :: termFitOverlap, termElectrostatic
   public :: termXCOverlap, termXCMesh, termXCExact

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! The nine parts of the force (see the table at the head of the file).
   !   The numbers are places in forceByTerm and nothing more: they are not
   !   the term numbers of DESIGN 42.5, and the output never prints them.
   integer, parameter :: termKinetic       = 1
   integer, parameter :: termOverlap       = 2
   integer, parameter :: termNuclear       = 3
   integer, parameter :: termPotential     = 4
   integer, parameter :: termFitOverlap    = 5
   integer, parameter :: termElectrostatic = 6
   integer, parameter :: termXCOverlap     = 7
   integer, parameter :: termXCMesh        = 8
   integer, parameter :: termXCExact       = 9
   integer, parameter :: numForceTerms     = 9

   ! The name by which the output calls each part.
   character (len=13), dimension (numForceTerms), parameter :: termName = &
         & [character (len=13) :: 'kinetic', 'overlap', 'nuclear', &
         & 'potential', 'fit-overlap', 'electrostatic', 'xc-overlap', &
         & 'xc-mesh', 'xc-exact']

   ! The force on every atom from each part, in hartree per bohr. The
   !   indices are (x y z, atom, part).
   real (kind=double), allocatable, dimension (:,:,:) :: forceByTerm

   ! Whether each part has been computed in this call. A part whose code
   !   does not exist yet stays .false. and is listed as absent.
   logical, dimension (numForceTerms) :: termPresent

   ! THE TWO DENSITY MATRICES in the program's orthogonalized valence
   !   functions, for every k-point (formValenceDensityMatrices). Write
   !   c_n for the wave function of state n at a k-point (a column of
   !   coefficients), f_n for its occupation with the weight of the k-point
   !   included, and e_n for its energy eigenvalue. Then
   !
   !!     valeRho       (mu,nu) = sum over n of f_n     c_n(mu) conjg(c_n(nu))
   !!     valeEnergyRho (mu,nu) = sum over n of f_n e_n c_n(mu) conjg(c_n(nu))
   !
   !   The first is the density matrix: its trace with any matrix of the
   !   setup is the expectation value of that matrix. The second weights
   !   each state also by its own eigenvalue. It appears in the force
   !   because the wave functions must stay normalized as the basis
   !   functions move: it multiplies the derivative of the overlap matrix.
   !
   !   Both are held as whole matrices, both triangles filled. Indices:
   !   (function, function, k-point, spin). In the build for the single
   !   k-point at the zone centre the matrices are real and have no
   !   k-point index. The spin index has the extent one until a spin
   !   polarized force exists.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:,:) :: valeRho
   complex (kind=double), allocatable, dimension (:,:,:,:) :: valeEnergyRho
#else
   real (kind=double), allocatable, dimension (:,:,:) :: valeRhoGamma
   real (kind=double), allocatable, dimension (:,:,:) :: valeEnergyRhoGamma
#endif

   ! How closely two numbers that should be equal must agree in the checks
   !   of this module: to this fraction of the larger of one and their own
   !   magnitude.
   real (kind=double), parameter :: checkTolerance = 1.0e-8_double

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

contains


! The stage: compute the force on every atom and write it (PSEUDOCODE 70.6).
!
! mainSCF calls this once, after the SCF cycle has been left and before the
!   solve that follows the cycle, in a run that asked for the force.
!   forceInputs holds what the converged iteration handed over (the type
!   scfForceInputs of O_SCFData). If the cycle did not converge it was never
!   filled, and this routine says so in the output and computes nothing.
!
! The routine releases the members of forceInputs when it has finished, and
!   every array of this module, so that a second call would start clean.
subroutine computeForce (forceInputs)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants, only: dim3
   use O_AtomicSites, only: numAtomSites
   use O_Potential, only: potDim
   use O_SCFData, only: scfForceInputs

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   type (scfForceInputs), intent (inout) :: forceInputs ! What the
         ! converged iteration handed over. Read here, and released here.

   ! Define local variables.
   real (kind=double), allocatable, dimension (:) :: xcPotCore ! The fit
         ! of the exchange-correlation potential at the core density. The
         ! mesh routine makes it and the routine of the fitted charges
         ! uses it, so it is held here between the two calls.

   ! Log the date and time we start.
   call timeStampStart (35)

   ! Step 1. Without a converged iteration there is nothing to take the
   !   derivative of.
   if (.not. forceInputs%filled) then
      write (20,*)
      write (20,*) "No force was computed: the self-consistent cycle did ",&
            & "not converge."
      call flush (20)
      call timeStampEnd (35)
      return
   endif

   ! Step 2. Refuse a run that is outside the conditions the force has been
   !   derived and coded for. (This stops the run.)
   call refuseOutsidePlainCase

   ! Step 3. The force credits what it finds for a potential site to the
   !   atom of the same number. Make sure the two lists agree. (This stops
   !   the run if they do not.)
   call checkSitesAreAtoms

   ! Step 4. Make room for the nine parts of the force. None is present
   !   until the routine that computes it says so.
   allocate (forceByTerm (dim3,numAtomSites,numForceTerms))
   forceByTerm(:,:,:) = 0.0_double
   termPresent(:) = .false.

   ! Step 5. Form the two density matrices of the converged iteration from
   !   its wave functions, and check them against what the cycle found.
   call formValenceDensityMatrices (forceInputs)

   ! Step 6. The parts of the force. Each will be one call here whose
   !   result is added to its own part of forceByTerm, and which marks that
   !   part present:
   !!     terms 1 to 4 (PSEUDOCODE 73), in this module;
   !!     the mesh part of term 7 (PSEUDOCODE 72), in O_ExchangeCorrelation,
   !!        called before the next because it returns a list that the next
   !!        one needs;
   !!     terms 5 and 6 and the rest of term 7 (PSEUDOCODE 71), in
   !!        O_ElectroStatics.
   !   The first of these (terms 1 to 4) is not coded yet.
   allocate (xcPotCore (potDim))
   call addExchCorrMeshTerm (forceInputs,xcPotCore)
   call addFittedChargeTerms (forceInputs,xcPotCore)
   deallocate (xcPotCore)

   ! Step 7. Add the parts up and write the result.
   call writeForce (forceInputs)

   ! Step 8. Release everything this stage held.
   deallocate (forceByTerm)
#ifndef GAMMA
   deallocate (valeRho)
   deallocate (valeEnergyRho)
#else
   deallocate (valeRhoGamma)
   deallocate (valeEnergyRhoGamma)
#endif
   deallocate (forceInputs%total)
   deallocate (forceInputs%valence)
   deallocate (forceInputs%core)
   deallocate (forceInputs%neutral)
   deallocate (forceInputs%nuclear)
   deallocate (forceInputs%residualByType)
   deallocate (forceInputs%modifiedPot)
   deallocate (forceInputs%potAverage)
   deallocate (forceInputs%xcPotential)
   deallocate (forceInputs%xcEnergyTotal)
   deallocate (forceInputs%xcEnergyCore)
   forceInputs%filled = .false.

   ! Log the date and time we end.
   call timeStampEnd (35)

end subroutine computeForce


! Write the message of a refusal and stop the run.
!
! Every refusal of this module has the same two lines: what the program
!   cannot compute yet, and what to change. The run is stopped with stopMPI
!   and not a bare stop, because in a parallel run the other processes are
!   waiting for work and only an abort ends them too.
subroutine refuseForce (whatWasAsked, whatToChange)

   ! Import necessary modules.
   use O_MPI, only: stopMPI

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   character (len=*), intent (in) :: whatWasAsked ! Completes the sentence
         ! "Imago cannot compute ... yet."
   character (len=*), intent (in) :: whatToChange ! One line of advice.

   write (20,*)
   write (20,*) "Imago cannot compute ",whatWasAsked," yet."
   write (20,*) whatToChange
   call flush (20)
   call stopMPI ("The force was refused: Imago cannot compute " // &
         & whatWasAsked // " yet.")

end subroutine refuseForce


! Refuse a run outside the plain case (DESIGN 42.1; PSEUDOCODE 70.6).
!
! Each condition below is one for which a term of the energy has no
!   derivative in this module yet, or for which the force as coded would be
!   wrong. Goal 10 requires that such a run be refused, or say that its
!   force is incomplete; it is refused. (Whole occupations are tested where
!   the occupations are made, in formValenceDensityMatrices.)
subroutine refuseOutsidePlainCase

   ! Import necessary modules.
   use O_Potential, only: rel, spin, numPlusUJAtoms
   use O_CommandLine, only: excitedQN_n
   use O_KPoints, only: numKPoints, kPointStyleCode, numFullMeshKP, &
         & numPointOps

   ! Make sure that no funny variables are defined.
   implicit none

   if (rel /= 0) then
      call refuseForce ("a force with the relativistic layer", &
            & "Run the force without the relativistic correction.")
   endif

   if (numPlusUJAtoms > 0) then
      call refuseForce ("a force with a Hubbard U correction", &
            & "Run the force without the Hubbard U terms.")
   endif

   if (spin /= 1) then
      call refuseForce ("a force for a spin polarized run", &
            & "Run the force without spin polarization.")
   endif

   if (excitedQN_n /= 0) then
      call refuseForce ("a force with an excited core electron", &
            & "Run the force for the ground state.")
   endif

   ! The k-points. The program normally solves only the k-points that the
   !   symmetry of the structure leaves distinct. A force made from those
   !   alone is wrong atom by atom until it has been averaged over the
   !   symmetry operations, which is not coded yet. So the run must have
   !   solved the whole mesh, or the structure must have no symmetry.
   !
   !   A mesh (style codes 1 and 2) knows how many points it had before it
   !   was reduced. A mesh that was folded only by k and -k being
   !   equivalent is accepted: such a pair carries density matrices that
   !   are complex conjugates of each other, and the force takes the real
   !   part (DESIGN 42.7). That is the case of a structure with no point
   !   operation other than the identity.
   if ((kPointStyleCode == 1) .or. (kPointStyleCode == 2)) then
      if ((numKPoints < numFullMeshKP) .and. (numPointOps > 1)) then
         call refuseForce ("a force from k-points reduced by symmetry", &
               & "Run the force with the whole mesh of k-points.")
      endif
   else

      ! An explicit list of k-points: the program cannot tell whether it is
      !   a whole mesh. Say so and go on.
      write (20,*)
      write (20,*) "NOTE (force): the k-points were given as a list. The ",&
            & "force is correct only if"
      write (20,*) "the list is a whole mesh, or the structure has no ",&
            & "symmetry."
   endif

end subroutine refuseOutsidePlainCase


! Check that potential site s is atom s (DESIGN 42.8; PSEUDOCODE 70.6).
!
! The program keeps two lists: the atomic sites, which carry the basis
!   functions, and the potential sites, which carry the Gaussians of the
!   charge and the potential and the nuclei. Parts of the force are found
!   for a potential site (the force on a nucleus, on a fitting Gaussian, on
!   a mesh) and must be credited to an atom. The force assumes the two
!   lists name the same places in the same order, and this routine stops
!   the run if they do not.
subroutine checkSitesAreAtoms

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: smallThresh
   use O_AtomicSites, only: numAtomSites, atomSites
   use O_PotSites, only: numPotSites, potSites
   use O_MPI, only: stopMPI

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: s ! Site index.

   if (numPotSites /= numAtomSites) then
      write (20,*)
      write (20,*) "The force needs one potential site for each atom, in ",&
            & "the same order."
      write (20,*) "This structure has ",numAtomSites," atoms and ",&
            & numPotSites," potential sites."
      call flush (20)
      call stopMPI ("The force: atoms and potential sites differ in number.")
   endif

   do s = 1, numPotSites
      if (any(abs(potSites(s)%cartPos(:) - atomSites(s)%cartPos(:)) > &
            & smallThresh)) then
         write (20,*)
         write (20,*) "Potential site ",s," and atom ",s," are not at the ",&
               & "same place."
         write (20,*) "The force credits a potential site to the atom of ",&
               & "the same number."
         call flush (20)
         call stopMPI ("The force: a potential site is not at its atom.")
      endif
   enddo

end subroutine checkSitesAreAtoms


! Compare two numbers that should be equal, and stop the run if they are
!   not, naming both.
!
! They must agree to checkTolerance times the larger of one and their own
!   magnitude, so that the test asks for about eight digits whether the
!   numbers are small or large.
subroutine requireAgreement (firstName, firstValue, secondName, secondValue)

   ! Import necessary modules.
   use O_Kinds
   use O_MPI, only: stopMPI

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   character (len=*), intent (in) :: firstName, secondName
   real (kind=double), intent (in) :: firstValue, secondValue

   ! Define local variables.
   real (kind=double) :: allowedDifference

   allowedDifference = checkTolerance * &
         & max(1.0_double,abs(firstValue),abs(secondValue))

   if (abs(firstValue - secondValue) > allowedDifference) then
      write (20,*)
      write (20,*) "The force stage found two numbers that should agree ",&
            & "and do not:"
      write (20,fmt="(3x,a,' = ',es24.16)") firstName, firstValue
      write (20,fmt="(3x,a,' = ',es24.16)") secondName, secondValue
      write (20,*) "The wave functions on file are then not those of the ",&
            & "converged iteration,"
      write (20,*) "and no force can be made from them."
      call flush (20)
      call stopMPI ("The force: a check of the density matrices failed.")
   endif

end subroutine requireAgreement


! Form the two density matrices of the converged iteration, for every
!   k-point, and check them (DESIGN 42.6, 42.12; PSEUDOCODE 70.7).
!
! WHERE THE WAVE FUNCTIONS COME FROM. makeValenceRho releases the
!   eigenvalues, the wave functions and the occupations at the end of every
!   iteration. What remains is on file: each solve writes its eigenvalues
!   and wave functions there. When this routine runs, the file holds those
!   of the last solve inside the SCF loop, which is the converged
!   iteration. So the eigenvalues are read back, the occupations are made
!   from them again by the routine the cycle uses (populateStates), and the
!   wave functions are read one k-point at a time.
!
! THE ARRAYS OF THE SOLVER. populateStates reads the array of eigenvalues of
!   the module O_SecularEquation, and readDataSCF delivers wave functions
!   into the array of that module. Both arrays have been released, so this
!   routine allocates them for its own use and releases them again.
!
! HOW THE MATRICES ARE BUILT. As makeValenceRho builds its density matrix
!   (PSEUDOCODE 31): the occupied columns are scaled by the square root of
!   their weight and one rank-k update (zherk, or dsyrk in the real build)
!   forms their sum of outer products, which runs far faster than one
!   update for each state. For the energy-weighted matrix the weight is
!   occupation times eigenvalue, which may have either sign. A weight that
!   is negative has no real square root, so its column is scaled by the
!   root of the magnitude, gathered in a second group, and that group's
!   update is subtracted. The update fills the upper triangle; the lower
!   is then filled from it, because the routines that will use these
!   matrices read whole ones.
!
! THE CHECKS. Five pairs of numbers that must agree, or the run stops:
!
!!     the electrons counted from the occupations, against the number of
!!        valence electrons of the input;
!!     the trace of the density matrix with the overlap matrix, against
!!        that count;
!!     the same trace, against the one the cycle found (electronCount);
!!     the trace of the energy-weighted density matrix with the overlap
!!        matrix, against the sum of the occupied eigenvalues;
!!     that sum, against the one the cycle found (occupiedEnergy).
!
!   The traces with the overlap matrix test the matrices themselves: a
!   wave function is normalized against the overlap, so each occupied
!   state adds exactly its occupation to the first trace and its
!   occupation times its eigenvalue to the second. The two comparisons
!   with the cycle test that these are the wave functions of the converged
!   iteration and of no other.
subroutine formValenceDensityMatrices (forceInputs)

   ! Import necessary modules.
   use HDF5
   use O_Kinds
   use O_Constants, only: smallThresh
   use O_Input, only: numStates, numElectrons
   use O_Potential, only: spin
   use O_AtomicSites, only: valeDim
   use O_KPoints, only: numKPoints, kPointWeight, kPointIntgCode
   use O_Populate, only: populateStates, cleanUpPopulation, &
         & electronPopulation, electronPopulation_LAT
   use O_SCFEigValHDF5, only: eigenValues_did, states
   use O_SCFIntegralsHDF5, only: atomOverlap_did, packedVVDims
   use O_SCFData, only: scfForceInputs
   use O_MPI, only: stopMPI
#ifndef GAMMA
   use zherkInterface
   use O_SecularEquation, only: energyEigenValues, valeVale, readDataSCF, &
         & cleanUpSecularEqn
   use O_MatrixSubs, only: readPackedMatrix, matrixElementMult, packMatrix
#else
   use dsyrkInterface
   use O_SecularEquation, only: energyEigenValues, valeValeGamma, &
         & cleanUpSecularEqn
   use O_SCFEigVecHDF5, only: eigenVectors_did, valeStates
   use O_MatrixSubs, only: readPackedMatrix, matrixElementMultGamma, &
         & packMatrixGamma
#endif

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   type (scfForceInputs), intent (in) :: forceInputs ! What the converged
         ! iteration handed over; the two numbers of the cycle are read.

   ! Define local variables.
   integer :: i ! K-point index.
   integer :: h ! Spin index.
   integer :: n ! State index.
   integer :: mu, nu ! Indices of valence functions.
   integer :: hdferr ! Status that each HDF5 read returns.
   integer :: dim1 ! 2 if a packed matrix has a real and an imaginary part,
         ! 1 if it is real.
   integer :: counter ! Place in the one-dimensional list of occupations.
   integer :: numPositive ! Columns gathered with a positive weight.
   integer :: numNegative ! Columns gathered with a negative weight.
   integer :: negativeFill ! Where the next negative column goes.
   real (kind=double) :: fraction ! How full a state is: 0 empty, 1 full.
   real (kind=double) :: stateWeight ! The weight of one state in a sum.
   real (kind=double) :: traceOfOneKPoint ! One k-point's part of a trace.
   real (kind=double) :: electronsFound ! Sum of the occupations.
   real (kind=double) :: occupiedEnergySum ! Sum of occupation times
         ! eigenvalue.
   real (kind=double) :: electronsByTrace ! Trace of the density matrix
         ! with the overlap matrix, over all k-points.
   real (kind=double) :: energyByTrace ! Trace of the energy-weighted
         ! density matrix with the overlap matrix, over all k-points.
   real (kind=double), allocatable, dimension (:,:,:) :: occupation ! The
         ! occupation of every state, with the weight of its k-point
         ! included. Indices: (state, k-point, spin).
   real (kind=double), allocatable, dimension (:,:) :: packedOverlap ! The
         ! overlap matrix of one k-point as it is stored: the upper
         ! triangle, column by column.
   real (kind=double), allocatable, dimension (:,:) :: packedDensity ! One
         ! of the two density matrices in the same packed form.
   character (len=120) :: refusalText ! The text of the refusal of partly
         ! filled states, which names the state.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:) :: scaledColumns
#else
   real (kind=double), allocatable, dimension (:,:) :: scaledColumns
#endif
         ! The wave functions of the occupied states of one k-point and
         ! spin, each scaled by the square root of the magnitude of its
         ! weight; the columns of positive weight first.

   ! A packed matrix has two components (real, imaginary) or one.
#ifndef GAMMA
   dim1 = 2
#else
   dim1 = 1
#endif

   ! Allocate the arrays of the solver that this routine fills for itself
   !   (see the head comment).
   allocate (energyEigenValues (numStates,numKPoints,spin))
#ifndef GAMMA
   allocate (valeVale (valeDim,numStates,spin))
   valeVale(:,:,:) = cmplx(0.0_double,0.0_double,double)
#else
   allocate (valeValeGamma (valeDim,numStates,spin))
   valeValeGamma(:,:,:) = 0.0_double
#endif

   ! Allocate the two density matrices of the module, and the work arrays.
#ifndef GAMMA
   allocate (valeRho       (valeDim,valeDim,numKPoints,spin))
   allocate (valeEnergyRho (valeDim,valeDim,numKPoints,spin))
   valeRho(:,:,:,:)       = cmplx(0.0_double,0.0_double,double)
   valeEnergyRho(:,:,:,:) = cmplx(0.0_double,0.0_double,double)
#else
   allocate (valeRhoGamma       (valeDim,valeDim,spin))
   allocate (valeEnergyRhoGamma (valeDim,valeDim,spin))
   valeRhoGamma(:,:,:)       = 0.0_double
   valeEnergyRhoGamma(:,:,:) = 0.0_double
#endif
   allocate (occupation    (numStates,numKPoints,spin))
   allocate (scaledColumns (valeDim,numStates))
   allocate (packedOverlap (dim1,valeDim*(valeDim+1)/2))
   allocate (packedDensity (dim1,valeDim*(valeDim+1)/2))

   ! Read the eigenvalues of the last solve inside the SCF loop.
   do i = 1, numKPoints
      do h = 1, spin
         call h5dread_f (eigenValues_did(i,h),H5T_NATIVE_DOUBLE,&
               & energyEigenValues(:,i,h),states,hdferr)
         if (hdferr /= 0) then
            call stopMPI ("The force: cannot read the energy eigenvalues.")
         endif
      enddo
   enddo

   ! Make the occupations from them, by the routine the cycle uses. (It
   !   also writes its line "Highest Occupied Energy" to the output again.)
   call populateStates

   ! Put the occupations in the form (state, k-point, spin) with the weight
   !   of the k-point included, exactly as makeValenceRho does. Under
   !   tetrahedron integration they already have that shape, in a
   !   convention that sums to one for a full band; the factor 2/spin
   !   converts it to the convention of the k-point weights, which sum to
   !   two. Otherwise they are one list in the order k-point, spin, state.
   if (kPointIntgCode == 1) then
      occupation(:,:,:) = electronPopulation_LAT(:,:,:) * 2.0_double / &
            & real(spin,double)
   else
      counter = 0
      do i = 1, numKPoints
         do h = 1, spin
            do n = 1, numStates
               counter = counter + 1
               occupation(n,i,h) = electronPopulation(counter)
            enddo
         enddo
      enddo
   endif

   ! Whole occupations (DESIGN 42.1). A full state at k-point i holds the
   !   weight of the k-point divided by the number of spin directions.
   !   A state that is neither full nor empty means the levels at the
   !   Fermi energy are partly filled, by degeneracy or by thermal
   !   smearing, and the force for that case is not coded.
   do i = 1, numKPoints
      do h = 1, spin
         do n = 1, numStates
            fraction = occupation(n,i,h) * real(spin,double) / &
                  & kPointWeight(i)
            if ((abs(fraction) > checkTolerance) .and. &
                  & (abs(fraction - 1.0_double) > checkTolerance)) then
               write (refusalText,fmt="(a,i0,a,i0,a,f10.6,a)") &
                     & "a force with partly filled states (state ",n,&
                     & " at k-point ",i," is filled to ",fraction,")"
               call refuseForce (trim(refusalText), &
                     & "Run the force for a system with a gap and no " // &
                     & "thermal smearing.")
            endif
         enddo
      enddo
   enddo

   ! Initialize the sums that are checked at the end.
   electronsFound    = 0.0_double
   occupiedEnergySum = 0.0_double
   electronsByTrace  = 0.0_double
   energyByTrace     = 0.0_double

   do i = 1, numKPoints
      do h = 1, spin

         ! Bring in the wave functions of this k-point and spin.
#ifndef GAMMA
         call readDataSCF (h,i,numStates,0)
#else
         ! readDataSCF reads nothing in this build: it expects the wave
         !   functions to be still in the solver's array, and here they
         !   are not. Every solve writes them to the file, so they are
         !   read from there.
         call h5dread_f (eigenVectors_did(1,i,h),H5T_NATIVE_DOUBLE,&
               & valeValeGamma(:,:numStates,h),valeStates,hdferr)
         if (hdferr /= 0) then
            call stopMPI ("The force: cannot read the wave functions.")
         endif
#endif

         ! THE DENSITY MATRIX. Gather the occupied columns, each scaled by
         !   the square root of its occupation, and add up what they hold.
         !   A state is skipped when its occupation is negligible, by the
         !   test makeValenceRho uses. No occupation is negative in the
         !   plain case, which the test of whole occupations above has
         !   made sure of.
         numPositive = 0
         do n = 1, numStates
            if (abs(occupation(n,i,h)) < smallThresh) cycle
            numPositive = numPositive + 1
#ifndef GAMMA
            scaledColumns(:,numPositive) = sqrt(occupation(n,i,h)) * &
                  & valeVale(:,n,h)
#else
            scaledColumns(:,numPositive) = sqrt(occupation(n,i,h)) * &
                  & valeValeGamma(:,n,h)
#endif
            electronsFound = electronsFound + occupation(n,i,h)
            occupiedEnergySum = occupiedEnergySum + occupation(n,i,h) * &
                  & energyEigenValues(n,i,h)
         enddo
         if (numPositive > 0) then
#ifndef GAMMA
            call zherk ('U','N',valeDim,numPositive,1.0_double,&
                  & scaledColumns(1,1),valeDim,1.0_double,&
                  & valeRho(:,:,i,h),valeDim)
#else
            call dsyrk ('U','N',valeDim,numPositive,1.0_double,&
                  & scaledColumns(1,1),valeDim,1.0_double,&
                  & valeRhoGamma(:,:,h),valeDim)
#endif
         endif

         ! THE ENERGY-WEIGHTED DENSITY MATRIX. The weight of a state is its
         !   occupation times its eigenvalue. Count the columns of each
         !   sign first, so that the positive ones can be gathered at the
         !   front and the negative ones behind them.
         numPositive = 0
         numNegative = 0
         do n = 1, numStates
            if (abs(occupation(n,i,h)) < smallThresh) cycle
            stateWeight = occupation(n,i,h) * energyEigenValues(n,i,h)
            if (stateWeight > 0.0_double) then
               numPositive = numPositive + 1
            else if (stateWeight < 0.0_double) then
               numNegative = numNegative + 1
            endif
         enddo
         negativeFill = numPositive
         numPositive  = 0
         do n = 1, numStates
            if (abs(occupation(n,i,h)) < smallThresh) cycle
            stateWeight = occupation(n,i,h) * energyEigenValues(n,i,h)
            if (stateWeight > 0.0_double) then
               numPositive = numPositive + 1
#ifndef GAMMA
               scaledColumns(:,numPositive) = sqrt(stateWeight) * &
                     & valeVale(:,n,h)
#else
               scaledColumns(:,numPositive) = sqrt(stateWeight) * &
                     & valeValeGamma(:,n,h)
#endif
            else if (stateWeight < 0.0_double) then
               negativeFill = negativeFill + 1
#ifndef GAMMA
               scaledColumns(:,negativeFill) = sqrt(-stateWeight) * &
                     & valeVale(:,n,h)
#else
               scaledColumns(:,negativeFill) = sqrt(-stateWeight) * &
                     & valeValeGamma(:,n,h)
#endif
            endif
         enddo
#ifndef GAMMA
         if (numPositive > 0) then
            call zherk ('U','N',valeDim,numPositive,1.0_double,&
                  & scaledColumns(1,1),valeDim,1.0_double,&
                  & valeEnergyRho(:,:,i,h),valeDim)
         endif
         if (numNegative > 0) then
            call zherk ('U','N',valeDim,numNegative,-1.0_double,&
                  & scaledColumns(1,numPositive+1),valeDim,1.0_double,&
                  & valeEnergyRho(:,:,i,h),valeDim)
         endif
#else
         if (numPositive > 0) then
            call dsyrk ('U','N',valeDim,numPositive,1.0_double,&
                  & scaledColumns(1,1),valeDim,1.0_double,&
                  & valeEnergyRhoGamma(:,:,h),valeDim)
         endif
         if (numNegative > 0) then
            call dsyrk ('U','N',valeDim,numNegative,-1.0_double,&
                  & scaledColumns(1,numPositive+1),valeDim,1.0_double,&
                  & valeEnergyRhoGamma(:,:,h),valeDim)
         endif
#endif

         ! Fill the lower triangle of both from the upper: each matrix is
         !   Hermitian (symmetric in the real build).
         do nu = 1, valeDim
            do mu = nu+1, valeDim
#ifndef GAMMA
               valeRho(mu,nu,i,h)       = conjg(valeRho(nu,mu,i,h))
               valeEnergyRho(mu,nu,i,h) = conjg(valeEnergyRho(nu,mu,i,h))
#else
               valeRhoGamma(mu,nu,h)       = valeRhoGamma(nu,mu,h)
               valeEnergyRhoGamma(mu,nu,h) = valeEnergyRhoGamma(nu,mu,h)
#endif
            enddo
         enddo
      enddo ! h (spin)

      ! THE TWO FREE CHECKS of this k-point (DESIGN 42.6), with the overlap
      !   matrix in the orthogonalized valence functions as the setup
      !   stored it. Each matrix is packed as makeValenceRho packs its
      !   density matrix, and the element-by-element product of two packed
      !   Hermitian matrices is the trace of their product. The trace is
      !   taken into a variable that starts from zero for each k-point,
      !   because the real build's routine doubles what it is handed.
      !   (Spin direction 1 is the only one in the plain case.)
      call readPackedMatrix (atomOverlap_did(i),packedOverlap,packedVVDims,&
            & dim1,valeDim)

      traceOfOneKPoint = 0.0_double
#ifndef GAMMA
      call packMatrix (valeRho(:,:,i,1),packedDensity,valeDim)
      call matrixElementMult (traceOfOneKPoint,packedOverlap,packedDensity,&
            & dim1,valeDim)
#else
      call packMatrixGamma (valeRhoGamma(:,:,1),packedDensity,valeDim)
      call matrixElementMultGamma (traceOfOneKPoint,packedOverlap,&
            & packedDensity,dim1,valeDim)
#endif
      electronsByTrace = electronsByTrace + traceOfOneKPoint

      traceOfOneKPoint = 0.0_double
#ifndef GAMMA
      call packMatrix (valeEnergyRho(:,:,i,1),packedDensity,valeDim)
      call matrixElementMult (traceOfOneKPoint,packedOverlap,packedDensity,&
            & dim1,valeDim)
#else
      call packMatrixGamma (valeEnergyRhoGamma(:,:,1),packedDensity,valeDim)
      call matrixElementMultGamma (traceOfOneKPoint,packedOverlap,&
            & packedDensity,dim1,valeDim)
#endif
      energyByTrace = energyByTrace + traceOfOneKPoint
   enddo ! i (k-point)

   ! Release the occupations, the arrays of the solver, and the work arrays.
   call cleanUpPopulation
   call cleanUpSecularEqn
   deallocate (occupation)
   deallocate (scaledColumns)
   deallocate (packedOverlap)
   deallocate (packedDensity)

   ! Write the numbers, then hold them against each other (see the head
   !   comment for what each comparison shows).
   write (20,*)
   write (20,*) "Force: checks of the density matrices"
   write (20,fmt="(3x,a,f20.12)") &
         & "Electrons, from the occupations:          ",electronsFound
   write (20,fmt="(3x,a,f20.12)") &
         & "Electrons, from the density matrix:       ",electronsByTrace
   write (20,fmt="(3x,a,f20.12)") &
         & "Electrons, as the cycle found them:       ",&
         & forceInputs%electronCount
   write (20,fmt="(3x,a,f20.12)") &
         & "Occupied eigenvalues, summed:             ",occupiedEnergySum
   write (20,fmt="(3x,a,f20.12)") &
         & "Occupied eigenvalues, from the matrix:    ",energyByTrace
   write (20,fmt="(3x,a,f20.12)") &
         & "Occupied eigenvalues, as the cycle found: ",&
         & forceInputs%occupiedEnergy
   call flush (20)

   call requireAgreement ("electrons from the occupations",electronsFound,&
         & "valence electrons of the input",real(numElectrons,double))
   call requireAgreement ("electrons from the density matrix",&
         & electronsByTrace,"electrons from the occupations",electronsFound)
   call requireAgreement ("electrons from the density matrix",&
         & electronsByTrace,"electrons the cycle found",&
         & forceInputs%electronCount)
   call requireAgreement ("occupied eigenvalues from the matrix",&
         & energyByTrace,"occupied eigenvalues summed",occupiedEnergySum)
   call requireAgreement ("occupied eigenvalues summed",occupiedEnergySum,&
         & "occupied eigenvalues the cycle found",forceInputs%occupiedEnergy)

end subroutine formValenceDensityMatrices


! Add the part of the force that comes from the mesh on which the
!   exchange-correlation energy is summed: the part xc-mesh (DESIGN 44.4,
!   parts B and C; PSEUDOCODE 72.5).
!
! The work is done by exchCorrMeshForce of O_ExchangeCorrelation, beside
!   the code that lays the mesh out, and the physics is explained at its
!   head. In short: the points of the mesh ride on the atoms, so the fit
!   of the exchange-correlation energy made on them changes when an atom
!   moves, even with the charge held fixed. That routine also returns the
!   fit of the exchange-correlation potential at the core density, which
!   addFittedChargeTerms needs for the part xc-exact; so this routine is
!   called first.
!
! Potential site s is atom s (checkSitesAreAtoms), so what is returned for
!   a site is added to the atom of the same number.
subroutine addExchCorrMeshTerm (forceInputs,xcPotCore)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3
   use O_PotSites, only: numPotSites
   use O_SCFData, only: scfForceInputs
   use O_ExchangeCorrelation, only: exchCorrMeshForce

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   type (scfForceInputs), intent (in) :: forceInputs ! What the converged
         ! iteration handed over: the fitted charges and potentials.
   real (kind=double), dimension (:), intent (out) :: xcPotCore ! The fit
         ! of the exchange-correlation potential at the core density.

   ! Define local variables.
   real (kind=double), allocatable, dimension (:,:) :: workXCMesh ! The
         ! force from the mesh, as returned: (x y z, potential site).

   ! The routine adds to its result array, so it starts from zero.
   allocate (workXCMesh (dim3,numPotSites))
   workXCMesh(:,:) = 0.0_double
   call exchCorrMeshForce (forceInputs%total,forceInputs%core,&
         & forceInputs%xcEnergyTotal,forceInputs%xcEnergyCore,workXCMesh,&
         & xcPotCore)

   ! Add the result to its part of the force, and mark the part present.
   forceByTerm(:,:,termXCMesh) = forceByTerm(:,:,termXCMesh) + &
         & workXCMesh(:,:)
   termPresent(termXCMesh) = .true.

   deallocate (workXCMesh)

end subroutine addExchCorrMeshTerm


! Add the parts of the force that come from the fitted charges: the parts
!   fit-overlap, electrostatic, xc-overlap and xc-exact (DESIGN 42.10, 44.4,
!   44.6; PSEUDOCODE 71.7).
!
! The work is done by fittedChargeForce of O_ElectroStatics, beside the
!   code that builds the integrals it differentiates. That routine returns
!   the force from the electrostatic energy of the fitted charges, and the
!   derivative of the overlap of the fitting Gaussians under each
!   "weighting" it is given: a pair of coefficient lists, one for each of
!   the two Gaussians of a pair. It does not know what a weighting means.
!   This routine does, and makes them:
!
!!     w   on the second Gaussian   on the first    both move   adds to
!!     1   -modifiedPot             valence         yes         fit-overlap
!!     2   xcEnergyTotal            total           yes         xc-overlap
!!     3   -xcEnergyCore            core            yes         xc-overlap
!!     4   xcPotential              total           no          xc-exact
!!     5   -xcPotCore               core            no          xc-exact
!
!   WEIGHTING 1. The valence charge q is fitted by solving S q = (the
!   density projected on the Gaussians), with S the overlap. When an atom
!   moves S changes, and so does the fit. The energy feels that through
!   the potential, and the result is -vhat . dS . q, where vhat is the
!   modified potential (DESIGN 42.4).
!
!   WEIGHTINGS 2 AND 3. The exchange-correlation energy is summed on a mesh
!   and then held as fitted lists, for the total charge and for the core
!   charge. In the form of that energy which the total force uses (form 1,
!   DESIGN 44.4), part A is q_tot . dS . e_tot - q_core . dS . e_core.
!
!   WEIGHTINGS 4 AND 5. The other form of the exchange-correlation term
!   (form 2, DESIGN 44.6) takes the mesh as exact. The energy then changes
!   only because the Gaussians that carry the charge move with their atom,
!   and each feels the exchange-correlation potential: the fitted
!   potential at the total density for the total charge, less the fitted
!   potential at the core density (xcPotCore, which the mesh routine made)
!   for the core charge. Only the Gaussian that carries the charge moves,
!   so only its site is credited. The forces of this form do not add up
!   to zero over the atoms; how far they are from it measures the error
!   of the fit, and writeForce prints it. This part is printed beside the
!   total force and is never added to it.
!
! Potential site s is atom s (checkSitesAreAtoms), so what is returned for
!   a site is added to the atom of the same number.
subroutine addFittedChargeTerms (forceInputs,xcPotCore)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3
   use O_Potential, only: potDim
   use O_PotSites, only: numPotSites
   use O_SCFData, only: scfForceInputs
   use O_ElectroStatics, only: fittedChargeForce

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   type (scfForceInputs), intent (in) :: forceInputs ! What the converged
         ! iteration handed over: the fitted charges and potentials.
   real (kind=double), dimension (:), intent (in) :: xcPotCore ! The fit
         ! of the exchange-correlation potential at the core density, from
         ! addExchCorrMeshTerm.

   ! Define local variables.
   integer, parameter :: numOverlapWeights = 5 ! The weightings asked for.
   real (kind=double), allocatable, dimension (:,:) :: weightOnSecond ! For
         ! each weighting, the list for the second Gaussian of a pair:
         ! (potential Gaussian, weighting).
   real (kind=double), allocatable, dimension (:,:) :: weightOnFirst ! The
         ! same for the first Gaussian.
   logical, dimension (numOverlapWeights) :: creditBothSites ! Whether both
         ! Gaussians of a pair move, each with its own site.
   real (kind=double), allocatable, dimension (:,:,:) :: workOverlap ! The
         ! force from the overlap under each weighting, as returned:
         ! (x y z, potential site, weighting).
   real (kind=double), allocatable, dimension (:,:) :: workElectrostatic
         ! The force from the electrostatic energy: (x y z, potential site).

   allocate (weightOnSecond    (potDim,numOverlapWeights))
   allocate (weightOnFirst     (potDim,numOverlapWeights))
   allocate (workOverlap       (dim3,numPotSites,numOverlapWeights))
   allocate (workElectrostatic (dim3,numPotSites))

   ! Make the five weightings of the table above. (The spin index of
   !   modifiedPot and of xcPotential has the extent one in the plain
   !   case.)
   weightOnSecond(:,1) = -forceInputs%modifiedPot(:,1)
   weightOnFirst(:,1)  =  forceInputs%valence(:)
   weightOnSecond(:,2) =  forceInputs%xcEnergyTotal(:)
   weightOnFirst(:,2)  =  forceInputs%total(:)
   weightOnSecond(:,3) = -forceInputs%xcEnergyCore(:)
   weightOnFirst(:,3)  =  forceInputs%core(:)
   weightOnSecond(:,4) =  forceInputs%xcPotential(:,1)
   weightOnFirst(:,4)  =  forceInputs%total(:)
   weightOnSecond(:,5) = -xcPotCore(:)
   weightOnFirst(:,5)  =  forceInputs%core(:)
   creditBothSites(1:3) = .true.
   creditBothSites(4:5) = .false.

   ! The routine adds to its two result arrays, so they start from zero.
   !   It is called once with every site as the first site; dealing the
   !   sites among the processes is a later step.
   workOverlap(:,:,:)     = 0.0_double
   workElectrostatic(:,:) = 0.0_double
   call fittedChargeForce (1,numPotSites,forceInputs%total,&
         & forceInputs%valence,forceInputs%neutral,forceInputs%nuclear,&
         & forceInputs%residualByType,numOverlapWeights,weightOnSecond,&
         & weightOnFirst,creditBothSites,workOverlap,workElectrostatic)

   ! Add each result to its part of the force, and mark the part present.
   forceByTerm(:,:,termFitOverlap) = forceByTerm(:,:,termFitOverlap) + &
         & workOverlap(:,:,1)
   forceByTerm(:,:,termXCOverlap) = forceByTerm(:,:,termXCOverlap) + &
         & workOverlap(:,:,2) + workOverlap(:,:,3)
   forceByTerm(:,:,termXCExact) = forceByTerm(:,:,termXCExact) + &
         & workOverlap(:,:,4) + workOverlap(:,:,5)
   forceByTerm(:,:,termElectrostatic) = &
         & forceByTerm(:,:,termElectrostatic) + workElectrostatic(:,:)
   termPresent(termFitOverlap)    = .true.
   termPresent(termXCOverlap)     = .true.
   termPresent(termXCExact)       = .true.
   termPresent(termElectrostatic) = .true.

   deallocate (weightOnSecond)
   deallocate (weightOnFirst)
   deallocate (workOverlap)
   deallocate (workElectrostatic)

end subroutine addFittedChargeTerms


! Add the parts of the force up and write the result (DESIGN 42.13;
!   PSEUDOCODE 70.8).
!
! TO THE MAIN OUTPUT, for a person: which parts are present and which are
!   absent; the force on each atom; the sum of the forces over the atoms;
!   the same sum for each part; and two numbers that size a known
!   shortfall of the force (below). With the output category "detail"
!   switched on, each part is also printed atom by atom.
!
! TO THE FILE fort.98, for a program: one header line and one line for each
!   atom, in a fixed layout, with every digit.
!
! THE SUM OVER THE ATOMS IS A CHECK. Moving every atom by the same amount
!   changes nothing, so the forces must add up to zero, and so must each
!   part by itself. The one exception is xc-exact: its sum is not zero and
!   measures the error of the fit behind it (DESIGN 44.6), and it is
!   labelled so.
!
! THE LEVEL. A force that has every part is written as "exact", the only
!   level of precision that exists so far (ARCHITECTURE 20.7). A force with
!   a part absent is written as "partial", so that no reader, person or
!   program, can take it for a complete one.
!
! THE TWO NUMBERS. The fit of the valence charge is corrected so that it
!   holds exactly the right number of electrons. The potential that the
!   Hamiltonian is built from lacks the matching term, so the force falls
!   short of the derivative of the energy by an amount that these two
!   numbers size together: the average of the fitted potential, and the
!   electrons that the fit missed before it was corrected (DESIGN 42.4).
!
! A CHECK OF THE MODIFIED POTENTIAL follows them: its integral over all
!   space, which every part of the force assumes to be zero (see where it
!   is written, below).
subroutine writeForce (forceInputs)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3
   use O_AtomicSites, only: numAtomSites, atomSites
   use O_AtomicTypes, only: atomTypes
   use O_Potential, only: intgConsts ! Integral of each potential Gaussian.
   use O_SCFData, only: scfForceInputs
   use O_Verboseness, only: isVerbose, VERB_DETAIL

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   type (scfForceInputs), intent (in) :: forceInputs ! What the converged
         ! iteration handed over; its two numbers for the output are read.

   ! Define local variables.
   integer :: a ! Atom index.
   integer :: t ! Index of a part of the force.
   logical :: forceIsComplete ! True when every part of the total is
         ! present.
   character (len=7) :: levelName ! "exact" or "partial".
   character (len=3) :: elementOfAtom ! The element name of one atom.
   character (len=200) :: presentNames ! The names of the parts present.
   character (len=200) :: absentNames  ! The names of the parts absent.
   real (kind=double), allocatable, dimension (:,:) :: totalForce ! The
         ! force on each atom: (x y z, atom).
   real (kind=double), dimension (dim3) :: sumOfTotal ! The total force
         ! summed over the atoms.
   real (kind=double), dimension (dim3,numForceTerms) :: sumByTerm ! Each
         ! part summed over the atoms.
   real (kind=double) :: potIntegral ! The integral of the modified
         ! potential over all space, which should be zero.
   real (kind=double) :: potMagnitude ! The same sum with every term
         ! taken positive: the scale to hold potIntegral against.
   real (kind=double) :: potRelative ! potIntegral over potMagnitude.

   ! Add up the total. It is the first eight parts: terms 1 to 6, and form
   !   1 of the exchange-correlation term (xc-overlap and xc-mesh). Form 2
   !   (xc-exact) is the alternative to form 1 and is never added. Form 1
   !   is the one in the total because it is the derivative of the energy
   !   that the run reports; the two forms are still to be compared
   !   (DESIGN 44.1).
   allocate (totalForce (dim3,numAtomSites))
   totalForce(:,:) = 0.0_double
   forceIsComplete = .true.
   do t = 1, numForceTerms
      if (t == termXCExact) cycle
      if (termPresent(t)) then
         totalForce(:,:) = totalForce(:,:) + forceByTerm(:,:,t)
      else
         forceIsComplete = .false.
      endif
   enddo
   if (forceIsComplete) then
      levelName = "exact"
   else
      levelName = "partial"
   endif

   ! The sums over the atoms.
   sumOfTotal(:) = sum(totalForce(:,:),dim=2)
   do t = 1, numForceTerms
      sumByTerm(:,t) = sum(forceByTerm(:,:,t),dim=2)
   enddo

   ! The names of the parts that are present and of those that are absent,
   !   each as one list separated by commas.
   presentNames = ""
   absentNames  = ""
   do t = 1, numForceTerms
      if (termPresent(t)) then
         if (len_trim(presentNames) > 0) then
            presentNames = trim(presentNames) // ","
         endif
         presentNames = trim(presentNames) // trim(termName(t))
      else
         if (len_trim(absentNames) > 0) then
            absentNames = trim(absentNames) // ","
         endif
         absentNames = trim(absentNames) // trim(termName(t))
      endif
   enddo
   if (len_trim(presentNames) == 0) presentNames = "none"
   if (len_trim(absentNames)  == 0) absentNames  = "none"

   ! The main output.
   write (20,*)
   write (20,*) "Force on each atom (hartree/bohr)"
   write (20,*) "   Level of precision: ",trim(levelName)
   write (20,*) "   Parts present: ",trim(presentNames)
   write (20,*) "   Parts absent:  ",trim(absentNames)
   if (.not. forceIsComplete) then
      write (20,*) "   THIS FORCE IS INCOMPLETE: the parts listed as ",&
            & "absent are not in it."
   endif
   write (20,*) "   Atom  El.              x                   y",&
         & "                   z"
   do a = 1, numAtomSites
      elementOfAtom = atomTypes(atomSites(a)%atomTypeAssn)%elementName
      write (20,fmt="(3x,i6,2x,a3,3(1x,f19.12))") a, elementOfAtom, &
            & totalForce(:,a)
   enddo
   write (20,fmt="(3x,a,3(1x,es14.6))") "Sum over the atoms:       ",&
         & sumOfTotal(:)
   do t = 1, numForceTerms
      if (.not. termPresent(t)) cycle
      if (t == termXCExact) then
         ! Not a check: this sum measures the error of the fit.
         write (20,fmt="(3x,a,a13,3(1x,es14.6),a)") "Sum of part ",&
               & termName(t), sumByTerm(:,t), "  (error of the fit)"
      else
         write (20,fmt="(3x,a,a13,3(1x,es14.6))") "Sum of part ",&
               & termName(t), sumByTerm(:,t)
      endif
   enddo
   write (20,fmt="(3x,a,f18.12)") &
         & "Average of the fitted potential:         ",&
         & forceInputs%potAverage(1)
   write (20,fmt="(3x,a,es18.8)") &
         & "Electrons missed by the uncorrected fit: ",&
         & forceInputs%electronDiff

   ! A check of the modified potential. Each of its coefficients times the
   !   integral of its Gaussian over all space, summed, is the integral of
   !   the modified potential, and every part of the force assumes that it
   !   is zero. The cycle made it zero by subtracting the fit of a constant
   !   (step 15a of makeSCFPot), so what is left is rounding: it is printed
   !   beside its size relative to the same sum taken with every term
   !   positive, which is 1e-12 or less when all is well. A larger number
   !   means the fit of the constant was poor, which happens when the
   !   potential Gaussians of the system are nearly dependent on each
   !   other, and the force is then not to be trusted.
   potIntegral  = sum(intgConsts(:) * forceInputs%modifiedPot(:,1))
   potMagnitude = sum(abs(intgConsts(:) * forceInputs%modifiedPot(:,1)))
   if (potMagnitude > 0.0_double) then
      potRelative = potIntegral / potMagnitude
   else
      potRelative = 0.0_double
   endif
   write (20,fmt="(3x,a,es18.8)") &
         & "Integral of the modified potential:      ",potIntegral
   write (20,fmt="(3x,a,es18.8,a)") &
         & "   relative to its magnitude:            ",potRelative,&
         & "  (should be zero)"
   if (abs(potRelative) > checkTolerance) then
      write (20,*) "WARNING (force): the integral of the modified ",&
            & "potential is not zero."
      write (20,*) "The potential Gaussians of this system are nearly ",&
            & "dependent; do not trust this force."
   endif

   ! Each part atom by atom, for a reader who asked how the result is
   !   built.
   if (isVerbose(VERB_DETAIL)) then
      do t = 1, numForceTerms
         if (.not. termPresent(t)) cycle
         write (20,*) "   Part ",trim(termName(t)),":"
         do a = 1, numAtomSites
            elementOfAtom = atomTypes(atomSites(a)%atomTypeAssn)%elementName
            write (20,fmt="(3x,i6,2x,a3,3(1x,f19.12))") a, elementOfAtom, &
                  & forceByTerm(:,a,t)
         enddo
      enddo
   endif
   call flush (20)

   ! The file for a program. One header line that names the units, the
   !   level, the parts present and the number of atoms; then one line for
   !   each atom.
   open (unit=98,file='fort.98',status='unknown',form='formatted')
   write (98,fmt="(a,a,a,a,a,i0)") "# force  units=hartree/bohr  level=",&
         & trim(levelName),"  terms=",trim(presentNames),"  atoms=",&
         & numAtomSites
   do a = 1, numAtomSites
      elementOfAtom = atomTypes(atomSites(a)%atomTypeAssn)%elementName
      write (98,fmt="(i8,1x,a3,3(1x,es24.16))") a, elementOfAtom, &
            & totalForce(:,a)
   enddo
   close (98)

   deallocate (totalForce)

end subroutine writeForce


end module O_Force
