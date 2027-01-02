!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_Imago

contains

subroutine Imago

   ! Import necessary modules. Note that 
   use O_SCFHDF5
   use O_PSCFHDF5
   use O_CommandLine
   use O_TimeStamps, only: initOperationLabels, printRunTiming
   use O_ElementData,     only: initElementData
   use O_MethodCitations, only: printMethodsBlock
   use O_MPI, only: mpiRank, mpiSize, barrierMPI, sendCtrlMPI, &
         & solveShutdown
   use O_SecularEquation, only: solveServerLoop
   use O_Force, only: joinForceSubStage
   use O_ELPASolve, only: teardownELPA

   ! Make sure that there are no accidental variable declarations.
   implicit none

   ! Define local variables.
   integer :: i ! Loop index over the worker ranks at shutdown.

   ! Initialize the logging labels.
   call initOperationLabels

   ! Initialize element data from periodic table of the elements.
   call initElementData

   ! Parse the command line parameters
   call parseCommandLine

   ! Now, we are ready to do *either* SCF or Post SCF work.
   !
   ! Under MPI, two regions carry distributed work: setupSCF's
   !   three-centre term stage (DESIGN 9.5) and the secular solves of
   !   the SCF iteration (DESIGN 9.6's k-point deal). Between those,
   !   the worker ranks sit in the solve server: root's secularEqnSCF
   !   ships each dealt k-point's matrices there and collects the
   !   eigenpairs, and everything else -- populate, density,
   !   potential update, the post-SCF blocks -- remains root-serial.
   !   After root's last solve it shuts the servers down and the
   !   workers fall to the certificate barrier below. A serial build
   !   has mpiRank 0 and runs all of it, exactly as always. (If root
   !   dies in its serial remainder, the MPI runtime sees a process
   !   exit without finalize and ends the whole job -- workers
   !   waiting in the server or at the barrier cannot hang it.)
   if (doSCF == 1) then
      call setupSCF ! Preparation for SCF cycle and wave function calculation.

      ! Worker ranks serve solves until root sends the shutdown. The
      !   server is handed the routine by which a worker joins a dealt
      !   part of the force (PSEUDOCODE 76.4): the server's own module
      !   cannot name it, because the force module uses that module.
      if (mpiRank /= 0) then
         call solveServerLoop (joinForceSubStage)
      endif

      if (mpiRank == 0) then
         call mainSCF ! The actual SCF cycle and wave function calculation.

         if (doDOS_SCF == 1) then
            call dos(1)  ! Passing inSCF == 1.
         endif

         if (doBond_SCF >= 1) then
            call bond(1, doBond_SCF)  ! Passing inSCF == 1
         endif

         if (doDIMO_SCF == 1) then
            call dimo(1)  ! Passing inSCF == 1
         endif

         if (doOPTC_SCF >= 1) then
            call optc(1, doOPTC_SCF)  ! Passing inSCF == 1
         endif

         if (doField_SCF == 1) then
            call field(1)  ! Passing inSCF == 1
         endif

         if (doMTOP_SCF == 1) then
            call mtop(1)  ! Passing inSCF == 1
         endif

         if (doPSCF == 1) then
            !call reset
         endif

         call cleanUpSCF

         call closeHDF5_SCF

         ! Every solve is done (the post-loop band computation in
         !   mainSCF was the last): end the workers' solve servers.
         !   They then proceed to the certificate barrier.
         do i = 1, mpiSize - 1
            call sendCtrlMPI (solveShutdown, 0, i)
         enddo
      endif

      ! Release the collective solver's handle and library on every
      !   rank that set them up (a no-op where none did).
      call teardownELPA
   endif

   if ((doPSCF == 1) .and. (mpiRank == 0)) then
      call intgPSCF ! Preparations for wave function calculation.

      call bandPSCF ! Wave function calculation.

      if (doDOS_PSCF == 1) then
         call dos(0) ! Passing inSCF == 0
      endif

      if (doBond_PSCF >= 1) then
         call bond(0, doBond_PSCF) ! Passing inSCF == 0
      endif

      if (doDIMO_PSCF == 1) then
         call dimo(0) ! Passing inSCF == 0
      endif

      if (doOptc_PSCF >= 1) then
         call optc(0, doOPTC_PSCF) ! Passing inSCF == 0
      endif

      if (doField_PSCF == 1) then
         call field(0)  ! Passing inSCF == 0
      endif

      if (doMTOP_PSCF == 1) then
         call mtop(0)  ! Passing inSCF == 0
      endif

      call cleanUpPSCF

      call closeHDF5_PSCF
   endif

   if ((doLoEn == 1) .and. (mpiRank == 0)) then
      call loen(0)
   endif

   ! Print the run timing table: every stage that ran, how long it took,
   !   and how much of that more ranks could shorten. It comes after all
   !   the work, so that every stage is in it, and before the citations,
   !   which stay the closing words of the log. On a rank other than 0 it
   !   does nothing.
   call printRunTiming

   ! Print the citations for the methods this run actually exercised. This
   !   is the last thing the run does because it is only now settled which
   !   branches above were taken.
   call printMethodsBlock

   ! Close the log here and only here. It is opened once, at the outermost
   !   level in parseCommandLine, and closing it anywhere but the matching
   !   outermost level leaves a trap for whatever is appended to the end of
   !   a run later: a write to the closed unit does not fail, it silently
   !   reconnects and truncates the file.
   close (20)

   ! Under MPI the certificate below must certify the WHOLE run --
   !   every rank finished, not merely this one -- so all ranks meet at
   !   a barrier before root writes it (PSEUDOCODE 24.5). A rank that
   !   died earlier never reaches the barrier, the job is ended by the
   !   scheduler or MPI_Abort, root never writes fort.2, and imago.py
   !   correctly reports failure. The barrier is the certificate's
   !   collective meaning and is not optional. In the serial build it
   !   is a no-op and mpiRank is 0, so this block is today's behavior.
   call barrierMPI

   ! Signal to the calling imago.py script that the program completed
   !   without an abortive error. This is the last statement of the run and
   !   must stay that way: it certifies everything above it, so anything
   !   placed after it would be work the certificate has already promised
   !   was finished. Certifying from a cleanup routine instead, as was done
   !   before, means certifying one stage while later stages have yet to
   !   run.
   if (mpiRank == 0) then
      open (unit=2,file='fort.2',status='unknown')
   endif

end subroutine Imago


subroutine setupSCF
   
   ! Import the precision variables
   use O_Kinds

   ! Import the necessary modules.
   use O_MPI, only: mpiRank, barrierMPI, bcastMPI, bcastIntVecMPI
   use O_SCFHDF5, only: initHDF5_SCF, suspendHDF5_SCF, resumeHDF5_SCF
   use O_SCFIntegralsHDF5, only: readPotTermDoneMask, setIntegralDims
   use O_SCFIntegralsHDF5, only: atomOverlap_did, atomOverlapCV_did, &
         & atomKEOverlap_did, atomMVOverlap_did, atomNPOverlap_did, &
         & atomDMOverlap_did, atomMMOverlap_did, &
         & atomOverlap_aid, atomKEOverlap_aid, atomMVOverlap_aid, &
         & atomNPOverlap_aid, atomDMOverlap_aid, atomMMOverlap_aid, &
         & numComponents, fullCVDims, packedVVDims
#ifndef GAMMA
   ! The k-point overlap dataset handles feed the gaussKOverlap calls
   !   below. The gamma-only build works at a single k-point and never
   !   computes those matrices, so these names exist only in the
   !   multi-k (complex) build.
   use O_SCFIntegralsHDF5, only: atomKOverlap_did, atomKOverlap_aid, &
         & fullVVDims
#endif
      use O_CommandLine, only: doDIMO_SCF, doOPTC_SCF, doField_SCF, &
         & doMTOP_SCF, doSYBD_SCF, doForce_SCF
   use O_Input, only: parseInput, numStates
   use O_Lattice, only: initializeLattice, initializeFindVec, &
         & cleanUpLattice
#ifndef GAMMA
   use O_KPoints, only: numKPoints, initializeKPoints
#else
   use O_KPoints, only: initializeKPoints
#endif
   use O_Basis, only: renormalizeBasis, cleanUpBasis
   use O_ExchangeCorrelation, only: maxNumRayPoints, getECMeshParameters, &
         & makeECMeshAndOverlap, cleanUpExchCorr
   use O_ElectroStatics, only: makeElectrostatics
   use O_GaussianRelations, only: makeAlphaDist, makeAlphaNucDist, &
         & makeAlphaPotDist, cleanUpGaussRelations
#ifndef GAMMA
   use O_Integrals,   only: allocateIntegralsSCF, gaussOverlapOL, &
         & gaussOverlapKE, gaussOverlapMV, gaussOverlapNP, &
         & elecPotGaussOverlap, cleanUpIntegrals, &
         & secondCleanUpIntegrals, coreValeOL
#else
   use O_Integrals,   only: allocateIntegralsSCFGamma, gaussOverlapOL, &
         & gaussOverlapKE, gaussOverlapMV, gaussOverlapNP, &
         & elecPotGaussOverlap, cleanUpIntegrals, &
         & secondCleanUpIntegrals, coreValeOLGamma
#endif
   use O_Integrals3Terms ! Use all so we can exclude gaussKOverlap
   use O_AtomicSites, only: coreDim, valeDim, &
         & cleanUpAtomSites, buildAtomPerm, &
         & buildInvAtomPerm
   use O_AtomicTypes, only: cleanUpRadialFns, cleanUpAtomTypes
   use O_PotSites, only: cleanUpPotSites
   use O_PotTypes, only: cleanUpPotTypes
   use O_Potential, only: rel, potDim, cleanUpPotential
   use O_CoreCharge, only: makeCoreRho

   ! Import the HDF5 module.
   use HDF5

   ! Import the necessary MPI files
!   use MPI

   ! Make sure that there are no accidental variable declarations.
   implicit none

   ! Define local variables.
   ! The three-centre term stage's done-mask: root reads it from the
   !   completion attributes before the file is suspended, and the
   !   broadcast copy steers every rank's snake deal (DESIGN 9.5,
   !   PSEUDOCODE 25.2).
   integer, allocatable, dimension (:) :: potTermDoneMask

   ! True on the process that will compute the force on the atoms after
   !   the SCF cycle. It keeps three sets of arrays that every other run
   !   releases at the end of this routine (see where it is set).
   logical :: keepForForce

   ! Define global mpi parameters
!   integer :: myWorldPid
!   integer :: numWorldProcs

   ! Define tau parameters
!   integer profiler(2) / 0, 0 /
!   save profiler

   ! Define error detectors for hdf, tau, and mpi. All three are
   !   commented out: nothing in this routine currently checks them,
   !   and a live-but-unused hdferr is reported by the audit build.
!   integer :: hdferr
!   integer :: tauerr
!   integer :: mpierr

   ! Initialize local variables.
!   zeroVectors(:,:) = 0.0_double

   ! Initialize the MPI interface
!   call MPI_INIT (mpierr)
!   call MPI_COMM_RANK (MPI_COMM_WORLD,myWorldPid,mpierr)
!   call MPI_COMM_SIZE (MPI_COMM_WORLD,numWorldProcs,mpierr)

   ! Initialize tau timer and start it.

!   call TAU_PROFILE_INIT()
!   call TAU_PROFILE_TIMER(profiler, 'setup')
!   call TAU_PROFILE_START(profiler)
!   call TAU_PROFILE_SET_NODE(0)

   ! Read in the input to initialize all the key data structure variables.
   call parseInput(1) ! inSCF=1


   ! Find specific computational parameters not EXPLICITLY given in the input
   !   file, but which can, however, be easily determined from the input file.
   call getImplicitInfo


   ! Create real-space and reciprocal-space super lattices out of the primitive
   !   lattice.  These "supercells" must be big enough so as to include all the
   !   points within a sphere bounded by the negligability limit.  Points
   !   outside the sphere are considered negligable.
   call initializeLattice (1)


   ! Setup the necessary data structures so that we can easily find the lattice
   !   vector that is closest to any other arbitrary vector.
   call initializeFindVec


   ! Compute the desired set of kpoints.
   call initializeKPoints (1) ! inSCF == 1


   ! Build the atom permutation table for IBZ unfolding of
   !   effective charge, bond order, and PDOS. For style codes
   !   1 and 2 this maps atoms under the crystal point group;
   !   for style code 0 it builds a trivial identity table
   !   (each atom maps to itself under the single identity op).
   !
   ! Skipped on the SYBD and MTOP paths. Symmetric band
   !   structure is a 1-D path of k-points where each point is
   !   its own end product (per-band eigenvalues, and -- when
   !   partial decomposition is added later -- a direct per-atom
   !   projection at that very k-point). Modern-theory-of-
   !   polarization builds its own FULL, unreduced mesh because
   !   the Berry phase is accumulated along strings of k-points
   !   that must all be present -- there is no IBZ. In neither
   !   case are there shell-summed quantities to reconstruct by
   !   unfolding an IBZ star, so atomPerm is genuinely
   !   unnecessary. The point ops machinery
   !   (computeRealPointOps, abcRealPointOps, abcRealFracTrans)
   !   is not initialized on either path, so calling
   !   buildAtomPerm here would also be a runtime error. See
   !   DESIGN 2.6.
   if ((doSYBD_SCF /= 1) .and. (doMTOP_SCF /= 1)) then
      call buildAtomPerm

      ! Build the inverse atom permutation table for LAT
      !   PDOS channel permutation (DESIGN 1.4). Must
      !   follow buildAtomPerm.
      call buildInvAtomPerm
   endif


   ! Renormalize the basis functions
   call renormalizeBasis


   ! Now, the dimensions of the system are known.  Set the integral
   !   dataset dimensions on EVERY rank: only root shapes the file
   !   with them, but every rank sizes its term-stage compute buffers
   !   from packedVVDims (PSEUDOCODE 25.1). Root's init call repeats
   !   the same arithmetic harmlessly.
   call setIntegralDims

   ! Initialize the HDF5 file structure format, and datasets.
   !
   ! ROOT ONLY (PSEUDOCODE 25.1): root is the sole owner of the HDF5
   !   file -- it creates the structure and holds every handle -- and
   !   the exchange-correlation mesh write goes through those
   !   handles. Worker ranks of a parallel run never open the file;
   !   they join back in at the distributed term stage below, and a
   !   term is written there by whichever rank computed it, under the
   !   file lock, with root's view of the file suspended.
   !
   ! THE EXCHANGE-CORRELATION MESH IS ROOT'S ALONE, ITS COUNT
   !   INCLUDED (DESIGN 45, PSEUDOCODE 69.7). The count of the mesh
   !   points (maxNumRayPoints) is wanted only to give the file its
   !   dimensions, and only root makes the file and lays out the
   !   mesh. So the count is made here, by root, and no other rank
   !   searches for the rays of the mesh or prints it.
   if (mpiRank == 0) then

      ! Determine the parameters for the exchange correlation mesh.
      call getECMeshParameters

      call initHDF5_SCF (maxNumRayPoints, numStates)

      ! Construct the exchange correlation overlap matrix, and
      !   sampling field.
      call makeECMeshAndOverlap
   endif


   ! Create the alpha distance matrices.
   call makeAlphaDist


   ! Allocate space to be used for each of the single matrix integrals.
#ifndef GAMMA
   call allocateIntegralsSCF(coreDim,valeDim,numKPoints)
#else
   call allocateIntegralsSCFGamma(coreDim,valeDim)
#endif


   ! EVERY RANK: the two-centre integral stages deal their atom-pair
   !   loops across all ranks (DESIGN 9.9, PSEUDOCODE 32).  Each rank
   !   walks its share of the pairs into its own copy of the matrices
   !   and the copies are summed onto root inside the stage; only root
   !   then orthogonalizes and writes through the handles it holds
   !   from initHDF5_SCF.  A worker passes its unallocated handle
   !   arrays, which the stages accept and never dereference.

   ! Calculate the matrix elements of the overlap between all LCAO
   !   basis fns.
   call gaussOverlapOL(numComponents,fullCVDims,packedVVDims,&
         & atomOverlap_did,atomOverlapCV_did,atomOverlap_aid)

   ! Calculate the matrix elements of the kinetic energy between
   !   all LCAO basis functions.
   call gaussOverlapKE(packedVVDims,atomKEOverlap_did,&
         & atomKEOverlap_aid)

   ! Calculate the matrix elements of the mass velocity between
   !   all LCAO basis functions if needed for the scalar
   !   relativistic calculation.
   if (rel == 1) then
      call gaussOverlapMV(packedVVDims,atomMVOverlap_did,&
            & atomMVOverlap_aid)
   endif

   ! The overlap stage leaves more than its file datasets behind: the
   !   core-valence overlap matrix stays in memory (coreValeOL) and
   !   every later orthogonalization consumes it -- including the
   !   term stage's ortho on the WORKER ranks, which never ran the
   !   overlap stage. Root therefore shares its copy (computed fresh
   !   above, or read back from the file when a restart skipped the
   !   stage) with everyone (PSEUDOCODE 25.1). Serial build: no-op.
#ifndef GAMMA
   call bcastMPI (coreValeOL)
#else
   call bcastMPI (coreValeOLGamma)
#endif

   ! Create the alpha distance matrix with nuclear alpha factor
   call makeAlphaNucDist


   ! Calculate the matrix elements of the overlap between all LCAO
   !   wave functions and the nuclear potentials.  Every rank, dealt
   !   by atom pair, as the stages above.
   call gaussOverlapNP(packedVVDims,atomNPOverlap_did,&
         & atomNPOverlap_aid)


   ! Create the alpha distance matrix with potential alpha factor
   call makeAlphaPotDist


   ! The distributed three-centre term stage (DESIGN 9.5, PSEUDOCODE
   !   25.3). Root reads which terms an earlier run already finished
   !   and broadcasts the mask; then root closes the file COMPLETELY
   !   (suspendHDF5_SCF), because the stage uses HDF5's own file lock
   !   as its write mutex and any held handle would keep the lock and
   !   starve every rank. The barrier keeps a fast worker from taking
   !   the lock before root has released it. Every rank -- root
   !   included -- then computes its dealt share of the terms and
   !   writes each one under the lock; the stage-end barrier inside
   !   elecPotGaussOverlap holds everyone until the last term is on
   !   disk, after which root alone rebuilds its handles
   !   (resumeHDF5_SCF) and carries the rest of the run.
   allocate (potTermDoneMask (potDim))
   if (mpiRank == 0) then
      call readPotTermDoneMask (potTermDoneMask)
   endif
   call bcastIntVecMPI (potTermDoneMask)
   if (mpiRank == 0) then
      call suspendHDF5_SCF
   endif
   call barrierMPI

   ! Calculate the matrix elements of the overlap between all LCAO
   !   wave functions and the potential site potential alphas.
   call elecPotGaussOverlap(packedVVDims,potTermDoneMask)

   deallocate (potTermDoneMask)
   if (mpiRank == 0) then
      call resumeHDF5_SCF (numStates)
   endif


   ! Now that all the single matrices are done being made we can deallocate
   !   the data structures that were used in all the above subroutines but are
   !   not necessary now.
   call cleanUpIntegrals

   ! If any supplementary three-term matrices (xyz) were requested for
   !   computing other properties, then allocate the space that is necessary
   !   for the integral calculation and do the integral. ROOT ONLY:
   !   these write through root's (now resumed) handles, and the
   !   workers' run is over -- everything below the term stage is the
   !   root-serial remainder of DESIGN 9.5's run shape.
   if (((doDIMO_SCF == 1) .or. (doOPTC_SCF >= 1) .or. &
         & (doMTOP_SCF == 1)) .and. (mpiRank == 0)) then

      ! Consider in the future an option to do the XYZ independently to
      !   conserve memory if that becomes a problem.
#ifndef GAMMA
      call allocateIntegrals3Terms(coreDim,valeDim,numKPoints)
#else
      call allocateIntegrals3TermsGamma(coreDim,valeDim)
#endif

      ! Do the relevant integrals.
      if (doDIMO_SCF == 1) then
         call gaussOverlapDM(packedVVDims,atomDMOverlap_did,atomDMOverlap_aid)
      endif
      if (doOPTC_SCF >= 1) then
         call gaussOverlapMM(packedVVDims,atomMMOverlap_did,atomMMOverlap_aid)
      endif
#ifndef GAMMA
      if (doMTOP_SCF == 1) then
         ! The k-point overlap matrices for the polarization. They are
         !   stored as full matrices (they are not Hermitian), with the
         !   real parts under the first family of dataset identifiers
         !   and the imaginary parts under the second.
         call gaussKOverlap(fullVVDims,atomKOverlap_did(:,:,1),&
               & atomKOverlap_did(:,:,2),atomKOverlap_aid)
      endif
#endif

      ! Clean up from the 3Term integrals.
      call cleanUpIntegrals3Terms
   endif


   ! Release what only the integrals needed: the overlap of the core
   !   functions with the valence functions (used to orthogonalize every
   !   matrix), the tables of the ranges beyond which a pair or a triple
   !   of Gaussians is negligible, and the basis functions themselves.
   !
   ! A RUN THAT ASKED FOR THE FORCE KEEPS THEM through the SCF cycle. The
   !   force is made, after the cycle, of the derivatives of the same
   !   integrals that the matrices were made of. It must walk the same
   !   pairs of Gaussians with the same ranges and contract them with the
   !   same basis functions, and it carries the density matrix from the
   !   orthogonalized valence functions to all basis functions with the
   !   same overlap.
   !
   ! WHICH PROCESS KEEPS WHAT (PSEUDOCODE 76.3). The walk over the pairs
   !   of atoms is shared among the processes, so EVERY process keeps the
   !   range tables and the basis functions. Carrying the density matrix
   !   to all basis functions is done on the root process alone, so ONLY
   !   THE ROOT keeps the core-valence overlap. Each process releases what
   !   it kept in releaseKeptSetupArrays (forces.F90): the root when the
   !   force stage ends, the others when the root tells them to.
   keepForForce = (doForce_SCF == 1)
   if (.not. (keepForForce .and. (mpiRank == 0))) then
      call secondCleanupIntegrals ! Overlap matrix parts used for ortho.
   endif
   if (.not. keepForForce) then
      call cleanUpGaussRelations
   endif
   if ((doField_SCF /= 1) .and. (.not. keepForForce)) then
      call cleanUpBasis
   endif


   ! Construct a vector describing the core charge density since it will not
   !   change throughout the SCF iterations because of core orthogonalization.
   !   Root-only: it feeds the SCF iteration, which only root runs.
   if ((coreDim /= 0) .and. (mpiRank == 0)) then
      call makeCoreRho
   endif


   ! Deallocate the data component of the atomType data structure that holds
   !   the radial functions since they are no longer needed.
   call cleanUpRadialFns


   ! Construct matrix operators and integral vectors that are used to later
   !   determine the electrostatic potential. Root-only: it writes
   !   through root's handles and feeds the root-serial SCF iteration.
   if (mpiRank == 0) then
      call makeElectrostatics
   endif


   !! Close all the parts of the setup HDF5 file.
   !call closeSetupHDF5


   !! Close the HDF5 interface.
   !call h5close_f (hdferr)
   !if (hdferr /= 0) stop 'Failed to close the HDF5 interface.'

   !! End the tau timer
!  ! call TAU_PROFILE_STOP(profiler)

   !! End the MPI interface
!  ! call MPI_FINALIZE (mpierr)

   !! Close the output file
   !close (20)

   !! Open a file to signal completion of the program.
   !open (unit=2,file='fort.2',status='unknown')

end subroutine setupSCF


subroutine getImplicitInfo

   ! Import necessary modules.
   use O_TimeStamps
   use O_ExchangeCorrelation, only: makeSampleVectors
   use O_AtomicTypes, only: getAtomicTypeImplicitInfo
   use O_AtomicSites, only: getAtomicSiteImplicitInfo
   use O_PotSites, only: getPotSiteImplicitInfo
   use O_PotTypes, only: getPotTypeImplicitInfo
   use O_Lattice, only: getRecipCellVectors
   use O_Potential, only: initPotStructures
   use O_Populate, only: initCoreStateStructures
   use O_Input, only: getDipoleMomentCenter, checkNetCharge

   implicit none

   call timeStampStart(2)

   ! If a dipole moment calculation is being done, then compute the
   !   coordinates of the moment center "C" in Cartesian coordinates.
   call getDipoleMomentCenter

   ! Subroutines need to be called in this order due to data dependencies.
   call makeSampleVectors

   call getAtomicTypeImplicitInfo
   call getAtomicSiteImplicitInfo

   ! The number of core states is now known, so the electron count of the
   !   input can be compared with the net charge it asks for. A mismatch
   !   stops the run here, before any integral is computed.
   call checkNetCharge

   call getPotSiteImplicitInfo
   call getPotTypeImplicitInfo

   call getRecipCellVectors

   call initPotStructures

   call initCoreStateStructures

   call timeStampEnd(2)

end subroutine getImplicitInfo


subroutine mainSCF

   ! Import necessary modules.
   use HDF5
   use O_Kinds
   use O_Input, only: numStates, iterFlagTDOS
   use O_Potential, only: converged, currIteration, lastIteration, &
         & spin, rel, initPotCoeffs, cleanUpPotential
   use O_PotentialUpdate, only: makeSCFPot
   use O_AtomicSites, only: valeDim, cleanUpAtomSites
   use O_AtomicTypes, only: cleanUpAtomTypes
   use O_PotSites, only: cleanUpPotSites
   use O_PotTypes, only: cleanUpPotTypes
   use O_SecularEquation, only: secularEqnSCF, cleanUpSecularEqn, &
         & shiftEnergyEigenValues
   use O_ValeCharge, only: makeValenceRho, cleanUpValenceIntegralCache
   use O_Populate, only: populateStates
   use O_LAPACKParameters, only: setBlockSize
   use O_ExchangeCorrelation, only: cleanUpExchCorr
   use O_DOS, only: computeIterationTDOS, printIterationTDOS, computeDOS
   use O_Bond, only: computeBond
   use O_Force, only: computeForce
   use O_CommandLine, only: doForce_SCF
   use O_SCFData, only: scfForceInputs

   ! Make sure that there are no accidental variable declarations.
   implicit none

   ! Define local variables.
   integer :: i
   integer :: imagoKill
   real (kind=double) :: totalEnergy
   logical :: forceWanted ! True in a run that asked for the force on the
         ! atoms (the -scfforce job).
   type (scfForceInputs) :: forceInputs ! What the converged iteration
         ! hands to the force: makeSCFPot fills it on the iteration that
         ! converges and computeForce reads and releases it. It lives here
         ! and in no module, so that nothing is left over from one
         ! calculation of the force to the next (see O_SCFData).

   ! Open (almost) all the text files that will be written to in this program.
   open (unit=7,file='fort.7',status='unknown',form='formatted')
   open (unit=8,file='fort.8',status='old',form='formatted')
   if (spin == 2) then
      open (unit=13,file='fort.13',status='unknown',form='formatted')
   endif
   open (unit=14,file='fort.14',status='unknown',form='formatted')

   ! Note the columns that record statistics for each iteration.  The first is
   !   the iteration
   !   number; writeIterationRecords in potentialUpdate.F90 lists them all.
   !   The six after Gap_Kind are the changes since the previous iteration
   !   of the total energy, the valence density on the meshes, the valence
   !   charge of a site, the magnetic moment of the cell and of a site, and
   !   last the verdict (1: this iteration met the convergence limits).
   write (7,*) "Iter.  Occ._Energy     El._Error   ", &
         & "Convergence    Total_Energy(au)      Mag._Mom.          ", &
         & "Gap(au)  Gap_Kind", &
         & "        dE(au)    dRho(mesh) dCharge(site) dMoment(cell)", &
         & " dMoment(type) Conv"
   call flush (7)

   ! Note the columns that record energy statistics for each iteration.
   if (rel == 0) then
      write (14,*) "Iter. Kinetic        ElecStat       ", &
            & "ExchCorr       Total"
   else
      write (14,*) "Iter. Kinetic        MassVel        ", &
            & "Darwin         ElecStat       ExchCorr       Total"
   endif
   call flush (14)

   ! Obtain the initial potential coefficients.
   call initPotCoeffs


   ! Set up LAPACK machine parameters.
   call setBlockSize(valeDim)

   ! Note whether this run asked for the force on the atoms. Nothing has
   !   been handed over for it yet.
   forceWanted = (doForce_SCF == 1)
   forceInputs%filled = .false.


   ! Begin the self consistance iterations

   do while (.true.)

      ! Solve the schrodinger equation
      do i = 1, spin
         call secularEqnSCF(i,numStates)
      enddo


      ! Find the Fermi level, and the number of occupied bands, and the
      !   number of electrons occupying each of those bands.
      call populateStates


      ! Compute the TDOS if it was requested for each iteration.
      if (iterFlagTDOS == 1) then
         call computeIterationTDOS
      endif


      ! Calculate the valence charge density
      call makeValenceRho(1) ! inSCF == 1


      ! Compute the new self consistant potential. In a run that asked for
      !   the force, makeSCFPot is also given forceInputs, which it fills on
      !   the iteration that converges and leaves alone on every other.
      if (forceWanted) then
         call makeSCFPot(totalEnergy,forceInputs)
      else
         call makeSCFPot(totalEnergy)
      endif


      ! Determine if the computation is complete
      if ((converged == 1) .or. (currIteration > lastIteration)) exit

      ! Check if the job was requested to stop.
      open (unit=666,file="imagoKill",status="OLD",IOSTAT=imagoKill)
      if (imagoKill == 0) then
         exit
      endif
   enddo

   ! Release the read-once integral cache (PSEUDOCODE 37) now that the
   !   SCF loop has ended, so its tens of gigabytes are returned before
   !   the post-SCF stages allocate their own working memory.  A no-op
   !   when the cache was never enabled.
   call cleanUpValenceIntegralCache

   ! Compute the force on every atom, if it was asked for (PSEUDOCODE 70.5).
   !   The place matters in both directions. It is AFTER the release of the
   !   integral cache, so that the force has that memory. And it is BEFORE
   !   the last solve below: that solve uses the potential that the mixing
   !   made for an iteration which will not happen, and it replaces the
   !   wave functions on file. The force must be made from the wave
   !   functions of the last solve inside the loop, because those are the
   !   ones the reported energy and the fitted charge came from (DESIGN
   !   42.12). If the cycle did not converge, computeForce says so in the
   !   output and computes nothing.
   if (forceWanted) then
      call computeForce (forceInputs)
   endif

   ! Print the accumulated TDOS in a useful format if requested in the input.
   if (iterFlagTDOS == 1) then
      call printIterationTDOS
   endif

   ! Compute the final band structure if convergence was achieved or if the
   !   last iteration was done.  (I.e. we are out of the SCF loop.)
   do i = 1, spin
      ! If we explicitly requested zero iterations, then do not recompute
      !   the wave function.
      if (lastIteration > 0) then
         call secularEqnSCF(i, numStates)
      endif
   enddo

end subroutine mainSCF


subroutine intgPSCF

   ! Import the necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Input, only: parseInput, numStates
   use O_CommandLine, only: doDIMO_PSCF, doOPTC_PSCF, doSYBD_PSCF, &
         & doMTOP_PSCF, doField_PSCF
   use O_Potential, only: initPotCoeffs, spin
   use O_Basis, only: renormalizeBasis, cleanUpBasis
#ifndef GAMMA
   use O_Integrals, only: allocateIntegralsPSCF, gaussOverlapOL,&
         & gaussOverlapHamPSCF, cleanUpIntegrals, secondCleanUpIntegrals, &
         & cleanUpHamIntegrals, reallocateIntegralsPSCF
#else
   use O_Integrals, only: allocateIntegralsPSCFGamma, gaussOverlapOL,&
         & gaussOverlapHamPSCF, cleanUpIntegrals, secondCleanUpIntegrals, &
         & cleanUpHamIntegrals, reallocateIntegralsPSCFGamma
#endif
   use O_Integrals3Terms ! Use all so we can exclude gaussKOverlap
   use O_PSCFHDF5, only: initHDF5_PSCF
   use O_PSCFIntegralsHDF5, only: atomOverlapPSCF_did, atomOverlapCV_PSCF_did,&
         & atomHamOverlapPSCF_did, atomDMOverlapPSCF_did,&
         & atomMMOverlapPSCF_did, atomOverlapPSCF_aid,&
         & atomHamOverlapPSCF_aid,atomDMOverlapPSCF_aid,atomMMOverlapPSCF_aid,&
         & numComponents,fullCVDimsPSCF,packedVVDimsPSCF
#ifndef GAMMA
   ! The k-point overlap dataset handles feed the gaussKOverlap calls
   !   below. The gamma-only build works at a single k-point and never
   !   computes those matrices, so these names exist only in the
   !   multi-k (complex) build.
   use O_PSCFIntegralsHDF5, only: atomKOverlapPSCF_did, &
         & atomKOverlapPSCF_aid, fullVVDimsPSCF
#endif
   use O_Lattice, only: initializeLattice, initializeFindVec
#ifndef GAMMA
   use O_KPoints, only: numKPoints, makePathKPoints, &
         & initializeKPoints
#else
   use O_KPoints, only: makePathKPoints, initializeKPoints
#endif
   use O_GaussianRelations, only: makeAlphaDist, makeAlphaNucDist,&
         & makeAlphaPotDist, cleanUpGaussRelations
   use O_AtomicSites, only: coreDim, valeDim, &
         & buildAtomPerm, buildInvAtomPerm

   ! Make sure that there are not accidental
   !   variable declarations.
   implicit none

   ! Define local variables.

   ! Initialize local variables.
!   zeroVectors(:,:) = 0.0_double

   ! Open the potential file that will be read from
   !   in this program.
   open (unit=8, file='fort.8', status='old', &
         & form='formatted')


   ! Read in the input to initialize all the key data
   !   structure variables.
   call parseInput(0) ! inSCF=0


   ! Find specific computational parameters not
   !   EXPLICITLY given in the input file, but which
   !   can be easily determined from the input file.
   call getImplicitInfo


   ! Create real-space super lattice out of the
   !   primitive lattice. These "supercells" must be
   !   big enough to include all the points within a
   !   sphere bounded by the negligibility limit.
   !   Points outside the sphere are considered
   !   negligible and are ignored.
   call initializeLattice (1)


   ! Setup the necessary data structures so that we
   !   can easily find the lattice vector that is
   !   closest to any other arbitrary vector.
   call initializeFindVec


   ! Initialize the kpoints according to any input
   !   control parameters.
   call initializeKPoints(0) ! inSCF == 0


   ! Build the atom permutation table for IBZ unfolding of
   !   effective charge, bond order, and PDOS. For style codes
   !   1 and 2 this maps atoms under the crystal point group;
   !   for style code 0 it builds a trivial identity table
   !   (each atom maps to itself under the single identity op).
   !
   ! Skipped on the SYBD and MTOP paths, for the reasons given
   !   at the twin call in setupSCF: a band path and a
   !   polarization string mesh have no IBZ star to unfold, and
   !   neither path initializes the point ops machinery that
   !   buildAtomPerm reads. See DESIGN 2.6.
   if ((doSYBD_PSCF /= 1) .and. (doMTOP_PSCF /= 1)) then
      call buildAtomPerm

      ! Build the inverse atom permutation table for LAT
      !   PDOS channel permutation (DESIGN 1.4). Must
      !   follow buildAtomPerm.
      call buildInvAtomPerm
   endif


   ! Renormalize the basis functions.
   call renormalizeBasis


   ! Prepare the HDF5 files for the post SCF calculations.
   call initHDF5_PSCF(numStates)


   ! Create the alpha distance matrices.
   call makeAlphaDist


   ! Allocate space for the integral results.
#ifndef GAMMA
   call allocateIntegralsPSCF(coreDim,valeDim,numKPoints)
#else
   call allocateIntegralsPSCFGamma(coreDim,valeDim)
#endif


   ! Read the provided potential coefficients.
   call initPotCoeffs


   ! Calculate the matrix elements of the overlap between all LCAO basis fns.
   call gaussOverlapOL(numComponents,fullCVDimsPSCF,packedVVDimsPSCF,&
         & atomOverlapPSCF_did,atomOverlapCV_PSCF_did,atomOverlapPSCF_aid)


   ! Create the alpha distance matrix with nuclear alpha factor
   call makeAlphaNucDist


   ! Create the alpha distance matrix with potential alpha factor
   call makeAlphaPotDist


   ! Reallocate integrals from the overlap to the hamiltonian.
#ifndef GAMMA
   call reallocateIntegralsPSCF(coreDim,valeDim,numKPoints,spin)
#else
   call reallocateIntegralsPSCFGamma(coreDim,valeDim,spin)
#endif


   ! Compute the hamiltonian matrix elements.
   call gaussOverlapHamPSCF(atomHamOverlapPSCF_did,atomHamOverlapPSCF_aid)


   ! Now that all the single matrices are done being made we can deallocate
   !   the data structures that were used in all the above subroutines but are
   !   not necessary now.
   call cleanUpHamIntegrals


   ! If any supplementary three-term matrices (xyz) were requested for
   !   computing other properties, then allocate the space that is necessary
   !   for the integral calculation and do the integral.
   if ((doDIMO_PSCF == 1) .or. (doOPTC_PSCF >= 1) .or. (doMTOP_PSCF == 1)) then

      ! Consider in the future an option to do the XYZ independently to
      !   conserve memory if that becomes a problem.
#ifndef GAMMA
      call allocateIntegrals3Terms(coreDim,valeDim,numKPoints)
#else
      call allocateIntegrals3TermsGamma(coreDim,valeDim)
#endif

      ! Do the relevant integrals.
      if (doDIMO_PSCF == 1) then
         call gaussOverlapDM(packedVVDimsPSCF,atomDMOverlapPSCF_did,&
               & atomDMOverlapPSCF_aid)
      endif
      if (doOPTC_PSCF >= 1) then
         call gaussOverlapMM(packedVVDimsPSCF,atomMMOverlapPSCF_did,&
               & atomMMOverlapPSCF_aid)
      endif
#ifndef GAMMA
      if (doMTOP_PSCF == 1) then
         ! The k-point overlap matrices for the polarization. They are
         !   stored as full matrices (they are not Hermitian), with the
         !   real parts under the first family of dataset identifiers
         !   and the imaginary parts under the second.
         call gaussKOverlap(fullVVDimsPSCF,atomKOverlapPSCF_did(:,:,1),&
               & atomKOverlapPSCF_did(:,:,2),atomKOverlapPSCF_aid)
      endif
#endif

      ! Clean up from the 3Term integrals.
      call cleanUpIntegrals3Terms
   endif


   call secondCleanupIntegrals ! Overlap matrix parts used for ortho.
   call cleanUpGaussRelations
   if (doField_PSCF /= 1) then
      call cleanUpBasis
   endif


end subroutine intgPSCF


subroutine bandPSCF

      ! Import the necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Input,            only: numStates
   use O_Potential,        only: spin
   use O_AtomicSites,      only: valeDim
   use O_LAPACKParameters, only: setBlockSize
   use O_Input,            only: numStates
   use O_CommandLine,      only: doSYBD_PSCF
   use O_Lattice,          only: initializeLattice, initializeFindVec
   use O_KPoints,          only: makePathKPoints, numKPoints, &
         & computePhaseFactors
   use O_PSCFIntegralsHDF5, only: numComponents, atomOverlapPSCF_did,&
         & atomHamOverlapPSCF_did
   use O_PSCFEigVecHDF5, only: eigenVectorsPSCF_did, eigenVectorsPSCF_aid
   use O_PSCFEigValHDF5, only: eigenValuesPSCF_did
   use O_SecularEquation, only: secularEqnPSCF, cleanUpSecularEqn

   ! Make sure that there are no accidental variable declarations.
   implicit none

   ! Define local variables.
   integer :: i


   ! Set up LAPACK machine parameters.
   call setBlockSize(valeDim)

   ! Compute the solid state wave function for each kpoint.

   ! Loop over all kpoints and compute the solid state wave function and
   !   energy eigen values for each. But first, ...
   ! Record the fact that we are starting the k-point loop so that when
   !   someone looks at the output file as the job is running they will
   !   know that all the little dots represent a count of the number of
   !   k-points. Then they can figure out the progress and progress rate.
   write (20,*) "Beginning k-point loop."
   write (20,*) "Expecting ",numKPoints," iterations."
   call flush (20)

   do i = 1, spin
      call secularEqnPSCF(i,numStates,numComponents,atomOverlapPSCF_did,&
            & atomHamOverlapPSCF_did,eigenValuesPSCF_did,&
            & eigenVectorsPSCF_did,eigenVectorsPSCF_aid)
   enddo

!   call cleanUpSecularEqn

   ! Print the band results if necessary.
   if (doSYBD_PSCF == 1) then
      call printSYBD
   endif

end subroutine bandPSCF


subroutine printSYBD

   ! Use necessary modules.
   use O_Potential,       only: spin
   use O_Constants,       only: hartree
   use O_Input,           only: numStates
   use O_KPoints,         only: numPathKP, pathKPointMag
   use O_Populate,        only: occupiedEnergy, populateStates
   use O_SecularEquation, only: energyEigenValues, shiftEnergyEigenValues
   use O_AtomicSites
   use O_AtomicTypes
   use O_PotTypes

   ! Define local variables.
   integer :: i,j,k,l
   integer :: basisFnCount
   integer :: currAtomType
   character*7 :: filename

   ! Obtain the fermi energy with the populate energy levels subroutine.
   call populateStates

   ! Adjust the energyEigenValues down by the fermi level determined above.
   call shiftEnergyEigenValues(occupiedEnergy)

   do i = 1, spin

      ! Create the filename.
      write (filename,fmt="(a5,i2)") "fort.",30+i

      ! Open the output file.
      open (unit=30+i,file=filename,status='new',form='formatted')

      ! Record the number of kpoints and the number of states
      write (30+i,*) numPathKP, numStates

      ! Record each kpoint's energy values
      do j = 1, numPathKP

         ! Record the distance of this kpoint from the beginning of the path.
         write (30+i,*) pathKPointMag(j)

         ! Record the energy values for this KPoint
         write (30+i,fmt="(11f14.5)") &
               & energyEigenValues(:numStates,j,i)*hartree
      enddo

      ! Close the output file.
      close (30+i)

      ! Create the filename.
      write (filename,fmt="(a5,i2)") "fort.",32+i

      ! Open a file that will contain the valence dimension meta-data.
      open(unit=32+i,file=filename,status='new',form='formatted')

      ! Print a metadata string for each n,l,m basis function.
      basisFnCount = 0
      do j = 1, numAtomSites
         currAtomType = atomSites(j)%atomTypeAssn
         do k = 1, atomTypes(currAtomType)%numValeRadialFns
            do l = -atomTypes(currAtomType)%valeQN_lList(k), &
                  & atomTypes(currAtomType)%valeQN_lList(k)
               basisFnCount = basisFnCount + 1
               write (32+i,fmt="(i5)",advance="NO") basisFnCount
               write (32+i,fmt="(i5)",advance="NO") j
               write (32+i,fmt="(a,a3)",advance="NO") " ", &
                     & atomTypes(currAtomType)%elementName
               write (32+i,fmt="(1e10.3)",advance="NO") &
                     & potTypes(currAtomType)%nucCharge
               write (32+i,fmt="(i5)",advance="NO") &
                     & atomTypes(currAtomType)%elementID
               write (32+i,fmt="(i5)",advance="NO") &
                     & atomTypes(currAtomType)%speciesID
               write (32+i,fmt="(i5)",advance="NO") &
                     & atomTypes(currAtomType)%typeID
               write (32+i,fmt="(i5)",advance="NO") &
                     & atomTypes(currAtomType)%valeQN_nList(k)
               write (32+i,fmt="(i5)",advance="NO") &
                     & atomTypes(currAtomType)%valeQN_lList(k)
               write (32+i,fmt="(i5)",advance="NO") l
               write (32+i,fmt="(3e15.6)") &
                     & atomSites(j)%cartPos(1:3)
               
            enddo
         enddo
      enddo

      ! Close the meta data file.
      close(32+i)
   enddo

end subroutine printSYBD


subroutine dos(inSCF)

   ! Use necessary modules.
   use O_TimeStamps
   use O_Potential,       only: spin
   use O_DOS,             only: computeDOS, computeTDOS_LAT
   use O_KPoints,         only: kPointIntgCode
   use O_Populate,        only: occupiedEnergy, populateStates
   use O_SecularEquation, only: shiftEnergyEigenValues


   ! Make sure that no funny variables are defined.
   implicit none

   ! Declare passed parameters.
   integer, intent(in) :: inSCF

   ! Open the DOS files that will be written to.  If a spin polarized
   !   calculation is being done, then 60, 70, 80 hold spin up and 61, 71, 81
   !   hold spin down.  60,61=TDOS; 70,71= PDOS; 80,81=Localization Index
   open (unit=60,file='fort.60',status='new',form='formatted')
   open (unit=70,file='fort.70',status='new',form='formatted')
   open (unit=80,file='fort.80',status='new',form='formatted')
   if (spin == 2) then
      open (unit=61,file='fort.61',status='new',form='formatted')
      open (unit=71,file='fort.71',status='new',form='formatted')
      open (unit=81,file='fort.81',status='new',form='formatted')
   endif


   ! Populate the electron states to find the highest occupied state (Fermi
   !   energy for metals).
   call populateStates

   ! Shift the energy eigen values according to the highest occupied state.
   call shiftEnergyEigenValues(occupiedEnergy)

   ! Dispatch to the DOS methods. When the LAT
   !   integration method is active, compute the TDOS
   !   via tetrahedra first (eigenvalues only, written
   !   to fort.60/61). Then call computeDOS, which
   !   handles PDOS (fort.70/71) and localization
   !   index (fort.80/81) for both LAT and Gaussian
   !   paths -- it branches internally on
   !   kPointIntgCode (DESIGN 1.4).
   if (kPointIntgCode == 1) then
      call computeTDOS_LAT
   endif
   call computeDOS(inSCF)

   ! Close the output files.
   close(60)
   close(70)
   close(80)
   if (spin == 2) then
      close(61)
      close(71)
      close(81)
   endif

end subroutine dos


subroutine bond (inSCF, doBond)

   ! Use necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Potential,       only: spin
   use O_Bond,            only: computeBond
   use O_Bond3C,          only: computeBond3C
   use O_Populate,        only: occupiedEnergy, populateStates, &
         & computeElectronPopulation_LAT
   use O_KPoints,         only: kPointIntgCode
   use O_Input,           only: thermalSigma
   use O_SecularEquation, only: shiftEnergyEigenValues


   ! Make sure that no funny variables are defined.
   implicit none

   ! Declare passed parameters.
   integer, intent(in) :: inSCF
   integer, intent(in) :: doBond

   ! Declare local variables.
   real(kind=double) :: thermalSigmaTemp


   ! Open the bond files that will be written to.
   open (unit=10,file='fort.10',status='new',form='formatted')
   if (spin == 2) then
      open (unit=11,file='fort.11',status='new',form='formatted')
   endif
   if (doBond == 2) then
      open (unit=12,file='fort.12',status='new',form='formatted')
      if (spin == 2) then
         open (unit=13,file='fort.13',status='new',form='formatted')
      endif
   endif


   ! The bond calculation must be done without any smearing to determine
   !   the number of electrons for each atom.  So we set the thermal smearing
   !   factor to zero after saving its input value for later.
   thermalSigmaTemp = thermalSigma
   thermalSigma = 0.0_double

   ! Populate the electron states to find the highest occupied state (Fermi
   !   energy for metals).
   call populateStates

   ! Shift the energy eigen values according to the highest occupied state.
   call shiftEnergyEigenValues(occupiedEnergy)

   ! When LAT integration is active, precompute the tetrahedron-based
   !   occupation weights before the bond/charge calculation. These
   !   replace the Gaussian-broadened electronPopulation weights.
   if (kPointIntgCode == 1) then
      ! Zero, because shiftEnergyEigenValues above has already moved
      !   the Fermi level to exactly that in this spectrum.  The SCF
      !   occupation path passes its own searched level instead, which
      !   is why the energy is an argument rather than an assumption
      !   (DESIGN 1.6).
      call computeElectronPopulation_LAT (0.0_double)
   endif

   ! Call the bond subroutine to compute the bond order and effective charge.
   call computeBond(inSCF)

   ! Compute the three center bond order if requested.
   if (doBond == 2) then
      call computeBond3C(inSCF)
   endif

   ! Restore the thermal sigma to the input vale.
   thermalSigma = thermalSigmaTemp

   ! Close the BOND files that were written to.
   close (10)
   if (spin == 2) then
      close (11)
   endif
   if (doBond == 2) then ! Close the 3-center files.
      close (12)
      if (spin == 2) then
         close (13)
      endif
   endif

end subroutine bond


subroutine dimo(inSCF)

   ! Use necessary modules.
   use O_TimeStamps
   use O_Potential,       only: spin
   use O_Populate,        only: occupiedEnergy, populateStates
   use O_SecularEquation, only: shiftEnergyEigenValues
   !use O_ValeCharge, only: makeValenceRho
   use O_DIMO,            only: computeDIMO


   ! Make sure that no funny variables are defined.
   implicit none

   ! Declare passed parameters.
   integer, intent(in) :: inSCF

   ! Open the DIMO files that will be written to.  If a spin polarized
   !   calculation is being done, then 74 holds spin up and 75 holds
   !   spin down.
   open (unit=74,file='fort.74',status='new',form='formatted')
   if (spin == 2) then
      open (unit=75,file='fort.75',status='new',form='formatted')
   endif


   ! Populate the electron states to find the highest occupied state (Fermi
   !   energy for metals).
   call populateStates

   ! Shift the energy eigen values according to the highest occupied state.
   call shiftEnergyEigenValues(occupiedEnergy)

   ! Call the DIMO subroutine to compute the dipole moment.
   !call makeValenceRho(inSCF)
   call computeDIMO(inSCF)

   ! Close the output files.
   close(74)
   if (spin == 2) then
      close(75)
   endif

end subroutine dimo


subroutine field(inSCF)

! The goal of this program is to produce plottable data of the solid state
!   wave function, data derived form it (e.g. the charge density), and/or
!   ancillary data such as the potential function. It permits plotting of
!   specific wave function states according to energy level by numerically
!   evaluating the analytical wave functions, wave functions squared, etc.
!   on a defined 3D uniform mesh. The data may be stored in either plain
!   text OpenDX format or in XDMF+HDF5 format for Paraview.

   ! Import the necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Populate,        only: populateStates
   use O_Potential,       only: initPotCoeffs
   use O_Field,           only: computeFieldMesh, cleanUpField
!   use O_SCFFieldHDF5,    only: wav_did, rho_did, pot_did, triggerAxis, &
!         & abcDimsChunk, fileFieldChunk_dsid
!   use O_PSCFFieldHDF5,    only: wavPSCF_did, rhoPSCF_did, potPSCF_did, &
!         & triggerAxisPSCF, abcDimsChunkPSCF, fileFieldChunkPSCF_dsid
   use O_Lattice,         only: initialize3DMesh
   use O_FieldHDF5,       only: prepFieldHDF5, closeFieldHDF5

   ! Make sure that there are not accidental variable declarations.
   implicit none


   ! Define passed parameters.
   integer, intent(in) :: inSCF


   ! Initialize (or access) the HDF field file.
   call prepFieldHDF5(inSCF)


   ! Open the potential file that will be read from in this program.
   open (unit=8,file='fort.8',status='old',form='formatted')


   ! Populate the electron states to find the highest occupied state (Fermi
   !   energ for metals).
   call populateStates


   ! Initialize certain parameters for constructing and traversing the 3D mesh.
   call initialize3DMesh


   ! Compute requested field values for each mesh point and store in HDF5.
   call computeFieldMesh(inSCF)


   ! Clean up any left over arrays that need to be deallocated.
   call cleanUpField


   ! Close the field HDF5 file.
   call closeFieldHDF5


end subroutine field


subroutine optc(inSCF,doOPTC)

   ! Use necessary modules.
   use O_TimeStamps
   use O_Potential,       only: spin
   use O_OptcSpectra,     only: computeOptcSpectra, printOptcSpectra
   use O_KPoints,         only: kPointIntgCode
   use O_Populate,        only: occupiedEnergy, populateStates, &
         & computeElectronPopulation_LAT
   use O_Lattice,         only: initializeLattice, initializeFindVec
   use O_Input,           only: detailCodePOPTC, numStates
   use O_OptcTransitions, only: transCounter, energyDiff, transitionProb, &
         & transitionProbPOPTC, getEnergyStatistics, computeTransitions, &
         & transProbBanded, transProbPOPTCBanded, pairIsWanted, &
         & cleanUpPOPTCIndex, transitionMoment, pairOccupancy, &
         & transMomentBanded, bandedOccupancy, transMomentPOPTCBanded
   use O_SecularEquation, only: shiftEnergyEigenValues, &
         & readGroundPACSInitEnergies
   use O_PSCFHDF5,        only: openGroundPACSHDF5_PSCF, &
         & closeGroundPACSHDF5_PSCF


   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer, intent(in) :: inSCF
   integer, intent(in) :: doOPTC


   ! Open the optc files that will be written to. 40,41=optical conductivity;
   !   50,51 = imaginary dielectric function (usually). Note, for XANES/ELNES
   !   calculations, we do not need the optical conductivity. Also note, for
   !   Sigma(E) calculations the 50,51 units are the Sigma(E) itself, not the
   !   imaginary dielectric function (epsilon2).
   if (doOPTC /= 2) then
      open (unit=40,file='fort.40',status='new',form='formatted')
   endif
   open (unit=50,file='fort.50',status='new',form='formatted')
   if (spin == 2) then
      if (doOPTC /= 2) then
         open (unit=41,file='fort.41',status='new',form='formatted')
      endif
      open (unit=51,file='fort.51',status='new',form='formatted')
   endif

   ! Populate the electron states to find the highest occupied state (Fermi
   !   energy for metals).
   call populateStates

   ! Shift the energy eigen values according to the highest occupied state.
   call shiftEnergyEigenValues(occupiedEnergy)

   ! A near-edge (PACS) spectrum is made of transitions from a core orbital
   !   that is occupied in the ground state to the empty states of the
   !   crystal with a hole in that orbital (DESIGN 49). This call of the
   !   program computed the core-hole state, so everything it holds so far
   !   belongs to that state. The ground state's post-SCF file, stored by an
   !   earlier call in the same directory, is opened here (read only, and
   !   checked), and the energies of the initial states are replaced by the
   !   ground state's. It is done at this point because the energies must
   !   already be shifted, and because getEnergyStatistics below reads
   !   them. The wave functions of the initial states are replaced later,
   !   one k-point at a time, inside computeTransitions.
   if (doOPTC == 2) then
      call openGroundPACSHDF5_PSCF(numStates)
      call readGroundPACSInitEnergies(numStates,occupiedEnergy)
   endif

   ! When the tetrahedron integration method is active, precompute the
   !   occupation weights it uses in place of the Gaussian-broadened
   !   electronPopulation. This mirrors the call in subroutine bond
   !   above, including the zero energy argument: the shift just applied
   !   has already moved the Fermi level to exactly zero in this
   !   spectrum, so there is no separate level to search for.
   !
   ! It has to be done here rather than left to the bond path. An
   !   optics-only run never enters subroutine bond at all, so without
   !   this the array the transition producer reads would be unallocated
   !   (DESIGN 12.4).
   if (kPointIntgCode == 1) then
      call computeElectronPopulation_LAT (0.0_double)
   endif

   ! Compute some statistics and variables concerning the energy values.
   call getEnergyStatistics(doOPTC)

   ! Compute the transition pairs and energy values of those transitions.
   call computeTransitions(inSCF,doOPTC)

   ! Accumulate the spectra, then write them. Two calls rather than one
   !   so that each routine is named for the single job it does, and so
   !   that the integration method is selected at the same level of the
   !   program where subroutine dos selects it (DESIGN 12.2).
   if (doOPTC /= 3) then  ! Not doing a Sigma(E) calculation.
      call computeOptcSpectra(doOPTC) ! Distinguishes optc from poptc.
      call printOptcSpectra(doOPTC)
   endif

   ! The ground state's post-SCF file of a near-edge calculation is not
   !   needed past this point. It is closed here, before the main program
   !   closes the HDF5 library along with this call's own post-SCF file.
   if (doOPTC == 2) then
      call closeGroundPACSHDF5_PSCF
   endif

   ! Deallocate unused matrices.
   deallocate (transCounter)
   if (doOPTC /= 3) then  ! Not doing a sigma(E) calculation.
      deallocate (energyDiff)

      ! The total transition probability exists for every non-sigma(E)
      !   calculation, partial or not: getEnergyStatistics allocates it
      !   unconditionally, and a partial calculation still fills and
      !   prints it (computePOPTCPairs sums each pair decomposition back
      !   into it, and getOptcCond broadens it into the total spectrum).
      !   So it is released here in both cases rather than only when the
      !   decomposition is switched off.
      deallocate (transitionProb)

      ! The pair-resolved probability, by contrast, is created only when
      !   a decomposition was requested AND the Gaussian pathway ran:
      !   computePOPTCPairs allocates it, and the tetrahedron pathway
      !   does not call that routine, filling transProbPOPTCBanded
      !   instead. So the release is guarded on the allocation itself.
      !   Guarding on the detail code alone was wrong for exactly the
      !   reason given below -- it made this a second place that had to
      !   agree with the first about when the array is created, and it
      !   stopped agreeing the moment a second pathway appeared.
      if (allocated(transitionProbPOPTC)) then
         deallocate (transitionProbPOPTC)
      endif

      ! The complex element and its occupancy weight exist only when the
      !   direction code asked for x, y and z or the full tensor; at the
      !   isotropic code the producer collapses on the spot and neither
      !   is ever allocated. Guarded on the allocation for the same
      !   reason as the arrays below.
      if (allocated(transitionMoment)) then
         deallocate (transitionMoment)
      endif
      if (allocated(pairOccupancy)) then
         deallocate (pairOccupancy)
      endif
   endif

   ! The band-pair stores belong to the tetrahedron pathway and exist
   !   only when it ran, so each release is guarded on the allocation
   !   rather than on the integration code. Guarding on the code instead
   !   would be a second place that has to agree with the first about
   !   when these were created.
   if (allocated(transProbBanded)) then
      deallocate (transProbBanded)
   endif
   if (allocated(transProbPOPTCBanded)) then
      deallocate (transProbPOPTCBanded)
   endif
   if (allocated(transMomentBanded)) then
      deallocate (transMomentBanded)
   endif
   if (allocated(bandedOccupancy)) then
      deallocate (bandedOccupancy)
   endif
   if (allocated(transMomentPOPTCBanded)) then
      deallocate (transMomentPOPTCBanded)
   endif

   ! The pruning mask describes those stores and is read by the
   !   accumulation that consumes them, so it is released with them
   !   rather than by computeTransitions, which merely built it.
   if (allocated(pairIsWanted)) then
      deallocate (pairIsWanted)
   endif

   ! The decomposition index is released here for the same reason, and
   !   it must be released AFTER the spectra have been written. The
   !   tetrahedron accumulation reads partialPerm from that index to
   !   permute the two partial indices at each corner, and it runs
   !   inside computeOptcSpectra above. Freeing the index at the end of
   !   computeTransitions, where it was built, starved that accumulation
   !   of the table without any error: its allocated() guard exists to
   !   cover the type grouped codes, which never build the table, so a
   !   table freed early looks exactly like one that was never needed
   !   (PSEUDOCODE 19.2.1a).
   if (detailCodePOPTC /= 0) then
      call cleanUpPOPTCIndex
   endif

end subroutine optc


subroutine mtop(inSCF)

   ! Use necessary modules.
   use HDF5
   use O_TimeStamps
   use O_Potential,       only: spin
   use O_Populate,        only: occupiedEnergy, populateStates
   use O_SecularEquation, only: shiftEnergyEigenValues
   use O_MTOP ! Use all to avoid def GAMMA issues.
      
   ! Make sure that no funny variables are defined.
   implicit none

   ! Declare passed parameters. The inSCF selector is consumed only by
   !   the computeMTOPPolarization call, which exists in the multi-k
   !   build alone, so the gamma compile reports it unused. It is kept
   !   anyway: both builds share the dispatch code that calls mtop.
   !   That warning is accepted.
   integer, intent(in) :: inSCF

   ! Declare local variables.
#ifndef GAMMA
   ! The polarization result comes from computeMTOPPolarization, which
   !   exists only in the multi-k build: the modern theory of
   !   polarization accumulates a Berry phase along strings of
   !   k-points, and the single-k-point gamma build has no strings to
   !   walk.
   real(kind=double), dimension(3,2) :: xyzP
#endif

   ! Open the MTOP files that will be written to.  If a spin polarized
   !   calculation is being done, then 180 holds spin up and 181 holds
   !   spin down.
   open (unit=180,file='fort.180',status='new',form='formatted')
   if (spin == 2) then
      open (unit=181,file='fort.181',status='new',form='formatted')
   endif


   ! Populate the electron states to find the highest occupied state (Fermi
   !   energy for metals).
   call populateStates

   ! Shift the energy eigen values according to the highest occupied state.
   call shiftEnergyEigenValues(occupiedEnergy)
#ifndef GAMMA
   call computeMTOPPolarization(inSCF,xyzP)

   !! Print out the MTOP result.
   !do i = 1, spin
   !   write(20,*) 'Polarization (a.u.):', xyzP(:,i)

   !   ! Print to stdout as requested
   !   if (i == 1) then
   !      write(20,fmt="(a)") "Spin Up"
   !      write(20,'(A,1X,F20.12)') 'P(x) =', xyzP(1,i)
   !      write(20,'(A,1X,F20.12)') 'P(y) =', xyzP(2,i)
   !      write(20,'(A,1X,F20.12)') 'P(z) =', xyzP(3,i)
   !   else
   !      write(20,fmt="(a)") "Spin Dn"
   !      write(20,'(A,1X,F20.12)') 'P(x) =', xyzP(1,i)
   !      write(20,'(A,1X,F20.12)') 'P(y) =', xyzP(2,i)
   !      write(20,'(A,1X,F20.12)') 'P(z) =', xyzP(3,i)
   !   endif

   !   ! Also write to fort.180 so the run script can copy it
   !   write(179+i,fmt="(3e16.8)") xyzP(:,i)
   !   flush(179+i)
   !enddo
#endif

   ! Close the output files.
   close(180)
   if (spin == 2) then
      close(181)
   endif

end subroutine mtop


subroutine loen(inSCF)

   use O_Kinds

   ! Import necessary module subroutines and data.
   use O_LocalEnv
   use O_Input,       only: parseInput, loenCode
   use O_Lattice,     only: initializeLattice, initializeFindVec,&
                          & cleanUpLattice
   use O_TimeStamps,  only: initOperationLabels

   ! Import the HDF5 module.
   use HDF5

   ! Make sure that there are no accidental variable declarations.
   implicit none

   ! Define passed parameters.
   integer, intent(in) :: inSCF


   ! A loen run never carries an SCF or post-SCF pass (DESIGN 5.10.2);
   !   parseCommandLine has already refused any command line that
   !   asks for one, so by the time control reaches here no pass has
   !   run and no input has been parsed.

   ! Read in the input to initialize all the key data structure variables.
   call parseInput(inSCF)


   ! Find specific computational parameters not EXPLICITLY given in the input
   !   file, but which can, however, be easily determined from the input file.
   call getImplicitInfo


   ! Create real-space and reciprocal-space super lattices out of the primitive
   !   lattice.  These "supercells" must be big enough so as to include all the
   !   points within a sphere bounded by the negligability limit.  Points
   !   outside the sphere are considered negligable.
   call initializeLattice (1)


   ! Setup the necessary data structures so that we can easily find the lattice
   !   vector that is closest to any other arbitrary vector.
   call initializeFindVec


   ! Compute the requested local environment metric.
   if (loenCode == 1) then
      call bispec ! Use the bispectrum component method.
   endif

   ! The log stays open and the completion signal is not raised here. Both
   !   belong to the whole run rather than to this stage, and both happen
   !   once, at the end of Imago.

end subroutine loen


subroutine cleanUpSCF

   ! Use necessary modules.
   use O_CommandLine, only: doDIMO_SCF
   use O_Lattice, only: cleanUpLattice
   use O_Potential, only:  cleanUpPotential, lastIteration
   use O_AtomicSites, only: cleanUpAtomSites
   use O_AtomicTypes, only: cleanUpAtomTypes
   use O_PotSites, only: cleanUpPotSites
   use O_PotTypes, only: cleanUpPotTypes
   use O_SecularEquation, only: cleanUpSecularEqn
   use O_KPoints, only: cleanUpKPoints
   use O_ExchangeCorrelation, only: cleanUpExchCorr
   use O_SCFMixing, only: cleanUpSCFMixing
   use O_SCFConvergence, only: cleanUpSCFConvergence

   implicit none

   ! Close the output files.
   close (7) ! Iteration data
   close (8) ! SCF Potential
   close (13) ! Magnetic moments
   close (14) ! Energy data per iteration

   ! The primary output stays open. It is closed once, at the end of Imago,
   !   after the method citations have been written to it.

   ! Deallocate all the other as of yet un-deallocated arrays.
   call cleanUpAtomTypes
   call cleanUpAtomSites
   call cleanUpPotTypes
   call cleanUpPotSites
   call cleanUpKPoints
   call cleanUpExchCorr
   call cleanUpPotential
   ! Release the potentials of earlier SCF iterations that the mixing kept.
   !   (Does nothing if no iteration was ever mixed.)
   call cleanUpSCFMixing
   ! Release what the measures of convergence remembered of the last SCF
   !   iteration. (Does nothing if no iteration was ever measured.)
   call cleanUpSCFConvergence
   call cleanUpLattice

   ! Because we already deallocated in makeValence Rho we only deallocate
   !   if necessary.
   if ((doDIMO_SCF < 0) .and. (lastIteration > 0)) then
      call cleanUpSecularEqn
   endif

   ! The completion signal is not raised here. A post-SCF stage may still
   !   be ahead, so this routine is in no position to certify that the run
   !   succeeded. That happens once, at the end of Imago.

end subroutine cleanUpSCF


subroutine cleanUpPSCF

   ! Use necessary modules.
   use O_CommandLine, only: doSYBD_PSCF, doDIMO_PSCF
   use O_Lattice, only: cleanUpLattice
   use O_Potential, only:  cleanUpPotential
   use O_AtomicSites, only: cleanUpAtomSites
   use O_AtomicTypes, only: cleanUpAtomTypes
   use O_PotSites, only: cleanUpPotSites
   use O_PotTypes, only: cleanUpPotTypes
   use O_SecularEquation, only: cleanUpSecularEqn
   use O_KPoints, only: cleanUpKPoints

   implicit none

   ! Close any opened files. The primary output is not among them; it is
   !   closed once, at the end of Imago, after the method citations have
   !   been written to it.
   close (8)

   ! Deallocate all the other as of yet un-deallocated arrays.
   call cleanUpAtomTypes
   call cleanUpAtomSites
   call cleanUpPotTypes
   call cleanUpPotSites
   call cleanUpKPoints
   call cleanUpPotential
   call cleanUpLattice

   ! Deallocate if necessary.
   if ((doSYBD_PSCF < 0) .and. (doDIMO_PSCF < 0)) then
      call cleanUpSecularEqn
   endif

   ! The completion signal is not raised here. It belongs to the whole run
   !   rather than to this stage, and happens once, at the end of Imago.

end subroutine cleanUpPSCF


end module O_Imago
