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
! PRESENT AND ABSENT PARTS. A run prints the names of the parts that were
!   computed and of those that were not, so that an incomplete force
!   cannot be read as a complete one. All nine are computed.
!
! THE PARTS OF THE BASIS FUNCTIONS IN BRIEF (terms 1 to 4; PSEUDOCODE 73).
!   The energy holds the traces of the density matrix with the kinetic,
!   nuclear and potential matrices, and the wave functions are normalized
!   against the overlap matrix. Every element of those matrices is an
!   integral over Gaussians that sit on atoms, so each moves with its
!   atoms. Three steps make the force from that:
!
!!     formCoreBlocks            the Hamiltonian between core functions
!!                               and all functions, which the next needs;
!!     formAllFunctionDensities  the two density matrices carried from
!!                               the orthogonalized valence functions to
!!                               ALL basis functions, core included;
!!     basisFunctionForce        the loop over pairs of atoms, in which
!!                               the derivative of every integral is
!!                               multiplied by its element of a density
!!                               matrix and credited to the atoms whose
!!                               Gaussians it contains.
!
!   The loop walks exactly the pairs of Gaussians that the setup walked
!   when it made the matrices (walkAtomPair), so that the force is the
!   derivative of the numbers the energy was made from.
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
   public :: joinForceSubStage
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

   ! THE DENSITY MATRICES OVER ALL BASIS FUNCTIONS, for every k-point
   !   (formAllFunctionDensities). The program solves for the wave
   !   functions in valence functions that have been made orthogonal to
   !   the core functions. An integral, though, is between the ORIGINAL
   !   functions, so to weight the derivative of an integral the density
   !   matrices are needed between those. "All" means the valence
   !   functions of every atom followed by the core functions of every
   !   atom: allDim = valeDim + coreDim. Function m of an atom sits at the
   !   place that allIndexOfPair holds for it (see walkAtomPair).
   !
   !!     rhoAll           the density matrix (P of DESIGN 42.6);
   !!     energyRhoAll     the energy-weighted density matrix, with the
   !!                      coupling to the core added to its valence-core
   !!                      blocks (Wtilde of DESIGN 42.6);
   !!     couplingRhoAll   that coupling by itself (G of DESIGN 42.6), kept
   !!                      apart only so that its share of the force can
   !!                      be printed. It is zero outside the valence-core
   !!                      blocks. Allocated only if there are core
   !!                      functions.
   !
   !   Indices: (function, function, k-point). The build for the single
   !   k-point at the zone centre has real matrices, and the third index
   !   has the extent one.
   !
   ! THE HAMILTONIAN AND THE OVERLAP OVER ALL BASIS FUNCTIONS
   !   (formCoreBlocks), in the same layout. Only the blocks with a core
   !   function on at least one side are needed, and only the pairs of
   !   atoms that can fill those are computed (unless testCoreBlocks).
   integer :: allDim
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:) :: rhoAll
   complex (kind=double), allocatable, dimension (:,:,:) :: energyRhoAll
   complex (kind=double), allocatable, dimension (:,:,:) :: couplingRhoAll
   complex (kind=double), allocatable, dimension (:,:,:) :: hamAll
   complex (kind=double), allocatable, dimension (:,:,:) :: overlapAll
#else
   real (kind=double), allocatable, dimension (:,:,:) :: rhoAll
   real (kind=double), allocatable, dimension (:,:,:) :: energyRhoAll
   real (kind=double), allocatable, dimension (:,:,:) :: couplingRhoAll
   real (kind=double), allocatable, dimension (:,:,:) :: hamAll
   real (kind=double), allocatable, dimension (:,:,:) :: overlapAll
#endif

   ! A SWITCH FOR A TEST BUILD, never set in the program as distributed.
   !   When true, formCoreBlocks computes the Hamiltonian and the overlap
   !   for ALL pairs of atoms, with the fitted potential of the run in
   !   place of the modified potential, and checks that they reproduce the
   !   energy eigenvalues of the run; and formAllFunctionDensities checks
   !   that the density matrix over all functions holds the right number
   !   of electrons. Together they test the walk over the Gaussians, the
   !   places of the functions in the matrices, and the step from the
   !   orthogonalized functions to all functions (PSEUDOCODE 73.5, 73.11).
   logical, parameter :: testCoreBlocks = .false.

   ! THE PAIR OF ATOMS IN HAND (walkAtomPair). The walk fills these for
   !   the two atoms of a pair, and the procedures it calls read them. The
   !   last index (or the only one) is 1 for the first atom and 2 for the
   !   second. They are the arrays that initializeAtomSite of O_Basis
   !   fills for the integral stages of the setup, under the same names
   !   with "pair" in front:
   !
   !!     pairElements        the element of each atom;
   !!     pairNumAlphas       how many primitive Gaussians it has;
   !!     pairNumValeStates   how many valence functions, which come first;
   !!     pairNumCoreStates   how many core functions, which come after;
   !!     pairNumTotalStates  the two together;
   !!     pairAlphas          the exponent of each primitive, rising;
   !!     pairlmAlphaIndex    how many angular components each primitive
   !!                         carries: 1 (s), 4 (s p), 9 (s p d) or 16;
   !!     pairlmIndex         the angular component of each function, 1 to
   !!                         16 (1 is s; 2 to 4 are p; 5 to 9 are d);
   !!     pairBasisFns        the coefficient of each primitive in each
   !!                         function: (primitive, function, atom);
   !!     pairPosition        the position of each atom in the home cell.
   !
   !   and, made by the walk itself:
   !
   !!     pairAtoms           the numbers of the two atoms;
   !!     pairLatticeVector   the lattice vector that brings the second
   !!                         atom nearest to the first;
   !!     allIndexOfPair      the place of each function of each atom among
   !!                         all functions: (function, atom).
   integer, dimension (2) :: pairAtoms
   integer, dimension (2) :: pairAtomType
   integer, dimension (2) :: pairElements
   integer, dimension (2) :: pairNumAlphas
   integer, dimension (2) :: pairNumCoreStates
   integer, dimension (2) :: pairNumValeStates
   integer, dimension (2) :: pairNumTotalStates
   integer, allocatable, dimension (:,:) :: pairlmIndex
   integer, allocatable, dimension (:,:) :: pairlmAlphaIndex
   integer, allocatable, dimension (:,:) :: allIndexOfPair
   real (kind=double), dimension (3,2) :: pairPosition
   real (kind=double), dimension (3) :: pairLatticeVector
   real (kind=double), allocatable, dimension (:,:) :: pairAlphas
   real (kind=double), allocatable, dimension (:,:,:) :: pairBasisFns

   ! The positions of the periodic images of one potential site that are
   !   within range of a pair of primitives (listThirdCentres): (x y z,
   !   image).
   real (kind=double), allocatable, dimension (:,:) :: thirdCentres

   ! The exponent-to-switch table of the integral routines: the number of
   !   angular components a primitive carries (1, 4, 9, 16) is turned into
   !   the bit that asks the routine for s, s p, s p d or s p d f. It is
   !   the table the setup uses.
   integer, dimension (16), parameter :: powerOfTwo = &
         & (/0,1,1,1,2,2,2,2,2,3,3,3,3,3,3,3/)

   ! THE POTENTIAL OF THE TWO WALKS over pairs of atoms (formCoreBlocks and
   !   basisFunctionForce): the coefficient of each potential Gaussian in
   !   the Hamiltonian. The root process fills it before each of the two
   !   calls, and each routine broadcasts it to the other processes, which
   !   have no potential of their own (PSEUDOCODE 76.5). It is released by
   !   releaseKeptSetupArrays.
   real (kind=double), allocatable, dimension (:) :: forcePotentialShared

   ! WORK OF formCoreBlocks, shared with the procedures it gives to the
   !   walk.
   !!     hamXBasisFn2        the Hamiltonian between the primitives of the
   !!                         first atom and the functions of the second,
   !!                         for the cell in hand: (angular component,
   !!                         primitive of 1, function of 2);
   !!     overlapXBasisFn2    the same for the overlap;
   !!     maxAlpha1Used       the last primitive of the first atom that the
   !!                         cell in hand reached;
   !!     blockOfFunctions    one cell's block between functions;
   !!     pairHam, pairOverlap  the blocks of the pair summed over the
   !!                         cells with the phase of each k-point.
   real (kind=double), allocatable, dimension (:,:,:) :: hamXBasisFn2
   real (kind=double), allocatable, dimension (:,:,:) :: overlapXBasisFn2
   real (kind=double), allocatable, dimension (:,:) :: blockOfFunctions
   integer :: maxAlpha1Used
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:,:) :: pairHam
   complex (kind=double), allocatable, dimension (:,:,:) :: pairOverlap
#else
   real (kind=double), allocatable, dimension (:,:) :: pairHam
   real (kind=double), allocatable, dimension (:,:) :: pairOverlap
#endif

   ! WORK OF basisFunctionForce, shared with the procedures it gives to
   !   the walk.
   !!     pairFactor          2 for a pair of different atoms, which stands
   !!                         for both halves of a Hermitian matrix, and 1
   !!                         for an atom with itself;
   !!     halfRho             the density matrix of the pair and cell in
   !!                         hand, taken from the functions of the first
   !!                         atom to its primitives: (angular component,
   !!                         primitive of 1, function of 2);
   !!     halfEnergyRho, halfCouplingRho  the same for the other two
   !!                         density matrices;
   !!     derivative          the derivative of the energy with respect to
   !!                         the position of each atom, part by part:
   !!                         (x y z, atom, slot). Slots 1 to 4 are the
   !!                         parts kinetic, overlap, nuclear, potential;
   !!                         slot 5 is the share of the coupling to the
   !!                         core in the overlap part.
   integer, parameter :: slotCoupling = 5
   real (kind=double) :: pairFactor
   real (kind=double), allocatable, dimension (:,:,:) :: halfRho
   real (kind=double), allocatable, dimension (:,:,:) :: halfEnergyRho
   real (kind=double), allocatable, dimension (:,:,:) :: halfCouplingRho
   real (kind=double), allocatable, dimension (:,:,:) :: derivative

   ! The procedures that walkAtomPair is given.
   abstract interface
      subroutine cellProcedure (cell)
         integer, intent (in) :: cell ! Place in the list cellDimsReal.
      end subroutine cellProcedure
      subroutine primitivePairProcedure (alpha1, alpha2, placedPosition, &
            & sepSqrd)
         use O_Kinds
         integer, intent (in) :: alpha1 ! Primitive of the first atom.
         integer, intent (in) :: alpha2 ! Primitive of the second atom.
         real (kind=double), dimension (3), intent (in) :: placedPosition
               ! Where the second atom is in the cell in hand.
         real (kind=double), intent (in) :: sepSqrd ! The square of the
               ! distance between the first atom and that position.
      end subroutine primitivePairProcedure
   end interface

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
   use O_AtomicSites, only: numAtomSites, valeDim, coreDim
   use O_Potential, only: potDim, potCoeffs
   use O_SCFData, only: scfForceInputs
   use O_MPI, only: mpiSize, stopMPI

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
   integer, parameter :: largestSharedDim = 46340 ! The largest allDim for
         ! which one k-point of a matrix (allDim squared elements) can
         ! still be counted by the default integer in which a message
         ! between processes counts its elements.
   integer :: clockBefore, clockAfter, clockRate ! For the time of the
         ! steps that the root process does alone.

   ! Log the date and time we start.
   call timeStampStart (35)

   ! Step 1. Without a converged iteration there is nothing to take the
   !   derivative of.
   if (.not. forceInputs%filled) then
      write (20,*)
      write (20,*) "No force was computed: the self-consistent cycle did ",&
            & "not converge."
      call flush (20)
      call tellWorkersOfForce (3) ! They release what they kept, too.
      call releaseKeptSetupArrays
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
   call system_clock (clockBefore,clockRate)
   call formValenceDensityMatrices (forceInputs)
   call system_clock (clockAfter)
   call recordRootPhase (35,'density matrices',&
         & real(clockAfter - clockBefore,double) / real(clockRate,double))

   ! Step 6. The parts of the force. Each will be one call here whose
   !   result is added to its own part of forceByTerm, and which marks that
   !   part present:
   !!     terms 1 to 4 (PSEUDOCODE 73), in this module;
   !!     the mesh part of term 7 (PSEUDOCODE 72), in O_ExchangeCorrelation,
   !!        called before the next because it returns a list that the next
   !!        one needs;
   !!     terms 5 and 6 and the rest of term 7 (PSEUDOCODE 71), in
   !!        O_ElectroStatics.
   !
   !   Terms 1 to 4 (PSEUDOCODE 73.8). The Hamiltonian between the core
   !   functions and all functions is needed only if there are core
   !   functions (or by the test build, which checks the whole of it).
   !
   !   THE TWO WALKS OVER PAIRS OF ATOMS ARE SHARED AMONG THE PROCESSES
   !   (PSEUDOCODE 76): formCoreBlocks and basisFunctionForce. They are
   !   nearly all of the cost of this stage. Each of the two wakes the
   !   other processes, which take their share of the pairs, and the
   !   results are added together on this process. Everything else in
   !   the stage is done by this process alone. The other processes have
   !   no potential of their own, so it is put into forcePotentialShared
   !   here before each walk, and the walk sends it to them.
   allDim = valeDim + coreDim

   ! The matrices over all functions go between the processes one k-point
   !   at a time, and a message counts its elements in a default integer.
   if ((mpiSize > 1) .and. (allDim > largestSharedDim)) then
      write (20,*) "The force cannot be shared among processes: the ",&
            & "number of basis functions,",allDim,", is more than",&
            & largestSharedDim,"."
      call stopMPI ("computeForce: too many basis functions to share; "//&
            & "see the output.")
   endif

   if (.not. allocated(forcePotentialShared)) then
      allocate (forcePotentialShared (potDim))
   endif
   if ((coreDim > 0) .or. testCoreBlocks) then
      ! The test build forms the blocks with the fitted potential of the
      !   run, so that their eigenvalues can be held against the run's.
      if (testCoreBlocks) then
         forcePotentialShared(:) = potCoeffs(:,1)
      else
         forcePotentialShared(:) = forceInputs%modifiedPot(:,1)
      endif
      call formCoreBlocks
   endif
   call formAllFunctionDensities
   forcePotentialShared(:) = forceInputs%modifiedPot(:,1)
   call basisFunctionForce
   deallocate (rhoAll)
   deallocate (energyRhoAll)
   if (allocated(couplingRhoAll)) deallocate (couplingRhoAll)

   allocate (xcPotCore (potDim))
   call system_clock (clockBefore,clockRate)
   call addExchCorrMeshTerm (forceInputs,xcPotCore)
   call system_clock (clockAfter)
   call recordRootPhase (35,'mesh',&
         & real(clockAfter - clockBefore,double) / real(clockRate,double))
   call system_clock (clockBefore,clockRate)
   call addFittedChargeTerms (forceInputs,xcPotCore)
   call system_clock (clockAfter)
   call recordRootPhase (35,'fitted charges',&
         & real(clockAfter - clockBefore,double) / real(clockRate,double))
   deallocate (xcPotCore)

   ! Step 7. Add the parts up and write the result.
   call writeForce (forceInputs)

   ! Step 8. Release everything this stage held. (The two density
   !   matrices in the valence functions were released when the ones over
   !   all functions had been made from them.)
   deallocate (forceByTerm)
   call tellWorkersOfForce (3) ! They release what they kept, too.
   call releaseKeptSetupArrays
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


! Release the arrays that the setup kept for the force (PSEUDOCODE 73.3,
!   76.3), on the process that calls this.
!
! In any other run setupSCF (imago.F90) releases these when the integrals
!   are done. In a run that asked for the force it leaves the tables of
!   ranges and the basis functions on every process, and the core-valence
!   overlap on the root process only. Each process releases here what it
!   kept, by the same calls as the setup and with the same exception: a
!   run that also computes fields on a mesh needs the basis functions
!   afterwards, and releases them itself. The root calls this when the
!   stage ends; another process calls it when the root tells it to
!   (joinForceSubStage, part 3).
!
! The potential that the two walks over pairs of atoms shared is released
!   here too, since this is the one call every process makes at the end.
subroutine releaseKeptSetupArrays

   ! Import necessary modules.
   use O_CommandLine, only: doField_SCF
   use O_Integrals, only: secondCleanUpIntegrals
   use O_GaussianRelations, only: cleanUpGaussRelations
   use O_Basis, only: cleanUpBasis
   use O_MPI, only: mpiRank

   ! Make sure that no funny variables are defined.
   implicit none

   if (mpiRank == 0) then
      call secondCleanUpIntegrals ! The core-valence overlap.
   endif
   call cleanUpGaussRelations  ! The tables of ranges.
   if (doField_SCF /= 1) then
      call cleanUpBasis        ! The basis functions.
   endif
   if (allocated(forcePotentialShared)) deallocate (forcePotentialShared)

end subroutine releaseKeptSetupArrays


! Tell every other process to join a part of the force (PSEUDOCODE 76.4).
!
! While the root process runs the SCF cycle and this stage, the other
!   processes wait in solveServerLoop (secularEqn.F90) for a message that
!   says what to do next. This sends each of them the message "a part of
!   the force", with the number of the part. Each then calls
!   joinForceSubStage, below, with that number. With one process, and in
!   the build without MPI, there is nobody to tell and nothing is sent.
subroutine tellWorkersOfForce (subStage)

   ! Import necessary modules.
   use O_MPI, only: mpiSize, sendCtrlMPI, forceTask

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: subStage ! The part: 1, the core blocks; 2,
         ! terms 1 to 4; 3, release what was kept from the setup.

   ! Define local variables.
   integer :: worker ! The number of another process.

   do worker = 1, mpiSize - 1
      call sendCtrlMPI (forceTask,subStage,worker)
   enddo

end subroutine tellWorkersOfForce


! What a process other than the root does when the root tells it to join
!   a part of the force (PSEUDOCODE 76.4). solveServerLoop calls this; the
!   main program handed it the routine, because the module of the server
!   cannot name anything in this module.
!
! For parts 1 and 2 the process calls the very routine that the root is
!   inside at that moment. The two then run side by side: each takes its
!   own share of the pairs of atoms, and the steps in which they exchange
!   data (the broadcast of the inputs, the sum of the results) meet because
!   both run the same statements in the same order. The few steps that only
!   the root may do are skipped inside those routines on another process.
subroutine joinForceSubStage (subStage)

   ! Import necessary modules.
   use O_AtomicSites, only: valeDim, coreDim
   use O_MPI, only: stopMPI

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: subStage ! The part, as the root named it.

   select case (subStage)
   case (1)
      ! The Hamiltonian and overlap between core functions and all
      !   functions. allDim is set by the root in computeForce, which this
      !   process never runs.
      allDim = valeDim + coreDim
      call formCoreBlocks
   case (2)
      ! The parts kinetic, overlap, nuclear and potential of the force.
      allDim = valeDim + coreDim
      call basisFunctionForce
   case (3)
      ! The stage is over (or will not be run): release what was kept.
      call releaseKeptSetupArrays
   case default
      call stopMPI ("joinForceSubStage: the root named a part of the "//&
            & "force that does not exist.")
   end select

end subroutine joinForceSubStage


! The product of two matrices, each taken as it is ('N') or as its
!   conjugate transpose ('H'), by the BLAS routine for a general product.
!
! The routine exists so that the code which calls it reads the same in
!   the two builds of the program. In the build for many k-points the
!   matrices are complex. In the build for the single k-point at the zone
!   centre they are real, and the conjugate transpose is the transpose.
subroutine matrixProduct (formOfFirst, formOfSecond, firstMatrix, &
      & secondMatrix, productMatrix)

   ! Import necessary modules.
   use O_Kinds
#ifndef GAMMA
   use zgemmInterface
#else
   use dgemmInterface
#endif

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   character (len=1), intent (in) :: formOfFirst  ! 'N' or 'H'.
   character (len=1), intent (in) :: formOfSecond ! 'N' or 'H'.
#ifndef GAMMA
   complex (kind=double), dimension (:,:), intent (in)  :: firstMatrix
   complex (kind=double), dimension (:,:), intent (in)  :: secondMatrix
   complex (kind=double), dimension (:,:), intent (out) :: productMatrix
#else
   real (kind=double), dimension (:,:), intent (in)  :: firstMatrix
   real (kind=double), dimension (:,:), intent (in)  :: secondMatrix
   real (kind=double), dimension (:,:), intent (out) :: productMatrix
#endif

   ! Define local variables.
   character (len=1) :: blasFormOfFirst, blasFormOfSecond ! The letters
         ! that the BLAS routine wants for the two forms.
   integer :: innerDim ! The dimension that the product sums over.

   ! The dimension summed over is the number of columns of the first
   !   matrix in the form it is used in.
   if (formOfFirst == 'H') then
      innerDim = size(firstMatrix,1)
   else
      innerDim = size(firstMatrix,2)
   endif

   ! A product with nothing in it. (BLAS would return the same, but a
   !   matrix of no extent has no leading dimension to hand over.)
   if ((size(productMatrix) == 0) .or. (innerDim == 0)) then
      productMatrix(:,:) = 0.0_double
      return
   endif

#ifndef GAMMA
   blasFormOfFirst  = 'N'
   blasFormOfSecond = 'N'
   if (formOfFirst  == 'H') blasFormOfFirst  = 'C'
   if (formOfSecond == 'H') blasFormOfSecond = 'C'
   call zgemm (blasFormOfFirst,blasFormOfSecond,size(productMatrix,1),&
         & size(productMatrix,2),innerDim,&
         & cmplx(1.0_double,0.0_double,double),firstMatrix,&
         & size(firstMatrix,1),secondMatrix,size(secondMatrix,1),&
         & cmplx(0.0_double,0.0_double,double),productMatrix,&
         & size(productMatrix,1))
#else
   blasFormOfFirst  = 'N'
   blasFormOfSecond = 'N'
   if (formOfFirst  == 'H') blasFormOfFirst  = 'T'
   if (formOfSecond == 'H') blasFormOfSecond = 'T'
   call dgemm (blasFormOfFirst,blasFormOfSecond,size(productMatrix,1),&
         & size(productMatrix,2),innerDim,1.0_double,firstMatrix,&
         & size(firstMatrix,1),secondMatrix,size(secondMatrix,1),&
         & 0.0_double,productMatrix,size(productMatrix,1))
#endif

end subroutine matrixProduct


! The conjugate transpose of a matrix (the transpose, in the build with
!   real matrices).
function adjointOf (matrix) result (adjoint)

   ! Import necessary modules.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed dummy variable and the result.
#ifndef GAMMA
   complex (kind=double), dimension (:,:), intent (in) :: matrix
   complex (kind=double), dimension (size(matrix,2),size(matrix,1)) :: &
         & adjoint
   adjoint(:,:) = transpose(conjg(matrix(:,:)))
#else
   real (kind=double), dimension (:,:), intent (in) :: matrix
   real (kind=double), dimension (size(matrix,2),size(matrix,1)) :: adjoint
   adjoint(:,:) = transpose(matrix(:,:))
#endif

end function adjointOf


! Make room for the data of the pair of atoms in hand (see the list of
!   module data), and for the list of third centres.
subroutine allocatePairArrays

   ! Import necessary modules.
   use O_Constants, only: dim3
   use O_AtomicTypes, only: maxNumAtomAlphas, maxNumStates
   use O_Lattice, only: numCellsReal

   ! Make sure that no funny variables are defined.
   implicit none

   allocate (pairlmIndex      (maxNumStates,2))
   allocate (pairlmAlphaIndex (maxNumAtomAlphas,2))
   allocate (allIndexOfPair   (maxNumStates,2))
   allocate (pairAlphas       (maxNumAtomAlphas,2))
   allocate (pairBasisFns     (maxNumAtomAlphas,maxNumStates,2))

   ! No more images of a site can be in range than there are cells in the
   !   list of lattice vectors.
   allocate (thirdCentres     (dim3,numCellsReal))

end subroutine allocatePairArrays


! Release what allocatePairArrays allocated.
subroutine releasePairArrays

   ! Make sure that no funny variables are defined.
   implicit none

   deallocate (pairlmIndex)
   deallocate (pairlmAlphaIndex)
   deallocate (allIndexOfPair)
   deallocate (pairAlphas)
   deallocate (pairBasisFns)
   deallocate (thirdCentres)

end subroutine releasePairArrays


! Walk every pair of primitive Gaussians of a pair of atoms that the
!   setup considers to overlap, in every periodic image of the second
!   atom, and call the given procedures as it goes (PSEUDOCODE 73.4).
!
! WHY THE WALK IS COPIED FROM THE SETUP. A matrix element between two basis
!   functions is a sum over their primitive Gaussians and over the periodic
!   images of the second atom. The setup (gaussOverlapKE and its siblings
!   in integrals.F90) leaves out the terms it judges negligible: a pair of
!   primitives whose product is too small at the distance in hand. The
!   force is the derivative of the energy as it was computed, so it must
!   include exactly the terms the setup included. This routine therefore
!   makes the same tests in the same order as those routines.
!
! THE TESTS. alphaDist (a, b, element 1, element 2) is the square of the
!   distance beyond which primitives a and b of two atoms of those
!   elements do not overlap. Primitives are numbered from the most
!   diffuse, so alphaDist (1, 1, ...) is the largest: if the two atoms are
!   further apart than that, the pair of atoms contributes nothing. The
!   same holds cell by cell for an image of the second atom.
!
! THE ORDER OF THE PRIMITIVES. For each "diagonal" pair (l, l) in turn: the
!   pair itself; then the pairs (l+1, l), (l+2, l), ... until one fails the
!   test; then the pairs (l, l+1), (l, l+2), ... until one fails. Each
!   failure ends its run because the primitives become sharper along it.
!   If a diagonal pair itself fails, so do all later ones.
!
! WHAT THE CALLER GIVES. Three procedures: onCellStart is called for each
!   image of the second atom that is within range, before its primitives;
!   onPrimitivePair for each pair of primitives that passes its test;
!   onCellDone after the primitives of that image. They read the data of
!   the pair from the module (see the list of module data).
subroutine walkAtomPair (atom1, atom2, onCellStart, onPrimitivePair, &
      & onCellDone)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3
   use O_AtomicSites, only: atomSites, valeDim
   use O_GaussianRelations, only: alphaDist
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & findLatticeVector
   use O_Basis, only: initializeAtomSite
   use O_MPI, only: stopMPI

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: atom1 ! The atom in the home cell.
   integer, intent (in) :: atom2 ! The atom whose images are walked.
   procedure (cellProcedure) :: onCellStart
   procedure (primitivePairProcedure) :: onPrimitivePair
   procedure (cellProcedure) :: onCellDone

   ! Define local variables.
   integer :: slot ! 1 for the first atom, 2 for the second.
   integer :: m ! A function of one atom.
   integer :: cell ! Place in the list of lattice vectors.
   integer :: diagonal ! The pair of primitives (diagonal, diagonal) from
         ! which the two runs in hand start.
   integer :: currentMode ! 0: at the diagonal pair. 1: running through
         ! the primitives of the first atom. 2: through those of the second.
   integer, dimension (2) :: alphaIndex ! The primitive in hand of each
         ! atom.
   real (kind=double), dimension (dim3) :: shiftedAtomPos ! The position
         ! of the second atom in the cell in hand.
   real (kind=double) :: atomSiteSepSqrd ! The square of the distance from
         ! the first atom to the nearest image of the second.
   real (kind=double) :: shiftedAtomSiteSep ! The square of the distance
         ! from the first atom to the image in hand.
   real (kind=double) :: currentNegligLimit ! The square of the distance
         ! beyond which no two primitives of these atoms overlap.
   real (kind=double) :: maxLatticeRadius ! The square of the length of
         ! the longest lattice vector that can bring an image in range.

   ! Copy the data of the two atoms into the arrays of the module.
   pairAtoms(1) = atom1
   pairAtoms(2) = atom2
   do slot = 1, 2
      call initializeAtomSite (pairAtoms(slot),slot,pairAtomType,&
            & pairElements,pairNumTotalStates,pairNumCoreStates,&
            & pairNumValeStates,pairNumAlphas,pairlmIndex,pairlmAlphaIndex,&
            & pairPosition,pairAlphas,pairBasisFns)

      ! The place of each function of this atom among all functions.
      !   Within an atom the valence functions come first. Among all
      !   functions the valence functions of every atom come first, and
      !   the core functions of every atom after them.
      do m = 1, pairNumTotalStates(slot)
         if (m <= pairNumValeStates(slot)) then
            allIndexOfPair(m,slot) = &
                  & atomSites(pairAtoms(slot))%cumulValeStates + m
         else
            allIndexOfPair(m,slot) = valeDim + &
                  & atomSites(pairAtoms(slot))%cumulCoreStates + &
                  & (m - pairNumValeStates(slot))
         endif
      enddo
   enddo

   ! Find the lattice vector that brings the second atom nearest to the
   !   first, and the square of the distance between them then.
   call findLatticeVector ((pairPosition(:,1) - pairPosition(:,2)),&
         & pairLatticeVector)
   atomSiteSepSqrd = sum((pairPosition(:,1) - pairPosition(:,2) - &
         & pairLatticeVector(:))**2)

   ! If the most diffuse primitives of the two atoms do not overlap even
   !   there, the pair contributes nothing.
   currentNegligLimit = alphaDist(1,1,pairElements(1),pairElements(2))
   if (atomSiteSepSqrd > currentNegligLimit) return

   ! No image further than this can be in range (the triangle inequality,
   !   written for squares of lengths).
   maxLatticeRadius = atomSiteSepSqrd + currentNegligLimit + 2.0_double * &
         & sqrt(atomSiteSepSqrd * currentNegligLimit)
   if (maxLatticeRadius > cellSizesReal(numCellsReal)) then
      write (20,*) "The force: more lattice points are needed for a pair ",&
            & "of atoms."
      write (20,*) "maxLatticeRadius requested=",maxLatticeRadius
      write (20,*) "max available=",cellSizesReal(numCellsReal)
      call flush (20)
      call stopMPI ("The force: more lattice points needed for a pair.")
   endif

   ! The images of the second atom. The list of lattice vectors is in the
   !   order of their length, so the loop can be left at the first that is
   !   too long.
   do cell = 1, numCellsReal
      if (cellSizesReal(cell) > maxLatticeRadius) exit

      shiftedAtomPos(:) = pairPosition(:,2) + pairLatticeVector(:) + &
            & cellDimsReal(:,cell)
      shiftedAtomSiteSep = sum((pairPosition(:,1) - shiftedAtomPos(:))**2)
      if (shiftedAtomSiteSep > currentNegligLimit) cycle

      call onCellStart (cell)

      ! The pairs of primitives (see THE ORDER OF THE PRIMITIVES above).
      do diagonal = 1, min(pairNumAlphas(1),pairNumAlphas(2))

         currentMode = 0
         alphaIndex(:) = diagonal

         ! If the diagonal pair does not overlap, no later pair does.
         if (alphaDist(diagonal,diagonal,pairElements(1),pairElements(2)) &
               & < shiftedAtomSiteSep) exit

         do while (.true.)

            if (currentMode == 1) then

               ! The next primitive of the first atom. When there is none
               !   left, start the run through those of the second.
               alphaIndex(1) = alphaIndex(1) + 1
               if (alphaIndex(1) > pairNumAlphas(1)) then
                  currentMode = 2
                  alphaIndex(1) = diagonal
                  cycle
               endif

            elseif (currentMode == 2) then

               ! The next primitive of the second atom. When there is none
               !   left, this diagonal is finished.
               alphaIndex(2) = alphaIndex(2) + 1
               if (alphaIndex(2) > pairNumAlphas(2)) exit
            endif

            ! Does this pair of primitives overlap? If not, the run in
            !   hand has ended: start the other run, or finish.
            if (alphaDist(alphaIndex(1),alphaIndex(2),pairElements(1),&
                  & pairElements(2)) < shiftedAtomSiteSep) then
               if (currentMode == 1) then
                  currentMode = 2
                  alphaIndex(1) = diagonal
                  cycle
               else
                  exit
               endif
            endif

            call onPrimitivePair (alphaIndex(1),alphaIndex(2),&
                  & shiftedAtomPos,shiftedAtomSiteSep)

            ! After the diagonal pair comes the run through the primitives
            !   of the first atom.
            if (currentMode == 0) currentMode = 1
         enddo
      enddo

      call onCellDone (cell)
   enddo

end subroutine walkAtomPair


! A procedure for walkAtomPair that does nothing, for a caller with no
!   work at the end of a cell.
subroutine noCellWork (cell)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed dummy variable.
   integer, intent (in) :: cell ! Place in the list cellDimsReal; not used.

   if (cell < 0) return ! (Only so that the argument is referred to.)

end subroutine noCellWork


! For a point (the centre of the product of two primitives) and a
!   potential site: the periodic image of the site nearest to the point,
!   and the vector from that image to the point (PSEUDOCODE 73.4).
!
! The integrals with a third centre (the nucleus of a site, or one of its
!   potential Gaussians) are summed over the periodic images of the site.
!   This routine finds where that sum starts; listThirdCentres makes the
!   list of images. The two together are the tests of nuclearPE and
!   electronicPE of integrals.F90.
subroutine nearestImageOfSite (overlapCentre, siteNumber, centreVector, &
      & imagePosition)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3
   use O_PotSites, only: potSites
   use O_Lattice, only: findLatticeVector

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   real (kind=double), dimension (dim3), intent (in) :: overlapCentre
   integer, intent (in) :: siteNumber ! The potential site.
   real (kind=double), dimension (dim3), intent (out) :: centreVector ! From
         ! the nearest image of the site to the point.
   real (kind=double), dimension (dim3), intent (out) :: imagePosition
         ! The position of that image.

   ! Define local variables.
   real (kind=double), dimension (dim3) :: nearestLatticeVector

   call findLatticeVector ((overlapCentre(:) - &
         & potSites(siteNumber)%cartPos(:)),nearestLatticeVector)
   centreVector(:) = overlapCentre(:) - potSites(siteNumber)%cartPos(:) - &
         & nearestLatticeVector(:)
   imagePosition(:) = potSites(siteNumber)%cartPos(:) + &
         & nearestLatticeVector(:)

end subroutine nearestImageOfSite


! List the periodic images of a potential site that are within a given
!   range of a point (PSEUDOCODE 73.4). The positions go into the module
!   array thirdCentres.
!
! centreVector and imagePosition are those of nearestImageOfSite. The
!   range is the square of a distance: the caller makes it from the
!   tables of ranges, for the nucleus or for one potential Gaussian, and
!   it depends on the two primitives and on how far apart they are.
subroutine listThirdCentres (centreVector, imagePosition, rangeSqrd, &
      & numCentres)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   real (kind=double), dimension (dim3), intent (in) :: centreVector
   real (kind=double), dimension (dim3), intent (in) :: imagePosition
   real (kind=double), intent (in) :: rangeSqrd
   integer, intent (out) :: numCentres ! How many images are in range.

   ! Define local variables.
   integer :: cell ! Place in the list of lattice vectors.
   real (kind=double) :: centreSepSqrd ! The square of the distance from
         ! the point to the nearest image.
   real (kind=double) :: maxLatticeRadius ! No image further than this
         ! (a square of a length) can be in range.

   numCentres = 0

   ! If the nearest image is out of range, they all are.
   centreSepSqrd = sum(centreVector(:)**2)
   if (centreSepSqrd > rangeSqrd) return

   maxLatticeRadius = centreSepSqrd + rangeSqrd + 2.0_double * &
         & sqrt(centreSepSqrd * rangeSqrd)

   do cell = 1, numCellsReal
      if (cellSizesReal(cell) > maxLatticeRadius) exit
      if (sum((centreVector(:) - cellDimsReal(:,cell))**2) > rangeSqrd) cycle
      numCentres = numCentres + 1
      thirdCentres(:,numCentres) = imagePosition(:) + cellDimsReal(:,cell)
   enddo

end subroutine listThirdCentres


! Form the Hamiltonian and the overlap between the ORIGINAL basis
!   functions, for the pairs of atoms of which at least one has core
!   functions (DESIGN 42.9; PSEUDOCODE 73.5). The results are the module
!   arrays hamAll and overlapAll.
!
! WHY THEY ARE NEEDED. The program solves in valence functions that have
!   been made orthogonal to the core functions:
!
!!     v' = v - sum over core functions c of  c O(c,v)
!
!   where O is the overlap of the core functions with the valence
!   functions. When an atom moves, O changes, so the function v' changes
!   by more than the movement of its own Gaussians. The force that results
!   needs the Hamiltonian between a core function and every function, and
!   the overlap between core functions (formAllFunctionDensities says how
!   they enter). The setup formed such blocks for one operator at a time,
!   before any potential existed, and released them; so they are formed
!   again here for the whole Hamiltonian,
!
!!     H = kinetic + nuclear + sum over potential Gaussians of
!!                                   (coefficient) x (three-centre integral)
!
!   with the modified potential as the coefficients (DESIGN 42.4).
!
! HOW. For each pair of atoms the walk of walkAtomPair visits the pairs of
!   primitive Gaussians. addPrimitiveToBlocks computes the integrals of one
!   pair of primitives and contracts them with the functions of the second
!   atom; addCellToPair, at the end of each image of the second atom,
!   contracts with the functions of the first atom and adds the block into
!   the pair's sum with the phase of each k-point. Those last two steps
!   are done by the routines of O_IntgSaving that the setup itself uses.
!
! THE TEST BUILD (testCoreBlocks) forms the blocks for all pairs and with
!   the fitted potential of the run, and checkCoreBlocksAgainstRun then
!   compares the eigenvalues they give with those of the run.
!
! THE PAIRS ARE SHARED AMONG THE PROCESSES (PSEUDOCODE 76.5). Every process
!   runs this routine at the same time: the root from computeForce, the
!   others because the root's first act here is to tell them to. Each
!   takes its own share of the pairs of atoms and fills the blocks of
!   those pairs in arrays that start from zero. The blocks of different
!   pairs lie in different places, so adding the arrays of all processes
!   together gives the whole of each matrix, and that sum is left on the
!   root, which alone goes on to use it. The coefficients of the potential
!   are in forcePotentialShared, which the root filled before the call
!   and which is sent to the others here.
subroutine formCoreBlocks

   ! Import necessary modules.
   use O_Kinds
   use O_AtomicSites, only: numAtomSites, atomSites
   use O_AtomicTypes, only: atomTypes, maxNumAtomAlphas, maxNumStates
   use O_KPoints, only: numKPoints
   use O_Potential, only: potDim
   use O_Integrals, only: dealPairRange
   use O_MPI, only: mpiRank, mpiSize, stopMPI, bcastMPI, reduceSumMPI
   use O_TimeStamps, only: recordDealtPhase
#ifndef GAMMA
   use O_IntgSaving, only: kPointLatticeOriginShift
#endif

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: atom1, atom2 ! The pair of atoms in hand.
   integer :: m1, m2 ! A function of each.
   integer :: all1, all2 ! Their places among all functions.
   integer :: k ! K-point index.
   logical :: firstHasCore, secondHasCore ! Whether each atom of the pair
         ! has core functions.
   integer :: firstAtomOfShare, firstPartnerOfShare ! The first pair of
         ! atoms that this process computes ...
   integer :: lastAtomOfShare, lastPartnerOfShare ! ... and the last.
   integer :: firstPartner, lastPartner ! The second atoms of the pairs
         ! that this process computes for the first atom in hand.
   integer :: clockBefore, clockAfter, clockRate ! For the time this
         ! process spends in its share of the pairs.

   ! Only the root: wake the other processes, which then run this routine
   !   too. The test build compares with the eigenvalues and the potential
   !   of the run, which only the root holds, so it is run on one process.
   if (mpiRank == 0) then
      if (testCoreBlocks .and. (mpiSize > 1)) then
         call stopMPI ("formCoreBlocks: run the test build of the core "//&
               & "blocks on one process.")
      endif
      call tellWorkersOfForce (1)
   endif

   ! The potential of the Hamiltonian that is formed, from the root to
   !   every process.
   if (.not. allocated(forcePotentialShared)) then
      allocate (forcePotentialShared (potDim))
   endif
   call bcastMPI (forcePotentialShared)

   ! Make room for the results, and start them from zero.
   allocate (hamAll     (allDim,allDim,numKPoints))
   allocate (overlapAll (allDim,allDim,numKPoints))
   hamAll(:,:,:)     = 0.0_double
   overlapAll(:,:,:) = 0.0_double

   ! Make room for the work arrays (see the list of module data).
   call allocatePairArrays
   allocate (hamXBasisFn2     (16,maxNumAtomAlphas,maxNumStates))
   allocate (overlapXBasisFn2 (16,maxNumAtomAlphas,maxNumStates))
   allocate (blockOfFunctions (maxNumStates,maxNumStates))
#ifndef GAMMA
   allocate (pairHam     (maxNumStates,maxNumStates,numKPoints))
   allocate (pairOverlap (maxNumStates,maxNumStates,numKPoints))
#else
   allocate (pairHam     (maxNumStates,maxNumStates))
   allocate (pairOverlap (maxNumStates,maxNumStates))
#endif

   ! This process's share of the pairs of atoms, by the rule the integral
   !   stages of the setup use (dealPairRange, integrals.F90). The pairs
   !   are counted row by row, a row being one first atom with every
   !   second atom not before it; a share is a run of that count, so it
   !   may begin and end part way along a row. With one process the share
   !   is every pair.
   call dealPairRange (firstAtomOfShare,firstPartnerOfShare,&
         & lastAtomOfShare,lastPartnerOfShare)
   call system_clock (clockBefore,clockRate)

   ! The pairs of atoms. Only the pairs with the second atom not before
   !   the first are computed; the other half of each matrix follows from
   !   its being Hermitian.
   do atom1 = firstAtomOfShare, lastAtomOfShare
      firstHasCore = &
            & (atomTypes(atomSites(atom1)%atomTypeAssn)%numCoreStates > 0)
      firstPartner = atom1
      lastPartner  = numAtomSites
      if (atom1 == firstAtomOfShare) firstPartner = firstPartnerOfShare
      if (atom1 == lastAtomOfShare)  lastPartner  = lastPartnerOfShare
      do atom2 = firstPartner, lastPartner
         secondHasCore = &
               & (atomTypes(atomSites(atom2)%atomTypeAssn)%numCoreStates > 0)

         ! A pair without a core function fills no block that is needed.
         if (.not. (firstHasCore .or. secondHasCore .or. &
               & testCoreBlocks)) cycle

#ifndef GAMMA
         pairHam(:,:,:)     = cmplx(0.0_double,0.0_double,double)
         pairOverlap(:,:,:) = cmplx(0.0_double,0.0_double,double)
#else
         pairHam(:,:)     = 0.0_double
         pairOverlap(:,:) = 0.0_double
#endif

         call walkAtomPair (atom1,atom2,startCellOfBlocks,&
               & addPrimitiveToBlocks,addCellToPair)

#ifndef GAMMA
         ! The images of the second atom were counted from the one nearest
         !   to the first atom, not from the atom in the home cell. Give
         !   each k-point the phase of that shift, as the setup does.
         call kPointLatticeOriginShift (pairNumTotalStates,pairHam,&
               & pairLatticeVector)
         call kPointLatticeOriginShift (pairNumTotalStates,pairOverlap,&
               & pairLatticeVector)
#endif

         ! Put the block at its place among all functions, and for two
         !   different atoms its conjugate transpose at the mirrored place.
         !   (The block of an atom with itself is whole as it stands: the
         !   walk went over every image.)
         do m2 = 1, pairNumTotalStates(2)
            all2 = allIndexOfPair(m2,2)
            do m1 = 1, pairNumTotalStates(1)
               all1 = allIndexOfPair(m1,1)
               do k = 1, numKPoints
#ifndef GAMMA
                  hamAll(all1,all2,k)     = pairHam(m1,m2,k)
                  overlapAll(all1,all2,k) = pairOverlap(m1,m2,k)
                  if (atom1 /= atom2) then
                     hamAll(all2,all1,k)     = conjg(pairHam(m1,m2,k))
                     overlapAll(all2,all1,k) = conjg(pairOverlap(m1,m2,k))
                  endif
#else
                  hamAll(all1,all2,k)     = pairHam(m1,m2)
                  overlapAll(all1,all2,k) = pairOverlap(m1,m2)
                  if (atom1 /= atom2) then
                     hamAll(all2,all1,k)     = pairHam(m1,m2)
                     overlapAll(all2,all1,k) = pairOverlap(m1,m2)
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
   call system_clock (clockAfter)

   ! Add the arrays of all processes together, onto the root. One k-point
   !   at a time, so that the number of elements in one message stays
   !   within what a default integer can count (computeForce checked that
   !   one k-point does).
   do k = 1, numKPoints
      call reduceSumMPI (hamAll(:,:,k))
      call reduceSumMPI (overlapAll(:,:,k))
   enddo

   ! The seconds each process spent on its share, for the timing report.
   call recordDealtPhase (35,'core blocks',&
         & real(clockAfter - clockBefore,double) / real(clockRate,double))

   ! Release the work arrays.
   call releasePairArrays
   deallocate (hamXBasisFn2)
   deallocate (overlapXBasisFn2)
   deallocate (blockOfFunctions)
   deallocate (pairHam)
   deallocate (pairOverlap)

   ! A process other than the root has given its share to the sum and has
   !   no further use for the two matrices. On the root they stay, for
   !   formAllFunctionDensities.
   if (mpiRank /= 0) then
      deallocate (hamAll)
      deallocate (overlapAll)
      return
   endif

   ! In the test build, hold the result against the run.
   if (testCoreBlocks) call checkCoreBlocksAgainstRun

end subroutine formCoreBlocks


! For walkAtomPair, at the start of an image of the second atom: start
!   from zero the two sums that addPrimitiveToBlocks adds to.
subroutine startCellOfBlocks (cell)

   ! Import necessary modules.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed dummy variable.
   integer, intent (in) :: cell ! Place in the list cellDimsReal; not used.

   if (cell < 0) return ! (Only so that the argument is referred to.)

   hamXBasisFn2(:,:pairNumAlphas(1),:pairNumTotalStates(2))     = 0.0_double
   overlapXBasisFn2(:,:pairNumAlphas(1),:pairNumTotalStates(2)) = 0.0_double
   maxAlpha1Used = 0

end subroutine startCellOfBlocks


! For walkAtomPair, for one pair of primitive Gaussians: the Hamiltonian
!   and the overlap between them, contracted with the functions of the
!   second atom (PSEUDOCODE 73.5).
!
! A primitive of an atom stands for a set of Gaussians of one exponent,
!   one for each angular component it carries (s; s and p; ...). An
!   integral routine returns a block (16,16) over the components of the
!   two primitives, of which only the part asked for is filled.
!
! THE HAMILTONIAN BLOCK is the kinetic integral, plus for every potential
!   site and each of its periodic images within range:
!
!!     minus the charge of its nucleus times the integral with the
!!        screened nucleus (a sharp Gaussian of charge, DESIGN 42.3);
!!     each of its potential Gaussians times its coefficient.
!
!   The ranges are those of the setup (nuclearPE and electronicPE): the
!   further apart the two primitives are, the smaller their product, and
!   the nearer a third centre must be to matter. The centre of the
!   product of the two primitives lies between them, at the fraction
!   alphaCenter of the way.
subroutine addPrimitiveToBlocks (alpha1, alpha2, placedPosition, sepSqrd)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3, smallThresh
   use O_PotSites, only: numPotSites
   use O_PotTypes, only: potTypes
   use O_Basis, only: initializePotSite
   use O_GaussianRelations, only: alphaDist, alphaCenter, alphaNucDist, &
         & alphaPotDist
   use O_GaussianIntegrals, only: overlap2CIntg, kinetic2CIntg, &
         & nuclear3CIntg, electron3CIntg

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: alpha1 ! Primitive of the first atom.
   integer, intent (in) :: alpha2 ! Primitive of the second atom.
   real (kind=double), dimension (3), intent (in) :: placedPosition ! Where
         ! the second atom is in the image in hand.
   real (kind=double), intent (in) :: sepSqrd ! The square of the distance
         ! between the first atom and that position.

   ! Define local variables.
   integer :: numLM1, numLM2 ! The angular components each primitive
         ! carries.
   integer :: l1l2Switch ! Tells an integral routine which components to
         ! fill.
   integer :: site ! A potential site.
   integer :: potType, potElement ! Its type and its element.
   integer :: potAlpha ! A potential Gaussian of its type.
   integer :: image ! One of its periodic images within range.
   integer :: numCentres ! How many of those there are.
   integer :: m2 ! A function of the second atom.
   real (kind=double) :: zFactor ! The charge of its nucleus.
   real (kind=double) :: nucAlpha ! The exponent of its screened nucleus.
   real (kind=double) :: coefficient ! Of one potential Gaussian.
   real (kind=double) :: reachFraction ! How much of the range of a third
         ! centre is left at this distance between the primitives.
   real (kind=double), dimension (dim3) :: potPosition ! Of the site.
   real (kind=double), dimension (dim3) :: overlapCentre ! The centre of
         ! the product of the two primitives.
   real (kind=double), dimension (dim3) :: centreVector, imagePosition
         ! See nearestImageOfSite.
   real (kind=double), dimension (16,16) :: oneBlock ! What an integral
         ! routine returns.
   real (kind=double), dimension (16,16) :: hamBlock ! The Hamiltonian
         ! between the two primitives.
   real (kind=double), dimension (16,16) :: overlapBlock ! The overlap.

   numLM1 = pairlmAlphaIndex(alpha1,1)
   numLM2 = pairlmAlphaIndex(alpha2,2)
   l1l2Switch = ishft(1,powerOfTwo(numLM1)) + ishft(16,powerOfTwo(numLM2))

   ! The overlap and the kinetic energy.
   call overlap2CIntg (pairAlphas(alpha1,1),pairAlphas(alpha2,2),&
         & pairPosition(:,1),placedPosition,l1l2Switch,overlapBlock)
   call kinetic2CIntg (pairAlphas(alpha1,1),pairAlphas(alpha2,2),&
         & pairPosition(:,1),placedPosition,l1l2Switch,oneBlock)
   hamBlock(:numLM1,:numLM2) = oneBlock(:numLM1,:numLM2)

   ! The centre of the product of the two primitives, and how much of the
   !   range of a third centre is left at this distance.
   overlapCentre(:) = alphaCenter(alpha1,alpha2,pairElements(1),&
         & pairElements(2)) * (pairPosition(:,1) - placedPosition(:)) + &
         & placedPosition(:)
   reachFraction = 1.0_double - sepSqrd / alphaDist(alpha1,alpha2,&
         & pairElements(1),pairElements(2))

   do site = 1, numPotSites
      call initializePotSite (site,potType,potElement,zFactor,nucAlpha,&
            & potPosition)
      call nearestImageOfSite (overlapCentre,site,centreVector,&
            & imagePosition)

      ! The nucleus of the site.
      if (zFactor >= smallThresh) then
         call listThirdCentres (centreVector,imagePosition,reachFraction * &
               & alphaNucDist(alpha1,alpha2,potElement,pairElements(1),&
               & pairElements(2)),numCentres)
         do image = 1, numCentres
            call nuclear3CIntg (pairAlphas(alpha1,1),pairAlphas(alpha2,2),&
                  & nucAlpha,pairPosition(:,1),placedPosition,&
                  & thirdCentres(:,image),l1l2Switch,oneBlock)
            hamBlock(:numLM1,:numLM2) = hamBlock(:numLM1,:numLM2) - &
                  & zFactor * oneBlock(:numLM1,:numLM2)
         enddo
      endif

      ! The potential Gaussians of the site.
      do potAlpha = 1, potTypes(potType)%numAlphas
         call listThirdCentres (centreVector,imagePosition,reachFraction * &
               & alphaPotDist(alpha1,alpha2,potAlpha,pairElements(1),&
               & pairElements(2),potElement),numCentres)
         coefficient = forcePotentialShared(potTypes(potType)%cumulAlphaSum+&
               & potAlpha)
         do image = 1, numCentres
            call electron3CIntg (pairAlphas(alpha1,1),pairAlphas(alpha2,2),&
                  & potTypes(potType)%alphas(potAlpha),pairPosition(:,1),&
                  & placedPosition,thirdCentres(:,image),l1l2Switch,oneBlock)
            hamBlock(:numLM1,:numLM2) = hamBlock(:numLM1,:numLM2) + &
                  & coefficient * oneBlock(:numLM1,:numLM2)
         enddo
      enddo
   enddo

   ! Contract with the functions of the second atom, as the setup does. A
   !   function whose angular component this primitive does not carry has
   !   no coefficient on it, and is skipped.
   do m2 = 1, pairNumTotalStates(2)
      if (pairlmIndex(m2,2) > numLM2) cycle
      hamXBasisFn2(:numLM1,alpha1,m2) = hamXBasisFn2(:numLM1,alpha1,m2) + &
            & hamBlock(:numLM1,pairlmIndex(m2,2)) * &
            & pairBasisFns(alpha2,m2,2)
      overlapXBasisFn2(:numLM1,alpha1,m2) = &
            & overlapXBasisFn2(:numLM1,alpha1,m2) + &
            & overlapBlock(:numLM1,pairlmIndex(m2,2)) * &
            & pairBasisFns(alpha2,m2,2)
   enddo
   maxAlpha1Used = max(alpha1,maxAlpha1Used)

end subroutine addPrimitiveToBlocks


! For walkAtomPair, at the end of an image of the second atom: contract
!   what addPrimitiveToBlocks gathered with the functions of the first
!   atom, and add the block into the sums of the pair with the phase that
!   each k-point gives to this image (PSEUDOCODE 73.5).
subroutine addCellToPair (cell)

   ! Import necessary modules.
   use O_Kinds
#ifndef GAMMA
   use O_IntgSaving, only: multWithBasisFn1, applyPhaseFactors
#else
   use O_IntgSaving, only: multWithBasisFn1, applyPhaseFactorsGamma
#endif

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed dummy variable.
   integer, intent (in) :: cell ! Place in the list cellDimsReal. (The
         ! build for the zone centre has no phases and does not use it.)

   ! Nothing was gathered if no pair of primitives passed its test. (The
   !   test of the cell is there only so that the argument is referred to
   !   in both builds.)
   if ((maxAlpha1Used == 0) .or. (cell < 1)) return

   ! The Hamiltonian.
   call multWithBasisFn1 (pairBasisFns,hamXBasisFn2,blockOfFunctions,&
         & pairlmIndex,pairNumTotalStates,maxAlpha1Used)
#ifndef GAMMA
   call applyPhaseFactors (pairHam,blockOfFunctions(&
         & 1:pairNumTotalStates(1),1:pairNumTotalStates(2)),&
         & pairNumTotalStates(1),pairNumTotalStates(2),cell,0)
#else
   call applyPhaseFactorsGamma (pairHam,blockOfFunctions(&
         & 1:pairNumTotalStates(1),1:pairNumTotalStates(2)),&
         & pairNumTotalStates(1),pairNumTotalStates(2),0)
#endif

   ! The overlap.
   call multWithBasisFn1 (pairBasisFns,overlapXBasisFn2,blockOfFunctions,&
         & pairlmIndex,pairNumTotalStates,maxAlpha1Used)
#ifndef GAMMA
   call applyPhaseFactors (pairOverlap,blockOfFunctions(&
         & 1:pairNumTotalStates(1),1:pairNumTotalStates(2)),&
         & pairNumTotalStates(1),pairNumTotalStates(2),cell,0)
#else
   call applyPhaseFactorsGamma (pairOverlap,blockOfFunctions(&
         & 1:pairNumTotalStates(1),1:pairNumTotalStates(2)),&
         & pairNumTotalStates(1),pairNumTotalStates(2),0)
#endif

end subroutine addCellToPair


! THE TEST of formCoreBlocks (PSEUDOCODE 73.5; test build only). Printed
!   to the main output, for each k-point:
!
!!     how far the core-valence block of the overlap formed here is from
!!        the one the setup kept (it should be zero to rounding: a direct
!!        test of the walk and of the places of the functions);
!!     how far the eigenvalues of the Hamiltonian formed here are from
!!        those of the run.
!
!   The Hamiltonian and the overlap in the orthogonalized valence
!   functions follow from the blocks between the original functions by
!   putting v' = v - sum of c O(c,v) on both sides:
!
!!     H' = H_vv - O^H H_cv - H_vc O + O^H H_cc O
!
!   and the same for the overlap. The eigenvalues agree only as closely
!   as the run converged, because the potential on hand is the one the
!   last iteration produced and the run solved with the one it started
!   that iteration from. The products are made with matmul: this is a
!   test and its speed does not matter.
subroutine checkCoreBlocksAgainstRun

   ! Import necessary modules.
   use HDF5
   use O_Kinds
   use O_Input, only: numStates
   use O_AtomicSites, only: valeDim, coreDim
   use O_KPoints, only: numKPoints
   use O_SCFEigValHDF5, only: eigenValues_did, states
   use O_MPI, only: stopMPI
#ifndef GAMMA
   use O_Integrals, only: coreValeOL
   use O_LAPACKZHEGV
#else
   use O_Integrals, only: coreValeOLGamma
   use O_LAPACKDSYGV
#endif

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: k ! K-point index.
   integer :: hdferr ! Status of the read of the eigenvalues.
   integer :: info ! Status that the solver returns.
   integer :: lwork ! Length of the solver's work array.
   real (kind=double), allocatable, dimension (:) :: eigenValuesHere
   real (kind=double), allocatable, dimension (:) :: eigenValuesOfRun
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:) :: coreValeOverlap
   complex (kind=double), allocatable, dimension (:,:) :: orthoHam
   complex (kind=double), allocatable, dimension (:,:) :: orthoOverlap
   complex (kind=double), allocatable, dimension (:) :: work
   real (kind=double), allocatable, dimension (:) :: rwork
#else
   real (kind=double), allocatable, dimension (:,:) :: coreValeOverlap
   real (kind=double), allocatable, dimension (:,:) :: orthoHam
   real (kind=double), allocatable, dimension (:,:) :: orthoOverlap
   real (kind=double), allocatable, dimension (:) :: work
#endif

   lwork = 4 * valeDim
   allocate (eigenValuesHere  (valeDim))
   allocate (eigenValuesOfRun (numStates))
   allocate (coreValeOverlap  (coreDim,valeDim))
   allocate (orthoHam         (valeDim,valeDim))
   allocate (orthoOverlap     (valeDim,valeDim))
   allocate (work             (lwork))
#ifndef GAMMA
   allocate (rwork            (3 * valeDim))
#endif

   write (20,*)
   write (20,*) "Force TEST BUILD: the Hamiltonian over all functions, ",&
         & "against the run"

   do k = 1, numKPoints

      ! The blocks between valence functions, and the step to the
      !   orthogonalized functions if there are core functions.
      orthoHam(:,:)     = hamAll(1:valeDim,1:valeDim,k)
      orthoOverlap(:,:) = overlapAll(1:valeDim,1:valeDim,k)
      if (coreDim > 0) then
#ifndef GAMMA
         coreValeOverlap(:,:) = coreValeOL(:,:,k)
#else
         coreValeOverlap(:,:) = coreValeOLGamma(:,:)
#endif
         write (20,fmt="(3x,a,i5,a,es12.4)") "k-point ",k,&
               & ": core-valence overlap, largest difference ",&
               & maxval(abs(overlapAll(valeDim+1:allDim,1:valeDim,k) - &
               & coreValeOverlap(:,:)))

         orthoHam(:,:) = orthoHam(:,:) &
               & - matmul(adjointOf(coreValeOverlap),&
               &      hamAll(valeDim+1:allDim,1:valeDim,k)) &
               & - matmul(hamAll(1:valeDim,valeDim+1:allDim,k),&
               &      coreValeOverlap) &
               & + matmul(adjointOf(coreValeOverlap),&
               &      matmul(hamAll(valeDim+1:allDim,valeDim+1:allDim,k),&
               &      coreValeOverlap))
         orthoOverlap(:,:) = orthoOverlap(:,:) &
               & - matmul(adjointOf(coreValeOverlap),&
               &      overlapAll(valeDim+1:allDim,1:valeDim,k)) &
               & - matmul(overlapAll(1:valeDim,valeDim+1:allDim,k),&
               &      coreValeOverlap) &
               & + matmul(adjointOf(coreValeOverlap),&
               &      matmul(overlapAll(valeDim+1:allDim,valeDim+1:allDim,k),&
               &      coreValeOverlap))
      endif

      ! The eigenvalues of that pair of matrices.
#ifndef GAMMA
      call zhegv (1,'N','U',valeDim,orthoHam,valeDim,orthoOverlap,valeDim,&
            & eigenValuesHere,work,lwork,rwork,info)
#else
      call dsygv (1,'N','U',valeDim,orthoHam,valeDim,orthoOverlap,valeDim,&
            & eigenValuesHere,work,lwork,info)
#endif
      if (info /= 0) then
         call stopMPI ("The force (test build): the eigenvalue solve failed.")
      endif

      ! The eigenvalues of the run, for spin direction 1.
      call h5dread_f (eigenValues_did(k,1),H5T_NATIVE_DOUBLE,&
            & eigenValuesOfRun(:),states,hdferr)
      if (hdferr /= 0) then
         call stopMPI ("The force: cannot read the energy eigenvalues.")
      endif

      write (20,fmt="(3x,a,i5,a,es12.4)") "k-point ",k,&
            & ": eigenvalues, largest difference          ",&
            & maxval(abs(eigenValuesHere(1:numStates) - &
            & eigenValuesOfRun(1:numStates)))
   enddo
   call flush (20)

   deallocate (eigenValuesHere)
   deallocate (eigenValuesOfRun)
   deallocate (coreValeOverlap)
   deallocate (orthoHam)
   deallocate (orthoOverlap)
   deallocate (work)
#ifndef GAMMA
   deallocate (rwork)
#endif

end subroutine checkCoreBlocksAgainstRun


! Carry the two density matrices from the orthogonalized valence functions
!   to all basis functions, for every k-point (DESIGN 42.6; PSEUDOCODE
!   73.6). The results are the module arrays rhoAll, energyRhoAll and
!   couplingRhoAll; the two matrices this routine starts from are released.
!
! THE STEP. Write P' for the density matrix as the program holds it
!   (valeRho), W' for the energy-weighted one (valeEnergyRho), and O for
!   the overlap of the core functions with the valence functions
!   (coreValeOL; rows are core functions). A wave function is a
!   combination of the functions v' = v - sum of c O(c,v), so in the
!   original functions v and c it has coefficients on both, and the
!   density matrix has four blocks:
!
!!     P_vv = P'             P_vc = -P' O^H
!!     P_cv = -O P'          P_cc =  O P' O^H
!
!   and W the same four from W'.
!
! THE COUPLING TO THE CORE. With these, the derivative of the energy at
!   fixed wave functions is Tr(P dH) - Tr(W dS) less one more term,
!   2 Re Tr(G dO), in which dO is the change of the core-valence overlap
!   and
!
!!     G = P' (H_vc - O^H H_cc) - W' O^H (1 - S_cc)
!
!   (DESIGN 42.6). It is there because O itself moves with the atoms. The
!   bracket in its first part is the Hamiltonian between an orthogonalized
!   valence function and a core function. It would vanish if the core
!   functions were exact eigenfunctions of the Hamiltonian of the crystal,
!   and they are not: they are functions of the free atom. Since dO is a
!   block of the derivative of the overlap matrix, G is added to the
!   valence-core block of W (and its conjugate transpose to the core-
!   valence block). The pair loop then needs no separate case for it.
!
! WHAT IS PRINTED, when there are core functions: the largest element of
!   that bracket over all k-points, its root-mean-square element, and the
!   core function and atom where the largest is (DESIGN 42.9). They say
!   how far the core functions are from eigenfunctions in this system.
subroutine formAllFunctionDensities

   ! Import necessary modules.
   use O_Kinds
   use O_AtomicSites, only: valeDim, coreDim, numAtomSites, atomSites
   use O_AtomicTypes, only: atomTypes
   use O_KPoints, only: numKPoints
#ifndef GAMMA
   use O_Integrals, only: coreValeOL
#else
   use O_Integrals, only: coreValeOLGamma
#endif

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: k ! K-point index.
   integer :: c ! Index of a core function.
   integer :: a ! Atom index.
   integer :: mu ! Index of a valence function.
   integer :: largestCore ! The core function of the largest element.
   integer :: largestAtom ! The atom that core function belongs to.
   real (kind=double) :: largestElement ! The largest magnitude of an
         ! element of the bracket (see the head comment).
   real (kind=double) :: sumOfSquares ! Of the magnitudes of its elements.
   real (kind=double) :: electronsOverAll ! Test build: the trace of the
         ! density matrix with the overlap over all functions.
#ifndef GAMMA
   complex (kind=double), allocatable, dimension (:,:) :: valeBlock
   complex (kind=double), allocatable, dimension (:,:) :: valeEnergyBlock
   complex (kind=double), allocatable, dimension (:,:) :: coreValeOverlap
   complex (kind=double), allocatable, dimension (:,:) :: overlapXRho
   complex (kind=double), allocatable, dimension (:,:) :: overlapXEnergyRho
   complex (kind=double), allocatable, dimension (:,:) :: coreCoreWork
   complex (kind=double), allocatable, dimension (:,:) :: valeCoreWork
   complex (kind=double), allocatable, dimension (:,:) :: orthoValeCoreHam
   complex (kind=double), allocatable, dimension (:,:) :: oneMinusOverlap
   complex (kind=double), allocatable, dimension (:,:) :: coupling
#else
   real (kind=double), allocatable, dimension (:,:) :: valeBlock
   real (kind=double), allocatable, dimension (:,:) :: valeEnergyBlock
   real (kind=double), allocatable, dimension (:,:) :: coreValeOverlap
   real (kind=double), allocatable, dimension (:,:) :: overlapXRho
   real (kind=double), allocatable, dimension (:,:) :: overlapXEnergyRho
   real (kind=double), allocatable, dimension (:,:) :: coreCoreWork
   real (kind=double), allocatable, dimension (:,:) :: valeCoreWork
   real (kind=double), allocatable, dimension (:,:) :: orthoValeCoreHam
   real (kind=double), allocatable, dimension (:,:) :: oneMinusOverlap
   real (kind=double), allocatable, dimension (:,:) :: coupling
#endif
         ! valeBlock, valeEnergyBlock: P' and W' of one k-point.
         ! coreValeOverlap: O. overlapXRho: O P'. overlapXEnergyRho: O W'.
         ! orthoValeCoreHam: the bracket H_vc - O^H H_cc.
         ! oneMinusOverlap: 1 - S_cc. coupling: G.
         ! coreCoreWork, valeCoreWork: products on the way.

   ! Make room for the results, and start them from zero.
   allocate (rhoAll       (allDim,allDim,numKPoints))
   allocate (energyRhoAll (allDim,allDim,numKPoints))
   rhoAll(:,:,:)       = 0.0_double
   energyRhoAll(:,:,:) = 0.0_double
   if (coreDim > 0) then
      allocate (couplingRhoAll (allDim,allDim,numKPoints))
      couplingRhoAll(:,:,:) = 0.0_double
   endif

   ! Make room for the work arrays.
   allocate (valeBlock         (valeDim,valeDim))
   allocate (valeEnergyBlock   (valeDim,valeDim))
   allocate (coreValeOverlap   (coreDim,valeDim))
   allocate (overlapXRho       (coreDim,valeDim))
   allocate (overlapXEnergyRho (coreDim,valeDim))
   allocate (coreCoreWork      (coreDim,coreDim))
   allocate (valeCoreWork      (valeDim,coreDim))
   allocate (orthoValeCoreHam  (valeDim,coreDim))
   allocate (oneMinusOverlap   (coreDim,coreDim))
   allocate (coupling          (valeDim,coreDim))

   largestElement = 0.0_double
   largestCore    = 0
   sumOfSquares   = 0.0_double

   do k = 1, numKPoints

      ! The matrices of this k-point. (Spin direction 1 is the only one in
      !   the plain case.)
#ifndef GAMMA
      valeBlock(:,:)       = valeRho(:,:,k,1)
      valeEnergyBlock(:,:) = valeEnergyRho(:,:,k,1)
      if (coreDim > 0) coreValeOverlap(:,:) = coreValeOL(:,:,k)
#else
      valeBlock(:,:)       = valeRhoGamma(:,:,1)
      valeEnergyBlock(:,:) = valeEnergyRhoGamma(:,:,1)
      if (coreDim > 0) coreValeOverlap(:,:) = coreValeOLGamma(:,:)
#endif

      ! The blocks between valence functions are the matrices themselves.
      rhoAll(1:valeDim,1:valeDim,k)       = valeBlock(:,:)
      energyRhoAll(1:valeDim,1:valeDim,k) = valeEnergyBlock(:,:)

      ! Without core functions there is nothing more.
      if (coreDim == 0) cycle

      ! The other three blocks of the density matrix.
      call matrixProduct ('N','N',coreValeOverlap,valeBlock,overlapXRho)
      call matrixProduct ('N','H',overlapXRho,coreValeOverlap,coreCoreWork)
      rhoAll(valeDim+1:allDim,1:valeDim,k) = -overlapXRho(:,:)
      rhoAll(1:valeDim,valeDim+1:allDim,k) = -adjointOf(overlapXRho)
      rhoAll(valeDim+1:allDim,valeDim+1:allDim,k) = coreCoreWork(:,:)

      ! The same three of the energy-weighted density matrix.
      call matrixProduct ('N','N',coreValeOverlap,valeEnergyBlock,&
            & overlapXEnergyRho)
      call matrixProduct ('N','H',overlapXEnergyRho,coreValeOverlap,&
            & coreCoreWork)
      energyRhoAll(valeDim+1:allDim,1:valeDim,k) = -overlapXEnergyRho(:,:)
      energyRhoAll(1:valeDim,valeDim+1:allDim,k) = &
            & -adjointOf(overlapXEnergyRho)
      energyRhoAll(valeDim+1:allDim,valeDim+1:allDim,k) = coreCoreWork(:,:)

      ! The bracket H_vc - O^H H_cc: the Hamiltonian between the
      !   orthogonalized valence functions and the core functions.
      coreCoreWork(:,:) = hamAll(valeDim+1:allDim,valeDim+1:allDim,k)
      call matrixProduct ('H','N',coreValeOverlap,coreCoreWork,valeCoreWork)
      orthoValeCoreHam(:,:) = hamAll(1:valeDim,valeDim+1:allDim,k) - &
            & valeCoreWork(:,:)

      ! The coupling G = P' (bracket) - W' O^H (1 - S_cc). The second
      !   part is written with (O W')^H, which is W' O^H because W' is
      !   Hermitian.
      oneMinusOverlap(:,:) = -overlapAll(valeDim+1:allDim,valeDim+1:allDim,k)
      do c = 1, coreDim
         oneMinusOverlap(c,c) = oneMinusOverlap(c,c) + 1.0_double
      enddo
      call matrixProduct ('N','N',valeBlock,orthoValeCoreHam,coupling)
      call matrixProduct ('H','N',overlapXEnergyRho,oneMinusOverlap,&
            & valeCoreWork)
      coupling(:,:) = coupling(:,:) - valeCoreWork(:,:)

      ! Add it to the valence-core blocks of the energy-weighted density
      !   matrix, and keep it by itself too.
      energyRhoAll(1:valeDim,valeDim+1:allDim,k) = &
            & energyRhoAll(1:valeDim,valeDim+1:allDim,k) + coupling(:,:)
      energyRhoAll(valeDim+1:allDim,1:valeDim,k) = &
            & energyRhoAll(valeDim+1:allDim,1:valeDim,k) + &
            & adjointOf(coupling)
      couplingRhoAll(1:valeDim,valeDim+1:allDim,k) = coupling(:,:)
      couplingRhoAll(valeDim+1:allDim,1:valeDim,k) = adjointOf(coupling)

      ! The numbers for the summary.
      do c = 1, coreDim
         do mu = 1, valeDim
            sumOfSquares = sumOfSquares + abs(orthoValeCoreHam(mu,c))**2
            if (abs(orthoValeCoreHam(mu,c)) > largestElement) then
               largestElement = abs(orthoValeCoreHam(mu,c))
               largestCore    = c
            endif
         enddo
      enddo
   enddo

   ! Test build: the density matrix over all functions must hold the
   !   valence electrons, Tr(P S) summed over the k-points, with the
   !   overlap over all functions that formCoreBlocks formed.
   if (testCoreBlocks) then
      electronsOverAll = 0.0_double
      do k = 1, numKPoints
         electronsOverAll = electronsOverAll + &
               & sum(real(rhoAll(:,:,k) * transpose(overlapAll(:,:,k)),&
               & double))
      enddo
      write (20,fmt="(3x,a,f20.12)") &
            & "Electrons, from the density over all functions: ",&
            & electronsOverAll
   endif

   ! The summary.
   if (coreDim > 0) then

      ! The atom that the core function of the largest element is on.
      largestAtom = 0
      do a = 1, numAtomSites
         if ((largestCore > atomSites(a)%cumulCoreStates) .and. &
               & (largestCore <= atomSites(a)%cumulCoreStates + &
               & atomTypes(atomSites(a)%atomTypeAssn)%numCoreStates)) then
            largestAtom = a
         endif
      enddo

      write (20,*)
      write (20,*) "Force: the Hamiltonian between the orthogonalized ",&
            & "valence functions"
      write (20,*) "and the core functions (zero if the core functions ",&
            & "were exact; hartree)"
      write (20,fmt="(3x,a,es14.6)") &
            & "Largest element in magnitude:   ",largestElement
      write (20,fmt="(3x,a,es14.6)") &
            & "Root-mean-square element:       ",sqrt(sumOfSquares / &
            & real(valeDim,double) / real(coreDim,double) / &
            & real(numKPoints,double))
      write (20,fmt="(3x,a,i0,a,i0)") &
            & "The largest is at core function ",largestCore," of atom ",&
            & largestAtom
      call flush (20)
   endif

   ! Release the two matrices this routine started from, the Hamiltonian
   !   and the overlap over all functions, and the work arrays.
#ifndef GAMMA
   deallocate (valeRho)
   deallocate (valeEnergyRho)
#else
   deallocate (valeRhoGamma)
   deallocate (valeEnergyRhoGamma)
#endif
   if (allocated(hamAll))     deallocate (hamAll)
   if (allocated(overlapAll)) deallocate (overlapAll)
   deallocate (valeBlock)
   deallocate (valeEnergyBlock)
   deallocate (coreValeOverlap)
   deallocate (overlapXRho)
   deallocate (overlapXEnergyRho)
   deallocate (coreCoreWork)
   deallocate (valeCoreWork)
   deallocate (orthoValeCoreHam)
   deallocate (oneMinusOverlap)
   deallocate (coupling)

end subroutine formAllFunctionDensities


! The parts kinetic, overlap, nuclear and potential of the force: the loop
!   over pairs of atoms (DESIGN 42.7, 42.8; PSEUDOCODE 73.7).
!
! THE IDEA. The energy holds the trace of the density matrix with the
!   kinetic, nuclear and potential matrices, and the normalization of the
!   wave functions brings in the trace of the energy-weighted density
!   matrix with the overlap matrix. Each matrix element is a sum of
!   integrals between primitive Gaussians, one on an atom in the home cell
!   and one on an atom in some cell. So the derivative of a trace is a sum
!   over the same integrals: the derivative of each integral with respect
!   to the position of an atom, times a weight that says how much of that
!   integral the trace holds. The weight is an element of the density
!   matrix carried down to the two primitives (startCellOfForce and
!   addPrimitiveForce say how).
!
! WHICH ATOMS ARE CREDITED. An integral between a Gaussian on atom 1 and
!   one on atom 2 depends on the two positions only through their
!   difference, so what atom 2 gains atom 1 loses. An integral with a
!   third centre (a nucleus, or a potential Gaussian of a site) depends on
!   three positions, and moving all three together changes nothing, so
!   the derivative for the third centre is minus the sum of the other two.
!
! THE PAIRS. The loop runs over pairs of a first atom with a second atom
!   that is not before it. A pair of different atoms is counted twice
!   (pairFactor), which stands for the other half of each Hermitian
!   matrix.
!
! THE PAIRS ARE SHARED AMONG THE PROCESSES (PSEUDOCODE 76.6). Every process
!   runs this routine at the same time: the root from computeForce, the
!   others because the root's first act here is to tell them to. The root
!   sends the others what the walk needs and they do not have: the
!   coefficients of the potential (forcePotentialShared, which the root
!   filled before the call) and the density matrices over all functions.
!   Each process then takes its own share of the pairs and adds what they
!   give to its own copy of the derivative. The copies are small (a few
!   numbers for each atom) and are added together on the root.
!
! THE RESULT is subtracted from the four parts of forceByTerm, since the
!   force is minus the derivative, and the four parts are marked present.
!   That, and the line of the summary, are done by the root alone.
subroutine basisFunctionForce

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3
   use O_AtomicSites, only: numAtomSites, atomSites, coreDim
   use O_AtomicTypes, only: atomTypes, maxNumAtomAlphas, maxNumStates
   use O_KPoints, only: numKPoints
   use O_Potential, only: potDim
   use O_Integrals, only: dealPairRange
   use O_MPI, only: mpiRank, bcastMPI, reduceSumMPI
   use O_TimeStamps, only: recordDealtPhase

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: atom1, atom2 ! The pair of atoms in hand.
   integer :: a ! Atom index.
   integer :: k ! K-point index.
   integer :: slot ! One of the slots of the derivative.
   integer :: largestAtom ! The atom that feels the coupling to the core
         ! most.
   real (kind=double) :: largestCoupling ! The magnitude of that force.
   real (kind=double) :: couplingMagnitude ! The same for one atom.
   character (len=3) :: elementOfAtom ! The element name of one atom.
   integer :: firstAtomOfShare, firstPartnerOfShare ! The first pair of
         ! atoms that this process computes ...
   integer :: lastAtomOfShare, lastPartnerOfShare ! ... and the last.
   integer :: firstPartner, lastPartner ! The second atoms of the pairs
         ! that this process computes for the first atom in hand.
   integer :: clockBefore, clockAfter, clockRate ! For the time this
         ! process spends in its share of the pairs.

   ! Only the root: wake the other processes, which then run this routine
   !   too.
   if (mpiRank == 0) call tellWorkersOfForce (2)

   ! The potential, from the root to every process.
   if (.not. allocated(forcePotentialShared)) then
      allocate (forcePotentialShared (potDim))
   endif
   call bcastMPI (forcePotentialShared)

   ! The density matrices over all functions, from the root to every
   !   process. The root made them (formAllFunctionDensities); another
   !   process makes room for them here. Whether the third exists is the
   !   same question on every process: are there core functions. They go
   !   one k-point at a time, so that the number of elements in one
   !   message stays within what a default integer can count.
   if (mpiRank /= 0) then
      allocate (rhoAll       (allDim,allDim,numKPoints))
      allocate (energyRhoAll (allDim,allDim,numKPoints))
      if (coreDim > 0) then
         allocate (couplingRhoAll (allDim,allDim,numKPoints))
      endif
   endif
   do k = 1, numKPoints
#ifndef GAMMA
      ! (The broadcast of complex numbers is written for an array of three
      !   indices, so one k-point is passed as a slice of extent one.)
      call bcastMPI (rhoAll(:,:,k:k))
      call bcastMPI (energyRhoAll(:,:,k:k))
      if (coreDim > 0) call bcastMPI (couplingRhoAll(:,:,k:k))
#else
      call bcastMPI (rhoAll(:,:,k))
      call bcastMPI (energyRhoAll(:,:,k))
      if (coreDim > 0) call bcastMPI (couplingRhoAll(:,:,k))
#endif
   enddo

   ! Make room for the work arrays (see the list of module data).
   call allocatePairArrays
   allocate (halfRho         (16,maxNumAtomAlphas,maxNumStates))
   allocate (halfEnergyRho   (16,maxNumAtomAlphas,maxNumStates))
   allocate (halfCouplingRho (16,maxNumAtomAlphas,maxNumStates))
   allocate (derivative      (dim3,numAtomSites,slotCoupling))
   derivative(:,:,:) = 0.0_double

   ! This process's share of the pairs of atoms (see formCoreBlocks for
   !   how the pairs are counted). With one process it is every pair.
   call dealPairRange (firstAtomOfShare,firstPartnerOfShare,&
         & lastAtomOfShare,lastPartnerOfShare)
   call system_clock (clockBefore,clockRate)

   ! The pairs of atoms.
   do atom1 = firstAtomOfShare, lastAtomOfShare
      firstPartner = atom1
      lastPartner  = numAtomSites
      if (atom1 == firstAtomOfShare) firstPartner = firstPartnerOfShare
      if (atom1 == lastAtomOfShare)  lastPartner  = lastPartnerOfShare
      do atom2 = firstPartner, lastPartner
         if (atom1 == atom2) then
            pairFactor = 1.0_double
         else
            pairFactor = 2.0_double
         endif
         call walkAtomPair (atom1,atom2,startCellOfForce,addPrimitiveForce,&
               & noCellWork)
      enddo
   enddo
   call system_clock (clockAfter)

   ! Add the derivatives of all processes together, onto the root, one
   !   slot (a matrix of three components by the atoms) at a time.
   do slot = 1, slotCoupling
      call reduceSumMPI (derivative(:,:,slot))
   enddo

   ! The seconds each process spent on its share, for the timing report.
   call recordDealtPhase (35,'terms 1 to 4',&
         & real(clockAfter - clockBefore,double) / real(clockRate,double))

   ! A process other than the root has given its share to the sum. It
   !   releases its copies of the density matrices and its work arrays,
   !   and goes back to waiting.
   if (mpiRank /= 0) then
      deallocate (rhoAll)
      deallocate (energyRhoAll)
      if (allocated(couplingRhoAll)) deallocate (couplingRhoAll)
      call releasePairArrays
      deallocate (halfRho)
      deallocate (halfEnergyRho)
      deallocate (halfCouplingRho)
      deallocate (derivative)
      return
   endif

   ! The force is minus the derivative of the energy.
   forceByTerm(:,:,termKinetic) = forceByTerm(:,:,termKinetic) - &
         & derivative(:,:,termKinetic)
   forceByTerm(:,:,termOverlap) = forceByTerm(:,:,termOverlap) - &
         & derivative(:,:,termOverlap)
   forceByTerm(:,:,termNuclear) = forceByTerm(:,:,termNuclear) - &
         & derivative(:,:,termNuclear)
   forceByTerm(:,:,termPotential) = forceByTerm(:,:,termPotential) - &
         & derivative(:,:,termPotential)
   termPresent(termKinetic)   = .true.
   termPresent(termOverlap)   = .true.
   termPresent(termNuclear)   = .true.
   termPresent(termPotential) = .true.

   ! The last line of the summary that formAllFunctionDensities began
   !   (DESIGN 42.9): how large a force the coupling to the core is, on
   !   the atom that feels it most. It is a share of the part "overlap"
   !   and is in the total already.
   if (coreDim > 0) then
      largestCoupling = 0.0_double
      largestAtom     = 1
      do a = 1, numAtomSites
         couplingMagnitude = sqrt(sum(derivative(:,a,slotCoupling)**2))
         if (couplingMagnitude > largestCoupling) then
            largestCoupling = couplingMagnitude
            largestAtom     = a
         endif
      enddo
      elementOfAtom = &
            & atomTypes(atomSites(largestAtom)%atomTypeAssn)%elementName
      write (20,fmt="(3x,a,es14.6,a,i0,a,a,a)") &
            & "Largest force from this coupling:",largestCoupling,&
            & " hartree/bohr, on atom ",largestAtom," (",&
            & trim(elementOfAtom),")"
      call flush (20)
   endif

   ! Release the work arrays.
   call releasePairArrays
   deallocate (halfRho)
   deallocate (halfEnergyRho)
   deallocate (halfCouplingRho)
   deallocate (derivative)

end subroutine basisFunctionForce


! For walkAtomPair, at the start of an image of the second atom: the three
!   density matrices between the functions of the two atoms for this
!   image, carried half-way to the primitive Gaussians (DESIGN 42.7, 42.8;
!   PSEUDOCODE 73.7).
!
! THE DENSITY MATRIX OF A PAIR AND AN IMAGE. The matrix M_k at k-point k
!   is a sum over the images of the second atom of the integral for that
!   image times the phase exp(i k.Lambda), Lambda being the lattice vector
!   of the image. The trace of the density matrix P_k with M_k, summed
!   over the k-points, is therefore a sum over the images of
!
!!     D(mu,nu) x integral(mu,nu),   D(mu,nu) = Re sum_k phase P_k(nu,mu)
!
!   with mu a function of the first atom and nu one of the second. D is
!   real: the imaginary parts cancel between the two halves of the
!   Hermitian matrix. In the build for the zone centre every phase is one.
!
! HALF-WAY TO THE PRIMITIVES. A function is a sum of primitives with
!   coefficients, so D between two functions becomes a weight between two
!   primitives by summing over the functions with their coefficients. The
!   sum over the functions of the first atom is made here, once for the
!   image; the sum over those of the second is made for each pair of
!   primitives, in addPrimitiveForce. The functions of an atom that share
!   an angular component (the 1s and 2s functions, say) land on the same
!   component of a primitive.
subroutine startCellOfForce (cell)

   ! Import necessary modules.
   use O_Kinds
   use O_AtomicSites, only: coreDim
#ifndef GAMMA
   use O_Constants, only: smallThresh
   use O_KPoints, only: numKPoints, kPoints, phaseFactor
#endif

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the passed dummy variable.
   integer, intent (in) :: cell ! Place in the list cellDimsReal.

   ! Define local variables.
   integer :: mu, nu ! A function of the first atom and of the second.
   integer :: allMu, allNu ! Their places among all functions.
   integer :: lm1 ! The angular component of function mu.
   integer :: alpha1 ! A primitive of the first atom.
   real (kind=double) :: rhoElement, energyRhoElement, couplingElement
         ! D(mu,nu) of the head comment, for each of the three matrices.
#ifndef GAMMA
   integer :: k ! K-point index.
   real (kind=double) :: kPointShiftDot ! k . (the lattice vector of the
         ! pair).
   complex (kind=double), dimension (numKPoints) :: cellPhase ! The phase
         ! of this image at each k-point.

   ! The phase of this image at each k-point: that of the lattice vector
   !   of the list, times that of the vector which brought the second atom
   !   nearest to the first. The second is taken as one when its angle is
   !   negligible, as the setup takes it (kPointLatticeOriginShift).
   do k = 1, numKPoints
      kPointShiftDot = sum(kPoints(:,k) * pairLatticeVector(:))
      if (abs(kPointShiftDot) >= smallThresh) then
         cellPhase(k) = phaseFactor(k,cell) * &
               & cmplx(cos(kPointShiftDot),sin(kPointShiftDot),double)
      else
         cellPhase(k) = phaseFactor(k,cell)
      endif
   enddo
#else
   if (cell < 0) return ! (Only so that the argument is referred to.)
#endif

   halfRho(:,:pairNumAlphas(1),:pairNumTotalStates(2))         = 0.0_double
   halfEnergyRho(:,:pairNumAlphas(1),:pairNumTotalStates(2))   = 0.0_double
   halfCouplingRho(:,:pairNumAlphas(1),:pairNumTotalStates(2)) = 0.0_double

   do nu = 1, pairNumTotalStates(2)
      allNu = allIndexOfPair(nu,2)
      do mu = 1, pairNumTotalStates(1)
         allMu = allIndexOfPair(mu,1)

         ! The elements of the three density matrices for this image.
         couplingElement = 0.0_double
#ifndef GAMMA
         rhoElement       = 0.0_double
         energyRhoElement = 0.0_double
         do k = 1, numKPoints
            rhoElement = rhoElement + &
                  & real(cellPhase(k) * rhoAll(allNu,allMu,k),double)
            energyRhoElement = energyRhoElement + &
                  & real(cellPhase(k) * energyRhoAll(allNu,allMu,k),double)
            if (coreDim > 0) then
               couplingElement = couplingElement + real(cellPhase(k) * &
                     & couplingRhoAll(allNu,allMu,k),double)
            endif
         enddo
#else
         rhoElement       = rhoAll(allNu,allMu,1)
         energyRhoElement = energyRhoAll(allNu,allMu,1)
         if (coreDim > 0) couplingElement = couplingRhoAll(allNu,allMu,1)
#endif

         ! Carry them from function mu to each primitive of the first
         !   atom, on the angular component of mu.
         lm1 = pairlmIndex(mu,1)
         do alpha1 = 1, pairNumAlphas(1)
            halfRho(lm1,alpha1,nu) = halfRho(lm1,alpha1,nu) + &
                  & pairBasisFns(alpha1,mu,1) * rhoElement
            halfEnergyRho(lm1,alpha1,nu) = halfEnergyRho(lm1,alpha1,nu) + &
                  & pairBasisFns(alpha1,mu,1) * energyRhoElement
            halfCouplingRho(lm1,alpha1,nu) = &
                  & halfCouplingRho(lm1,alpha1,nu) + &
                  & pairBasisFns(alpha1,mu,1) * couplingElement
         enddo
      enddo
   enddo

end subroutine startCellOfForce


! For walkAtomPair, for one pair of primitive Gaussians: the derivative of
!   every integral between them, weighted and credited to the atoms
!   (DESIGN 42.8; PSEUDOCODE 73.7).
!
! NAMES. A is the position of the first atom, B that of the image of the
!   second, C that of a third centre. A derivative routine returns a block
!   (16,16,3): the derivative with respect to B of the integral between
!   each angular component of the first primitive and each of the second,
!   along x, y and z.
!
! THE DERIVATIVE WITH RESPECT TO A of a three-centre integral comes from
!   the same routine called with the two primitives exchanged: it then
!   differentiates with respect to what it takes for its second centre,
!   which is A. The block it returns has its two component indices in the
!   other order, which contractExchanged allows for.
!
! THE FOUR PARTS, with w the density matrix on this pair of primitives
!   and ww the energy-weighted one:
!
!!     kinetic     w  x d(kinetic integral)/dB        to atom 2; minus
!!                                                    that to atom 1.
!!     overlap    -ww x d(overlap integral)/dB        likewise. (The
!!                                                    minus sign: this is
!!                                                    the term -Tr(W dS).)
!!     nuclear     w  x (-charge) x d(integral with a nucleus)
!!                                                    dB to atom 2, dA to
!!                                                    atom 1, and minus
!!                                                    their sum to the
!!                                                    atom of the nucleus.
!!     potential   w  x (coefficient) x d(integral with a potential
!!                 Gaussian)                          the same three.
!
!   The third centres and their images are those the setup includes (see
!   addPrimitiveToBlocks, which walks them the same way).
subroutine addPrimitiveForce (alpha1, alpha2, placedPosition, sepSqrd)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3, smallThresh
   use O_AtomicSites, only: coreDim
   use O_PotSites, only: numPotSites
   use O_PotTypes, only: potTypes
   use O_Basis, only: initializePotSite
   use O_GaussianRelations, only: alphaDist, alphaCenter, alphaNucDist, &
         & alphaPotDist
   use O_GaussianIntegrals, only: dkinetic2CIntg, doverlap2CIntg, &
         & dnuclear3CIntgCB, delectron3CIntgCB

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: alpha1 ! Primitive of the first atom.
   integer, intent (in) :: alpha2 ! Primitive of the second atom.
   real (kind=double), dimension (3), intent (in) :: placedPosition ! Where
         ! the second atom is in the image in hand (B).
   real (kind=double), intent (in) :: sepSqrd ! The square of the distance
         ! between the first atom and that position.

   ! Define local variables.
   integer :: atom1, atom2 ! The two atoms of the pair.
   integer :: numLM1, numLM2 ! The angular components each primitive
         ! carries.
   integer :: switchAB ! Tells a routine which components to fill, for the
         ! primitives in the order (first, second).
   integer :: switchBA ! The same for the order (second, first).
   integer :: nu ! A function of the second atom.
   integer :: lm2 ! Its angular component.
   integer :: site ! A potential site; also the atom it is (site s is
         ! atom s, checkSitesAreAtoms).
   integer :: potType, potElement ! Its type and its element.
   integer :: potAlpha ! A potential Gaussian of its type.
   integer :: image ! One of its periodic images within range.
   integer :: numCentres ! How many of those there are.
   real (kind=double) :: zFactor ! The charge of its nucleus.
   real (kind=double) :: nucAlpha ! The exponent of its screened nucleus.
   real (kind=double) :: coefficient ! Of one potential Gaussian.
   real (kind=double) :: reachFraction ! How much of the range of a third
         ! centre is left at this distance between the primitives.
   real (kind=double), dimension (dim3) :: potPosition ! Of the site.
   real (kind=double), dimension (dim3) :: overlapCentre ! The centre of
         ! the product of the two primitives.
   real (kind=double), dimension (dim3) :: centreVector, imagePosition
         ! See nearestImageOfSite.
   real (kind=double), dimension (dim3) :: gradient ! A weighted
         ! derivative of a two-centre integral with respect to B.
   real (kind=double), dimension (dim3) :: gradientA, gradientB ! Of a
         ! three-centre integral, with respect to A and to B.
   real (kind=double), dimension (16,16) :: rhoPrim, energyRhoPrim, &
         & couplingPrim ! The three density matrices on this pair of
         ! primitives: (component of the first, component of the second).
   real (kind=double), dimension (16,16,3) :: derivB ! A block of
         ! derivatives with respect to B.
   real (kind=double), dimension (16,16,3) :: derivExchanged ! A block
         ! from a call with the primitives exchanged: derivatives with
         ! respect to A, indexed (component of the second, of the first).

   atom1  = pairAtoms(1)
   atom2  = pairAtoms(2)
   numLM1 = pairlmAlphaIndex(alpha1,1)
   numLM2 = pairlmAlphaIndex(alpha2,2)
   switchAB = ishft(1,powerOfTwo(numLM1)) + ishft(16,powerOfTwo(numLM2))
   switchBA = ishft(1,powerOfTwo(numLM2)) + ishft(16,powerOfTwo(numLM1))

   ! The density matrices on this pair of primitives: the second half of
   !   the step that startCellOfForce began, with the factor that counts
   !   a pair of different atoms twice. A function whose angular component
   !   this primitive does not carry has no coefficient on it.
   rhoPrim(:numLM1,:numLM2)       = 0.0_double
   energyRhoPrim(:numLM1,:numLM2) = 0.0_double
   couplingPrim(:numLM1,:numLM2)  = 0.0_double
   do nu = 1, pairNumTotalStates(2)
      lm2 = pairlmIndex(nu,2)
      if (lm2 > numLM2) cycle
      coefficient = pairFactor * pairBasisFns(alpha2,nu,2)
      rhoPrim(:numLM1,lm2) = rhoPrim(:numLM1,lm2) + &
            & coefficient * halfRho(:numLM1,alpha1,nu)
      energyRhoPrim(:numLM1,lm2) = energyRhoPrim(:numLM1,lm2) + &
            & coefficient * halfEnergyRho(:numLM1,alpha1,nu)
      couplingPrim(:numLM1,lm2) = couplingPrim(:numLM1,lm2) + &
            & coefficient * halfCouplingRho(:numLM1,alpha1,nu)
   enddo

   ! THE KINETIC PART.
   call dkinetic2CIntg (pairAlphas(alpha1,1),pairAlphas(alpha2,2),&
         & pairPosition(:,1),placedPosition,switchAB,derivB)
   gradient(:) = contractBlock (rhoPrim,derivB,numLM1,numLM2)
   derivative(:,atom2,termKinetic) = derivative(:,atom2,termKinetic) + &
         & gradient(:)
   derivative(:,atom1,termKinetic) = derivative(:,atom1,termKinetic) - &
         & gradient(:)

   ! THE OVERLAP PART, with the weight minus the energy-weighted density
   !   matrix; and the share of the coupling to the core in it, into a
   !   slot of its own that is printed and never added to anything.
   call doverlap2CIntg (pairAlphas(alpha1,1),pairAlphas(alpha2,2),&
         & pairPosition(:,1),placedPosition,switchAB,derivB)
   gradient(:) = contractBlock (energyRhoPrim,derivB,numLM1,numLM2)
   derivative(:,atom2,termOverlap) = derivative(:,atom2,termOverlap) - &
         & gradient(:)
   derivative(:,atom1,termOverlap) = derivative(:,atom1,termOverlap) + &
         & gradient(:)
   if (coreDim > 0) then
      gradient(:) = contractBlock (couplingPrim,derivB,numLM1,numLM2)
      derivative(:,atom2,slotCoupling) = derivative(:,atom2,slotCoupling) - &
            & gradient(:)
      derivative(:,atom1,slotCoupling) = derivative(:,atom1,slotCoupling) + &
            & gradient(:)
   endif

   ! THE NUCLEAR AND POTENTIAL PARTS: the third centres. First the centre
   !   of the product of the two primitives, and how much of the range of
   !   a third centre is left at this distance.
   overlapCentre(:) = alphaCenter(alpha1,alpha2,pairElements(1),&
         & pairElements(2)) * (pairPosition(:,1) - placedPosition(:)) + &
         & placedPosition(:)
   reachFraction = 1.0_double - sepSqrd / alphaDist(alpha1,alpha2,&
         & pairElements(1),pairElements(2))

   do site = 1, numPotSites
      call initializePotSite (site,potType,potElement,zFactor,nucAlpha,&
            & potPosition)
      call nearestImageOfSite (overlapCentre,site,centreVector,&
            & imagePosition)

      ! The nucleus of the site. Its integral enters the Hamiltonian
      !   times minus the charge of the nucleus.
      if (zFactor >= smallThresh) then
         call listThirdCentres (centreVector,imagePosition,reachFraction * &
               & alphaNucDist(alpha1,alpha2,potElement,pairElements(1),&
               & pairElements(2)),numCentres)
         do image = 1, numCentres
            call dnuclear3CIntgCB (pairAlphas(alpha1,1),&
                  & pairAlphas(alpha2,2),nucAlpha,pairPosition(:,1),&
                  & placedPosition,thirdCentres(:,image),switchAB,derivB)
            call dnuclear3CIntgCB (pairAlphas(alpha2,2),&
                  & pairAlphas(alpha1,1),nucAlpha,placedPosition,&
                  & pairPosition(:,1),thirdCentres(:,image),switchBA,&
                  & derivExchanged)
            gradientB(:) = -zFactor * &
                  & contractBlock (rhoPrim,derivB,numLM1,numLM2)
            gradientA(:) = -zFactor * &
                  & contractExchanged (rhoPrim,derivExchanged,numLM1,numLM2)
            derivative(:,atom2,termNuclear) = &
                  & derivative(:,atom2,termNuclear) + gradientB(:)
            derivative(:,atom1,termNuclear) = &
                  & derivative(:,atom1,termNuclear) + gradientA(:)
            derivative(:,site,termNuclear) = &
                  & derivative(:,site,termNuclear) - gradientA(:) - &
                  & gradientB(:)
         enddo
      endif

      ! The potential Gaussians of the site, each with its coefficient of
      !   the modified potential.
      do potAlpha = 1, potTypes(potType)%numAlphas
         call listThirdCentres (centreVector,imagePosition,reachFraction * &
               & alphaPotDist(alpha1,alpha2,potAlpha,pairElements(1),&
               & pairElements(2),potElement),numCentres)
         coefficient = forcePotentialShared(potTypes(potType)%cumulAlphaSum+&
               & potAlpha)
         do image = 1, numCentres
            call delectron3CIntgCB (pairAlphas(alpha1,1),&
                  & pairAlphas(alpha2,2),potTypes(potType)%alphas(potAlpha),&
                  & pairPosition(:,1),placedPosition,thirdCentres(:,image),&
                  & switchAB,derivB)
            call delectron3CIntgCB (pairAlphas(alpha2,2),&
                  & pairAlphas(alpha1,1),potTypes(potType)%alphas(potAlpha),&
                  & placedPosition,pairPosition(:,1),thirdCentres(:,image),&
                  & switchBA,derivExchanged)
            gradientB(:) = coefficient * &
                  & contractBlock (rhoPrim,derivB,numLM1,numLM2)
            gradientA(:) = coefficient * &
                  & contractExchanged (rhoPrim,derivExchanged,numLM1,numLM2)
            derivative(:,atom2,termPotential) = &
                  & derivative(:,atom2,termPotential) + gradientB(:)
            derivative(:,atom1,termPotential) = &
                  & derivative(:,atom1,termPotential) + gradientA(:)
            derivative(:,site,termPotential) = &
                  & derivative(:,site,termPotential) - gradientA(:) - &
                  & gradientB(:)
         enddo
      enddo
   enddo

end subroutine addPrimitiveForce


! The sum, for each direction, of a block of derivatives times the weights
!   of the two primitives it is between: three numbers.
function contractBlock (weights, derivBlock, numLM1, numLM2) result (total)

   ! Import necessary modules.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables and the result.
   real (kind=double), dimension (16,16), intent (in) :: weights ! Indices:
         ! (component of the first primitive, component of the second).
   real (kind=double), dimension (16,16,3), intent (in) :: derivBlock ! In
         ! the same order, for x, y and z.
   integer, intent (in) :: numLM1, numLM2 ! The components that each
         ! primitive carries; the rest of the arrays is not defined.
   real (kind=double), dimension (3) :: total

   ! Define local variables.
   integer :: axis

   do axis = 1, 3
      total(axis) = sum(weights(:numLM1,:numLM2) * &
            & derivBlock(:numLM1,:numLM2,axis))
   enddo

end function contractBlock


! The same sum for a block that came from a call with the two primitives
!   exchanged: its indices are (component of the second primitive,
!   component of the first), and the weights are as for contractBlock.
function contractExchanged (weights, derivBlock, numLM1, numLM2) &
      & result (total)

   ! Import necessary modules.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables and the result.
   real (kind=double), dimension (16,16), intent (in) :: weights
   real (kind=double), dimension (16,16,3), intent (in) :: derivBlock
   integer, intent (in) :: numLM1, numLM2
   real (kind=double), dimension (3) :: total

   ! Define local variables.
   integer :: axis

   do axis = 1, 3
      total(axis) = sum(weights(:numLM1,:numLM2) * &
            & transpose(derivBlock(:numLM2,:numLM1,axis)))
   enddo

end function contractExchanged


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
