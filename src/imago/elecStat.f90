!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_ElectroStatics

   ! Import necessary modules.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access. The two sub-stage workers were private when
   !   makeElectrostatics was their only caller; the distributed
   !   setup (PSEUDOCODE 28) gives them a second legitimate entry --
   !   the solve server calls the one a control message names -- so
   !   they are public now.
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   real (kind=double), allocatable, dimension (:,:) :: nonLocalResidualQ
   real (kind=double), allocatable, dimension (:,:) :: nonLocalNeutQPot
   real (kind=double), allocatable, dimension (:)   :: nonLocalNucQPot
   real (kind=double), allocatable, dimension (:)   :: localNucQPot
   real (kind=double), allocatable, dimension (:,:) :: localNeutQPot
   real (kind=double), allocatable, dimension (:,:) :: potAlphaOverlap ! This
      ! matrix is potDim x potDim in size and is used for multiple purposes.
      ! It represents the overlap between all pairs of the Gaussian functions
      ! that are used for the electronic potential and valence charge density.
      ! The all pairs includes neighboring cells.  Note that the coefficients
      ! in front of the Gaussian functions are not included because they are
      ! still unknown for both the potential and valence charge density.

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


subroutine makeElectrostatics

   ! Use necessary modules.
   use O_TimeStamps

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Start making the matrices
   call timeStampStart(14)

   ! Create the real space matrices
   call neutralAndNuclearQPot

   ! Create the reciprocal space matrices
   call residualQ

   ! Log the date and time we end.
   call timeStampEnd(14)

end subroutine makeElectrostatics


subroutine neutralAndNuclearQPot

   ! Include the definition modules we need.
   use O_Kinds
   use O_Constants, only: dim3, smallThresh, pi

   ! Import the necessary HDF modules.
   use HDF5
   use O_SCFElecStatHDF5, only: potAlphaOverlap_did, nonLocalNeutQPot_did, &
         & nonLocalNucQPot_did, localNeutQPot_did, localNucQPot_did, &
         & potOLAndLocalQ_aid, potPot, pot

   ! Import the necessary object modules.
   use O_Lattice, only: numCellsReal, cellDimsReal, logElecThresh, &
         & findLatticeVector
   use O_PotTypes, only: potTypes, maxNumPotAlphas
   use O_PotSites, only: numPotSites, potSites
   use O_Potential, only: potDim

   ! Import the MPI layer: the site deal, the sum-onto-root combine,
   !   and the worker wake-up (PSEUDOCODE 28; DESIGN 9.2's first
   !   exercise).
   use O_MPI, only: mpiRank, mpiSize, loadBalMPI, reduceSumMPI, &
         & sendCtrlMPI, elecStatTask

   ! Import the stage timing report, which this routine hands its
   !   per-rank loop time and root's write time to (PSEUDOCODE 40.8).
   use O_TimeStamps, only: recordDealtPhase, recordRootPhase

   ! Import external subroutines.
   use O_MathSubs

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the local loop control variables.
   integer :: i,j,k,l,m ! Loop variables.  loop1=i, nestedloop2=j ...
   integer :: hdferr
   integer :: hdf5Status
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! The dealt site range of this rank (PSEUDOCODE 28.2), and the
   !   per-rank loop accounting the acceptance record requires.
   integer :: initSiteIdx, finSiteIdx
   integer :: clockBefore, clockAfter, clockRate
   real (kind=double), dimension (1) :: myLoopSeconds

   ! Iteration dependent variables.  For each pair of potential sites these
   !   values will change when the potential type of either site changes.
   integer, dimension (2) :: currentType ! This stores the type number of the
         ! current i-loop and j-loop atoms.  (1) is i, and (2) is j.
   integer, dimension (2) :: currentNumAlphas ! This stores the number of
         ! alphas for potential type of the current i-loop and j-loop atoms.
         ! (1) is i, and (2) is j.
   real (kind=double), allocatable, dimension (:,:) :: currentAlphas
   real (kind=double), allocatable, dimension (:,:) :: currentAlphasSqrt

   ! Local index record keeping variables.
   integer :: initAlphaIndex(2), finAlphaIndex(2) ! Indices that track which
         ! number alphas are being dealt with out of all alphas in the system.
         ! This is in reference to potDim.
   integer :: matrixIndex(2) ! Index record keeping variables.
   integer :: arrayIndex ! Index record keeping variables.

   ! The pairs of Gaussians that one pair of sites adds at one distance, as
   !   listStaircasePairs lists them.
   integer :: numPairs  ! How many pairs are in the list.
   integer :: pairIndex ! Loop index over the list.
   integer, allocatable, dimension (:) :: pairAlpha1 ! For each pair, the
         ! number of its Gaussian among those of the type of site i.
   integer, allocatable, dimension (:) :: pairAlpha2 ! The same for site j.

   ! Local intermediate matrices.  These are used to speed calculation of the
   !   above matrices.
   real (kind=double), allocatable, dimension (:,:) :: potOverlapCoeff ! This
         ! matrix is used primarily in the calculation of the potential
         ! overlap matrix.  It is (Pi/atom1,alpha1 + atom2,alpha2)**1.5.
   real (kind=double), allocatable, dimension (:,:) :: reducedPotAlpha ! This is
         ! a matrix describing a relation between the potential alphas of the
         ! current two potential sites.  It has a form analagous to the
         ! reduced mass of the two body central potential problem in mechanics:
         ! m1*m2/(m1+m2).  Here m1 is alpha1 of atom1 and m2 is alpha2 of atom2.
   real (kind=double), allocatable, dimension (:,:) :: reducedPotAlphaSqrt !
         ! This is just the square root of the above matrix.
   real (kind=double), allocatable, dimension (:,:) :: neutralQPotCoeff ! This
         ! matrix is Pi**3 / (atom1,alpha1 * atom2,alpha2)**1.5.  It is used
         ! for the summation of the local neutral valence potential-charge
         ! matrix and the nonlocal neutral valence potential-charge matrix.

   ! Local locational vectors and distance variables
   real (kind=double), dimension (dim3) :: potSiteSep ! This is simply the
         ! vector difference between two potential site location vectors.
   real (kind=double), dimension (dim3) :: latticeVector ! This vector points
         ! to the lattice point that is closest to the potSiteSep vector.
   real (kind=double), dimension (dim3) :: minSepVector  ! This is the vector
         ! difference between the potential site seperation vector (potSiteSep)
         ! and the closest lattice point vector (latticeVector).  It represents
         ! the minimal separation vector between two sites.
   real (kind=double) :: potSiteOffset ! This is the distance from potential
         ! site one to potential site two offset by the lattice Vector.
   real (kind=double) :: potSiteOffsetSqrd ! This is the square of the above
         ! value.

   ! Misc. factors that are not defined directly in the constants module.
   real (kind=double) :: piXX3       ! Pi**3
   real (kind=double) :: piXX32      ! Pi**1.5 = Pi**(3/2)
   real (kind=double) :: sqrtPi      ! Sqrt(Pi)
   real (kind=double) :: x2InvSqrtPi ! 2.0 / Sqrt(Pi)
   real (kind=double) :: x2pi        ! 2.0 * Pi

   ! Misc. intermediate calculations of different interactions.
   real (kind=double) :: nuclearFactor ! This can be made into a temp matrix
         ! like some other parameters too.
   real (kind=double) :: screenMagnitude  ! This depends on the potential site
         ! seperation and so cannot easily be made into a simple matrix.
         ! However, some of the multiplications can be removed so that only
         ! the effect of the superlattice potential site seperation is left.
   real (kind=double) :: coeff ! The same as the above applies to this.

   ! Determine if this calculation has already been completed by a
   !   previous Imago execution. Root alone reads the attribute (it
   !   is the sole holder of the file), and the read GATES the
   !   dispatch: a completed sub-stage sends no wake-up at all, so
   !   the workers stay in the solve server (PSEUDOCODE 28.1).
   attribIntDims(1) = 1
   if (mpiRank == 0) then
      hdf5Status = 0
      call h5aread_f(potOLAndLocalQ_aid,H5T_NATIVE_INTEGER,hdf5Status,&
            & attribIntDims,hdferr)
      if (hdferr /= 0) stop 'Failed to read pot OL and local Q status.'
      if (hdf5Status == 1) then
         write(20,*) "Pot OL and local Q electrostatics already ",&
               & "exists. Skipping."
         return
      endif

      ! Wake every worker out of the solve server and into this
      !   sub-stage (sub-stage 1 of the electrostatic setup); they
      !   call this same subroutine and take the all-ranks path
      !   below.
      do i = 1, mpiSize - 1
         call sendCtrlMPI (elecStatTask, 1, i)
      enddo
   endif

   ! Allocate space for the coulomb potential matrices that are created here.
   allocate (nonLocalNeutQPot (potDim,potDim))
   allocate (nonLocalNucQPot  (potDim))
   allocate (localNucQPot     (potDim))
   allocate (localNeutQPot    (potDim,potDim))
   allocate (potAlphaOverlap  (potDim,potDim))

   ! Allocate space for the temporary intermediate matrices that will be used
   !   only during this subroutine.
   allocate (potOverlapCoeff     (maxNumPotAlphas,maxNumPotAlphas))
   allocate (reducedPotAlpha     (maxNumPotAlphas,maxNumPotAlphas))
   allocate (reducedPotAlphaSqrt (maxNumPotAlphas,maxNumPotAlphas))
   allocate (neutralQPotCoeff    (maxNumPotAlphas,maxNumPotAlphas))
   allocate (currentAlphas       (maxNumPotAlphas,2))
   allocate (currentAlphasSqrt   (maxNumPotAlphas,2))

   ! The list of pairs can hold every pair of two types, which no walk
   !   exceeds.
   allocate (pairAlpha1 (maxNumPotAlphas*maxNumPotAlphas))
   allocate (pairAlpha2 (maxNumPotAlphas*maxNumPotAlphas))

   ! Initialize any factors not taken from the constants module.
   x2Pi        = 2.0_double * pi
   sqrtPi      = sqrt(pi)
   piXX3       = pi**3
   piXX32      = pi * sqrt(pi)
   x2InvSqrtPi = 2.0_double / sqrtPi 

   ! Initialize all the matrices that will be filled in a cumulative or partial
   !   way.
   nonLocalNeutQPot (:,:) = 0.0_double
   nonLocalNucQPot  (:)   = 0.0_double
   localNucQPot     (:)   = 0.0_double
   localNeutQPot    (:,:) = 0.0_double
   potAlphaOverlap  (:,:) = 0.0_double
   reducedPotAlpha  (:,:) = 0.0_double

   ! Initialize the counters that track what alphas we are currently
   !   dealing with out of all the alphas in the whole system (potDim).
   initAlphaIndex(1) = 0
   finAlphaIndex(1) = 0

   ! Initialize other variables.
   currentNumAlphas(:) = 0
   currentType(:)      = 0

   ! Deal the outer site loop across the ranks (DESIGN 9.2): each
   !   rank accumulates its contiguous site range into its private
   !   copies of the matrices zeroed above, and the copies are
   !   summed onto root after the loop. At one rank the range is
   !   the full 1..numPotSites and nothing else changes.
   call loadBalMPI (numPotSites, initSiteIdx, finSiteIdx)

   ! Many different things are computed in this subroutine.
   !
   ! A key aspect of Imago is that the charge density is cast into the form of
   !   a sum of atom centered Gaussian functions.  This form will allow for
   !   easy evaluation of the Coulomb electrostatic potential energy and the
   !   exchange-correlation energy.  Casting the valence charge density into
   !   the form of atom centered Gaussian functions follows a very similar
   !   procedure to the one used for the core charge density.  A set of
   !   equations is produced that relates the overlap of every Gaussian pair
   !   and the overlap between each Gaussian and the exact charge density
   !   represenstation (square of the solid state wave function).  In this
   !   subroutine, the overlap between each Gaussian pair including the
   !   Gaussians from image cells in the lattice are accumulated.  Note, that
   !   this matrix is real and symmetric and hence we really only need the
   !   upper triangle.  (This is the potAlphaOverlap matrix.) 

   ! To make the coulomb potential matrices we first create a smaller set of
   !   matrices.  This set of matrices is created for each possible combination
   !   of non-equivalent potential types.  The matrices are essentially factors
   !   that are constant during the lattice vector loop.  Each pair of
   !   potential sites runs through the hundred or so real space lattice
   !   vectors.

   ! It is also useful that these matrices only have to be calculated each time
   !   the potential sites change to a different potential type.  However,
   !   (although still useful for the lattice vector loop) this becomes less
   !   efficient when the number of potential types grows, especially with
   !   respect to the number of potential sites.

   ! In this light, there are a couple of ways that this can be sped up.
   !1) The matrices will be symmetric in the case that the two sets of
   !   potential alphas currently under consideration are the same. This
   !   would occur in the case of more than one potential type representing
   !   the same element (e.g. ca1 and ca2 from fluorapatite).
   !2) The matrices for every identical pair of elements will be identical.
   !   (e.g. The matrix formed from o1 and o2 from fluorapatite will be the
   !   exact same as the matrix formed by (o1,o3), and (o2,o3).  Also, the
   !   matrix formed by (ca1,o1) will be the same as the matrix set formed by
   !   (ca1,o2), (ca1,o3), (ca2,o1), (ca2,o2), and (ca3,o3).  etc.

   ! So, a little more complexity can reduce the number of times these must be
   !   calculated.  For small systems with only a few dozen types this is
   !   clearly of little consequence and not a prioriety yet.  However, if we
   !   later wish to do much larger systems with hundreds of types and
   !   thousands of sites such an improvement may be useful.

   ! The basic algorithm here is to consider the interaction between the
   !   Gaussians on each potential site (i) and the Gaussians on each other
   !   potential site (j) possibly in another replicated cell (k).  The
   !   exponential term in the Gaussian is used as a measure for the degree of
   !   interaction such that when this value reaches some threshold the level
   !   of interaction is considered to be negligable and any further
   !   interaction integrals can be disregarded.
   ! Some details are as follows:  The exponential alphas for the Gaussians
   !   at each site are arranged in monotonically increasing order.  The
   !   interactions between any pair of sites proceeds by consideration of the
   !   two longest ranged Gaussians first (one from each site).  If these two
   !   Gaussians are determined to have a non-negligable interaction then the
   !   interaction intergrals for this pair are computed.  Then the longest
   !   ranged Gaussian from site i and all the other Gaussians from the other
   !   site j are used for calculation.  Then the longest ranged Gaussian from
   !   site j and all the other Gaussians from the other site i are used for
   !   calculation.  (This is the first column, and then the first row of the
   !   interaction matrix between these two sites.)  Then the second longest
   !   ranged Gaussians of both sites are considered and the same procedure
   !   is used.  The second column and second row are computed (excluding the
   !   interaction with the longest ranged Gaussian because that was already
   !   done).  This proceeds down the diagonal of the matrix until at some
   !   point two Gaussians on the diagonal pass the threshold and have a
   !   negligable interaction.  At this point the algorithm stops for this
   !   pair of sites and the next site (j) in replicated cell (k) is chosen.
   ! In most cases the negligability limit will be reached before all the
   !   Gaussian pairs are considered.  This is because the diagonal elements
   !   (which are used to determine the negligability limit) represent shorter
   !   and shorter ranged Gaussians as the calculation proceeds.  Indeed, the
   !   the chance that the negligability limit will be reached before the final
   !   pair of Gaussians for a particular pair of sites is almost 100%.  The
   !   later Gaussians are very narrow and not broad at all.  The only time
   !   that *all* the Gaussians from a particular site pair will have non-
   !   negligable overlap is when the two sites are actually the same site in
   !   the original cell.  In this case all Gaussians will be the same and even
   !   the most sharp will overlap.
   ! In the past the program allowed for the use of auxiliary potential sites
   !   that were not associated with atomic sites.  This method has not been
   !   used in a very long time due to the arbitrary nature of when, how many,
   !   and where to add the auxiliary functions.  However, if they were added,
   !   then it would be possible to not reach the negligability limit before
   !   they were almost all considered (note the tricky aspect that the first
   !   alpha loop only goes to numAlphas - 1 or so).  Imagine only 3 or so very
   !   broad Gaussians at some auxiliary site and you could see how this might
   !   happen.  Now, in the future I may add the ability to have auxiliary
   !   functions back in to the OLCAO method, but at the moment that will be
   !   a lot more trouble than it is worth because it was rarely used, rather
   !   arbitrary, and there are some considerable computational efficiencies
   !   that have been developed *assuming* that all potential (charge) sites
   !   map to atomic sites too.  Still, we will keep this current algorithm
   !   because it isn't all that bad even for our now simpler case of no
   !   auxiliary functions.
   !
   ! The outer sites are DEALT across ranks (PSEUDOCODE 28.2), so
   !   the type-local data refreshes on a TYPE CHANGE rather than on
   !   the firstPotType flag -- the flag marks only one site per
   !   type, which a mid-range start would never see -- and the
   !   whole-system alpha indices come from the type's cumulative
   !   alpha count rather than a sequential carry, so any starting
   !   site computes them correctly. Sites are ordered with each
   !   type contiguous (the precondition the original sequential
   !   carry already relied on), so serially this refreshes at
   !   exactly the same sites as before.
   call system_clock (clockBefore, clockRate)
   do i = initSiteIdx, finSiteIdx
      if (potSites(i)%potTypeAssn /= currentType(1)) then

         ! Assign local copies of the potential type assignment of the current
         !   potential site, and the number of alphas for that type.
         currentType(1)         = potSites(i)%potTypeAssn
         currentNumAlphas(1)    = potTypes(currentType(1))%numAlphas
         currentAlphas(:currentNumAlphas(1),1) = &
               & potTypes(currentType(1))%alphas(:currentNumAlphas(1))
         currentAlphasSqrt(:currentNumAlphas(1),1) = &
               & sqrt(currentAlphas(:currentNumAlphas(1),1))

         ! Update the indices for which alphas we are dealing with out of all
         !   the alphas in the whole system.
         initAlphaIndex(1) = potTypes(currentType(1))%cumulAlphaSum
         finAlphaIndex(1)  = initAlphaIndex(1) + currentNumAlphas(1)
      endif


      ! Initialize a pair of counters to track what alphas we are currently
      !   dealing with out of all the alphas in the whole system for the second
      !   nested loop of all alphas in the system.
      initAlphaIndex(2) = 0
      finAlphaIndex(2) = 0

      do j = 1, numPotSites
         if (potSites(j)%firstPotType == 1) then

            ! Assign local copies of the potential type assignment of the
            !   current potential site, and the number of alphas for that type.
            currentType(2)         = potSites(j)%potTypeAssn
            currentNumAlphas(2)    = potTypes(currentType(2))%numAlphas
            currentAlphas(:currentNumAlphas(2),2) = &
                  & potTypes(currentType(2))%alphas(:currentNumAlphas(2))
            currentAlphasSqrt(:currentNumAlphas(2),2) = &
                  & sqrt(currentAlphas(:currentNumAlphas(2),2))

            ! Update the indices for which alphas we are dealing with out of
            !   all the alphas in the whole system.
            initAlphaIndex(2) = finAlphaIndex(2)
            finAlphaIndex(2)  = finAlphaIndex(2) + currentNumAlphas(2)

            do k = 1, currentNumAlphas(2)

               ! Assign values for the matrix that contributes the alphas of
               !   exponential functions used to describe the potential
               !   overlap matrix, and the real space electrostatic non-local
               !   matrix, etc.  The equation is:
               !   (alpha1 * alpha2) / (alpha1 + alpha2) for each alpha in the
               !   list of alphas for the current types.
               reducedPotAlpha(:currentNumAlphas(1),k) = &
                     & currentAlphas(:currentNumAlphas(1),1) * &
                     & currentAlphas(k,2) / &
                     &(currentAlphas(:currentNumAlphas(1),1) + &
                     & currentAlphas(k,2))

               ! Assign values for the matrix that contributes to the local
               !  (bare-nuclear/neutral-valence) potential charge matrices.
               neutralQPotCoeff(:currentNumAlphas(1),k) = &
                     & piXX3 / (currentAlphas(:currentNumAlphas(1),1) * &
                     & currentAlphasSqrt(:currentNumAlphas(1),1) * &
                     & currentAlphas(k,2) * currentAlphasSqrt(k,2))

               ! Assign values for the matrix that defines coefficients that
               !   determine the values in the potential overlap matrix later.
               !   The equation is (pi/(alpha1 + alpha2)**1.5 for each alpha
               !   in the list of alphas for the current types.
               potOverlapCoeff(:currentNumAlphas(1),k) = &
                     & threeHalvesPower(pi / &
                     & (currentAlphas(:currentNumAlphas(1),1) + &
                     & currentAlphas(k,2)))
            enddo

            ! Compute here the square root of the above reducedPotAlpha matrix.
            reducedPotAlphaSqrt(:currentNumAlphas(1),:currentNumAlphas(2)) = &
                  & sqrt(reducedPotAlpha(:currentNumAlphas(1),&
                  & :currentNumAlphas(2)))

         endif

         ! Determine the seperation between the two current potential sites.
         !   Note that since the two potential sites are both within the same
         !   system cell (unit cell whatever), the difference between them will
         !   always be within one unit cell of the octants of the 3-D cartesean
         !   coordinate system.
         potSiteSep(:) = potSites(i)%cartPos(:) - potSites(j)%cartPos(:)

         ! Find the origin (vector) of the superlattice site closest to the
         !   difference between the position vectors of two potential sites.
         !   Since the potSiteSep is always in one of the first octants of the
         !   3-D cartesean coordinate system the closest superlattice site will
         !   always be either the system origin, or the first lattice point
         !   encountered in any of the 26 possible directions.

         call findLatticeVector (potSiteSep,latticeVector)


         ! Determine the distance between the latticeVector calculated above,
         !   and the potSiteSep vector also calculated above.  This is the
         !   minimum separation distance between the two sites accounting for
         !   periodic boundary conditions.
         minSepVector(:) = potSiteSep(:) - latticeVector(:)


         do k = 1, numCellsReal
            potSiteOffsetSqrd = sum((minSepVector(:) - cellDimsReal(:,k))**2)
            potSiteOffset = sqrt(potSiteOffsetSqrd)

            ! List the pairs of Gaussians that this pair of sites adds at
            !   this distance: the walk down the diagonal that the long
            !   comment above describes, written once in listStaircasePairs
            !   so that the force on the atoms (fittedChargeForce) walks
            !   exactly the same pairs. The list is empty when even the two
            !   broadest Gaussians are too sharp to reach across.
            call listStaircasePairs (currentNumAlphas(1),currentNumAlphas(2),&
                  & reducedPotAlpha,potSiteOffsetSqrd,numPairs,pairAlpha1,&
                  & pairAlpha2)

            ! Add each listed pair to the non-local part or the gaussian
            !   local part, and to the overlap.  l is the Gaussian of site i
            !   and m is the Gaussian of site j.
            do pairIndex = 1, numPairs
               l = pairAlpha1(pairIndex)
               m = pairAlpha2(pairIndex)

               ! Identify the current matrix indices.
               matrixIndex(1) = initAlphaIndex(1) + l
               matrixIndex(2) = initAlphaIndex(2) + m

               ! Determine if this current set will apply to the local
               !   or the non-local part of the electroStatic matrix set.
               if (abs(potSiteOffsetSqrd) >= smallThresh) then
                  nonLocalNeutQPot(matrixIndex(2),matrixIndex(1)) = &
                     & nonLocalNeutQPot(matrixIndex(2),matrixIndex(1)) + &
                     & neutralQPotCoeff(l,m) / potSiteOffset * &
                     & (- error_fn(currentAlphasSqrt(l,1)*potSiteOffset) + &
                     & (+ error_fn(reducedPotAlphaSqrt(l,m)*potSiteOffset)))
               else
                  localNeutQPot(matrixIndex(2),matrixIndex(1)) = &
                     & localNeutQPot(matrixIndex(2),matrixIndex(1)) + &
                     & neutralQPotCoeff(l,m) * x2InvSqrtPi * &
                     & reducedPotAlphaSqrt(l,m)
               endif

               ! Calculate the electroStatic potential Overlap matrix ??
               potAlphaOverlap(matrixIndex(2),matrixIndex(1)) = &
                  & potAlphaOverlap(matrixIndex(2),matrixIndex(1)) + &
                  & potOverlapCoeff(l,m) * exp(-reducedPotAlpha(l,m) * &
                  & potSiteOffsetSqrd)
            enddo

            ! Begin another loop to calculate the gaussian screened nuclear
            !   charge integral vector.
            do m = 1, currentNumAlphas(1)

               ! Identify the index of the charge array to be filled
               arrayIndex = initAlphaIndex(1) + m

               ! Calculate the sum of nuclear and electronic potential alphas.
               nuclearFactor = currentAlphas(m,1) + &
                     & potTypes(currentType(2))%nucAlpha

               ! Calculate the magnitude of the screening vector for this
               !   index. This is like: r^2 * alpha1*alpha2 / (alpha1+alpha2).
               screenMagnitude = potSiteOffsetSqrd * currentAlphas(m,1) * &
                     & potTypes(currentType(2))%nucAlpha / nuclearFactor

               if (screenMagnitude < logElecThresh) then
                  if (abs(screenMagnitude) >= smallThresh) then

                     ! Caluclate the coefficient factor for the evaluation
                     !   that follows
                     coeff = currentAlphas(m,1) * potSiteOffset / &
                        & sqrt(nuclearFactor)

                     nonLocalNucQPot(arrayIndex) = &
                        & nonLocalNucQPot(arrayIndex) - &
                        & potTypes(currentType(2))%nucCharge * &
                        & piXX32 * exp(-screenMagnitude) * error_fn(coeff) / &
                        & coeff / nuclearFactor
                  else
                     nonLocalNucQPot(arrayIndex) = &
                        & nonLocalNucQPot(arrayIndex) - &
                        & potTypes(currentType(2))%nucCharge * &
                        & exp(-screenMagnitude) * x2pi / nuclearFactor
                  endif
               else
                  exit ! Exit when the screenMagnitude is sufficiently small.
               endif
            enddo
         enddo

         ! Determine the local bare nuclear potential charge matrix (array
         !   really since only the diagonal values are non-zero).

         ! If the seperation is very small then the indices are referring to
         !   the same atom and so we include this contribution.
         if (dot_product(potSiteSep(:),potSiteSep(:)) < smallThresh) then

            ! This assignment is simply -2 * pi * (current nuclear charge) / 
            !   this atom's potential alphas.  The +1 is used in the range
            !   since the init and fin AlphaIndex values are low by one since
            !   that make life much clearer up above.

            localNucQPot(initAlphaIndex(1)+1:finAlphaIndex(1)) = &
               & localNucQPot(initAlphaIndex(1)+1:finAlphaIndex(1)) - &
               & x2pi * potTypes(currentType(1))%nucCharge / &
               & potTypes(currentType(1))%alphas(:currentNumAlphas(1))
         endif
      enddo
   enddo
   call system_clock (clockAfter)
   myLoopSeconds(1) = real (clockAfter - clockBefore, double)&
         & / real (clockRate, double)

   ! Deallocate the variables that will not be used later.
   deallocate (potOverlapCoeff)
   deallocate (reducedPotAlpha)
   deallocate (reducedPotAlphaSqrt)
   deallocate (currentAlphas)
   deallocate (currentAlphasSqrt)
   deallocate (neutralQPotCoeff)
   deallocate (pairAlpha1)
   deallocate (pairAlpha2)

   ! Combine every rank's partial accumulators onto root -- the sum
   !   of the dealt ranges IS the serial result -- and gather the
   !   per-rank loop times so the balance is measured, not assumed
   !   (PSEUDOCODE 28.2).
   call reduceSumMPI (potAlphaOverlap)
   call reduceSumMPI (nonLocalNeutQPot)
   call reduceSumMPI (nonLocalNucQPot)
   call reduceSumMPI (localNeutQPot)
   call reduceSumMPI (localNucQPot)

   ! Hand this rank's loop time to the stage timing report as a dealt
   !   phase of the electrostatic stage, operation code 14 (PSEUDOCODE
   !   40.8).  The call is collective, so it is made here, before the
   !   workers leave.
   call recordDealtPhase (14, 'real loop', myLoopSeconds(1))

   ! Only root holds the summed result and the file; the workers
   !   release their copies and return to the solve server.
   if (mpiRank /= 0) then
      deallocate (nonLocalNeutQPot)
      deallocate (nonLocalNucQPot)
      deallocate (localNucQPot)
      deallocate (localNeutQPot)
      deallocate (potAlphaOverlap)
      return
   endif

   ! Record the potential overlap and local Q data.  Root does this
   !   alone, so the writes are timed and reported as a rank-0-only
   !   phase: time that more ranks cannot shorten.
   call system_clock (clockBefore, clockRate)
   call h5dwrite_f(potAlphaOverlap_did,H5T_NATIVE_DOUBLE, &
         & potAlphaOverlap(:,:),potPot,hdferr)
   if (hdferr /= 0) stop 'Failed to write pot alpha overlap'
   call h5dwrite_f(nonLocalNeutQPot_did,H5T_NATIVE_DOUBLE, &
         & nonLocalNeutQPot(:,:),potPot,hdferr)
   if (hdferr /= 0) stop 'Failed to write non local neut q pot'
   call h5dwrite_f(nonLocalNucQPot_did,H5T_NATIVE_DOUBLE, &
         & nonLocalNucQPot(:),pot,hdferr)
   if (hdferr /= 0) stop 'Failed to write non local nuc q pot'
   call h5dwrite_f(localNeutQPot_did,H5T_NATIVE_DOUBLE, &
         & localNeutQPot(:,:),potPot,hdferr)
   if (hdferr /= 0) stop 'Failed to write local neut q pot'
   call h5dwrite_f(localNucQPot_did,H5T_NATIVE_DOUBLE, &
         & localNucQPot(:),pot,hdferr)
   if (hdferr /= 0) stop 'Failed to write local nuc q pot'

   ! Record that the calculations are complete.
   call h5awrite_f(potOLAndLocalQ_aid,H5T_NATIVE_INTEGER,1,&
         & attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to record potOLAndLocalQ success'
   call h5aclose_f(potOLAndLocalQ_aid,hdferr)
   if (hdferr /= 0) stop 'Failed to close potOLAndLocalQ attribute'
   call system_clock (clockAfter)
   call recordRootPhase (14, 'write', &
         & real (clockAfter - clockBefore, double) &
         & / real (clockRate, double))

   ! Dellocate the variables from the global data structures that will not
   !   be used later.
   deallocate (nonLocalNeutQPot)
   deallocate (nonLocalNucQPot)
   deallocate (localNucQPot)
   deallocate (localNeutQPot)
   deallocate (potAlphaOverlap)

end subroutine neutralAndNuclearQPot

subroutine residualQ

   ! Include the modules we need
   use O_Kinds
   use O_Constants, only: dim3, pi, smallThresh

   ! Import the necessary HDF modules
   use HDF5
   use O_SCFElecStatHDF5, only: nonLocalResidualQ_did, nonLocalResidualQ_aid,&
         & potTypesPot

   ! Import the necessary object modules.
   use O_Lattice, only: numCellsRecip, cellSizesRecip, cellDimsRecip, &
         & logElecThresh, realCellVolume, numCellsReal, cellDimsReal, &
         & cellSizesReal, findLatticeVector
   use O_PotSites, only: numPotSites, potSites
   use O_PotTypes, only: numPotTypes, potTypes, maxNumPotAlphas, minPotAlpha
   use O_Potential, only: potDim

   ! Import the MPI layer (PSEUDOCODE 28; see neutralAndNuclearQPot).
   use O_MPI, only: mpiRank, mpiSize, loadBalMPI, reduceSumMPI, &
         & sendCtrlMPI, elecStatTask

   ! Import the stage timing report (see neutralAndNuclearQPot).
   use O_TimeStamps, only: recordDealtPhase, recordRootPhase

   ! Import external subroutines.
   use O_MathSubs

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the local loop control variables.
   integer :: i,j,k,l ! Loop variables.  loop1=i, nestedloop2=j ...
   integer :: hdferr
   integer :: hdf5Status
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! The dealt site range of this rank and the per-rank loop
   !   accounting (PSEUDOCODE 28.2).
   integer :: initSiteIdx, finSiteIdx
   integer :: clockBefore, clockAfter, clockRate
   real (kind=double), dimension (1) :: myLoopSeconds

   ! Iteration dependent variables.  For each pair of potential sites these
   !   values will change when the potential type of either site changes.
   integer, dimension (2) :: currentType ! This stores the type number of the
         ! current i-loop and j-loop atoms.  (1) is i, and (2) is j.
   integer, dimension (2) :: currentNumAlphas ! This stores the number of
         ! alphas for potential type of the current i-loop and j-loop atoms.
         ! (1) is i, and (2) is j.
   integer :: currentElement
   integer :: lastElement
   real (kind=double), allocatable, dimension (:,:) :: currentAlphas
   real (kind=double), allocatable, dimension (:,:) :: currentAlphasSqrt
   real (kind=double), allocatable, dimension (:,:) :: currentAlphasFactor

   ! Local index record keeping variables.
   integer :: initAlphaIndex, finAlphaIndex ! Indices that track which
         ! number alphas are being dealt with out of all alphas in the system.
   integer :: matrixIndex(2) ! Index record keeping variables.

   ! Local intermediate matrices.  These are used to speed calculation of the
   !   above matrices.
   real (kind=double), allocatable, dimension (:,:) :: reducedPotAlphaSqrt

   ! Local locational vectors and distance variables
   real (kind=double), dimension (dim3) :: potSiteSep ! This is simply the
         ! vector difference between two potential site location vectors.
   real (kind=double), dimension (dim3) :: latticeVector ! This vector points
         ! to the lattice point that is closest to the potSiteSep vector.
   real (kind=double), dimension (dim3) :: minSepVector ! This is the vector
         ! difference between the potential site seperation vector (potSiteSep)
         ! and the closest lattice point vector (latticeVector).  It represents
         ! the minimum separation vector between two sites.
   real (kind=double) :: potSiteOffset ! This is the distance from potential
         ! site 1 to potential site 2 offset by the lattice Vector.
   real (kind=double) :: potSiteOffsetSqrd ! This is the square of the above
         ! value.
!   real (kind=double) :: currentRecipDistance ! This is

   ! Misc. intermediate factors and coefficients.
   real (kind=double) :: minReducedAlpha ! This is the relation between the
         ! current alpha being calculated and the minimal alpha of the whole
         ! system.  It is the same type of calculation as the
         ! reducedPotAlphaSqrt described above (except without the sqrt).
   real (kind=double) :: inv4MinReducedAlpha ! 1/4 * 1/minReducedAlpha
   real (kind=double) :: alphaFactor ! Like the minReducedAlpha except that
         ! this is just a simple multiplication of the two alphas.
   real (kind=double) :: alphaSelfFactor ! This is the above alphaFactor *
         ! x2InvSqrtPi * (reducedPotAlphaSqrt for the current alpha - the
         ! minReducedAlpha from above)
   real (kind=double) :: alphaVolumeFactor ! This is the above alphaFactor *
         ! 4 * pi / real space cell volume.
   real (kind=double) :: logElecThreshSqrt
   real (kind=double) :: minSepLength ! Length of minSepVector: the distance
         ! between the two current potential sites at their nearest images.
   real (kind=double) :: imageCutoffDist ! The distance from the first site
         ! beyond which a periodic image of the second site adds less than
         ! the electrostatic cut-off to the real-space sum (DESIGN 43.1).
   real (kind=double) :: latticeLeaveSqrd ! The squared length of a lattice
         ! vector beyond which no image can be nearer than imageCutoffDist,
         ! so that the loop over lattice vectors may be left (DESIGN 43.3).
   real (kind=double), allocatable, dimension (:) :: phase
   real (kind=double), allocatable, dimension (:) :: minReducedAlphaSqrt ! Sqrt
         ! of the above minReducedAlpha for each potential alpha of a type.
   real (kind=double), allocatable, dimension (:,:) :: recipCellExp
!   real (kind=double) :: phase

   ! Misc. factors that are derived from values in the constants module.
   real (kind=double) :: piXX3       ! Pi**3
   real (kind=double) :: piXX32      ! Pi**1.5 = Pi**(3/2)
   real (kind=double) :: sqrtPi      ! Sqrt(Pi)
   real (kind=double) :: x2InvSqrtPi ! 2.0 / sqrt(pi)

   ! For writing the attribute.

   ! Determine if this calculation has already been completed by a
   !   previous Imago execution. Root alone reads and, when there is
   !   work, wakes the workers into this sub-stage (sub-stage 2);
   !   see neutralAndNuclearQPot for the pattern (PSEUDOCODE 28.1).
   attribIntDims(1) = 1
   if (mpiRank == 0) then
      hdf5Status = 0
      call h5aread_f(nonLocalResidualQ_aid,H5T_NATIVE_INTEGER,hdf5Status,&
            & attribIntDims,hdferr)
      if (hdferr /= 0) stop 'Failed to read non-local residual Q status.'
      if (hdf5Status == 1) then
         write(20,*) "Non-local residual Q electrostatics exists. Skipping."
         call h5aclose_f(nonLocalResidualQ_aid,hdferr)
         if (hdferr /= 0) then
            stop 'Failed to close non-local residual Q status.'
         endif
         return
      endif
      do i = 1, mpiSize - 1
         call sendCtrlMPI (elecStatTask, 2, i)
      enddo
   endif

   ! Allocate space for the coulomb potential matrices that are created here.
   allocate (nonLocalResidualQ (numPotTypes,potDim))

   ! Allocate space for the temporary matrices that will be used only during
   !   this subroutine.
   allocate (reducedPotAlphaSqrt (maxNumPotAlphas,maxNumPotAlphas))
   allocate (currentAlphas       (maxNumPotAlphas,2))
   allocate (currentAlphasSqrt   (maxNumPotAlphas,2))
   allocate (currentAlphasFactor (maxNumPotAlphas,2))
   allocate (recipCellExp        (numCellsRecip,maxNumPotAlphas))
   allocate (minReducedAlphaSqrt (maxNumPotAlphas))
   allocate (phase               (numCellsRecip))

   ! Initialize the matrix to zero since the process to fill it is a
   !   cumulative summation.
   nonLocalResidualQ (:,:) = 0.0_double

   ! Initialize the pi factor and logElecThreshSqrt
   piXX3             = pi**3
   piXX32            = pi * sqrt(pi)
   sqrtPi            = sqrt(Pi)
   x2InvSqrtPi       = 2.0_double / sqrtPi
   logElecThreshSqrt = sqrt(logElecThresh)

   ! Initialize other variables.
   currentNumAlphas(:) = 0
   currentType(:)      = 0

   ! Initialize a pair of counters to track what alphas we are currently
   !   dealing with out of all the alphas in the whole system.
   initAlphaIndex = 0
   finAlphaIndex  = 0

   ! Initialize the current element and type to zero.
   currentElement = 0
   currentType(1) = 0

   ! Deal the outer site loop across the ranks (DESIGN 9.2), exactly
   !   as in neutralAndNuclearQPot.
   call loadBalMPI (numPotSites, initSiteIdx, finSiteIdx)

   ! Begin with nested loops over the potential alphas of each potential site.
   !   The type-local data refreshes on a TYPE CHANGE with the alpha
   !   indices from the type's cumulative count, so any dealt range
   !   start computes them correctly (see neutralAndNuclearQPot).
   call system_clock (clockBefore, clockRate)
   do i = initSiteIdx, finSiteIdx
      if (potSites(i)%potTypeAssn /= currentType(1)) then
!write(20,*) "FPT:i",i

         ! Assign local copies of the potential type assignment of the current
         !   potential site, and the number of alphas for that type.
         currentType(1)           = potSites(i)%potTypeAssn
         currentNumAlphas(1)      = potTypes(currentType(1))%numAlphas
         currentAlphas(:currentNumAlphas(1),1) = &
               & potTypes(currentType(1))%alphas(:currentNumAlphas(1))
         currentAlphasSqrt(:currentNumAlphas(1),1) = &
               & sqrt(currentAlphas(:currentNumAlphas(1),1))
         currentAlphasFactor(:currentNumAlphas(1),1) = piXX32 / &
               & (currentAlphas(:currentNumAlphas(1),1) * &
               & currentAlphasSqrt(:currentNumAlphas(1),1))
         lastElement    = currentElement
         currentElement = potTypes(currentType(1))%elementID

         ! Update the indices for which alphas we are dealing with out of all
         !   the alphas in the whole system.
         initAlphaIndex = potTypes(currentType(1))%cumulAlphaSum
         finAlphaIndex  = initAlphaIndex + currentNumAlphas(1)

         ! Compute key variables for the alphas of this potential type.  This
         !   only needs to be done when the alphas actually change (which can
         !   only happen when the element changes).

         if (lastElement /= currentElement) then
!write(20,*) "lastElem /= currElem,i",lastElement,currentElement,i
            do j = 1, currentNumAlphas(1)

               ! Get the potential alpha overlap between the current alpha and
               !   the minimal potential alpha of the whole system.
               minReducedAlpha = currentAlphas(j,1) * minPotAlpha / &
                            &(currentAlphas(j,1) + minPotAlpha)

               ! Square root of the above
               minReducedAlphaSqrt(j) = sqrt(minReducedAlpha)

               ! One fourth of the inverse of minReducedAlpha
               inv4MinReducedAlpha = 0.25_double / minReducedAlpha


               ! Compute the exp decay factor for the reciprocal space cells.
               recipCellExp(2:,j) = exp(-cellSizesRecip(2:) * &
                     & inv4MinReducedAlpha) / cellSizesRecip(2:)
            enddo
         endif

      endif

      ! Initialize the matrix index counter for the second nested loop.
      matrixIndex(2) = 0

      do j = 1, numPotSites
         if (potSites(j)%firstPotType == 1) then

            ! Increment the matrixIndex(2) value
            matrixIndex(2) = matrixIndex(2) + 1

            ! Assign local copies of the potential type assignment of the
            !   current potential site, and the number of alphas for that type.
            currentType(2)           = potSites(j)%potTypeAssn
            currentNumAlphas(2)      = potTypes(currentType(2))%numAlphas
            currentAlphas(:currentNumAlphas(2),2) = &
                  & potTypes(currentType(2))%alphas(:currentNumAlphas(2))
            currentAlphasSqrt(:currentNumAlphas(2),2) = &
                  & sqrt(currentAlphas(:currentNumAlphas(2),2))
            currentAlphasFactor(:currentNumAlphas(2),2) = piXX32 / &
                  & (currentAlphas(:currentNumAlphas(2),2) * &
                  & currentAlphasSqrt(:currentNumAlphas(2),2))

            do k = 1, currentNumAlphas(2)

               ! Assign values for the matrix that contributes the alphas of
               !   exponential functions used to describe the potential
               !   overlap matrix, and the real space electrostatic non-local
               !   matrix, etc.  The equation is:
               !   (alpha1 * alpha2) / (alpha1 + alpha2) for each alpha in the
               !   list of alphas for the current types.
               reducedPotAlphaSqrt(:currentNumAlphas(1),k) = sqrt( &
                  & currentAlphas(:currentNumAlphas(1),1) * &
                  & currentAlphas(k,2) / &
                  &(currentAlphas(:currentNumAlphas(1),1) + &
                  & currentAlphas(k,2)))
            enddo
         endif

         ! Determine the seperation between the two current potential sites.
         !   Note that since the two potential sites are both within the same
         !   system cell (unit cell whatever), the difference between them will
         !   always be within one of unit cell the octants of the 3-D cartesean
         !   coordinate system.
         potSiteSep(:) = potSites(i)%cartPos(:) - potSites(j)%cartPos(:)

         ! Compute the phase factors for the reciprocal space lattice.
         do k = 1, numCellsRecip
            phase(k) = cos(sum(cellDimsRecip(:,k) * potSiteSep(:)))
         enddo
!write (20,*) "i,j,numCellsRecip ",i,j,numCellsRecip
!do k = 1, numCellsRecip
!write (20,*) phase(k)
!enddo

         ! Find the origin (vector) of the superlattice site closest to the
         !   difference between the position vectors of two potential sites.
         !   Since the potSiteSep is always in one of the first octants of the
         !   3-D cartesean coordinate system the closest superlattice site will
         !   always be either the system origin, or the first lattice point
         !   encountered in any of the 26 possible directions.
         call findLatticeVector (potSiteSep,latticeVector)

         ! Determine the distance between the latticeVector calculated above,
         !   and the potSiteSep vector also calculated above.
         minSepVector(:) = potSiteSep(:) - latticeVector(:)
!write(20,*) "minSepVec ",minSepVector(:)

         ! The length of that separation. The loop over lattice vectors
         !   below needs it to decide when it may stop.
         minSepLength = sqrt(sum(minSepVector(:)**2))

         do k = 1, currentNumAlphas(1)

            ! Set the value for the first matrix index of the reciprocal
            !   electrostatic matrix.
            matrixIndex(1) = initAlphaIndex + k

            ! The next set of little assignment statements is designed to make
            !   the loops over real space and reciprocal space cells as fast
            !   as possible by eliminating any factors or coefficients that
            !   are independent of the potential site seperation over all
            !   potential sites in all the replicated cells.

            ! Calculate an alpha interaction factor with the current second
            !   nested loop minimal alpha.
            alphaFactor = currentAlphasFactor(k,1) * &
                        & currentAlphasFactor(1,2)

            ! Calculate the coefficient used for the case of self reference in
            !   the real part of the ewald summation.
            alphaSelfFactor = x2InvSqrtPi * alphaFactor* &
                            & (reducedPotAlphaSqrt(k,1)-minReducedAlphaSqrt(k))

            ! Calculate a relation between the above factor and the cell
            !   volume in real space.
            alphaVolumeFactor = 4.0_double * pi * alphaFactor / realCellVolume

            ! Real part of Ewald Summation.
            !
            ! Each lattice vector places one periodic image of the second
            !   site. An image adds a difference of two error functions
            !   divided by its distance from the first site, and once both
            !   error functions have reached one to within the electrostatic
            !   cut-off the image adds nothing. That happens beyond the
            !   distance computed next: the cut-off over the smaller of the
            !   two square-rooted exponents.
            imageCutoffDist = logElecThreshSqrt / &
                  & min(minReducedAlphaSqrt(k),reducedPotAlphaSqrt(k,1))

            ! WHEN THE LOOP MAY STOP, AND WHEN IT MAY ONLY SKIP (DESIGN 43).
            !   The list of lattice vectors is in order of the LENGTH of the
            !   vector. The DISTANCE to an image is not in that order. Take
            !   two sites 7 apart along x in a cell 15 long: the lattice
            !   vectors -15 and +15 along x are equally long, but one puts
            !   the image 22 away and the other 8 away, and the far one may
            !   come first in the list. So a far image says nothing about
            !   the images after it: a single far image is SKIPPED, and the
            !   loop goes on.
            ! The loop is LEFT only on the length of the lattice vector
            !   itself. An image is never nearer than the length of its
            !   lattice vector less the separation of the two sites, so
            !   once the vector is longer than the cut-off distance plus
            !   that separation, its image is too far and so is the image
            !   of every later (longer) vector.
            latticeLeaveSqrd = (imageCutoffDist + minSepLength)**2

            do l = 1, numCellsReal

               ! Leave when no later image can be within the cut-off.
               if (cellSizesReal(l) > latticeLeaveSqrd) exit

               potSiteOffsetSqrd = sum((minSepVector(:) - cellDimsReal(:,l))**2)

               if (potSiteOffsetSqrd < smallThresh) then
                  nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) = &
                     & nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) + &
                     & alphaSelfFactor
               else
                  potSiteOffset = sqrt(potSiteOffsetSqrd)

                  ! Skip this one image if it is beyond the cut-off.
                  if (potSiteOffset > imageCutoffDist) cycle

                  nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) = &
                     & nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) + &
                     & alphaFactor * (- error_fn(minReducedAlphaSqrt(k) * &
                     & potSiteOffset) + (error_fn(reducedPotAlphaSqrt(k,1)*&
                     & potSiteOffset))) / potSiteOffset
               endif
            enddo

!            ! Zero point value for reciprocal summation
!            nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) = &
!               & nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) - &
!               & alphaVolumeFactor * (0.25 / minPotAlpha)

            ! The second term (in the parenthesis and after the sum) is the
            !   zero point value for the reciprocal summation.
            nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) = &
                  & nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) + &
                  & alphaVolumeFactor * (sum(recipCellExp(2:numCellsRecip,k) * &
                  & phase(2:numCellsRecip)) - (0.25_double / minPotAlpha))


!            do l = 2, numCellsRecip
!               nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) = &
!                     & nonLocalResidualQ(matrixIndex(2),matrixIndex(1)) + &
!                     & recipCellExp(l,k) * alphaVolumeFactor * phase(l)
!            enddo
         enddo
      enddo

      ! Record that this loop has finished
      if (mod(i,10) .eq. 0) then
         write (20,ADVANCE="NO",FMT="(a1)") "|"
      else
         write (20,ADVANCE="NO",FMT="(a1)") "."
      endif
      if (mod(i,50) .eq. 0) then
         write (20,*) " ",i
      endif
      call flush (20)

   enddo
   write (20,*)
   call system_clock (clockAfter)
   myLoopSeconds(1) = real (clockAfter - clockBefore, double)&
         & / real (clockRate, double)

   ! Deallocate the variables that will not be used later. The reciprocal
   !   lattice vectors (cellDimsRecip, cellSizesRecip of O_Lattice) are NOT
   !   among them: the force on the atoms sums over them again after the
   !   SCF cycle (fittedChargeForce), and cleanUpLattice releases them.
   deallocate (reducedPotAlphaSqrt)
   deallocate (currentAlphas)
   deallocate (currentAlphasSqrt)
   deallocate (currentAlphasFactor)
   deallocate (phase)
   deallocate (recipCellExp)
   deallocate (minReducedAlphaSqrt)

   ! Combine the partial accumulators onto root and record the
   !   per-rank balance (PSEUDOCODE 28.2), as in the first
   !   sub-stage.
   call reduceSumMPI (nonLocalResidualQ)

   ! Hand this rank's loop time to the stage timing report as a dealt
   !   phase of the electrostatic stage, operation code 14.  Collective,
   !   so made before the workers leave, as in the first sub-stage.
   call recordDealtPhase (14, 'recip loop', myLoopSeconds(1))

   ! Only root holds the summed result and the file; the workers
   !   release their copies and return to the solve server.
   if (mpiRank /= 0) then
      deallocate (nonLocalResidualQ)
      return
   endif

   ! Write to disk the matrices that will be used by main later.  Root
   !   does this alone, so it is timed as a rank-0-only phase.  It
   !   carries the same label as the first sub-stage's writes, so the
   !   report adds the two into one "write" line for the stage.
   call system_clock (clockBefore, clockRate)
   call h5dwrite_f(nonLocalResidualQ_did,H5T_NATIVE_DOUBLE, &
         & nonLocalResidualQ(:,:),potTypesPot,hdferr)
   if (hdferr /= 0) stop 'Failed to write non local residual charge'

   ! Record that the calculations are complete.
   call h5awrite_f(nonLocalResidualQ_aid,H5T_NATIVE_INTEGER,1,&
         & attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to record nonLocalResidualQ success'
   call h5aclose_f(nonLocalResidualQ_aid,hdferr)
   if (hdferr /= 0) stop 'Failed to close nonLocalResidualQ attribute'
   call system_clock (clockAfter)
   call recordRootPhase (14, 'write', &
         & real (clockAfter - clockBefore, double) &
         & / real (clockRate, double))

   ! Deallocate matrix from a global data structure that will not be used
   !   later.
   deallocate (nonLocalResidualQ)

end subroutine residualQ


! List the pairs of Gaussians that two potential sites contribute at one
!   distance (PSEUDOCODE 71.3).
!
! THE PICTURE. Each site carries a list of Gaussians in order of rising
!   exponent, so the first of each list is the broadest and reaches
!   farthest. Lay the pairs out as a table with the Gaussians of the first
!   site down the side and those of the second along the top. The overlap
!   of a pair falls off with distance as exp(-m d**2), where m = a b/(a+b)
!   is the "reduced" exponent of the pair, so the pairs that matter at a
!   large distance are in the corner of the table where both are broad.
!
! THE WALK goes down the diagonal of the table from that corner. At step l
!   it looks at the diagonal pair (l,l). If that pair is too sharp to reach
!   across the distance (m d**2 above the electrostatic cut-off) the walk
!   stops, because every pair still to come is sharper. Otherwise it takes
!   the rest of row l (Gaussian l of the first site with Gaussians l and
!   up of the second) and the rest of column l (Gaussians l+1 and up of
!   the first site with Gaussian l of the second), and moves on. The pairs
!   taken at each step form an L, and the steps together a staircase.
!
! WHAT THE WALK DOES NOT DO, which matters to anyone comparing numbers. It
!   tests only the diagonal pair of each step, so the far ends of a row or
!   a column that it takes may be pairs beyond the cut-off. And the last
!   step, at the end of the shorter list, is taken without any test. So a
!   few pairs beyond the cut-off are included. They are tiny, but the
!   stored matrices contain them, and the force on the atoms must be the
!   derivative of exactly what is stored. That is why the walk is written
!   here once, for the setup (neutralAndNuclearQPot) and the force
!   (fittedChargeForce) alike.
!
! THE ORDER of the list is the order in which the setup has always added
!   the pairs, so that each sum it forms is the same to the last bit.
subroutine listStaircasePairs (numAlphas1, numAlphas2, reducedPotAlpha, &
      & offsetSqrd, numPairs, pairAlpha1, pairAlpha2)

   ! Import necessary modules.
   use O_Kinds
   use O_Lattice, only: logElecThresh

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: numAlphas1 ! Gaussians of the type of the first
         ! site.
   integer, intent (in) :: numAlphas2 ! Gaussians of the type of the second
         ! site.
   real (kind=double), dimension (:,:), intent (in) :: reducedPotAlpha ! The
         ! reduced exponent a b/(a+b) of each pair; the first index is the
         ! Gaussian of the first site.
   real (kind=double), intent (in) :: offsetSqrd ! The squared distance
         ! between the two centres.
   integer, intent (out) :: numPairs ! How many pairs are listed.
   integer, dimension (:), intent (out) :: pairAlpha1 ! For each pair, its
         ! Gaussian of the first site. The caller gives room for every pair
         ! of the two types, which no list exceeds.
   integer, dimension (:), intent (out) :: pairAlpha2 ! The same for the
         ! second site.

   ! Define local variables.
   integer :: l ! The step along the diagonal.
   integer :: m ! The place along a row or a column.
   integer :: minNumAlphas ! The length of the shorter of the two lists.
   integer :: maxNumAlphas ! The length of the longer.
   logical :: walkStopped  ! True once a diagonal pair was out of reach.

   minNumAlphas = min(numAlphas1,numAlphas2)
   maxNumAlphas = max(numAlphas1,numAlphas2)
   numPairs     = 0
   walkStopped  = .false.

   ! Every step but the last: test the diagonal pair, then take its row
   !   and its column.
   do l = 1, minNumAlphas - 1

      ! Every pair still to come has a larger reduced exponent than this
      !   one, so if this one is out of reach the walk is over.
      if (reducedPotAlpha(l,l) * offsetSqrd > logElecThresh) then
         walkStopped = .true.
         exit
      endif

      ! The row: Gaussian l of the first site with l and up of the second.
      do m = l, numAlphas2
         numPairs = numPairs + 1
         pairAlpha1(numPairs) = l
         pairAlpha2(numPairs) = m
      enddo

      ! The column: Gaussians l+1 and up of the first site with Gaussian l
      !   of the second.
      do m = l+1, numAlphas1
         numPairs = numPairs + 1
         pairAlpha1(numPairs) = m
         pairAlpha2(numPairs) = l
      enddo
   enddo

   ! The last step, taken without a test: the last Gaussian of the shorter
   !   list with what remains of the longer.
   if (.not. walkStopped) then
      do m = minNumAlphas, maxNumAlphas
         numPairs = numPairs + 1
         if (numAlphas1 <= numAlphas2) then
            pairAlpha1(numPairs) = minNumAlphas
            pairAlpha2(numPairs) = m
         else
            pairAlpha1(numPairs) = m
            pairAlpha2(numPairs) = minNumAlphas
         endif
      enddo
   endif

end subroutine listStaircasePairs


! The slope of erf(x)/x with respect to x (PSEUDOCODE 71.5, note 4).
!
! The function erf(x)/x appears in the potential of a screened nucleus
!   felt by a Gaussian charge, and the force needs its slope:
!
!!     d/dx [ erf(x)/x ] = (2/sqrt(pi)) exp(-x**2)/x - erf(x)/x**2
!
!   For small x each of the two parts is about 1/x and they nearly cancel
!   (the slope itself is about -4x/(3 sqrt(pi))), so the formula loses
!   digits exactly where x is small: a broad Gaussian beside a sharp
!   nucleus. There the slope is taken from the power series of erf,
!
!!     erf(x)/x = (2/sqrt(pi)) (1 - x**2/3 + x**4/10 - x**6/42 + x**8/216 ..)
!!     slope    = (2/sqrt(pi)) (-2x/3 + 2x**3/5 - x**5/7 + x**7/27 ..)
!
!   whose first term left out is below 1e-16 of the first term for x < 0.01.
function slopeOfErfOverArg (x)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: pi
   use O_MathSubs, only: error_fn

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the function result and the passed dummy variable.
   real (kind=double) :: slopeOfErfOverArg
   real (kind=double), intent (in) :: x ! The argument; positive.

   ! Define local variables.
   real (kind=double) :: x2InvSqrtPi ! 2 / sqrt(pi)
   real (kind=double) :: xSqrd       ! x**2

   x2InvSqrtPi = 2.0_double / sqrt(pi)
   xSqrd       = x * x

   if (x < 0.01_double) then
      slopeOfErfOverArg = x2InvSqrtPi * x * (-2.0_double/3.0_double + &
            & xSqrd * (2.0_double/5.0_double + xSqrd * &
            & (-1.0_double/7.0_double + xSqrd / 27.0_double)))
   else
      slopeOfErfOverArg = x2InvSqrtPi * exp(-xSqrd) / x - &
            & error_fn(x) / xSqrd
   endif

end function slopeOfErfOverArg


! The force on the atoms from the fitted charges (DESIGN 42.10, 44.4;
!   PSEUDOCODE 71.5).
!
! WHAT THE SETUP BUILT, AND WHAT THIS ROUTINE DIFFERENTIATES. The two setup
!   routines above fill four tables of integrals between the Gaussians
!   that carry the fitted charge and potential, each a function of the
!   distance d between two centres:
!
!!     overlap          of Gaussian alpha (site i) with Gaussian beta (site j)
!!     neutral charge   the potential at Gaussian alpha of the neutral
!!                      charge built on Gaussian beta
!!     nucleus          the potential at Gaussian alpha of the screened
!!                      nucleus of site j
!!     residual charge  the potential at Gaussian alpha of the residual
!!                      charge of the type of site j (an Ewald sum: a
!!                      part in real space and a part in reciprocal space)
!
!   The energy is these tables multiplied by lists of coefficients (the
!   fitted charges) and added up. When an atom moves, d changes, and the
!   force is minus the change of the energy. The coefficients are held
!   fixed here: how they change with the atoms is accounted for by other
!   parts of the force (DESIGN 42.4). So this routine repeats the loops of
!   the setup, pair of sites by pair of sites and cell by cell, and where
!   the setup added a function f(d) it adds the slope f'(d) times the
!   coefficients, along the unit vector from one centre to the other.
!
! EXACTLY THE SAME TERMS. The setup cuts its sums off (the walk of
!   listStaircasePairs, the exit of the loop over the nucleus, the walk
!   over lattice vectors of residualQ). The force must be the derivative
!   of the energy as it was summed, so each loop here is cut off by the
!   same test at the same place as its loop in the setup.
!
! TWO RESULTS.
!
!!     forceElectrostatic   The force from the electrostatic energy of the
!!                          fitted charges: the neutral, nucleus and
!!                          residual tables with the weights that
!!                          sumElecStatEnergy gives them,
!!                             1/2 (total + nuclear)(alpha) neutral(beta)
!!                             1/2 (total + nuclear)(alpha) residual(type j)
!!                             - valence(alpha)        [the nucleus table]
!!     forceOverlap         The derivative of the overlap table under each
!!                          "weighting" that the caller lists: a pair of
!!                          coefficient lists, one for the Gaussian of
!!                          site j and one for that of site i.
!
!   The routine is not told what a weighting means. The overlap of the
!   fitting Gaussians enters the energy in more than one way (through the
!   fit of the valence charge, and through the exchange-correlation energy)
!   and the caller, which knows the terms of the force, makes one weighting
!   for each. For a weighting the caller also says who moves: both
!   Gaussians, each with its own site, or only the Gaussian of site i.
!
! WHO IS CREDITED. For the ordered pair (i,j) the routine gathers the
!   derivative of the energy with respect to the position of site i. Every
!   function here depends only on the vector between the two centres, so
!   the derivative with respect to the position of site j is minus that.
!   The force is minus the derivative: it is subtracted at site i and
!   added at site j. Every pair of sites is visited in both orders, as in
!   the setup; the two visits are different terms of the energy (the
!   Gaussian "alpha" is on site i in one and on site j in the other), so
!   nothing is counted twice.
!
! A SITE WITH ITSELF, and with its own periodic images, gives no force and
!   is skipped. Where both Gaussians move, the two centres move together
!   and the distance does not change. Where only one moves, the images at
!   +L and -L have the same weights and opposite vectors, and cancel.
!
! THE RANGE OF FIRST SITES is an argument so that the loop can be dealt
!   among the processes as the setup's loop is. The results are ADDED to
!   the two arrays, which the caller has set to zero.
subroutine fittedChargeForce (firstSite, lastSite, chargeTotal, &
      & chargeValence, chargeNeutral, chargeNuclear, residualByType, &
      & numOverlapWeights, weightOnSecond, weightOnFirst, creditBothSites, &
      & forceOverlap, forceElectrostatic)

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: dim3, pi, smallThresh
   use O_Lattice, only: numCellsReal, cellDimsReal, cellSizesReal, &
         & numCellsRecip, cellDimsRecip, cellSizesRecip, logElecThresh, &
         & realCellVolume, findLatticeVector
   use O_PotTypes, only: potTypes, maxNumPotAlphas, minPotAlpha
   use O_PotSites, only: numPotSites, potSites
   use O_MathSubs, only: error_fn, threeHalvesPower
   use O_MPI, only: stopMPI

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define passed dummy variables.
   integer, intent (in) :: firstSite, lastSite ! The range of first sites i
         ! that this call covers.
   real (kind=double), dimension (:), intent (in) :: chargeTotal ! The
         ! fitted total charge: one coefficient for each potential Gaussian.
   real (kind=double), dimension (:), intent (in) :: chargeValence ! The
         ! fitted valence charge.
   real (kind=double), dimension (:), intent (in) :: chargeNeutral ! The
         ! neutral part of the fitted charge.
   real (kind=double), dimension (:), intent (in) :: chargeNuclear ! The
         ! Gaussian charges that stand for the nuclei.
   real (kind=double), dimension (:), intent (in) :: residualByType ! The
         ! residual charge of each potential type.
   integer, intent (in) :: numOverlapWeights ! How many weightings of the
         ! overlap derivative the caller asks for.
   real (kind=double), dimension (:,:), intent (in) :: weightOnSecond ! For
         ! each weighting, the coefficient list for the Gaussian of site j.
         ! Indices: (potential Gaussian, weighting).
   real (kind=double), dimension (:,:), intent (in) :: weightOnFirst ! The
         ! same for the Gaussian of site i.
   logical, dimension (:), intent (in) :: creditBothSites ! For each
         ! weighting: .true. if both Gaussians move, each with its own site;
         ! .false. if only the Gaussian of site i moves.
   real (kind=double), dimension (:,:,:), intent (inout) :: forceOverlap
         ! ADDED TO: the force from the overlap under each weighting.
         ! Indices: (x y z, potential site, weighting).
   real (kind=double), dimension (:,:), intent (inout) :: forceElectrostatic
         ! ADDED TO: the force from the electrostatic energy of the fitted
         ! charges. Indices: (x y z, potential site).

   ! Define the local loop control variables.
   integer :: i ! The first site.
   integer :: j ! The second site.
   integer :: k ! A cell (lattice vector) of real or reciprocal space.
   integer :: a, b ! Gaussians of the types of site i and of site j.
   integer :: w ! A weighting of the overlap derivative.
   integer :: pairIndex ! Place in the list of pairs of Gaussians.

   ! What changes when the type of a site changes. (1) is site i, (2) is j.
   integer, dimension (2) :: currentType ! The types of the two sites.
   integer, dimension (2) :: currentNumAlphas ! Their numbers of Gaussians.
   integer :: firstTerm1 ! The number of potential Gaussians of the system
         ! that come before the first Gaussian of site i.
   integer :: firstTerm2 ! The same for site j.
   integer :: nextTerm2  ! The first Gaussian after those of site j.
   integer :: typeOfJ ! The count of types met so far in the loop over j:
         ! the index of the type of site j in residualByType, as the setup
         ! (residualQ) indexes its table.
   integer :: alphaTerm ! Gaussian a of site i among all of the system.
   integer :: betaTerm  ! Gaussian b of site j among all of the system.
   real (kind=double), allocatable, dimension (:,:) :: currentAlphas ! The
         ! exponents of the two types: (Gaussian, 1 or 2).
   real (kind=double), allocatable, dimension (:,:) :: currentAlphasSqrt
         ! Their square roots.
   real (kind=double), allocatable, dimension (:,:) :: reducedPotAlpha ! The
         ! reduced exponent a b/(a+b) of each pair: (of site i, of site j).
   real (kind=double), allocatable, dimension (:,:) :: reducedPotAlphaSqrt
         ! Its square root.
   real (kind=double), allocatable, dimension (:,:) :: neutralQPotCoeff
         ! pi**3 / (a b)**1.5: the factor of the neutral-charge function.
   real (kind=double), allocatable, dimension (:,:) :: potOverlapCoeff
         ! (pi/(a+b))**1.5: the factor of the overlap.
   real (kind=double), allocatable, dimension (:) :: minReducedAlpha ! For
         ! each Gaussian of site i, its reduced exponent with the smallest
         ! exponent of the whole system. It is the exponent of the smooth
         ! function that the Ewald sum of the residual charge subtracts in
         ! real space and adds back in reciprocal space.
   real (kind=double), allocatable, dimension (:) :: minReducedAlphaSqrt
         ! Its square root.
   real (kind=double), allocatable, dimension (:,:) :: recipFactor ! For
         ! each reciprocal lattice vector G and Gaussian of site i:
         ! exp(-G**2 / (4 minReducedAlpha)) / G**2.
   real (kind=double), allocatable, dimension (:) :: recipSine ! For each
         ! reciprocal lattice vector: sin(G . separation of the two sites).

   ! The pairs of Gaussians of one pair of sites at one distance.
   integer :: numPairs
   integer, allocatable, dimension (:) :: pairAlpha1
   integer, allocatable, dimension (:) :: pairAlpha2

   ! Positions and distances.
   real (kind=double), dimension (dim3) :: potSiteSep ! Position of site i
         ! less that of site j.
   real (kind=double), dimension (dim3) :: latticeVector ! The lattice
         ! vector nearest to potSiteSep.
   real (kind=double), dimension (dim3) :: minSepVector ! potSiteSep less
         ! that lattice vector: the two sites at their nearest images.
   real (kind=double) :: minSepLength ! The length of minSepVector.
   real (kind=double), dimension (dim3) :: centreVector ! The vector from
         ! the image of site j in one cell to site i.
   real (kind=double) :: offsetSqrd ! Its squared length.
   real (kind=double) :: offset     ! Its length, the distance d.
   real (kind=double), dimension (dim3) :: unitVector ! centreVector / d.

   ! The derivatives gathered over one ordered pair of sites.
   real (kind=double), allocatable, dimension (:,:) :: derivOverlap ! Of
         ! the overlap under each weighting, with respect to the position
         ! of site i: (x y z, weighting).
   real (kind=double), dimension (dim3) :: derivElec ! Of the electrostatic
         ! energy with respect to the position of site i.

   ! Intermediate numbers of the formulas.
   real (kind=double), allocatable, dimension (:) :: electrostaticWeight
         ! 1/2 (total + nuclear): the weight that the electrostatic energy
         ! puts on the Gaussian of site i in the neutral and residual tables.
   real (kind=double) :: reducedAlpha ! The reduced exponent of one pair.
   real (kind=double) :: slope ! The slope f'(d) of one function.
   real (kind=double) :: slopeOverDist ! f'(d) / d.
   real (kind=double) :: pairWeight ! The coefficients that multiply a slope.
   real (kind=double) :: nuclearFactor ! Exponent of the Gaussian of site i
         ! plus the exponent of the screened nucleus of site j.
   real (kind=double) :: nucAlphaOfJ ! That exponent of the nucleus.
   real (kind=double) :: screenMagnitude ! d**2 times the reduced exponent
         ! of the Gaussian with the nucleus.
   real (kind=double) :: coeff ! The argument of the error function of the
         ! nucleus function: alpha d / sqrt(nuclearFactor).
   real (kind=double) :: alphaFactor ! pi**3 / (alpha_a b1)**1.5, where b1
         ! is the smallest exponent of the type of site j: the factor of
         ! the residual-charge function.
   real (kind=double) :: imageCutoffDist ! Beyond this distance an image
         ! adds less than the electrostatic cut-off to the real-space sum
         ! of the residual charge (see residualQ).
   real (kind=double) :: latticeLeaveSqrd ! The squared length of a lattice
         ! vector beyond which no later image can be within that distance.
   real (kind=double), dimension (dim3) :: recipGradient ! The gradient of
         ! the reciprocal-space sum with respect to the position of site i.

   ! Factors made from pi.
   real (kind=double) :: piXX3       ! pi**3
   real (kind=double) :: piXX32      ! pi**1.5
   real (kind=double) :: x2InvSqrtPi ! 2 / sqrt(pi)
   real (kind=double) :: logElecThreshSqrt

   ! Allocate the work arrays, as the two setup routines do.
   allocate (currentAlphas       (maxNumPotAlphas,2))
   allocate (currentAlphasSqrt   (maxNumPotAlphas,2))
   allocate (reducedPotAlpha     (maxNumPotAlphas,maxNumPotAlphas))
   allocate (reducedPotAlphaSqrt (maxNumPotAlphas,maxNumPotAlphas))
   allocate (neutralQPotCoeff    (maxNumPotAlphas,maxNumPotAlphas))
   allocate (potOverlapCoeff     (maxNumPotAlphas,maxNumPotAlphas))
   allocate (minReducedAlpha     (maxNumPotAlphas))
   allocate (minReducedAlphaSqrt (maxNumPotAlphas))
   allocate (recipFactor         (numCellsRecip,maxNumPotAlphas))
   allocate (recipSine           (numCellsRecip))
   allocate (pairAlpha1          (maxNumPotAlphas*maxNumPotAlphas))
   allocate (pairAlpha2          (maxNumPotAlphas*maxNumPotAlphas))
   allocate (derivOverlap        (dim3,numOverlapWeights))
   allocate (electrostaticWeight (size(chargeTotal)))

   ! Initialize the factors made from pi and from the cut-off.
   piXX3             = pi**3
   piXX32            = pi * sqrt(pi)
   x2InvSqrtPi       = 2.0_double / sqrt(pi)
   logElecThreshSqrt = sqrt(logElecThresh)

   ! The weight of the Gaussian of site i in the neutral and residual
   !   parts of the electrostatic energy.
   electrostaticWeight(:) = 0.5_double * (chargeTotal(:) + chargeNuclear(:))

   ! No type has been met yet.
   currentType(:)      = 0
   currentNumAlphas(:) = 0
   reducedPotAlpha(:,:) = 0.0_double
   firstTerm1 = 0

   do i = firstSite, lastSite

      ! Set what depends on the type of site i, when the type changes.
      !   (On a change of type and not on the flag firstPotType, so that a
      !   range that starts in the middle of a type is handled correctly;
      !   see neutralAndNuclearQPot.)
      if (potSites(i)%potTypeAssn /= currentType(1)) then
         currentType(1)      = potSites(i)%potTypeAssn
         currentNumAlphas(1) = potTypes(currentType(1))%numAlphas
         currentAlphas(:currentNumAlphas(1),1) = &
               & potTypes(currentType(1))%alphas(:currentNumAlphas(1))
         currentAlphasSqrt(:currentNumAlphas(1),1) = &
               & sqrt(currentAlphas(:currentNumAlphas(1),1))
         firstTerm1 = potTypes(currentType(1))%cumulAlphaSum

         ! The exponent of the smooth function of the Ewald sum for each
         !   Gaussian of this type, and its table of factors over the
         !   reciprocal lattice vectors. (Vector 1 is the zero vector and
         !   has no factor.)
         do a = 1, currentNumAlphas(1)
            minReducedAlpha(a) = currentAlphas(a,1) * minPotAlpha / &
                  & (currentAlphas(a,1) + minPotAlpha)
            minReducedAlphaSqrt(a) = sqrt(minReducedAlpha(a))
            recipFactor(2:,a) = exp(-cellSizesRecip(2:) * 0.25_double / &
                  & minReducedAlpha(a)) / cellSizesRecip(2:)
         enddo
      endif

      ! Start the count of types and of Gaussians for the loop over j.
      typeOfJ   = 0
      nextTerm2 = 0
      firstTerm2 = 0

      do j = 1, numPotSites

         ! Set what depends on the pair of types, when site j is the first
         !   of its type, as the setup does.
         if (potSites(j)%firstPotType == 1) then
            typeOfJ             = typeOfJ + 1
            currentType(2)      = potSites(j)%potTypeAssn
            currentNumAlphas(2) = potTypes(currentType(2))%numAlphas
            currentAlphas(:currentNumAlphas(2),2) = &
                  & potTypes(currentType(2))%alphas(:currentNumAlphas(2))
            currentAlphasSqrt(:currentNumAlphas(2),2) = &
                  & sqrt(currentAlphas(:currentNumAlphas(2),2))
            firstTerm2 = nextTerm2
            nextTerm2  = nextTerm2 + currentNumAlphas(2)

            do b = 1, currentNumAlphas(2)

               ! The reduced exponent a b/(a+b) of each pair.
               reducedPotAlpha(:currentNumAlphas(1),b) = &
                     & currentAlphas(:currentNumAlphas(1),1) * &
                     & currentAlphas(b,2) / &
                     &(currentAlphas(:currentNumAlphas(1),1) + &
                     & currentAlphas(b,2))

               ! The factor of the neutral-charge function.
               neutralQPotCoeff(:currentNumAlphas(1),b) = &
                     & piXX3 / (currentAlphas(:currentNumAlphas(1),1) * &
                     & currentAlphasSqrt(:currentNumAlphas(1),1) * &
                     & currentAlphas(b,2) * currentAlphasSqrt(b,2))

               ! The factor of the overlap.
               potOverlapCoeff(:currentNumAlphas(1),b) = &
                     & threeHalvesPower(pi / &
                     & (currentAlphas(:currentNumAlphas(1),1) + &
                     & currentAlphas(b,2)))
            enddo
            reducedPotAlphaSqrt(:currentNumAlphas(1),:currentNumAlphas(2)) = &
                  & sqrt(reducedPotAlpha(:currentNumAlphas(1),&
                  & :currentNumAlphas(2)))
         endif

         ! A site with itself and its own images gives no force (see the
         !   head comment).
         if (j == i) cycle

         ! The separation of the two sites, and the same at their nearest
         !   images, exactly as the setup forms them.
         potSiteSep(:) = potSites(i)%cartPos(:) - potSites(j)%cartPos(:)
         call findLatticeVector (potSiteSep,latticeVector)
         minSepVector(:) = potSiteSep(:) - latticeVector(:)
         minSepLength    = sqrt(sum(minSepVector(:)**2))

         ! Nothing gathered yet for this pair of sites.
         derivOverlap(:,:) = 0.0_double
         derivElec(:)      = 0.0_double
         nucAlphaOfJ       = potTypes(currentType(2))%nucAlpha

         ! PART (a) AND PART (b): the loop over cells of
         !   neutralAndNuclearQPot.
         do k = 1, numCellsReal
            centreVector(:) = minSepVector(:) - cellDimsReal(:,k)
            offsetSqrd      = sum(centreVector(:)**2)

            ! Two different sites at the same place cannot be differentiated
            !   (and the engine accepts no such structure).
            if (offsetSqrd < smallThresh) then
               write (20,*) "fittedChargeForce: potential sites ",i," and ",&
                     & j," are at the same place."
               call flush (20)
               call stopMPI ("The force: two potential sites coincide.")
            endif
            offset        = sqrt(offsetSqrd)
            unitVector(:) = centreVector(:) / offset

            ! (a) The overlap and the neutral charge, over the pairs of
            !   Gaussians that the setup added at this distance.
            call listStaircasePairs (currentNumAlphas(1),currentNumAlphas(2),&
                  & reducedPotAlpha,offsetSqrd,numPairs,pairAlpha1,&
                  & pairAlpha2)
            do pairIndex = 1, numPairs
               a = pairAlpha1(pairIndex)
               b = pairAlpha2(pairIndex)
               alphaTerm    = firstTerm1 + a
               betaTerm     = firstTerm2 + b
               reducedAlpha = reducedPotAlpha(a,b)

               ! The overlap is f(d) = (pi/(a+b))**1.5 exp(-m d**2), with m
               !   the reduced exponent. Its slope is -2 m d f(d), so the
               !   slope over d needs no division.
               slopeOverDist = -2.0_double * reducedAlpha * &
                     & potOverlapCoeff(a,b) * exp(-reducedAlpha * offsetSqrd)
               do w = 1, numOverlapWeights
                  derivOverlap(:,w) = derivOverlap(:,w) + &
                        & weightOnSecond(betaTerm,w) * &
                        & weightOnFirst(alphaTerm,w) * slopeOverDist * &
                        & centreVector(:)
               enddo

               ! The neutral-charge function is
               !!   f(d) = C [ erf(sqrt(m) d) - erf(sqrt(alpha_a) d) ] / d
               !   with C = neutralQPotCoeff. The slope of erf(s d) with
               !   respect to d is (2/sqrt(pi)) s exp(-s**2 d**2), so
               !!   f'(d) = C { (2/sqrt(pi)) [ sqrt(m) exp(-m d**2)
               !!                 - sqrt(alpha_a) exp(-alpha_a d**2) ] / d
               !!               - [ erf(sqrt(m) d)
               !!                 - erf(sqrt(alpha_a) d) ] / d**2 }
               slope = neutralQPotCoeff(a,b) * (x2InvSqrtPi * &
                     & (reducedPotAlphaSqrt(a,b) * &
                     & exp(-reducedAlpha * offsetSqrd) - &
                     & currentAlphasSqrt(a,1) * &
                     & exp(-currentAlphas(a,1) * offsetSqrd)) / offset - &
                     & (error_fn(reducedPotAlphaSqrt(a,b) * offset) - &
                     & error_fn(currentAlphasSqrt(a,1) * offset)) / &
                     & offsetSqrd)
               derivElec(:) = derivElec(:) + electrostaticWeight(alphaTerm) * &
                     & chargeNeutral(betaTerm) * slope * unitVector(:)
            enddo

            ! (b) The screened nucleus of site j in this cell, felt by each
            !   Gaussian of site i; left at the first Gaussian too sharp to
            !   reach it, as in the setup. The function is
            !!   f(d) = -Z pi**1.5 / nu * exp(-s) * erf(c)/c
            !   with nu = alpha_a + (exponent of the nucleus),
            !   s = d**2 alpha_a (exponent of the nucleus) / nu, and
            !   c = alpha_a d / sqrt(nu). Both s and c depend on d:
            !!   f'(d) = -Z pi**1.5 / nu * exp(-s) *
            !!           { -(2 s / d) erf(c)/c
            !!             + (alpha_a / sqrt(nu)) * slope of erf(c)/c }
            do a = 1, currentNumAlphas(1)
               nuclearFactor   = currentAlphas(a,1) + nucAlphaOfJ
               screenMagnitude = offsetSqrd * currentAlphas(a,1) * &
                     & nucAlphaOfJ / nuclearFactor
               if (screenMagnitude >= logElecThresh) exit
               coeff = currentAlphas(a,1) * offset / sqrt(nuclearFactor)
               slope = -potTypes(currentType(2))%nucCharge * piXX32 / &
                     & nuclearFactor * exp(-screenMagnitude) * &
                     & (-2.0_double * screenMagnitude / offset * &
                     & error_fn(coeff) / coeff + &
                     & currentAlphas(a,1) / sqrt(nuclearFactor) * &
                     & slopeOfErfOverArg(coeff))

               ! The energy holds this table times minus the valence charge.
               derivElec(:) = derivElec(:) - chargeValence(firstTerm1 + a) * &
                     & slope * unitVector(:)
            enddo
         enddo ! k (cells of real space)

         ! PART (c): the residual charge of the type of site j, by the two
         !   sums of residualQ. The sine of each reciprocal lattice vector
         !   with the separation of the sites is the same for every
         !   Gaussian, so it is formed once. (The setup uses potSiteSep
         !   itself here, not the nearest-image vector; so does this.)
         do k = 2, numCellsRecip
            recipSine(k) = sin(sum(cellDimsRecip(:,k) * potSiteSep(:)))
         enddo

         do a = 1, currentNumAlphas(1)
            alphaTerm = firstTerm1 + a

            ! The factor of the function, and the coefficients that the
            !   electrostatic energy multiplies it by.
            alphaFactor = piXX3 / (currentAlphas(a,1) * &
                  & currentAlphasSqrt(a,1) * currentAlphas(1,2) * &
                  & currentAlphasSqrt(1,2))
            pairWeight = electrostaticWeight(alphaTerm) * &
                  & residualByType(typeOfJ)

            ! Real space, by the walk of residualQ: the loop is LEFT on the
            !   length of the lattice vector, and a single image beyond the
            !   cut-off distance is SKIPPED (see the comments there). The
            !   function of one image is
            !!   f(d) = C [ erf(sqrt(m) d) - erf(sqrt(m0) d) ] / d
            !   with m the reduced exponent of alpha_a with the broadest
            !   Gaussian of the type of site j and m0 = minReducedAlpha;
            !   its slope has the form of the neutral-charge slope above.
            imageCutoffDist = logElecThreshSqrt / &
                  & min(minReducedAlphaSqrt(a),reducedPotAlphaSqrt(a,1))
            latticeLeaveSqrd = (imageCutoffDist + minSepLength)**2
            do k = 1, numCellsReal
               if (cellSizesReal(k) > latticeLeaveSqrd) exit
               centreVector(:) = minSepVector(:) - cellDimsReal(:,k)
               offsetSqrd      = sum(centreVector(:)**2)
               offset          = sqrt(offsetSqrd)
               if (offset > imageCutoffDist) cycle
               slope = alphaFactor * (x2InvSqrtPi * &
                     & (reducedPotAlphaSqrt(a,1) * &
                     & exp(-reducedPotAlpha(a,1) * offsetSqrd) - &
                     & minReducedAlphaSqrt(a) * &
                     & exp(-minReducedAlpha(a) * offsetSqrd)) / offset - &
                     & (error_fn(reducedPotAlphaSqrt(a,1) * offset) - &
                     & error_fn(minReducedAlphaSqrt(a) * offset)) / &
                     & offsetSqrd)
               derivElec(:) = derivElec(:) + pairWeight * slope * &
                     & centreVector(:) / offset
            enddo

            ! Reciprocal space. The setup adds
            !!   (4 pi C / V) * sum over G of recipFactor(G) cos(G . sep)
            !   and the gradient of cos(G . sep) with respect to the
            !   position of site i is -sin(G . sep) G.
            recipGradient(:) = 0.0_double
            do k = 2, numCellsRecip
               recipGradient(:) = recipGradient(:) - recipFactor(k,a) * &
                     & recipSine(k) * cellDimsRecip(:,k)
            enddo
            derivElec(:) = derivElec(:) + pairWeight * 4.0_double * pi * &
                  & alphaFactor / realCellVolume * recipGradient(:)
         enddo

         ! Credit the pair. Each gathered vector is the derivative of the
         !   energy with respect to the position of site i; with respect to
         !   the position of site j it is minus that; and the force is
         !   minus the derivative.
         forceElectrostatic(:,i) = forceElectrostatic(:,i) - derivElec(:)
         forceElectrostatic(:,j) = forceElectrostatic(:,j) + derivElec(:)
         do w = 1, numOverlapWeights
            forceOverlap(:,i,w) = forceOverlap(:,i,w) - derivOverlap(:,w)
            if (creditBothSites(w)) then
               forceOverlap(:,j,w) = forceOverlap(:,j,w) + derivOverlap(:,w)
            endif
         enddo
      enddo ! j (second site)
   enddo ! i (first site)

   ! Release the work arrays.
   deallocate (currentAlphas)
   deallocate (currentAlphasSqrt)
   deallocate (reducedPotAlpha)
   deallocate (reducedPotAlphaSqrt)
   deallocate (neutralQPotCoeff)
   deallocate (potOverlapCoeff)
   deallocate (minReducedAlpha)
   deallocate (minReducedAlphaSqrt)
   deallocate (recipFactor)
   deallocate (recipSine)
   deallocate (pairAlpha1)
   deallocate (pairAlpha2)
   deallocate (derivOverlap)
   deallocate (electrostaticWeight)

end subroutine fittedChargeForce

end module O_ElectroStatics
