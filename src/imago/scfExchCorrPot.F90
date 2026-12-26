!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! THE EXCHANGE-CORRELATION POTENTIAL OF THE CELL.
!
! Besides the electrostatic potential, an electron in the crystal feels a
!   potential that stands for two effects that the electrostatic picture
!   leaves out: electrons of the same spin avoid each other (exchange), and
!   all electrons avoid each other more than the average charge density
!   says (correlation). Density functional theory writes this potential, and
!   an energy that goes with it, as a function of the charge density at each
!   point of space. The function is called the "functional"; there are
!   several, and the input chooses one (xcCode).
!
! This module holds the step of makeSCFPot (potentialUpdate.F90) that
!   computes this potential in every iteration of the self-consistent (SCF)
!   cycle, and four of the functionals.
!
!!    makeExchCorrPot   Step 6. Evaluate the functional on a mesh of points
!!                      around every site, and express the potential and
!!                      the energy for each electron as coefficients of the
!!                      potential's Gaussians. It has two helpers inside
!!                      it, formMeshDensities and evaluateFunctionalOnMesh.
!!    vonBarthHedin, oldEXCORR, pbe96 (with GCOR2), and the functions g1
!!    and g2            Functionals that evaluateFunctionalOnMesh calls.
!!                      See the note at their head, after makeExchCorrPot.
!
! WHY A MESH. The electrostatic potential is a linear function of the
!   charge, so it follows from the coefficients of the fitted charge by
!   matrix multiplication (see O_SCFElecStatPot). The exchange-correlation
!   potential is not linear in the charge. It has to be evaluated from the
!   density point by point and then fitted to the Gaussians, which is what
!   this step does.
!
! WHERE THE NUMBERS COME FROM. The charges of this iteration are handed in
!   as an argument, and the fitted potential and energies are handed back in
!   another, both in the types of the module O_SCFData. The meshes were laid
!   down once, before the cycle began, and are read from the setup file; the
!   handles of those datasets, and what else does not change during the
!   cycle, the routine takes from the module that owns it with a "use"
!   statement at its head.
module O_SCFExchCorrPot

   ! Import the precision of a real number.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Only the step is for the use of other modules.
   private
   public :: makeExchCorrPot

contains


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
!! Arguments (in):
!!    charges             Its members:
!!       total            Total electronic charge.
!!       core             Core charge.
!!       spinDifference   Spin difference (spin polarized only).
!! Arguments (in and out):
!!    exchCorr            Its three members are allocated here and set (and
!!                        are released by formOutputPot of makeSCFPot):
!!       potential        The exchange-correlation potential. In a
!!                        calculation that is not spin polarized it has one
!!                        column. In a spin polarized one, column 1 is the
!!                        potential of a spin up electron and column 2 that
!!                        of a spin down electron.
!!       energyTotal      Energy for each electron, at the total density.
!!       energyCore       Energy for each electron, at the core density.
!! Reads from other modules:
!!    xcCode, GGA, spin   What kind of calculation this is.
!! Work space (allocated and released here):
!!    exchCorrIntegrals   The same three, integrated against each potential
!!                        Gaussian over the meshes; what is fitted.
!!    fitWork             The right-hand sides given to the linear solver
!!                        and, on return, its solutions.
!!    exchCorrRho, exchCorrRhoCore, exchCorrRhoSpin   Densities on a mesh.
!!    exchCorrOverlap     Overlap matrix of the potential's Gaussians as
!!                        the meshes integrate it; the solver destroys it.
!!                        (It is an array of O_ExchangeCorrelation.)
!! Allocates in another module (O_ExchangeCorrelation) and leaves allocated:
!!    radialWeight, exchRhoOp   One site's mesh. measureConvergence of
!!                        makeSCFPot reads every site's mesh again into
!!                        these two arrays, and releases them.
!
! HOW THE TWO HELPERS SHARE THEIR DATA. formMeshDensities and
!   evaluateFunctionalOnMesh are INTERNAL subroutines of this one: they are
!   written after its "contains" statement and before its "end subroutine".
!   An internal subroutine can use every variable that is declared in the
!   subroutine that holds it (its "host"), and everything the host takes
!   from other modules with its "use" statements, exactly as if those
!   declarations were its own. Fortran calls this host association. It is
!   the reason that neither helper has an argument list.
!
! ONE RULE FOR ANYONE WHO EDITS A HELPER: declare nothing inside it except
!   its own loop index variables (i, j, k). A variable declared inside a
!   helper with the same name as one declared here would compile without any
!   warning and would give the helper a private variable of its own, cut off
!   from the one that this routine and the other helper use.
subroutine makeExchCorrPot (charges, exchCorr)

   ! Import necessary modules.
   use HDF5
   use O_Constants, only: smallThresh
   use O_Potential, only: spin, potDim, xcCode, GGA
   use O_PotSites, only: numPotSites, potSites
   use O_PotTypes, only: potTypes
   use O_ExchangeCorrelation, only: maxNumRayPoints, radialWeight, exchRhoOp, &
         & exchCorrOverlap, numRayPoints
   use O_SCFExchCorrHDF5, only: numPoints_did, radialWeight_did, &
         & exchRhoOp_did, exchCorrOverlap_did, numPoints, points, potPoints
   use O_SCFElecStatHDF5, only: potPot
   ! The functionals, in the module of functionals that the atomic program
   !   atomRSCF also compiles (../xcFunctionals.f90).
   use O_XCFunctionals, only: ceperleyAlder, wigner, hedinLundqvist
   use O_LAPACKDPOSVX
   use O_SCFData, only: scfCharges, scfExchCorrPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (in) :: charges
   type (scfExchCorrPot), intent (inout) :: exchCorr

   ! Define the loop index variables of this routine.
   integer :: i

   ! Define the other local variables of this routine. Every one of them is
   !   shared with the two internal subroutines below (see the note on host
   !   association above). The loop index variables of the internal
   !   subroutines are not here: each declares its own.
   integer :: hdferr ! Status that each HDF5 read returns.
   integer :: info   ! Status that the linear solver returns.
   integer :: numOpValues ! Number of values the setup file holds for each
         ! Gaussian at each mesh point: 1 (the value), or 10 (the value and
         ! nine derivatives) for a functional that uses the gradient.
   integer :: currentType ! Potential type of the current site.
   real (kind=double) :: coreSum     ! Core density at one mesh point.
   real (kind=double) :: totalSum    ! Total density at one mesh point.
   real (kind=double) :: spinDiffSum ! Spin difference at one mesh point.
   ! Derivatives of the densities at one mesh point, for a functional that
   !   uses the gradient (GGA == 1). S stands for a sum over the Gaussians;
   !   the letters after it say which derivative (X, Y, Z: first; XX to ZZ:
   !   second). A closing C marks the core density and a closing S the spin
   !   difference; no closing letter marks the total density.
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
   real (kind=double), dimension (4) :: currentExchCorrPot
   ! A functional of O_XCFunctionals returns an energy and the potentials
   !   of the two spin directions. Where only the energy is wanted (at the
   !   core density) the potentials are received by these two and never
   !   read. They are two variables and not one because Fortran does not
   !   allow one variable to be given to a routine in two places when the
   !   routine assigns to both.
   real (kind=double) :: unusedPotUp
   real (kind=double) :: unusedPotDown
   ! Work space of the fit. A linear solver takes its right-hand sides side
   !   by side as the columns of one matrix and returns its solutions in the
   !   same columns; fitWork is that matrix.
   real (kind=double), allocatable, dimension (:,:) :: fitWork
   ! Exchange and correlation: the potential that an electron feels and the
   !   energy for each electron at the total and at the core density (see
   !   O_SCFData). The same three functions are held in two forms: the
   !   argument exchCorr holds each as fitted coefficients of the potential's
   !   Gaussians, which is what the steps after this one read.
   type (scfExchCorrPot) :: exchCorrIntegrals ! Each function integrated
         ! against every potential Gaussian: running sums over the mesh
         ! points of all the sites, added to by evaluateFunctionalOnMesh.
   real (kind=double), allocatable, dimension (:,:) :: exchCorrRho
   real (kind=double), allocatable, dimension (:,:) :: exchCorrRhoCore
   real (kind=double), allocatable, dimension (:,:) :: exchCorrRhoSpin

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

   ! Release the densities on the mesh and the overlap matrix. Nothing after
   !   this step reads them: every later step works with the fitted
   !   coefficients in exchCorr.
   deallocate (exchCorrRho)
   deallocate (exchCorrRhoCore)
   deallocate (exchCorrRhoSpin)
   deallocate (exchCorrOverlap)

contains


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

end subroutine makeExchCorrPot


! THE FUNCTIONALS THAT ARE KEPT IN THIS FILE.
!
! The routines from here to the end of the module (vonBarthHedin, oldEXCORR,
!   pbe96, its helper GCOR2, and the functions g1 and g2 that oldEXCORR
!   calls) each evaluate one exchange-correlation functional at one point of
!   space. They are here because evaluateFunctionalOnMesh, which calls them,
!   is here; they were moved into this file exactly as they stood in
!   potentialUpdate.F90, with their comments.
!
! Their proper home is the module O_XCFunctionals (../xcFunctionals.f90),
!   which already holds the Wigner, Ceperley-Alder and Hedin-Lundqvist
!   functionals and is compiled by the atomic program atomRSCF as well, so
!   that the atom and the crystal are computed with the same functional
!   (ARCHITECTURE 18; TODO R38). Anyone who changes one of these routines
!   should move it there in the same piece of work.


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


end module O_SCFExchCorrPot
