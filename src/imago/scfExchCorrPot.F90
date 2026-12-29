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
!   cycle. It holds no functional: every functional is a subroutine of the
!   module O_XCFunctionals (../xcFunctionals.f90), which the atomic program
!   atomRSCF compiles as well, so that the atom and the crystal are
!   computed with the same functional.
!
!!    makeExchCorrPot   Step 6. Evaluate the functional on a mesh of points
!!                      around every site, and express the potential and
!!                      the energy for each electron as coefficients of the
!!                      potential's Gaussians. It has two helpers inside
!!                      it, formMeshDensities and evaluateFunctionalOnMesh.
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
!!    gradRho, gradSqRho, gradSqRhoCore   Gradients of densities on a
!!                        mesh (a functional of the gradient only).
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
   use O_Potential, only: spin, potDim, xcCode, GGA, potAlphas
   use O_PotSites, only: numPotSites, potSites
   use O_PotTypes, only: potTypes
   use O_ExchangeCorrelation, only: maxNumRayPoints, radialWeight, exchRhoOp, &
         & exchCorrOverlap, numRayPoints
   use O_SCFExchCorrHDF5, only: numPoints_did, radialWeight_did, &
         & exchRhoOp_did, exchCorrOverlap_did, numPoints, points, potPoints
   use O_SCFElecStatHDF5, only: potPot
   ! The functionals, in the module of functionals that the atomic program
   !   atomRSCF also compiles (../xcFunctionals.f90).
   use O_XCFunctionals, only: ceperleyAlder, wigner, hedinLundqvist, &
         & vonBarthHedin, pbe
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
         ! Gaussian at each mesh point: 1 (the value), or 4 (the value and
         ! what its three first derivatives are built from) for a
         ! functional that uses the gradient.
   integer :: currentType ! Potential type of the current site.
   real (kind=double) :: coreSum     ! Core density at one mesh point.
   real (kind=double) :: totalSum    ! Total density at one mesh point.
   real (kind=double) :: spinDiffSum ! Spin difference at one mesh point.
   ! The gradient of the core density at the mesh point in hand (its x, y
   !   and z components), for a functional that uses the gradient
   !   (GGA == 1). Only its square is kept, in gradSqRhoCore.
   real (kind=double), dimension (3) :: gradRhoCorePoint
   real (kind=double), dimension (4) :: currentExchCorrPot
   ! What a functional of the gradient returns besides its energy and
   !   potentials: the derivative of the exchange-correlation energy in a
   !   unit volume with respect to the square of the gradient of the
   !   density, at the total density of the point in hand.
   real (kind=double) :: energyByGradSq
   ! A functional of O_XCFunctionals returns an energy and the potentials
   !   of the two spin directions, and a functional of the gradient
   !   returns three derivatives besides. Where only some of these are
   !   wanted the rest are received by the variables below and never read:
   !   at the core density only the energy is wanted; and of the three
   !   derivatives two belong to the gradient of the spin difference,
   !   which is not coded. They are separate variables and not one because
   !   Fortran does not allow one variable to be given to a routine in two
   !   places when the routine assigns to both.
   real (kind=double) :: unusedPotUp
   real (kind=double) :: unusedPotDown
   real (kind=double) :: unusedByGradSq
   real (kind=double) :: unusedByGradDot
   real (kind=double) :: unusedByGradSqSpin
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
   ! For a functional that uses the gradient (GGA == 1; not allocated
   !   otherwise), at each point of the current site's mesh:
   real (kind=double), allocatable, dimension (:,:) :: gradRho ! The
         ! gradient of the total density: (x, y or z; mesh point).
   real (kind=double), allocatable, dimension (:) :: gradSqRho ! That
         ! gradient dotted with itself.
   real (kind=double), allocatable, dimension (:) :: gradSqRhoCore ! The
         ! gradient of the core density dotted with itself.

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
   ! If running GGA calculation space is allocated for what the first
   !   derivatives of the exchange potential operator are built from, and
   !   for the gradients that formMeshDensities forms from them.
   if (GGA == 0) then
      numOpValues = 1
   else
      numOpValues = 4
      allocate (gradRho       (3,maxNumRayPoints))
      allocate (gradSqRho     (maxNumRayPoints))
      allocate (gradSqRhoCore (maxNumRayPoints))
   endif
   allocate (exchCorrRho     (1,maxNumRayPoints))
   allocate (exchCorrRhoCore (1,maxNumRayPoints))
   allocate (radialWeight    (maxNumRayPoints))
   allocate (exchRhoOp       (potDim,maxNumRayPoints,numOpValues))
   allocate (exchCorrIntegrals%potential   (potDim,spin))
   allocate (exchCorrIntegrals%energyTotal (potDim))
   allocate (exchCorrIntegrals%energyCore  (potDim))
   ! The spin difference is held as a density alone: no functional here
   !   uses its derivatives.
   allocate (exchCorrRhoSpin (1,maxNumRayPoints))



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
   if (GGA == 1) then
      deallocate (gradRho)
      deallocate (gradSqRho)
      deallocate (gradSqRhoCore)
   endif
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
!   to know how the total density, and the core density, change around
!   each point. The gradient of a density is built as the density is,
!   Gaussian by Gaussian. The setup file holds, in exchRhoOp(:,point,2) to
!   (:,point,4), each Gaussian times the components of the vector d from
!   its site to the point (d_x, d_y, d_z), summed over the sites of its
!   type. With c the coefficient and alpha the exponent of a Gaussian
!   (potAlphas), and a sum over the Gaussians understood:
!
!!   d(rho)/dx      = c (-2 alpha) [d_x row]
!
!   and the same for the other axes. These are exact derivatives of the
!   fitted density; nothing is differenced. The functional itself wants
!   one number, the gradient dotted with itself, which does not depend on
!   how the x, y and z axes are chosen. It is formed for the total
!   density and for the core density. For the total density the three
!   components are kept as well, because the fit of the potential needs
!   the gradient as a vector (see evaluateFunctionalOnMesh); for the core
!   density only an energy is wanted, and an energy needs the square
!   alone. No second derivative of a density is formed anywhere. No
!   derivative is forced to a least value; a derivative may have either
!   sign and may be zero.
!
!! Reads:
!!    exchRhoOp           Every Gaussian (and what its derivatives are built
!!                        from) at each point of the current site's mesh.
!!    potAlphas           The exponent of every Gaussian, in the order of
!!                        the coefficients.
!!    numRayPoints        Number of points in the current site's mesh.
!!    charges%total, core, spinDifference   Total, core and spin difference
!!                        charges.
!! Sets, for each point j of the mesh:
!!    exchCorrRho(1,j)        Total density.
!!    exchCorrRhoCore(1,j)    Core density.
!!    exchCorrRhoSpin(1,j)    Spin difference density.
!!    gradRho(1:3,j)          Gradient of the total density (GGA == 1 only,
!!                            as are the next two).
!!    gradSqRho(j)            That gradient dotted with itself.
!!    gradSqRhoCore(j)        The gradient of the core density dotted with
!!                            itself.
!!    gradRhoCorePoint        Work space: the gradient of the core density
!!                            at one point.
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

         ! The gradient of the total density: for each Gaussian,
         !   (coefficient) (-2 alpha) (stored row), along x, y and z. The
         !   three components are kept, and their sum of squares.
         gradRho(1,j) = -2.0_double * sum(potAlphas(:potDim) &
               & * charges%total(:potDim) * exchRhoOp(:potDim,j,2))
         gradRho(2,j) = -2.0_double * sum(potAlphas(:potDim) &
               & * charges%total(:potDim) * exchRhoOp(:potDim,j,3))
         gradRho(3,j) = -2.0_double * sum(potAlphas(:potDim) &
               & * charges%total(:potDim) * exchRhoOp(:potDim,j,4))
         gradSqRho(j) = sum(gradRho(:,j)**2)

         ! The same for the core density, with the core coefficients. Only
         !   the sum of squares is kept.
         gradRhoCorePoint(1) = -2.0_double * sum(potAlphas(:potDim) &
               & * charges%core(:potDim) * exchRhoOp(:potDim,j,2))
         gradRhoCorePoint(2) = -2.0_double * sum(potAlphas(:potDim) &
               & * charges%core(:potDim) * exchRhoOp(:potDim,j,3))
         gradRhoCorePoint(3) = -2.0_double * sum(potAlphas(:potDim) &
               & * charges%core(:potDim) * exchRhoOp(:potDim,j,4))
         gradSqRhoCore(j) = sum(gradRhoCorePoint(:)**2)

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
!!    For a functional of the gradient only (see its branch):
!!    gradRho, gradSqRho, gradSqRhoCore   The gradient of the total
!!                        density and its square, and the square of the
!!                        gradient of the core density, at the mesh
!!                        points, from formMeshDensities.
!!    exchRhoOp(:,j,2:4)  What the gradient of every potential Gaussian
!!                        at point j is built from.
!!    potAlphas           The exponent of every Gaussian.
!! Sets:
!!    exchCorrIntegrals   Running integrals (added to, never reset here).
!!    currentExchCorrPot  Work space: the functional's answers at one point.
!!    energyByGradSq      Work space: one more answer of a functional of
!!                        the gradient at one point.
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
   ! 200 = Perdew, Burke and Ernzerhof (PBE) GGA
   ! 300 = Scalar relativistic Wigner LDA
   ! 301 = Scalar relativistic Ceperley-Alder LDA
   ! 302 = Scalar relativistic Hedin-Lundqvist LDA
   ! 350 = Scalar relativistic Ceperley-Alder LSDA
   ! 351 = Scalar relativistic von Barth-Hedin LSDA
   ! 400 = Scalar relativistic Perdew, Burke and Ernzerhof (PBE) GGA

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
         ! von Barth and Hedin Exchange-Correlation (LSDA). The results
         !   go where the four accumulations below expect them: (1)
         !   the potential of a spin-up electron, (2) that of a
         !   spin-down electron, (3) the energy for each electron at
         !   the total density, (4) the energy for each electron at
         !   the core density.
         do j = 1, numRayPoints
            call vonBarthHedin (exchCorrRho(1,j), exchCorrRhoSpin(1,j), &
                  & currentExchCorrPot(3), currentExchCorrPot(1), &
                  & currentExchCorrPot(2))
            ! The core density is given a spin difference of zero
            !   because the core electrons are taken to have none.
            call vonBarthHedin (exchCorrRhoCore(1,j), 0.0_double, &
                  & currentExchCorrPot(4), unusedPotUp, unusedPotDown)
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
         ! Perdew, Burke and Ernzerhof Exchange-Correlation (GGA). A
         !   functional of the gradient: besides the density it is
         !   given the square of the gradient of the density, which
         !   formMeshDensities formed. It is coded for equal spin
         !   populations only, so it is called with a spin difference
         !   of zero, as the Wigner functional is above, and with
         !   zeros for the two numbers that belong to the gradient of
         !   the spin difference: (1) the potential and (2) the energy
         !   for each electron at the total density, (3) the energy
         !   for each electron at the core density.
         !
         ! THE POTENTIAL OF THIS FUNCTIONAL IS NEVER FORMED AT A POINT.
         !   What pbe returns in place (1) is only the first part of
         !   it, f_rho: the derivative of the energy in a unit volume
         !   with respect to the density. The whole potential is
         !
         !!   v = f_rho - 2 div( f_sigma grad rho )
         !
         !   with f_sigma (energyByGradSq) the derivative with respect
         !   to the square of the gradient. The second part holds
         !   second derivatives of the density. But the fit needs v
         !   only multiplied by each Gaussian G and integrated, and in
         !   that integral the derivative can be moved from the
         !   density onto the Gaussian (integration by parts):
         !
         !!   integral of v G
         !!      = integral of [ f_rho G + 2 f_sigma (grad rho).(grad G) ]
         !
         !   The gradient of Gaussian i at point j is -2 alpha_i times
         !   rows 2 to 4 of exchRhoOp, so the second term is -4 f_sigma
         !   alpha_i times the gradient of the density dotted with
         !   those rows. That is the second line of the first
         !   accumulation below.
         !
         ! THE TWO SIDES ARE EQUAL AS INTEGRALS OVER ALL SPACE. The
         !   sums made here are not such integrals: the points and
         !   weights of the mesh are those of a least-squares fit, and
         !   the meshes of neighbouring sites lie over one another. So
         !   on these points the equality holds only approximately,
         !   and what is fitted differs a little from a fit of the
         !   potential's values (DESIGN 41.2 measures it). An energy
         !   has no such second part, and is accumulated as for every
         !   other functional.
         do j = 1, numRayPoints
            call pbe (exchCorrRho(1,j), 0.0_double, gradSqRho(j), &
                  & 0.0_double, 0.0_double, currentExchCorrPot(2), &
                  & currentExchCorrPot(1), unusedPotDown, &
                  & energyByGradSq, unusedByGradDot, unusedByGradSqSpin)
            ! The core density is given the square of its own
            !   gradient: the energy of the core alone depends on how
            !   the core density changes in space, and not on how the
            !   total density does.
            call pbe (exchCorrRhoCore(1,j), 0.0_double, &
                  & gradSqRhoCore(j), 0.0_double, 0.0_double, &
                  & currentExchCorrPot(3), unusedPotUp, unusedPotDown, &
                  & unusedByGradSq, unusedByGradDot, unusedByGradSqSpin)
            exchCorrIntegrals%potential(:,1) = &
                  & exchCorrIntegrals%potential(:,1) + &
                  & radialWeight(j) * (currentExchCorrPot(1) * &
                  & exchRhoOp(:potDim,j,1) &
                  & - 4.0_double * energyByGradSq * potAlphas(:potDim) * &
                  & (gradRho(1,j) * exchRhoOp(:potDim,j,2) &
                  & + gradRho(2,j) * exchRhoOp(:potDim,j,3) &
                  & + gradRho(3,j) * exchRhoOp(:potDim,j,4)))
            exchCorrIntegrals%energyTotal(:) = &
                  & exchCorrIntegrals%energyTotal(:) + &
                  & radialWeight(j) * currentExchCorrPot(2) * &
                  & exchRhoOp(:potDim,j,1)
            exchCorrIntegrals%energyCore(:) = &
                  & exchCorrIntegrals%energyCore(:) + &
                  & radialWeight(j) * currentExchCorrPot(3) * &
                  & exchRhoOp(:potDim,j,1)
         enddo
   endif

end subroutine evaluateFunctionalOnMesh

end subroutine makeExchCorrPot


end module O_SCFExchCorrPot
