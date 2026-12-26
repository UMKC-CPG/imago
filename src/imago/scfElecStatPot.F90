!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! THE ELECTROSTATIC POTENTIAL OF THE CELL.
!
! Every charge in the crystal, electronic and nuclear, produces an
!   electrostatic potential that every electron feels. In each iteration of
!   the self-consistent (SCF) cycle the electronic charge is new, so this
!   potential has to be made again. This module holds the two steps of
!   makeSCFPot (potentialUpdate.F90) that make it.
!
!!    makeElecStatPot   Step 3. Apply the electrostatic operators to the
!!                      fitted charges. This gives the potential in six
!!                      separate pieces.
!!    fitElecStatPot    Step 5. Combine the pieces and express the
!!                      potential that an electron feels as coefficients
!!                      of the potential's Gaussians.
!
! Between the two, step 4 (sumElecStatEnergy of O_SCFEnergy) forms the
!   electrostatic energy from the six pieces while they are still apart,
!   because the energy counts them differently. That is why the pieces are
!   made by one step and fitted by another.
!
! WHY SIX PIECES. The potential at a site is divided by where the charge
!   that produces it sits (at the SAME site, or at all the OTHER sites of
!   the crystal) and by what the charge is (the nuclei; the core
!   electrons; the valence electrons made neutral with their nucleus; and
!   the small "residual" charge by which a site departs from neutral). The
!   neutral parts are summed in real space, where they converge quickly
!   because a neutral site has no long-range field. The residual part is
!   summed in reciprocal space (an Ewald sum), where it converges quickly.
!
! WHERE THE NUMBERS COME FROM. The charges of this iteration are handed in
!   as an argument, and the potential is handed back in another, both in
!   the types of the module O_SCFData. The operators were computed once,
!   before the cycle began, and are read from the setup file; the handles
!   of those datasets, and what else does not change during the cycle,
!   each routine takes from the module that owns it with a "use" statement
!   at its head.
module O_SCFElecStatPot

   ! Import the precision of a real number.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Only the two steps are for the use of other modules.
   private
   public :: makeElecStatPot, fitElecStatPot

contains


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
!! Arguments (in):
!!    charges             Its members:
!!       valence          Valence charge.
!!       core             Core charge.
!!       neutral          Neutral charge.
!!       residualByTerm   Residual charge (by term).
!!       residualByType   Residual charge (by type).
!! Arguments (in and out):
!!    elecStat            Six members are allocated here and set (and are
!!                        released by fitElecStatPot):
!!       neutralOtherSites  From the neutral total charge of other sites.
!!       valenceSameSite    From the neutral valence charge of the same
!!                          site.
!!       coreSameSite       From the core charge of the same site.
!!       nucleiOtherSites   From the nuclei of other sites.
!!       nucleusSameSite    From the nucleus of the same site.
!!       residual           From the residual charge.
!! Work space in another module (O_ElectroStatics):
!!    nonLocalNeutQPot, localNeutQPot, nonLocalResidualQ   The three
!!                        operator matrices. They are allocated, read, used
!!                        and released here one after the other, so that no
!!                        two of them are ever in memory together.
!! Reads from other modules:
!!    potDim, numPotTypes, and the dataset handles of O_SCFElecStatHDF5.
subroutine makeElecStatPot (charges, elecStat)

   ! Import necessary modules.
   use HDF5
   use O_Potential, only: potDim
   use O_PotTypes, only: numPotTypes
   use O_ElectroStatics, only: nonLocalNeutQPot, localNeutQPot, &
         & nonLocalResidualQ
   use O_SCFElecStatHDF5, only: nonLocalNeutQPot_did, localNeutQPot_did, &
         & localNucQPot_did, nonLocalNucQPot_did, nonLocalResidualQ_did, &
         & pot, potPot, potTypesPot
   use O_SCFData, only: scfCharges, scfElecStatPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (in) :: charges
   type (scfElecStatPot), intent (inout) :: elecStat

   ! Define the loop index variables of this routine.
   integer :: i

   ! Define the other local variables of this routine.
   integer :: hdferr ! Status that each HDF5 read returns.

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


! STEP 5. Express the electrostatic potential as coefficients of the
!   potential's Gaussians.
!
! The six pieces of makeElecStatPot are integrals of the potential against
!   each Gaussian, not coefficients. They are combined into two sums (the
!   real-space pieces, and the reciprocal-space piece from the residual
!   charge) and each sum is turned into coefficients by solving with the
!   overlap matrix of the Gaussians: a least squares fit.
!
!! Arguments (in and out):
!!    elecStat            Its six pieces, from makeElecStatPot, are read
!!                        and then released: nothing reads them after the
!!                        fit. Two members are allocated here and set (and
!!                        are released by formOutputPot of makeSCFPot):
!!       fittedRealSpace  Fitted coefficients of the real-space pieces.
!!       fittedResidual   Fitted coefficients of the residual piece.
!! Reads from other modules:
!!    potAlphaOverlap     Overlap matrix of the potential's Gaussians.
!!    potDim
!! Work space (allocated and released here):
!!    fitWork             The two right-hand sides given to the linear
!!                        solver and, on return, its two solutions.
!!    tempOverlap         A copy of the overlap matrix (the solver destroys
!!                        the matrix it is given).
!
! After this step the electrostatic potential that an electron feels is
!   elecStat%fittedRealSpace + elecStat%fittedResidual.
subroutine fitElecStatPot (elecStat)

   ! Import necessary modules.
   use O_Potential, only: potDim
   use O_ElectroStatics, only: potAlphaOverlap
   use O_LAPACKDPOSVX
   use O_SCFData, only: scfElecStatPot

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfElecStatPot), intent (inout) :: elecStat

   ! Define the loop index variables of this routine.
   integer :: i

   ! Define the other local variables of this routine.
   integer :: info ! Status that the linear solver returns.
   real (kind=double), allocatable, dimension (:,:) :: fitWork ! The
         ! solver takes its right-hand sides side by side as the columns of
         ! one matrix and returns its solutions in the same columns.
   real (kind=double), allocatable, dimension (:,:) :: tempOverlap ! The
         ! copy of the overlap matrix that is given to the solver.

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
   allocate (tempOverlap (potDim,potDim))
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

   ! Give back the work matrices and the six pieces. The pieces have done
   !   their two jobs (the electrostatic energy and this fit) and no later
   !   step reads them.
   deallocate (fitWork)
   deallocate (tempOverlap)
   deallocate (elecStat%neutralOtherSites)
   deallocate (elecStat%valenceSameSite)
   deallocate (elecStat%coreSameSite)
   deallocate (elecStat%nucleiOtherSites)
   deallocate (elecStat%nucleusSameSite)
   deallocate (elecStat%residual)

end subroutine fitElecStatPot

end module O_SCFElecStatPot
