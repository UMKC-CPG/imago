!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! HOW FAR THE SELF-CONSISTENT CYCLE IS FROM ITS END.
!
! One iteration of the self-consistent (SCF) cycle starts from a potential
!   (the "used" potential) and ends with the potential that the resulting
!   electrons produce (the "output" potential). The calculation is
!   self-consistent when the two are the same. This module turns the
!   difference between them into one number, the measure of convergence,
!   and compares that number with the limit that the input sets.
!
! That number is not the only sign of an approach to self-consistency. As
!   the cycle settles, the total energy, the density of the electrons and
!   (in a spin polarized calculation) the magnetic moments stop changing
!   from one iteration to the next too, and not necessarily all at the
!   same iteration. The module therefore forms five further measures, each
!   the change of something since the previous iteration, and the input
!   gives a limit for each kind. A limit of zero means "report this
!   measure, but do not require anything of it".
!
! The module knows no physics and reads no file. It is handed lists of
!   numbers and hands numbers back, and it uses no other module of the
!   program but the one that defines the precision of a real number. That
!   is on purpose: it lets the measure be tested by itself (see
!   auxiliary/scfConvergenceTest.f90). The part of the work that does need
!   to know what a potential site is, and to read each site's mesh from the
!   setup file, stays with the caller (measureConvergence in
!   potentialUpdate.F90), which goes through the sites and hands each one's
!   mesh to this module.
!
! THE WORDS USED HERE.
!
!!   potChange      The output potential less the used potential, as the
!!                  coefficients of the potential's Gaussian functions: one
!!                  list of coefficients for each spin direction (each
!!                  "channel"). All zeros at self-consistency.
!!   mesh           The points in real space, around one potential site, at
!!                  which functions are looked at. Each point has a weight
!!                  (the volume of space that it stands for).
!!   mesh operator  A matrix, (number of coefficients) by (number of mesh
!!                  points). Column p holds the value of every Gaussian at
!!                  mesh point p, so that the sum over the coefficients of
!!                  (operator(:,p) times coefficients) is the value at
!!                  point p of the function that the coefficients stand for.
!
!!   valenceRho     The valence charge of this iteration, as coefficients
!!                  of the same Gaussians (both spins together).
!!   type           Sites that are equivalent share one "type"; a quantity
!!                  "of a type" is that of ONE site of the type.
!
! THE MEASURE OF THE POTENTIAL. For one site and one channel, with c the
!   coefficients of potChange, O the mesh operator, w the weights, and the
!   sums over p running over the mesh points in use at the site:
!
!!   d(p)       = sum over k of O(k,p) c(k)          potChange at point p
!!   siteChange = sqrt ( sum_p w(p) d(p)^2  /  sum_p w(p) )
!
!   which is the weighted root-mean-square of the change of the potential
!   over the site's mesh, in Hartree. The measure of the iteration is the
!   LARGEST siteChange over all sites and all channels. So it answers the
!   question "where in the cell is the potential still changing the most,
!   and by how much?"
!
! THE OTHER MEASURES. "Previous" means the iteration before, in the same
!   run of the program.
!
!!   energyChange      | total energy - previous total energy |    Hartree
!!   densityChange     The formula of the potential's measure, with c the
!!                     change of valenceRho since the previous iteration:
!!                     the largest root-mean-square change of the valence
!!                     density over a site's mesh.      electrons / Bohr^3
!!   siteChargeChange  The largest, over the types, of | charge of a type
!!                     - its previous charge |.                  electrons
!!   momentChange      | magnetic moment of the cell - previous |
!!   typeMomentChange  The largest, over the types, of | moment of a type
!!                     - its previous moment |.
!
!   Why two measures of the density. siteChargeChange is in electrons, a
!   unit one can picture, but it cannot see charge that moves about within
!   one site (from a tight Gaussian to a diffuse one, say) while the site's
!   total stays the same. densityChange looks at the density point by
!   point and does see it. That is why the limit of the density applies to
!   densityChange, and siteChargeChange is reported only.
!
!   The first iteration has no previous one. Each of these five measures is
!   then given the value notMeasured (-1), which no real measure can have
!   because each is an absolute value or the root of a sum of squares; and
!   a measure that was not made never passes a limit. In a calculation that
!   is not spin polarized the two measures of the moment are zero.
!
! HOW IT IS CALLED, once in every SCF iteration:
!
!!   call startMeasure (valenceRho)
!!   for each site:  call addSiteToMeasure (operator, weights, numPoints,
!!                                          potChange)
!!   call finishMeasure (totalEnergy, typeCharges, record [, typeMoments,
!!                       cellMoment])
!!   ... later ...   if (isConverged (record, limits)) then ...
!
!   and once when the cycle is over: call cleanUpSCFConvergence.
module O_SCFConvergence

   ! Import the precision of a real number. No other module is used.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access. Everything is hidden except what is named here.
   private
   public :: convergenceRecord, convergenceLimits
   public :: startMeasure, addSiteToMeasure, finishMeasure, isConverged
   public :: cleanUpSCFConvergence, notMeasured

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module derived types.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! What was measured in one SCF iteration. It is a derived type, and not
   !   a bare number, so that further measures can join those that exist
   !   without any call that passes the record having to change. Each
   !   measure is defined at the head of this file.
   type convergenceRecord
      real (kind=double) :: potentialChange ! The largest root-mean-square
            ! change of the potential over a site's mesh. Hartree.
      real (kind=double) :: energyChange ! Size of the change of the total
            ! energy since the previous iteration. Hartree.
      real (kind=double) :: densityChange ! The largest root-mean-square
            ! change of the valence density over a site's mesh since the
            ! previous iteration. Electrons per cubic Bohr.
      real (kind=double) :: siteChargeChange ! The largest change of the
            ! valence charge of a type since the previous iteration.
            ! Electrons. Reported only: it has no limit.
      real (kind=double) :: momentChange ! Size of the change of the cell's
            ! magnetic moment since the previous iteration. Zero in a
            ! calculation that is not spin polarized.
      real (kind=double) :: typeMomentChange ! The largest change of the
            ! magnetic moment of a type since the previous iteration. Zero
            ! in a calculation that is not spin polarized.
   end type convergenceRecord

   ! The limits that the measures are compared with. A measure passes when
   !   it is BELOW its limit. A limit of zero means that its measure is
   !   reported but that nothing is required of it.
   type convergenceLimits
      real (kind=double) :: potential ! For potentialChange. Hartree.
      real (kind=double) :: energy    ! For energyChange. Hartree.
      real (kind=double) :: density   ! For densityChange. Electrons per
            ! cubic Bohr.
      real (kind=double) :: spin      ! For momentChange and for
            ! typeMomentChange: both must be below it.
   end type convergenceLimits

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! The value given to a measure that could not be made because there was
   !   no previous iteration to compare with. No measure that was made can
   !   be negative.
   real (kind=double), parameter :: notMeasured = -1.0_double

   ! The largest siteChange met so far in the measurement that is under
   !   way, for the potential and for the valence density. startMeasure
   !   sets them to zero, each addSiteToMeasure may raise them, and
   !   finishMeasure hands them out. They carry nothing from one SCF
   !   iteration to the next.
   real (kind=double) :: largestPotentialChange = 0.0_double
   real (kind=double) :: largestDensityChange   = 0.0_double

   ! What is remembered from the previous SCF iteration, so that the next
   !   one has something to compare with. havePrevious is false until one
   !   iteration has been measured (and again after the clean-up); while it
   !   is false none of the others holds anything.
   logical :: havePrevious = .false.
   real (kind=double) :: previousEnergy     ! Total energy.
   real (kind=double) :: previousCellMoment ! Magnetic moment of the cell.
   real (kind=double), allocatable, dimension (:) :: previousRho ! Valence
         ! charge coefficients.
   real (kind=double), allocatable, dimension (:) :: previousTypeCharges
         ! Valence charge of one site of each type.
   real (kind=double), allocatable, dimension (:) :: previousTypeMoments
         ! Magnetic moment of one site of each type (spin polarized only).

   ! The change of the valence charge coefficients from the previous
   !   iteration to the one being measured. Formed by startMeasure, used by
   !   every addSiteToMeasure, released by finishMeasure. Not allocated
   !   while the first iteration is measured.
   real (kind=double), allocatable, dimension (:) :: rhoChange

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


! Begin the measurement of one SCF iteration: no site has been seen yet.
!   The change of the valence charge since the previous iteration is formed
!   here, once, because every site's mesh will need it; and the valence
!   charge of this iteration is then remembered for the next.
!
!! Arguments (in):
!!    valenceRho     (number of coefficients) The valence charge of this
!!                   iteration (see the head of this file).
subroutine startMeasure (valenceRho)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   real (kind=double), dimension (:), intent (in) :: valenceRho

   ! Initialize the value of the convergence delta that will be tested to see
   !   if the potentials have converged.
   largestPotentialChange = 0.0_double

   ! The same for the measure of the density.
   largestDensityChange = 0.0_double

   ! With a previous iteration to compare with, form the change of the
   !   valence charge. Without one, make the place where this iteration's
   !   charge will be remembered.
   if (havePrevious) then
      allocate (rhoChange (size (valenceRho)))
      rhoChange(:) = valenceRho(:) - previousRho(:)
   else
      allocate (previousRho (size (valenceRho)))
   endif

   ! Remember this iteration's valence charge. (The difference has been
   !   taken, so the previous one is no longer needed.)
   previousRho(:) = valenceRho(:)

end subroutine startMeasure


! Take one site into the measurement: form the change of the potential at
!   the points of the site's mesh, for each channel, and keep the site's
!   root-mean-square change if it is the largest met so far. Then, if there
!   was a previous iteration, do the same with the change of the valence
!   density.
!
!! Arguments (in):
!!    meshOperator   (number of coefficients, mesh points held) The mesh
!!                   operator of this site (see the head of this file).
!!    meshWeights    (mesh points held) The weight of each mesh point.
!!    numMeshPoints  The number of mesh points in use at this site. The
!!                   arrays are sized for the site with the most points, so
!!                   they may hold more places than this; places beyond it
!!                   hold nothing meaningful and are not looked at.
!!    potChange      (number of coefficients, channels) Output potential
!!                   less used potential.
subroutine addSiteToMeasure (meshOperator, meshWeights, numMeshPoints, &
      & potChange)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   real (kind=double), dimension (:,:), intent (in) :: meshOperator
   real (kind=double), dimension (:),   intent (in) :: meshWeights
   integer, intent (in) :: numMeshPoints
   real (kind=double), dimension (:,:), intent (in) :: potChange

   ! Define the local variables used in this subroutine.
   integer :: channel ! Loop index over the channels (spin directions).
   integer :: point   ! Loop index over the mesh points in use.
   real (kind=double) :: weightSum      ! Sum of the weights in use.
   real (kind=double) :: weightedSquare ! Sum of weight times change^2.
   real (kind=double) :: siteChange     ! Root-mean-square change here.
   real (kind=double), allocatable, dimension (:) :: meshChange ! The
         ! change of the potential at each mesh point in use: d(p).

   allocate (meshChange (numMeshPoints))

   ! Calculate the exchange-correlation rho matrix operator times the
   !   potential vector difference to get the difference in real space.
   do channel = 1, size (potChange, 2)
      do point = 1, numMeshPoints
         meshChange(point) = sum(meshOperator(:,point) * &
               & potChange(:,channel))
      enddo

      ! Determine the delta to be tested.
      weightSum      = sum (meshWeights(:numMeshPoints))
      weightedSquare = sum (meshWeights(:numMeshPoints) * &
            & meshChange(:numMeshPoints)**2)
      siteChange     = sqrt(weightedSquare / weightSum)
      largestPotentialChange = max (siteChange,largestPotentialChange)
   enddo

   ! The same arithmetic for the change of the valence density. The mesh
   !   operator turns coefficients of a charge into its density at the mesh
   !   points just as it turns coefficients of a potential into the
   !   potential there.
   if (havePrevious) then
      do point = 1, numMeshPoints
         meshChange(point) = sum(meshOperator(:,point) * rhoChange(:))
      enddo

      weightSum      = sum (meshWeights(:numMeshPoints))
      weightedSquare = sum (meshWeights(:numMeshPoints) * &
            & meshChange(:numMeshPoints)**2)
      siteChange     = sqrt(weightedSquare / weightSum)
      largestDensityChange = max (siteChange,largestDensityChange)
   endif

   deallocate (meshChange)

end subroutine addSiteToMeasure


! End the measurement of one SCF iteration: form the measures that compare
!   single numbers with the previous iteration's, hand out everything that
!   was found, and remember this iteration's numbers for the next.
!
!! Arguments (in):
!!    totalEnergy    The total energy of this iteration.
!!    typeCharges    (types) The valence charge of one site of each type.
!!    typeMoments    (types) OPTIONAL. The magnetic moment of one site of
!!                   each type.
!!    cellMoment     OPTIONAL. The magnetic moment of the cell.
!!                   The two optional arguments are given together, and
!!                   only in a spin polarized calculation. Without them the
!!                   two measures of the moment are zero.
!! Arguments (out):
!!    record         The measures of this iteration.
subroutine finishMeasure (totalEnergy, typeCharges, record, typeMoments, &
      & cellMoment)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   real (kind=double), intent (in) :: totalEnergy
   real (kind=double), dimension (:), intent (in) :: typeCharges
   type (convergenceRecord), intent (out) :: record
   real (kind=double), dimension (:), intent (in), optional :: typeMoments
   real (kind=double), intent (in), optional :: cellMoment

   ! Define the local variables used in this subroutine.
   logical :: spinPolarized ! True when the moments were handed in.

   spinPolarized = present (typeMoments) .and. present (cellMoment)

   ! The potential's measure needs no previous iteration.
   record%potentialChange = largestPotentialChange

   if (havePrevious) then

      ! Compare with what was remembered.
      record%energyChange     = abs (totalEnergy - previousEnergy)
      record%densityChange    = largestDensityChange
      record%siteChargeChange = maxval (abs (typeCharges(:) - &
            & previousTypeCharges(:)))
      if (spinPolarized) then
         record%momentChange     = abs (cellMoment - previousCellMoment)
         record%typeMomentChange = maxval (abs (typeMoments(:) - &
               & previousTypeMoments(:)))
      endif

      ! The change of the valence charge has served every site.
      deallocate (rhoChange)
   else

      ! This is the first iteration: there is nothing to compare with.
      record%energyChange     = notMeasured
      record%densityChange    = notMeasured
      record%siteChargeChange = notMeasured
      record%momentChange     = notMeasured
      record%typeMomentChange = notMeasured

      ! Make the places where this iteration's numbers will be remembered.
      allocate (previousTypeCharges (size (typeCharges)))
      if (spinPolarized) then
         allocate (previousTypeMoments (size (typeMoments)))
      endif
   endif

   ! Without spin polarization there is no moment that could change.
   if (.not. spinPolarized) then
      record%momentChange     = 0.0_double
      record%typeMomentChange = 0.0_double
   endif

   ! Remember this iteration's numbers for the next.
   previousEnergy         = totalEnergy
   previousTypeCharges(:) = typeCharges(:)
   if (spinPolarized) then
      previousCellMoment     = cellMoment
      previousTypeMoments(:) = typeMoments(:)
   endif
   havePrevious = .true.

end subroutine finishMeasure


! Say whether an iteration with these measures has converged: true when
!   every measure of which something is required is BELOW its limit.
!
! Nothing is required of a measure whose limit is zero. The limit of spin
!   holds both measures of the moment. The change of the site charges has
!   no limit (see the head of this file for why).
!
!! Arguments (in):
!!    record         The measures of the iteration, from finishMeasure.
!!    limits         The limits from the input.
function isConverged (record, limits)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this function.
   type (convergenceRecord), intent (in) :: record
   type (convergenceLimits), intent (in) :: limits

   ! Define the result of this function.
   logical :: isConverged

   isConverged = passes (record%potentialChange,  limits%potential) .and. &
               & passes (record%energyChange,     limits%energy)    .and. &
               & passes (record%densityChange,    limits%density)   .and. &
               & passes (record%momentChange,     limits%spin)      .and. &
               & passes (record%typeMomentChange, limits%spin)

end function isConverged


! Say whether one measure passes its limit.
!
!! Arguments (in):
!!    measure        One measure of a record.
!!    limit          The limit that belongs to it.
function passes (measure, limit)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this function.
   real (kind=double), intent (in) :: measure
   real (kind=double), intent (in) :: limit

   ! Define the result of this function.
   logical :: passes

   if (limit <= 0.0_double) then

      ! Nothing is required of this measure: it is reported only.
      passes = .true.
   elseif (measure < 0.0_double) then

      ! The measure could not be made (first iteration), so it cannot be
      !   said to have met a limit.
      passes = .false.
   else

      ! A measure exactly equal to the limit has not passed.
      passes = (measure < limit)
   endif

end function passes


! Forget the previous iteration, so that the next measurement is treated as
!   a first iteration, and release the memory that was kept for it. Guard
!   each deallocation because this may be called when no iteration was ever
!   measured.
subroutine cleanUpSCFConvergence

   ! Make sure that no funny variables are defined.
   implicit none

   if (allocated (previousRho))         deallocate (previousRho)
   if (allocated (previousTypeCharges)) deallocate (previousTypeCharges)
   if (allocated (previousTypeMoments)) deallocate (previousTypeMoments)
   if (allocated (rhoChange))           deallocate (rhoChange)

   havePrevious = .false.

end subroutine cleanUpSCFConvergence


end module O_SCFConvergence
