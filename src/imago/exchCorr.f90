!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_ExchangeCorrelation

   ! Import necessary modules.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Exchange Correlation mesh definition.
   integer :: printXCMesh ! 0 = Do not print the mesh; 1 = Print it.
   integer :: numSampleVectors ! How many vectors to use.
   real (kind=double), dimension (2) :: angSampleWeights ! This holds the
         !   weighting factor coefficients that are applied to the vectors.
         !   There are two weighting zones:  The region inside the covalent
         !   radius and the region outside the covalent radius (defined by the
         !   potential type definition).  Presently the default input uses the
         !   same factor for both regions and so the covalent radius has little
         !   meaning or use.  Testing should be applied though.
   real (kind=double), allocatable, dimension (:,:) :: angSampleVectors !
         !   The angular sample vectors are held here.  The first dimension
         !   holds the three space coordinates of the vectors, and the
         !   second dimension is the number of vectors.  Note that it is
         !   assumed that the vectors are already normalized to one in the
         !   input file and that no normalization will occur in the program.
   real (kind=double) :: rSampleIn  ! This is the radius that divides the
         !   inner range of a vector from the middle range of a vector.
   real (kind=double) :: rSampleOut ! This is the radius that divides the
         !   outer range of a vector from the middle range of a vector.
   real (kind=double) :: rSampleSpace ! This is the spacing of the sample
         !   points.

   real (kind=double), allocatable, dimension (:)     :: radialWeight
   real (kind=double), allocatable, dimension (:,:)   :: exchCorrOverlap
   real (kind=double), allocatable, dimension (:,:,:) :: exchRhoOp
   integer :: numRayPoints    ! Number of ray points for a specific potential
                              !   site.  Also used to determine the max.
   integer :: maxNumRayPoints ! Max number of ray points of all the potential
                              !   sites in the system.

   ! HOW THE MESH IS LAID OUT, AND BY WHOM (DESIGN 45, PSEUDOCODE 69).
   !   Around every potential site lies a set of sample points. They are
   !   arranged on rays: straight lines that leave the site along a fixed
   !   set of directions (angSampleVectors), each carrying a row of points
   !   that crowd together toward the site. Two rules define the mesh, and
   !   each is written in exactly one routine of this module:
   !
   !!   findRayLengths   How long each ray of a site is: it stops where the
   !!                    territory of a neighbouring atom begins, or at a
   !!                    largest radius.
   !!   layOutRay        Where the points lie on a ray of a given length,
   !!                    and what weight each has.
   !
   !   Three users call those two routines for one site at a time:
   !   getECMeshParameters, which only counts the points so that the setup
   !   file can be given its dimensions; makeECMeshAndOverlap, which places
   !   the points and sums the Gaussians on them; and the calculation of
   !   forces, which must lay out again the very mesh the energy was summed
   !   on (DESIGN 44.8). Because each user asks for what it needs when it
   !   needs it, this module keeps no ray length and no site position from
   !   one routine to the next: there is nothing to release afterwards and
   !   nothing that a second setup in the same program could find already
   !   allocated.

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


! Count the sample points of the exchange-correlation mesh (DESIGN 45,
!   PSEUDOCODE 69.5).
!
! The setup file holds, for every potential site, one number for each
!   potential Gaussian at each sample point of the site. Before that file
!   can be created its dimensions must be known, and so the largest number
!   of points that any one site has. This routine finds it
!   (maxNumRayPoints). It places no point and keeps nothing else: for each
!   site it asks for the lengths of the rays (findRayLengths) and for the
!   number of points on each (layOutRay), and adds them up.
!   makeECMeshAndOverlap, which runs next, asks the same two routines again
!   and then places the points.
!
! When the input asks for the mesh to be printed (PRINT_XC_MESH), this is
!   also the routine that writes it, to unit 200: the number of sites and
!   of directions, the position of every site, and then for each ray of
!   each site its direction and length, the radius of each further point
!   on it, and the word END.
!
! This routine is called by the root process alone (setupSCF of imago.F90).
!   Only the root creates the setup file and lays out the mesh, so no other
!   process has a use for the count.
subroutine getECMeshParameters

   ! Include the modules we need.
   use O_Kinds
   use O_Constants, only: dim3, smallThresh
   use O_PotSites, only: numPotSites, potSites
   use O_PotTypes, only: minPotAlpha, potTypes
   use O_TimeStamps

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the local loop control variables.
   integer :: i,j,k ! Loop variables.  loop1=i, nestedloop2=j ...

   ! Local boundary parameters to be assigned from the passed structures.
   real (kind=double) :: currentCovRadiusHalf

   ! The dividing planes that can end a ray of the current potential site
   !   (PSEUDOCODE 49.2).  A ray of a site must stop where the territory of
   !   another atom begins.  The territory of each periodic image of each
   !   site is marked off by a plane, and each plane is described here by
   !   the vector from the current site to the point of that plane nearest
   !   to the site.  The set is gathered once for a site (by gatherRayBounds,
   !   which findRayLengths calls) and then used for every ray of that site.
   !   This routine owns the two arrays and lends them to findRayLengths as
   !   work space, so that they are allocated once and not once a site.
   real (kind=double), allocatable, dimension (:,:) :: boundVectors ! The
         ! vector to each dividing plane.  Index 1 = x,y,z; index 2 = plane.
   real (kind=double), allocatable, dimension (:) :: boundDistSqrd ! The
         ! squared length of each of those vectors.

   ! What findRayLengths returns for the current potential site.
   real (kind=double), allocatable, dimension (:) :: rayLength ! The length
         ! of each ray of the site, one for each angular sample vector.
   integer, allocatable, dimension (:) :: rayEndPlane ! The dividing plane
         ! that ends each ray (0 = none). Not used by this routine.

   ! Local boundary parameters.
   real (kind=double) :: maxRadius
   real (kind=double) :: maxRadiusSqrd
   real (kind=double) :: minRadius
   real (kind=double) :: weightFactor ! The factor that the radial spacing
         ! of the points puts in every weight (see layOutRay). The weights
         ! are not wanted here, but layOutRay takes the factor all the same.

   ! Local variable counters or index reference numbers
   integer, dimension (2) :: currentPotType
   integer :: currentNumRayPoints
   integer :: numPointsOnRay   ! Number of points on the current ray.
   integer :: numOrdinaryOnRay ! The same without the closing point.

   ! The radius and weight of every point of one ray. Wanted only when the
   !   mesh is printed, and allocated then for one ray at a time.
   real (kind=double), allocatable, dimension (:) :: printRadius
   real (kind=double), allocatable, dimension (:) :: printWeight


   ! Start collecting the exchange correlation mesh point counts.
   call timeStampStart(5)


   ! Allocate space for the dividing planes of one potential site.  This is
   !   a first size only: gatherRayBounds makes the two arrays longer when a
   !   site turns out to need more.
   allocate(boundVectors (dim3,64))
   allocate(boundDistSqrd (64))

   ! Allocate space for the lengths of the rays of one potential site, and
   !   for the plane that ends each.
   allocate(rayLength   (numSampleVectors))
   allocate(rayEndPlane (numSampleVectors))

   ! In the event that someone wants the exchange correlation mesh printed
   !   for visualization, then this is where that starts.
   if (printXCMesh == 1) then
      write (200,*) numPotSites
      write (200,*) numSampleVectors

      ! Print the position of every potential site for plotting of the XC
      !   mesh.
      do i = 1, numPotSites
         write (200,*) potSites(i)%cartPos(:)
      enddo
   endif

   ! Initialize the current guess for the number of points needed for each ray.
   numRayPoints = 0

   ! Determine the maximum radius that any ray should extend.  Use the smallest
   !   (i.e. most broad) to define this external radius.  Note that all atoms
   !   are treated to initially have the same maximum radius.
   maxRadius = sqrt(rSampleOut/minPotAlpha)
   maxRadiusSqrd = maxRadius**2

   ! The factor that the radial spacing puts in the weight of every point
   !   (see layOutRay).
   weightFactor = (1.0_double - rSampleSpace) / sqrt(rSampleSpace)


   do i = 1, numPotSites

      ! Get the current potential type from the site number.
      currentPotType(1) = potSites(i)%potTypeAssn

      ! Determine if this potential site contributes to the exchange
      !   correlation potential.  If not, then skip this site.
      if (potTypes(currentPotType(1))%covalentRadius < smallThresh) cycle

      ! Store the current potential site's covalent radius divided by two.
      currentCovRadiusHalf = potTypes(currentPotType(1))%covalentRadius / &
            & 2.0_double

      ! Start an index counter for this potential site for the number of
      !   points for this site's mesh.
      currentNumRayPoints = 0

      ! Determine the minimum radius that any point should be located at for
      !   this potential site.  Use the largest alpha (i.e. the most narrow)
      !   to define this internal radius.
      minRadius = sqrt(rSampleIn / potTypes(currentPotType(1))%alphas&
            & (potTypes(currentPotType(1))%numAlphas))

      ! Find the length of every ray of site i. Each ray stops at the nearest
      !   of the planes that divide the territory of site i from that of a
      !   neighbouring atom, or at maxRadius if it meets none.
      call findRayLengths (i,maxRadius,maxRadiusSqrd,boundVectors,&
            & boundDistSqrd,rayLength,rayEndPlane)

      ! Begin a loop over each of the angular sample vectors at site i.
      do j = 1, numSampleVectors

         ! Count the points on this ray.
         call layOutRay (rayLength(j),minRadius,currentCovRadiusHalf,&
               & weightFactor,numPointsOnRay,numOrdinaryOnRay)

         ! Add them to the number of points for this site's mesh.
         currentNumRayPoints = currentNumRayPoints + numPointsOnRay

         ! If requested, print the ray. (For XCMesh)
         if (printXCMesh == 1) then

            ! The radii of the points are wanted now, so the ray is laid
            !   out a second time with room for them.
            allocate (printRadius(numPointsOnRay))
            allocate (printWeight(numPointsOnRay))
            call layOutRay (rayLength(j),minRadius,currentCovRadiusHalf,&
                  & weightFactor,numPointsOnRay,numOrdinaryOnRay,&
                  & printRadius,printWeight)

            ! Print the unit vector describing the current ray direction
            !   and the radius of that ray, which is also the radius of its
            !   first point.
            write (200,*) angSampleVectors(:,j), rayLength(j)

            ! Print the radius of each further point on the ray. The closing
            !   point, the one nearest the site, is not printed.
            do k = 2, numOrdinaryOnRay
               write (200,*) printRadius(k)
            enddo

            ! We are done with this ray and we print "END" to signify that.
            write (200,*) "END"

            deallocate (printRadius)
            deallocate (printWeight)
         endif
      enddo ! j, numSampleVectors

      ! Determine the maximum number of ray points required so far.  This will
      !   later determine the dimension of the exchange correlation mesh
      !   data structure.
      numRayPoints = max (currentNumRayPoints,numRayPoints)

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
   enddo ! i, numPotSites

   ! At this point, the numRayPoints is the maximum possible number of points
   !   for any ray and we can rename it for use as the dimension of the
   !   exchange correlation data structures.
   maxNumRayPoints = numRayPoints

   ! Deallocate everything this routine allocated. Nothing but the count
   !   (maxNumRayPoints) is kept.
   deallocate(boundVectors)
   deallocate(boundDistSqrd)
   deallocate(rayLength)
   deallocate(rayEndPlane)

   ! Log the date and time we end.
   call timeStampEnd(5)

end subroutine getECMeshParameters


! Find the length of every ray of one potential site, and the dividing plane
!   that ends each (DESIGN 45.2, PSEUDOCODE 69.3).
!
! A ray leaves the site along one of the fixed directions (angSampleVectors)
!   and must stop where the territory of another atom begins. Each
!   neighbouring atom, and each periodic image of one, marks off its
!   territory by a plane; gatherRayBounds collects those planes for the
!   site, each described by the vector b from the site to the nearest point
!   of the plane. A ray along the unit vector u meets the plane through the
!   point b, perpendicular to b, at the length
!
!!   |b|^2 / (b . u)
!
!   provided b . u is positive; otherwise the ray points away from the plane
!   and never meets it. The ray ends at the nearest such meeting, or at
!   maxRadius if every meeting is farther than that or there is none.
!
! This is the one statement of that rule. The count of the points
!   (getECMeshParameters), the placing of the points (makeECMeshAndOverlap)
!   and the calculation of forces all take the lengths of the rays from
!   here, so that they cannot disagree about where a ray ends.
!
!! Arguments (in):
!!    siteIndex       The potential site whose rays are wanted.
!!    maxRadius       The greatest length that any ray may have.
!!    maxRadiusSqrd   The square of it.
!! Arguments (work space, lent by the caller):
!!    boundVectors    The vector to each dividing plane of the site.
!!    boundDistSqrd   The squared length of each of those vectors.
!!                    gatherRayBounds fills the two arrays, and makes them
!!                    longer when a site needs more room than they have. On
!!                    return they hold the planes of this site, which is how
!!                    a caller can look up the plane that ended a ray.
!! Arguments (out):
!!    rayLength       The length of each ray, one for each direction.
!!    rayEndPlane     For each ray, the number (second index of
!!                    boundVectors) of the plane that ends it, or 0 for a
!!                    ray that reaches maxRadius. The force on the atoms
!!                    needs it: a ray changes length when the atom behind
!!                    that plane moves (DESIGN 44.4, part C). When two
!!                    planes meet a ray at exactly the same length the
!!                    first of them is named.
!! Arguments (work space, optional; give both or neither):
!!    boundSite       For each dividing plane, the potential site whose
!!                    image stands behind it.
!!    boundFraction   For each dividing plane, the fraction f of the way to
!!                    that image at which the plane lies.
!!                    Only the force on the atoms asks for these two: it
!!                    must know which atom moves a plane, and by how much
!!                    of its own movement. They are passed to
!!                    gatherRayBounds, which fills them (see there).
subroutine findRayLengths (siteIndex,maxRadius,maxRadiusSqrd,boundVectors,&
      & boundDistSqrd,rayLength,rayEndPlane,boundSite,boundFraction)

   ! Include the modules we need.
   use O_Kinds
   use O_Constants, only: smallThresh

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   integer, intent(in) :: siteIndex
   real (kind=double), intent(in) :: maxRadius
   real (kind=double), intent(in) :: maxRadiusSqrd
   real (kind=double), allocatable, dimension (:,:), intent(inout) :: &
         & boundVectors
   real (kind=double), allocatable, dimension (:), intent(inout) :: &
         & boundDistSqrd
   real (kind=double), dimension (:), intent(out) :: rayLength
   integer, dimension (:), intent(out) :: rayEndPlane
   integer, allocatable, dimension (:), intent(inout), optional :: boundSite
   real (kind=double), allocatable, dimension (:), intent(inout), optional :: &
         & boundFraction

   ! Define the local variables used in this subroutine.
   integer :: sampleVector ! Loop index over the directions of the rays.
   integer :: plane        ! Loop index over the dividing planes.
   integer :: numBounds    ! The number of dividing planes of this site.
   integer :: nearestPlane ! The plane that ends the current ray so far.
   real (kind=double) :: siteAngleDot ! This is the dot product of the vector
         ! to a dividing plane (see boundVectors) and the angular sample
         ! vector of the current loop iteration.
   real (kind=double) :: planeCrossing ! The length at which the current ray
         ! meets the current plane.
   real (kind=double) :: currentMaxRadius ! The length of the current ray as
         ! far as the planes looked at so far allow.

   ! Gather the dividing planes that can end a ray of this site: one for
   !   every periodic image of every potential site (the images of the site
   !   itself included) that is near enough to matter. A caller that asked
   !   whose plane each is has that recorded too. (gatherRayBounds checks
   !   that the two optional arrays came together; an optional argument
   !   that was not given may be passed on as it is.)
   call gatherRayBounds (siteIndex,maxRadius,maxRadiusSqrd,boundVectors,&
         & boundDistSqrd,numBounds,boundSite,boundFraction)

   ! Begin a loop over each of the angular sample vectors at this site.
   do sampleVector = 1, numSampleVectors

      ! Initialize the value for the maximum length of the current ray, and
      !   record that no plane has ended it yet.
      currentMaxRadius = maxRadius
      nearestPlane = 0

      ! Begin a loop over the dividing planes gathered for this site.
      do plane = 1, numBounds

         ! Get the dot product of the vector to this dividing plane and
         !   the current angular sample vector.  This is the projection
         !   of the vector to the plane on the direction of the ray.
         siteAngleDot = sum(boundVectors(:,plane) * &
               & angSampleVectors(:,sampleVector))

         ! If these two vectors are perpendicular, or the ray points
         !   away from the plane, then the ray never meets the plane and
         !   the plane does not help estimate the maximum ray length.
         if (siteAngleDot <= smallThresh) cycle

         ! Redetermine the value for the maximum length of the current
         !   ray.  A ray along the unit vector u meets the plane through
         !   the point b, perpendicular to b, at the length |b|^2/(b.u).
         planeCrossing = boundDistSqrd(plane)/siteAngleDot
         if (planeCrossing < currentMaxRadius) then
            currentMaxRadius = planeCrossing
            nearestPlane = plane
         endif
      enddo ! plane, numBounds

      ! Save the maximum radius obtained for this angular sample vector, and
      !   the plane that set it.
      rayLength(sampleVector)   = currentMaxRadius
      rayEndPlane(sampleVector) = nearestPlane
   enddo ! sampleVector, numSampleVectors

end subroutine findRayLengths


! Lay out the sample points of one ray: how many there are and, if the
!   caller wants them, how far each is from the site and what weight it has
!   (DESIGN 45.2 and 45.3, PSEUDOCODE 69.4).
!
! THE RULE. The first point is at the far end of the ray, at the distance
!   rayLength from the site. Each further point is nearer the site by the
!   constant factor rSampleSpace (0.8 in the usual input), so that the points
!   crowd together toward the nucleus, where the charge density changes most
!   quickly:
!
!!   rayLength,  rayLength * s,  rayLength * s^2,  ...       (s = rSampleSpace)
!
!   The row ends with the first point that lies inside minRadius, the radius
!   below which the sharpest Gaussian of the site has stopped changing. One
!   CLOSING POINT is then added, nearer the site still, which stands for all
!   the space between that last point and the nucleus.
!
! THE WEIGHTS. Points spaced by a constant factor stand each for a shell
!   whose thickness is proportional to its radius r, and the volume that a
!   direction sweeps out in such a shell is proportional to r^3. So the
!   weight of an ordinary point is
!
!!   (weight of the direction) * weightFactor * r^3
!!   weightFactor = (1 - s) / sqrt(s)
!
!   halved for the first point, which sits on the edge of the site's
!   territory and so stands for half a shell. The closing point, which
!   stands for a whole small sphere, has the weight
!
!!   (weight of the direction) * r'^3 / 3       r' = sqrt(s) * (last radius)
!
!   and is placed at 0.75 r'. The weight of the direction is
!   angSampleWeights, which may differ between two zones: (2) outside half
!   the covalent radius of the site and outside minRadius, (1) inside
!   either. The usual input gives both zones the same weight.
!
! THESE WEIGHTS ARE THOSE OF A FIT, NOT OF AN INTEGRAL. The mesh is used to
!   fit functions to the potential's Gaussians by least squares, and a
!   common factor in every weight cancels from such a fit. Nothing here
!   makes the weights add up to a volume.
!
! THREE DETAILS OF THE RULE THAT ARE EASY TO MISS, all kept as they have
!   always been because every stored energy depends on them:
!
!!   1. The weight of a point is formed BEFORE the zone of that point is
!!      tested. A point therefore takes the weight of the zone that the
!!      point outside it was found in.
!!   2. If the weight of the zone just entered is zero, the row ends at
!!      once, with no closing point.
!!   3. The radius of each point is reached by multiplying the one before
!!      it by rSampleSpace, once a step, and each weight is formed by the
!!      expressions below exactly as written. A different order of the same
!!      arithmetic would change the last bit of a weight, and with it the
!!      last digits of every energy the program has ever reported.
!
! This is the one statement of that rule (see findRayLengths for who uses
!   it). A caller that only wants to know the number of points leaves out
!   the two arrays.
!
!! Arguments (in):
!!    rayLength       The length of the ray, from findRayLengths.
!!    minRadius       The radius inside which the row of points ends:
!!                    sqrt(rSampleIn / largest exponent of the site's type).
!!    covRadiusHalf   Half the covalent radius of the site's type.
!!    weightFactor    (1 - rSampleSpace) / sqrt(rSampleSpace).
!! Arguments (out):
!!    numPoints       The number of points on the ray, the closing point
!!                    included.
!!    numOrdinary     The number of points before the closing point (equal
!!                    to numPoints when the row ended without one).
!! Arguments (out, optional; give both or neither):
!!    pointRadius     The distance of each point from the site, starting
!!                    with the outermost. For the closing point it is the
!!                    distance at which the point is placed, 0.75 r'.
!!    pointWeight     The weight of each point.
subroutine layOutRay (rayLength,minRadius,covRadiusHalf,weightFactor,&
      & numPoints,numOrdinary,pointRadius,pointWeight)

   ! Include the modules we need.
   use O_Kinds
   use O_Constants, only: smallThresh

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), intent(in) :: rayLength
   real (kind=double), intent(in) :: minRadius
   real (kind=double), intent(in) :: covRadiusHalf
   real (kind=double), intent(in) :: weightFactor
   integer, intent(out) :: numPoints
   integer, intent(out) :: numOrdinary
   real (kind=double), dimension (:), intent(out), optional :: pointRadius
   real (kind=double), dimension (:), intent(out), optional :: pointWeight

   ! Define the local variables used in this subroutine.
   logical :: wantPoints ! The caller gave the two arrays.
   integer :: weightingIndex ! Which of the two zone weights is in force.
   real (kind=double) :: currentPointRadius ! Radius of the point in hand.
   real (kind=double) :: endPointFactor ! A factor that reduces the weight of
         ! the first point treated (that is the point farthest from the
         ! potential site) by a factor of two.  After the first point is
         ! processed, this factor is changed to 1.0 so it has no later
         ! effect.
   real (kind=double) :: rSampleSpaceSqrt ! Square root of rSampleSpace.

   ! The two arrays are given together or not at all.
   wantPoints = present(pointRadius)
   if (present(pointWeight) .neqv. wantPoints) then
      stop "layOutRay: pointRadius and pointWeight are given together."
   endif

   rSampleSpaceSqrt = sqrt(rSampleSpace)

   ! Initialize the radius of the first sample point on this ray, the choice
   !   of weighting factor, the end point factor, and the count.
   currentPointRadius = rayLength
   weightingIndex = 2
   endPointFactor = 0.5_double
   numPoints = 0

   do while (.true.)

      ! Increment the number of points for this ray.
      numPoints = numPoints + 1

      ! Store the radius of this point and the weighting factor for it.
      if (wantPoints) then
         pointRadius(numPoints) = currentPointRadius
         pointWeight(numPoints) = angSampleWeights(weightingIndex) * &
               & weightFactor * endPointFactor * currentPointRadius**3
      endif

      ! Switch the value of the endPointFactor to 1.0 so it has no more
      !   effect on the weighting of points.
      endPointFactor = 1.0_double

      ! Determine the zone in which the current point exists.  If it is
      !   in the zone below either test parameter then the weighting
      !   factor is changed.
      if (currentPointRadius < covRadiusHalf .or. &
            & currentPointRadius < minRadius) weightingIndex = 1

      ! If the weighting factor for the current zone is too small then
      !   we exit the loop. The row has no closing point.
      if (angSampleWeights(weightingIndex) < smallThresh) then
         numOrdinary = numPoints
         exit
      endif

      ! If the radius is less than the minRadius then we record one
      !   more point, the closing point, and exit.
      if (currentPointRadius < minRadius) then

         numOrdinary = numPoints

         ! Increment the number of points for this ray.
         numPoints = numPoints + 1

         ! Update the position of the current point radius as usual,
         !   except with a slightly larger spacing due to the sqrt.
         currentPointRadius = currentPointRadius * rSampleSpaceSqrt

         ! Store the radius at which this point is placed (note the
         !   factor 0.75) and its weighting factor, which is formed in a
         !   bit different way than before and from the radius without
         !   the 0.75.
         if (wantPoints) then
            pointRadius(numPoints) = 0.75_double * currentPointRadius
            pointWeight(numPoints) = angSampleWeights(1) * &
                  & (currentPointRadius**3) / 3.0_double
         endif

         exit
      endif

      ! Multiply the radius by a spacing factor to reduce its distance.
      currentPointRadius = currentPointRadius * rSampleSpace
   enddo ! while true

end subroutine layOutRay


! Gather the dividing planes that can end a ray of one potential site
!   (DESIGN 23.4, PSEUDOCODE 49.4).
!
! A ray of sample points that leaves potential site i must stop where the
!   territory of another atom begins, or the two atoms would sample the same
!   region of space twice.  The boundary between site i and another atom at
!   the separation "sep" (from i to the other atom) is the plane that is
!   perpendicular to sep and that passes through the point f * sep, where
!   f = R_i / (R_i + R_k) and R is the covalent radius of each atom: the plane
!   is closer to the atom with the smaller radius, and half way between two
!   atoms of equal radius.  The vector f * sep, from site i to the nearest
!   point of the plane, is all that is needed to describe the plane.
!
! "Another atom" is every periodic image of every potential site.  The images
!   of site i itself are included, because in a crystal with one atom in the
!   cell the neighbours of that atom are its own images.
!
! The images are found pair by pair.  For sites i and k the separation is
!   first reduced to the shortest separation between any image of k and site
!   i (findLatticeVector), and the lattice points are then added to that one
!   at a time.  Because the reduction is made on the separation of the pair,
!   it does not matter which cell either atom is in: the nearest image of k
!   may be in a neighbouring cell and is found all the same.  (An earlier
!   form of this search reduced the position of each site on its own, and
!   then two neighbouring atoms on either side of half a cell edge could be
!   sent to opposite corners of the cell and lose each other.)
!
! Only the planes closer to site i than maxRadius are kept.  A ray meets a
!   plane at a length that is never less than the distance of the plane, and
!   no ray is longer than maxRadius, so a plane at maxRadius or beyond can
!   not end any ray.
!
! The list of lattice points (O_Lattice) is complete only inside a sphere of
!   squared radius negligLimitReal.  If a pair of sites needs lattice points
!   beyond that sphere the program stops with a message, since a neighbour
!   that is silently missed gives a wrong mesh and a wrong energy.  With the
!   usual input this can happen only for two types whose covalent radii are
!   very different (f far from one half).
!
! WHOSE PLANE EACH IS (optional). The mesh itself needs only the planes. The
!   force on the atoms needs more: when the atom behind a plane moves, the
!   plane moves by the fraction f of that movement, the rays it ends change
!   length, and the energy summed on the mesh changes (DESIGN 44.4, part
!   C). A caller that gives the two arrays boundSite and boundFraction
!   therefore receives, for each plane, the potential site whose image
!   stands behind it and the fraction f. The two arrays are given together
!   or not at all, and are made longer here together with the other two.
subroutine gatherRayBounds (siteIndex,maxRadius,maxRadiusSqrd,boundVectors,&
      & boundDistSqrd,numBounds,boundSite,boundFraction)

   ! Include the modules we need.
   use O_Kinds
   use O_Constants, only: dim3, smallThresh
   use O_Lattice, only: numCellsReal, cellSizesReal, cellDimsReal, &
         & negligLimitReal, findLatticeVector
   use O_PotSites, only: numPotSites, potSites
   use O_PotTypes, only: potTypes

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   integer, intent(in) :: siteIndex ! The potential site whose rays are to
         ! be bounded.
   real (kind=double), intent(in) :: maxRadius ! The greatest length that
         ! any ray may have.
   real (kind=double), intent(in) :: maxRadiusSqrd ! The square of it.
   real (kind=double), allocatable, dimension (:,:), intent(inout) :: &
         & boundVectors ! The vector from the site to the nearest point of
         ! each dividing plane.  Made longer here when it is full.
   real (kind=double), allocatable, dimension (:), intent(inout) :: &
         & boundDistSqrd ! The squared length of each of those vectors.
   integer, intent(out) :: numBounds ! The number of planes gathered.
   integer, allocatable, dimension (:), intent(inout), optional :: &
         & boundSite ! The potential site behind each plane.
   real (kind=double), allocatable, dimension (:), intent(inout), optional :: &
         & boundFraction ! The fraction f of each plane.

   ! Define the local variables used in this subroutine.
   logical :: wantOwners ! The caller gave boundSite and boundFraction.
   integer, allocatable, dimension (:) :: longerSite
   real (kind=double), allocatable, dimension (:) :: longerFraction
   integer :: otherSite   ! Loop index over all the potential sites.
   integer :: latticeCell ! Loop index over the list of lattice points.
   real (kind=double) :: siteCovRadius  ! Covalent radius of this site.
   real (kind=double) :: otherCovRadius ! Covalent radius of the other site.
   real (kind=double) :: covalentRadiusFactor ! The fraction f of the way
         ! from this site to the other one at which the plane lies.
   real (kind=double), dimension (dim3) :: potSiteSep ! Vector from this
         ! site to the other site, as the two are given in the input.
   real (kind=double), dimension (dim3) :: latticeVector ! The lattice
         ! point nearest to potSiteSep.
   real (kind=double), dimension (dim3) :: minSepVector ! The shortest
         ! vector from this site to any periodic image of the other site.
   real (kind=double) :: minSepMag ! The length of minSepVector.
   real (kind=double) :: maxLatticeRadiusSqrd ! Lattice points with a
         ! squared length above this can not give a plane within maxRadius.
   real (kind=double), dimension (dim3) :: candidate ! The vector to the
         ! plane of the image now being considered.
   real (kind=double) :: candidateDistSqrd ! Its squared length.
   real (kind=double), allocatable, dimension (:,:) :: longerVectors
   real (kind=double), allocatable, dimension (:)   :: longerDistSqrd

   ! The two optional arrays are given together or not at all.
   wantOwners = present(boundSite)
   if (present(boundFraction) .neqv. wantOwners) then
      stop "gatherRayBounds: boundSite and boundFraction are given together."
   endif

   ! No plane has been gathered yet.
   numBounds = 0

   ! Get the covalent radius of the site whose rays are being bounded.
   siteCovRadius = potTypes(potSites(siteIndex)%potTypeAssn)%covalentRadius

   ! Consider every potential site in the cell, the site itself included.
   do otherSite = 1, numPotSites

      ! Determine if the other site contributes to the exchange correlation
      !   potential.  If not, then it bounds nothing and is skipped.
      otherCovRadius = potTypes(potSites(otherSite)%potTypeAssn)%&
            & covalentRadius
      if (otherCovRadius < smallThresh) cycle

      ! Calculate the fraction of the way to the other site at which the
      !   dividing plane lies, from the covalent radius of each site.
      covalentRadiusFactor = siteCovRadius / (siteCovRadius + otherCovRadius)

      ! Find the shortest vector from this site to any periodic image of
      !   the other site: take the separation as given and remove from it
      !   the lattice point that is nearest to it.
      potSiteSep(:) = potSites(otherSite)%cartPos(:) - &
            & potSites(siteIndex)%cartPos(:)
      call findLatticeVector(potSiteSep,latticeVector)
      minSepVector(:) = potSiteSep(:) - latticeVector(:)
      minSepMag = sqrt(sum(minSepVector(:)**2))

      ! The image of the other site at the lattice point R gives a plane at
      !   the distance f * |minSepVector + R|.  That is less than maxRadius
      !   only if |R| is less than maxRadius / f + |minSepVector|.
      maxLatticeRadiusSqrd = (maxRadius / covalentRadiusFactor + &
            & minSepMag)**2

      ! The list of lattice points holds every point inside the sphere of
      !   squared radius negligLimitReal and can not be relied on beyond
      !   it.  Stop if this pair needs more than that.
      if (maxLatticeRadiusSqrd > negligLimitReal) then
         write (20,*) 'More lattice points are needed to bound the ', &
               & 'exchange-correlation mesh'
         write (20,*) 'of potential site ',siteIndex,' against site ', &
               & otherSite
         write (20,*) 'Squared distance needed    = ',maxLatticeRadiusSqrd
         write (20,*) 'Squared distance available = ',negligLimitReal
         write (20,*) 'The covalent radii of the two types are ', &
               & siteCovRadius,' and ',otherCovRadius
         stop
      endif

      ! Add each lattice point in turn to the shortest separation.  The
      !   list is in order of increasing length, so the loop is left at
      !   the first lattice point that is too long to matter.
      do latticeCell = 1, numCellsReal

         if (cellSizesReal(latticeCell) > maxLatticeRadiusSqrd) exit

         ! Get the vector from this site to the nearest point of the plane
         !   that divides it from this image of the other site.
         candidate(:) = covalentRadiusFactor * &
               & (minSepVector(:) + cellDimsReal(:,latticeCell))
         candidateDistSqrd = sum(candidate(:)**2)

         ! A plane at maxRadius or beyond can not end any ray.
         if (candidateDistSqrd >= maxRadiusSqrd) cycle

         ! A zero vector is the site itself (the other site is this site
         !   and the lattice point is the origin).  It is not a neighbour.
         if (candidateDistSqrd <= smallThresh) cycle

         ! Make the two arrays twice as long if they are full, keeping
         !   what they hold.
         if (numBounds == size(boundDistSqrd)) then
            allocate (longerVectors(dim3,2*numBounds))
            allocate (longerDistSqrd(2*numBounds))
            longerVectors(:,:numBounds) = boundVectors(:,:numBounds)
            longerDistSqrd(:numBounds)  = boundDistSqrd(:numBounds)
            call move_alloc (longerVectors,boundVectors)
            call move_alloc (longerDistSqrd,boundDistSqrd)
            if (wantOwners) then
               allocate (longerSite(2*numBounds))
               allocate (longerFraction(2*numBounds))
               longerSite(:numBounds)     = boundSite(:numBounds)
               longerFraction(:numBounds) = boundFraction(:numBounds)
               call move_alloc (longerSite,boundSite)
               call move_alloc (longerFraction,boundFraction)
            endif
         endif

         ! Record this plane, and whose it is if that was asked for.
         numBounds = numBounds + 1
         boundVectors(:,numBounds) = candidate(:)
         boundDistSqrd(numBounds)  = candidateDistSqrd
         if (wantOwners) then
            boundSite(numBounds)     = otherSite
            boundFraction(numBounds) = covalentRadiusFactor
         endif
      enddo ! latticeCell, numCellsReal
   enddo ! otherSite, numPotSites

end subroutine gatherRayBounds


subroutine makeECMeshAndOverlap

   ! Include the modules we need
   use O_Kinds
   use O_Constants, only: dim3, smallThresh
   use O_Lattice, only: logElecThresh, numCellsReal, cellSizesReal, &
         & cellDimsReal, findLatticeVector
   use O_PotSites, only: potSites, numPotSites
   use O_PotTypes, only: potTypes, maxNumPotAlphas, minPotAlpha
   use O_Potential, only: potDim, GGA
   use O_TimeStamps

   ! Import the necessary HDF modules
   use HDF5
   use O_SCFExchCorrHDF5, only: numPoints_did, numPoints, radialWeight_did, &
         & points, exchRhoOp_did, potPoints, exchCorrOverlap_did, potPot, &
         & exchCorrGroup_aid

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the local loop control variables.
   integer :: i,j,k,l,m,n ! Loop variables.  loop1=i, nestedloop2=j ...
   integer :: hdferr
   integer :: hdf5Status
   integer(hsize_t), dimension (1) :: attribIntDims ! Attribute dataspace dim

   ! Local boundary parameters to be assigned from the passed structures.
   real (kind=double) :: rSampleSpaceSqrt
   real (kind=double), allocatable, dimension (:) :: currentPotAlphas

   ! Local locational vectors and distance variables
   real (kind=double), dimension (dim3) :: latticeVector ! This vector points
         ! to the lattice point that is closest to the position vector of each
         ! potential site in the system cell.
   real (kind=double), dimension (dim3) :: currentPotLatticeSep ! This stores
         ! the above value for the current loop iteration.
   real (kind=double), dimension (dim3) :: currentAngleVector ! This vector
         ! is the current angular sample vector in the loop over sample vectors.
   real (kind=double), allocatable, dimension (:,:) :: exchangePointRadius !
         ! This is the stored radius vector from each potential site to each of
         ! its mesh points.  The dimensions will be dim3, maxNumRayPoints.
   real (kind=double), dimension (dim3) :: exchangePointSiteSep ! This
         ! holds a vector indicating the seperation between the current
         ! exchange point and the current potential site.
   real (kind=double), dimension (dim3) :: currentRayPoint ! This points to
         ! an exchange point on a ray for each iteration of the point, and ray
         ! loops.
   real (kind=double), dimension (dim3) :: latticeOffset ! This vector gives
         ! the relation between each potential site and each exchange point on
         ! a lattice.

   ! Local boundary parameters.
   real (kind=double) :: minRadius
   real (kind=double) :: maxRadius     ! The greatest length of any ray.
   real (kind=double) :: maxRadiusSqrd ! The square of it.

   ! The dividing planes of the current potential site, as work space lent
   !   to findRayLengths (see getECMeshParameters for what they are), and
   !   what that routine returns for the site.
   real (kind=double), allocatable, dimension (:,:) :: boundVectors
   real (kind=double), allocatable, dimension (:) :: boundDistSqrd
   real (kind=double), allocatable, dimension (:) :: rayLength ! The length
         ! of each ray of the site, one for each angular sample vector.
   integer, allocatable, dimension (:) :: rayEndPlane ! The dividing plane
         ! that ends each ray (0 = none). Not used by this routine.

   ! What layOutRay returns for the current ray.
   real (kind=double), allocatable, dimension (:) :: rayPointRadius ! The
         ! distance of each point of the ray from the potential site.
   real (kind=double), allocatable, dimension (:) :: rayPointWeight ! The
         ! weight of each point of the ray.
   integer :: numOrdinaryOnRay ! The number of points of the ray before its
         ! closing point. Not used by this routine.

   ! Local variable counters and indices
   integer :: currentNumRayPoints
   integer :: initPotAlphaIndex
   integer :: finPotAlphaIndex
   integer :: currentPotAlphaIndex
   integer :: currentNumPotAlphas
   integer, dimension (2) :: currentPotType


   ! Local factors and coefficients updated through loop iterations
   real (kind=double) :: covalentRadiusHalf
   real (kind=double) :: currentNegligLimit
   real (kind=double) :: weightFactor
   real (kind=double) :: latticeOffsetMagSqrd
   real (kind=double) :: currentNegligLimitPlus
   real (kind=double) :: radialmagnitude
   real (kind=double) :: currentAlphaMagnitude

   ! The three components of the vector from a potential site to a mesh
   !   point. They are what the first derivatives of a Gaussian centred on
   !   the site are built from (GGA only).
   real (kind=double) :: xdistance
   real (kind=double) :: ydistance
   real (kind=double) :: zdistance

   ! Value of one Gaussian of one site at one mesh point (GGA only).
   real (kind=double) :: gaussValue

   ! We need to know the size of the last dimension in the exchRhoOp matrix.
   !   This value is determined by whether or not we are doing an LDA (1) or a
   !   GGA (4) based calculation.
   integer :: numOpValues

   ! Start making the exchange correlation matrices and mesh points.
   call timeStampStart(7)

   ! Determine if this calculation has already been completed by a previous
   !   Imago execution.
   hdf5Status = 0
   attribIntDims(1) = 1
   call h5aread_f(exchCorrGroup_aid,H5T_NATIVE_INTEGER,hdf5Status,&
         & attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to read exch corr group status.'
   if (hdf5Status == 1) then
      write(20,*) "Exch corr group results already exist. Skipping."
      call timeStampEnd(7)
      call h5aclose_f(exchCorrGroup_aid,hdferr)
      if (hdferr /= 0) stop 'Failed to close exchCorrGroup attribute'
      return
   endif

   ! Initialize variables to avoid compiler warnings.
   xdistance = 0.0_double
   ydistance = 0.0_double
   zdistance = 0.0_double

   ! Pull variables out of the large data structures and assign local values
   !   to them.
   rSampleSpaceSqrt = sqrt(rSampleSpace)

   ! Allocate space for matrices that will be pointed to by global data
   !   structures later.
   allocate (radialWeight(maxNumRayPoints))

   ! When GGA=0 only space for the rho operator is allocated. When GGA=1 space
   !   is also allocated for what the three first derivatives of the rho
   !   operator are built from. (No second derivative is stored: a
   !   functional of the gradient is used in a form that needs none. See
   !   the comment on the four rows below.)
   if (GGA == 0) then ! Doing LDA
      numOpValues = 1
   else ! Doing GGA
      numOpValues = 4
   endif
   allocate (exchRhoOp(potDim,maxNumRayPoints,numOpValues))
   allocate (exchCorrOverlap(potDim,potDim))


   ! Allocate space for matrices and arrays that are used only locally
   allocate (currentPotAlphas (maxNumPotAlphas))
   allocate (exchangePointRadius(dim3,maxNumRayPoints))

   ! Allocate space for the dividing planes of one potential site (a first
   !   size only: gatherRayBounds makes the two arrays longer when a site
   !   needs more), for the lengths of the rays of one site, and for the
   !   points of one ray. maxNumRayPoints is the largest number of points
   !   of any one SITE, which no single ray can exceed.
   allocate (boundVectors (dim3,64))
   allocate (boundDistSqrd (64))
   allocate (rayLength   (numSampleVectors))
   allocate (rayEndPlane (numSampleVectors))
   allocate (rayPointRadius (maxNumRayPoints))
   allocate (rayPointWeight (maxNumRayPoints))

   ! Determine the maximum radius that any ray should extend.  Use the smallest
   !   (i.e. most broad) to define this external radius.  Note that all atoms
   !   are treated to initially have the same maximum radius.
   maxRadius = sqrt(rSampleOut/minPotAlpha)
   maxRadiusSqrd = maxRadius**2

   ! Initialize the exchCorrOverlap matrix to zero since it will later be
   !   created through cumulative summation.
   exchCorrOverlap(:,:) = 0.0_double

   ! Initialize other variables.
   currentNegligLimit  = 0.0_double
   currentNumPotAlphas = 0

   do i = 1, numPotSites

      ! Initialize the radialWeight to zero for each potential iteration.
      radialWeight(:) = 0.0_double

      ! Get the current potential type from the site number.
      currentPotType(1) = potSites(i)%potTypeAssn

      ! Determine if this potential site contributes to the exchange
      !   correlation potential.  If not, then skip this site.
      if (potTypes(currentPotType(1))%covalentRadius < smallThresh) cycle

      ! Store the value of half the current potential site's covalent radius.
      covalentRadiusHalf = potTypes(currentPotType(1))%covalentRadius / &
            & 2.0_double

      ! Initialize the exchange Rho Operator matrix for this potential site.
      exchRhoOp(:,:,:) = 0.0_double

      ! Initialize a counter to index the total number of points.  Note that
      !   this should work out to the same number that was calculated in the
      !   previous subroutine.  The previous subroutine just obtained this
      !   dimension variable for dynamic allocation, along with some other
      !   minor matrices.
      numRayPoints = 0

      ! Initialize the weighting factor
      weightFactor = (1.0_double - rSampleSpace) / rSampleSpaceSqrt

      ! Record the position of this potential site as seen from the lattice
      !   point nearest to it.  The sample points of the site are placed
      !   about that position.
      call findLatticeVector(potSites(i)%cartPos,latticeVector)
      currentPotLatticeSep(:) = potSites(i)%cartPos(:) - latticeVector(:)

      ! Determine the minimum radius that any point should be located at for
      !   this potential site.
      minRadius = sqrt(rSampleIn / potTypes(currentPotType(1))% &
            & alphas(potTypes(currentPotType(1))%numAlphas))

      ! Find the length of every ray of this site: each stops at the nearest
      !   of the planes that divide the territory of the site from that of a
      !   neighbouring atom, or at maxRadius if it meets none.
      call findRayLengths (i,maxRadius,maxRadiusSqrd,boundVectors,&
            & boundDistSqrd,rayLength,rayEndPlane)


      do j = 1, numSampleVectors

         ! Store the value of the current angular sample vector.
         currentAngleVector(:) = angSampleVectors(:,j)

         ! Lay out the points of this ray: the number of points ON THIS RAY,
         !   and the distance from the site and the weight of each. (The
         !   rule for them is in layOutRay.)
         call layOutRay (rayLength(j),minRadius,covalentRadiusHalf,&
               & weightFactor,currentNumRayPoints,numOrdinaryOnRay,&
               & rayPointRadius,rayPointWeight)

         ! Store the position of each point of the ray plus the exchange
         !   position constant, and its weighting factor, after the points
         !   of the rays already done for this site.
         do k = 1, currentNumRayPoints
            exchangePointRadius(:,numRayPoints+k) = rayPointRadius(k) * &
                  & currentAngleVector(:) + currentPotLatticeSep(:)
            radialWeight(numRayPoints+k) = rayPointWeight(k)
         enddo

         ! Increment the total number of ray points of this site.
         numRayPoints = numRayPoints + currentNumRayPoints


         ! Initiate a loop over the points for this ray.
         do k = numRayPoints - currentNumRayPoints + 1, numRayPoints

            ! Store the position vector of the current point on the current ray.
            currentRayPoint(:) = exchangePointRadius(:,k)

            ! Initialize two cumulative index counters on the range of potential
            !   alphas being considered out of all the potential alphas in the
            !   whole system.
            initPotAlphaIndex = 0
            finPotAlphaIndex  = 0

            do l = 1, numPotSites

               ! Get the current potential type from the site number.
               currentPotType(2) = potSites(l)%potTypeAssn

               ! Get the seperation vector from the current exchange point on
               !   the current ray to the current potential site.
               exchangePointSiteSep(:) = currentRayPoint(:) - &
                     & potSites(l)%cartPos(:)
!if ((k==1).and.(1==1)) then
!write(20,*) "ijkl=", i,j,k,l
!write(20,*) "ePSS=",exchangePointSiteSep(:)
!write(20,*) "cRP=",currentRayPoint(:)
!write(20,*) "l potSites(l)%Pos=",l,potSites(l)%cartPos(:)
!endif

               ! If this potential site is the first in a set of equivalent
               !   potential sites then we update certain parameters and
               !   indices.
               if (potSites(l)%firstPotType == 1) then

                  ! Store the number of potential alphas for this site
                  currentNumPotAlphas = potTypes(currentPotType(2))%numAlphas

                  ! Store local values for the current potential alphas.
                  currentPotAlphas(:currentNumPotAlphas) = &
                        & potTypes(currentPotType(2))%alphas(:&
                        & currentNumPotAlphas)

                  ! Determine the maximum radial distance beyond which values
                  !   are considered negligible.
                  currentNegligLimit = logElecThresh/currentPotAlphas(1)

                  ! Update the alpha indices
                  initPotAlphaIndex = finPotAlphaIndex
                  finPotAlphaIndex  = initPotAlphaIndex + currentNumPotAlphas
               endif

               ! Get the lattice point vector that is closest to the current
               !   exchangePointSiteSep vector.
               call findLatticeVector(exchangePointSiteSep,latticeVector)
!if ((k==1).and.(1==1)) then
!write(20,*) "lV=",latticeVector(:)
!endif

               ! Determine the vector which is the exchange point vector - 
               !   the position vector of the current potential site - 
               !   the lattice point vector for the point closest to the
               !   difference between the exhcange point vector and the
               !   potential site vector.  This is used to define the relation
               !   between the potential site and the exchange point over all
               !   the lattice sites in a later loop.
               latticeOffset(:) = exchangePointSiteSep(:) - latticeVector(:)
!if ((k==1).and.(l==1)) then
!write(20,*) "ijkl=", i,j,k,l
!write(20,*) "latOff=",latticeOffset(:)
!endif

               ! Get the square of the magnitude of the latticeOffset vector
               latticeOffsetMagSqrd = sum(latticeOffset(:)**2)

               ! Determine the distance beyond which a replicated lattice cell
               !   will not be considered.
               currentNegligLimitPlus = currentNegligLimit + &
                     & latticeOffsetMagSqrd + 2.0_double * &
                     & sqrt(currentNegligLimit * latticeOffsetMagSqrd)

               ! Begin a loop over all the replicated cells.
               do m = 1, numCellsReal

                  ! Once the cells are beyond the required range for this
                  !   potential site we exit the cell loop.
                  if (cellSizesReal(m) > currentNegligLimitPlus) exit

                  ! Determine the magnitude of the radial component.
                  radialMagnitude = sum((latticeOffset(:)-cellDimsReal(:,m))**2)
!if (k==1) then
!write(20,*) "ijklm=", i,j,k,l,m
!write(20,*) "rM,cNL=", radialMagnitude,currentNegligLimit
!write(20,*) "latOff=", latticeOffset(:)
!write(20,*) "cellDimReal=", cellDimsReal(:,m)
!endif

                  ! If this particular potential site is beyond the required
                  !   range then we cycle on this loop.
                  if (radialMagnitude > currentNegligLimit) cycle

                  ! These are the distances used when calculating the first
                  ! derivatives (xdistance,ydistance,zdistance) for the
                  ! exchange rho op value as a gaussian function: the
                  ! components of the vector from the site to the point.
                  if (GGA == 1) then
                     xdistance = latticeOffset(1)-cellDimsReal(1,m)
                     ydistance = latticeOffset(2)-cellDimsReal(2,m)
                     zdistance = latticeOffset(3)-cellDimsReal(3,m)
                  endif

                  do n = 1, currentNumPotAlphas

                     ! Determin the range magnitude for the current alpha
                     currentAlphaMagnitude = currentPotAlphas(n) * &
                           & radialMagnitude

                     ! If this range is beyond the negligability limit then
                     !   we exit this loop. and continue with the next cell.
                     if (currentAlphaMagnitude > logElecThresh) exit

                     ! Increment the index for which alpha we are dealing with
                     !   out of all alphas in the whole system
                     currentPotAlphaIndex = initPotAlphaIndex + n

                     ! Save the exchange rho op value for this point and alpha.
                     !   If we are doing a GGA calculation then we also need to
                     !   save what the first (x,y,z) derivatives are built
                     !   from.
                     if (GGA == 0) then
                        ! Save just this point.
                        exchRhoOp(currentPotAlphaIndex,k,1) = &
                              & exchRhoOp(currentPotAlphaIndex,k,1) + &
                              & exp(-currentAlphaMagnitude)
                     else
                        ! WHAT THE FOUR ROWS HOLD. Each row is a plain sum,
                        !   over the sites of this potential type and their
                        !   periodic images, of the Gaussian exp(-alpha d^2)
                        !   alone or times one component of d, the vector
                        !   from the site to the mesh point:
                        !
                        !!   row 1          the Gaussian itself
                        !!   rows 2 to 4    times d_x, d_y, d_z
                        !
                        ! NO EXPONENT IS IN THE ROWS. The first derivatives
                        !   of a Gaussian are
                        !
                        !!   d/dx       exp(-alpha d^2)
                        !!      = -2 alpha d_x exp(-alpha d^2)
                        !
                        !   so the gradient of the Gaussian at the point is
                        !   -2 alpha times rows 2 to 4. The factor is
                        !   applied where the rows are used, in
                        !   scfExchCorrPot.F90, which has the exponent of
                        !   every Gaussian (potAlphas).
                        !
                        ! THE ROWS ARE USED TWICE THERE. Multiplied by the
                        !   charge coefficients and summed over the
                        !   Gaussians, they give the gradient of a density
                        !   at the point (formMeshDensities). Taken one
                        !   Gaussian at a time, they give the gradient of
                        !   that Gaussian, which the fit of the potential
                        !   of a functional of the gradient needs
                        !   (evaluateFunctionalOnMesh).
                        !
                        ! NO SECOND DERIVATIVE IS STORED. The potential of
                        !   such a functional contains second derivatives
                        !   of the density, but the fit is made in a form
                        !   that moves one derivative onto the Gaussian
                        !   being fitted with, so that none is needed (see
                        !   the head of ../xcFunctionals.f90).
                        gaussValue = exp(-currentAlphaMagnitude)
                        exchRhoOp(currentPotAlphaIndex,k,1) = &
                              & exchRhoOp(currentPotAlphaIndex,k,1) + &
                              & gaussValue
                        exchRhoOp(currentPotAlphaIndex,k,2) = &
                              & exchRhoOp(currentPotAlphaIndex,k,2) + &
                              & xdistance * gaussValue
                        exchRhoOp(currentPotAlphaIndex,k,3) = &
                              & exchRhoOp(currentPotAlphaIndex,k,3) + &
                              & ydistance * gaussValue
                        exchRhoOp(currentPotAlphaIndex,k,4) = &
                              & exchRhoOp(currentPotAlphaIndex,k,4) + &
                              & zdistance * gaussValue
                     endif
                  enddo ! n, currentNumPotAlphas
               enddo ! m, numCellsReal
            enddo ! l, numPotSites
         enddo ! k, numRayPoints - currentNumRayPoints + 1, numRayPoints
      enddo ! j, numSampleVectors


      ! Accumulate values in the exchange correlation overlap matrix here
      do j = 1, numRayPoints
         do k = 1, potDim
            exchCorrOverlap(1:k,k) = exchCorrOverlap(1:k,k) + &
            exchRhoOp(k,j,1) * exchRhoOp(1:k,j,1) * radialWeight(j)
         enddo
      enddo


      ! Save values calculated from this potential site loop.

      ! Write the values for the radialWeight and exchRhoOp in HDF5 format.
      call h5dwrite_f(numPoints_did(i),H5T_NATIVE_INTEGER, &
            & numRayPoints,numPoints,hdferr)
      if (hdferr /= 0) stop 'Failed to write num ray points'
      call h5dwrite_f(radialWeight_did(i),H5T_NATIVE_DOUBLE, &
            & radialWeight(:),points,hdferr)
      if (hdferr /= 0) stop 'Failed to write radial weights'
      call h5dwrite_f(exchRhoOp_did(i),H5T_NATIVE_DOUBLE, &
            & exchRhoOp(:,:,:),potPoints,hdferr)
      if (hdferr /= 0) stop 'Failed to write exchange rho operator'


      ! Record the progress so far.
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

   ! Save to disk the overlap that was accumulated through each loop

   ! Write the exchCorrOverlap to disk in HDF5 format.
   call h5dwrite_f(exchCorrOverlap_did,H5T_NATIVE_DOUBLE, &
         & exchCorrOverlap(:,:),potPot,hdferr)
   if (hdferr /= 0) stop 'Failed to write exch corr overlap'

   ! Record that the calculation is complete.
   call h5awrite_f(exchCorrGroup_aid,H5T_NATIVE_INTEGER,1,&
         & attribIntDims,hdferr)
   if (hdferr /= 0) stop 'Failed to record exchCorrGroup success'
   call h5aclose_f(exchCorrGroup_aid,hdferr)
   if (hdferr /= 0) stop 'Failed to close exchCorrGroup attribute'


   ! Deallocate space for matrices and arrays that are used only locally.
   deallocate (currentPotAlphas)
   deallocate (exchangePointRadius)
   deallocate (boundVectors)
   deallocate (boundDistSqrd)
   deallocate (rayLength)
   deallocate (rayEndPlane)
   deallocate (rayPointRadius)
   deallocate (rayPointWeight)
   deallocate (radialWeight)
   deallocate (exchRhoOp)
   deallocate (exchCorrOverlap)

   ! Log the date and time we end.
   call timeStampEnd(7)

end subroutine makeECMeshAndOverlap


! The force on the atoms from the mesh on which the exchange-correlation
!   energy is summed (DESIGN 44.4, parts B and C; 44.7 to 44.9; PSEUDOCODE
!   72.4).
!
! HOW THE ENERGY DEPENDS ON THE MESH. The exchange-correlation energy of
!   each electron, eps, is a function of the density at a point. The
!   program evaluates it at the points of the mesh and FITS it to the
!   potential's Gaussians g_k by least squares. With w_p the weight of
!   point p, the fit of eps at the charge X (the total charge, or the core
!   charge alone) is the list of coefficients
!
!!     e_X = M^-1 b_X       M(k,k') = sum_p w_p g_k(p) g_k'(p)
!!                          b_X(k)  = sum_p w_p eps_X(p) g_k(p)
!
!   and the energy is  q_tot . S . e_tot - q_core . S . e_core,  with q the
!   charge coefficients and S the exact overlap of the Gaussians. The
!   points ride on the atoms and so do the Gaussians, so when an atom
!   moves, M and b change. This routine computes what that does to the
!   energy, with the charges q held fixed. (The change of S is a part of
!   its own, computed with the electrostatics: PSEUDOCODE 71.)
!
! THE SECOND LIST OF COEFFICIENTS. Define  lambda_X = M^-1 S q_X.  Then the
!   energy of charge X is lambda_X . b_X, and a small change gives
!   lambda_X . db_X - lambda_X . dM . e_X.  Written point by point, with
!
!!     Lam_X(p) = sum_k lambda_X(k) g_k(p)   the second list as a function
!!     Fit_X(p) = sum_k e_X(k) g_k(p)        the fit of eps as a function
!!     res_X(p) = eps_X(p) - Fit_X(p)        what the fit misses at p
!
!   the change is a sum over the points of two things:
!
!!     (change of w_p) * Lam_X(p) res_X(p)
!!     w_p * sum_k (change of g_k(p)) *
!!           [ res_X(p) lambda_X(k)
!!             + Lam_X(p) ( eps'_X(p) q_X(k) - e_X(k) ) ]
!
!   where eps' is the slope of eps with the density. If the mesh
!   integrated exactly, M would equal S, lambda would equal q, and res
!   would vanish: these terms measure how far the mesh is from that.
!
! PART B: THE GAUSSIANS MOVE RELATIVE TO THE POINTS. A point belongs to one
!   site, i, and moves with it. A Gaussian centred on another site, l,
!   changes its value at the point when either site moves, by equal and
!   opposite amounts. So each such Gaussian adds to the derivative for
!   site l and takes the same from site i. Gaussians of the point's own
!   site move with the point and add nothing here.
!
! PART C: THE RAYS CHANGE LENGTH. A ray of site i that ends at the dividing
!   plane of a neighbouring atom n grows or shrinks when n or i moves (see
!   findRayLengths: the length is |b|^2 / (b . u)). Every point of the ray
!   lies at a fixed fraction of the length, so it slides along the ray,
!   which changes every Gaussian there, including those of site i itself;
!   and every weight is proportional to the cube of the length. Both
!   effects are gathered for the ray into one number, the slope of the
!   energy with the length of the ray, and that is multiplied by the slope
!   of the length with the position of atom n.
!
! A FUNCTIONAL OF THE GRADIENT (DESIGN 44.9) makes eps depend also on the
!   square of the gradient of the density. The gradient of a Gaussian at
!   the point changes when its centre moves, through the second
!   derivatives of the Gaussian, and that adds one term to part B.
!
! A DENSITY THAT WAS CUT OFF. The fitted density can dip below zero where
!   the true density is tiny, and the cycle sets it to zero there. A small
!   move leaves it at zero, so the slopes of eps are taken as zero at such
!   a point. Its res and Lam still enter.
!
! CHECKS MADE IN EVERY RUN (DESIGN 44.8). The derivative is right only if
!   it is taken on the very mesh the energy was summed on. So the routine
!   lays the mesh out again by the two rules of this module, and compares
!   with what the setup stored: the number of points and every weight of
!   each site, and at every point the value of every Gaussian that its own
!   walk over the sites adds up. After the pass it also checks that the
!   fitted list e_tot it was handed is the fit on this mesh. It stops the
!   run, naming the place, if any of these fails.
!
! WHAT IT RETURNS BESIDES. The pass also forms the fit of the
!   exchange-correlation potential at the CORE density (xcPotCore). The
!   cycle never makes that list; the other form of the exchange-correlation
!   force needs it, and it costs nothing extra here.
!
! Two charges are carried throughout, the total (index 1, sign +1) and the
!   core (index 2, sign -1), as the energy holds them. The arrays that
!   exist once for each charge have a last index for the spin direction
!   too. It has the extent one: the force is not yet coded for a spin
!   polarized calculation (DESIGN 44.10), and the index is there so that
!   adding it later changes no array.
!
! The routine runs on the root process alone, as the layout of the mesh in
!   the setup does. Its cost is about that of laying the mesh out once.
!
!! Arguments (in):
!!    chargeTotal, chargeCore       The fitted total and core charges.
!!    xcEnergyTotal, xcEnergyCore   The fit of eps at each (e_tot, e_core).
!! Arguments (inout):
!!    forceMesh       ADDED TO: the force of parts B and C on each
!!                    potential site. Indices: (x y z, site).
!! Arguments (out):
!!    xcPotCore       The fit of the exchange-correlation potential at the
!!                    core density.
subroutine exchCorrMeshForce (chargeTotal, chargeCore, xcEnergyTotal, &
      & xcEnergyCore, forceMesh, xcPotCore)

   ! Include the modules we need.
   use HDF5
   use O_Kinds
   use O_Constants, only: dim3, smallThresh
   use O_Lattice, only: logElecThresh, numCellsReal, cellSizesReal, &
         & cellDimsReal, findLatticeVector
   use O_PotSites, only: potSites, numPotSites
   use O_PotTypes, only: potTypes, maxNumPotAlphas, minPotAlpha
   use O_Potential, only: potDim, GGA, potAlphas, xcFunctional
   use O_SCFExchCorrHDF5, only: numPoints_did, numPoints, radialWeight_did, &
         & points, exchRhoOp_did, potPoints, exchCorrOverlap_did, potPot
   use O_SCFElecStatHDF5, only: potAlphaOverlap_did
   use O_XCFunctionals, only: evaluateFunctional, functionalUsesGradient
   use O_LAPACKDPOSVX, only: solveDPOSVX
   use O_MPI, only: stopMPI

   ! Make certain that no implicit variables are accidently declared.
   implicit none

   ! Define the dummy variables passed to this subroutine.
   real (kind=double), dimension (:), intent(in) :: chargeTotal
   real (kind=double), dimension (:), intent(in) :: chargeCore
   real (kind=double), dimension (:), intent(in) :: xcEnergyTotal
   real (kind=double), dimension (:), intent(in) :: xcEnergyCore
   real (kind=double), dimension (:,:), intent(inout) :: forceMesh
   real (kind=double), dimension (:), intent(out) :: xcPotCore

   ! The two charges, and the one spin direction (see the head comment).
   integer, parameter :: numCharges = 2  ! 1 = total, 2 = core.
   integer, parameter :: numSpinHere = 1 ! Extent of the spin index.
   real (kind=double), dimension (numCharges), parameter :: &
         & chargeSign = [1.0_double, -1.0_double] ! How each enters the
         ! energy: the total is added and the core is taken away.

   ! How closely the mesh laid out here must agree with the stored one, as
   !   a fraction of the stored number; and how closely the fitted list
   !   must be the fit on this mesh, as a fraction of the largest mesh sum.
   real (kind=double), parameter :: meshTolerance = 1.0e-12_double
   real (kind=double), parameter :: fitTolerance  = 1.0e-8_double

   ! Define the local loop control variables.
   integer :: i ! The potential site whose mesh is in hand.
   integer :: j ! A direction (a ray) of that site.
   integer :: p ! A point of that site's mesh.
   integer :: l ! A potential site whose Gaussians are summed at a point.
   integer :: m ! A cell (lattice vector); or a point along one ray.
   integer :: n ! A Gaussian of the type of site l.
   integer :: k ! A potential Gaussian among all of the system (a "term").
   integer :: x ! Which charge: 1 = total, 2 = core.
   integer :: h ! Spin direction (one only).
   integer :: hdferr ! Status that each HDF5 read returns.
   integer :: info   ! Status that the linear solver returns.

   ! Settings.
   logical :: usesGradient ! The functional wants the gradient of the density.
   integer :: numOpValues  ! Values stored for each Gaussian at each point:
         ! 1, or 4 when the three gradient rows are there too.
   real (kind=double) :: maxRadius     ! The greatest length of any ray.
   real (kind=double) :: maxRadiusSqrd ! The square of it.
   real (kind=double) :: minRadius     ! Where the row of points ends.
   real (kind=double) :: covalentRadiusHalf
   real (kind=double) :: weightFactor  ! See layOutRay.

   ! The charges and the fitted lists gathered by charge, so that a loop
   !   over the two charges can index them: (term, charge).
   real (kind=double), allocatable, dimension (:,:) :: charge
   real (kind=double), allocatable, dimension (:,:) :: fittedEnergy

   ! The two overlaps and the second list of coefficients.
   real (kind=double), allocatable, dimension (:,:) :: exactOverlap ! S.
   real (kind=double), allocatable, dimension (:,:) :: meshOverlap  ! M.
   real (kind=double), allocatable, dimension (:,:,:) :: lambda ! M^-1 S q:
         ! (term, charge, spin).
   real (kind=double), allocatable, dimension (:,:) :: rightSides ! Work
         ! space of the solves.

   ! The mesh of one site as it is laid out again here.
   real (kind=double), dimension (dim3) :: latticeVector
   real (kind=double), dimension (dim3) :: siteOrigin ! The site as seen
         ! from the lattice point nearest to it.
   real (kind=double), allocatable, dimension (:,:) :: boundVectors
   real (kind=double), allocatable, dimension (:) :: boundDistSqrd
   integer, allocatable, dimension (:) :: boundSite ! The site behind
         ! each dividing plane.
   real (kind=double), allocatable, dimension (:) :: boundFraction ! The
         ! fraction f of each dividing plane.
   real (kind=double), allocatable, dimension (:) :: rayLength
   integer, allocatable, dimension (:) :: rayEndPlane
   real (kind=double), allocatable, dimension (:) :: rayPointRadius
   real (kind=double), allocatable, dimension (:) :: rayPointWeight
   integer :: numOnRay    ! Points of the ray in hand.
   integer :: numOrdinary ! Those before its closing point (not used).
   integer :: numSitePoints ! Points of the site laid out so far.
   integer, allocatable, dimension (:) :: firstPointOfRay
   integer, allocatable, dimension (:) :: lastPointOfRay
   real (kind=double), allocatable, dimension (:,:) :: pointPosition ! The
         ! position of each point: (x y z, point).
   real (kind=double), allocatable, dimension (:) :: laidOutWeight ! The
         ! weight of each point as laid out here.
   real (kind=double), allocatable, dimension (:) :: lengthFraction ! The
         ! distance of each point from its site as a fraction of the length
         ! of its ray.

   ! The mesh of one site as the setup stored it.
   integer :: numStoredPoints
   real (kind=double), allocatable, dimension (:) :: storedWeight
   real (kind=double), allocatable, dimension (:,:,:) :: storedGaussians
         ! (term, point, 1): the Gaussian of the term summed over the sites
         ! of its type and their images. (term, point, 2:4), when stored:
         ! the same sum with each Gaussian times the x, y, z components of
         ! the vector from its centre to the point.

   ! The functions at each point of one site: (point, charge, spin).
   real (kind=double), allocatable, dimension (:,:,:) :: rho ! The density,
         ! set to zero where the fit made it negative.
   logical, allocatable, dimension (:,:,:) :: rhoWasCut ! Where that was.
   real (kind=double), allocatable, dimension (:,:,:) :: lambdaAtPoint ! Lam.
   real (kind=double), allocatable, dimension (:,:,:) :: fitAtPoint ! Fit.
   real (kind=double), allocatable, dimension (:,:,:) :: fitResidual ! res.
   real (kind=double), allocatable, dimension (:,:,:) :: meshEnergy ! eps.
   real (kind=double), allocatable, dimension (:,:,:) :: meshPotUp ! The
         ! potential that the functional returns: d(rho eps)/d(rho).
   real (kind=double), allocatable, dimension (:,:,:) :: energyByGradSq
         ! The functional's d(rho eps)/d(gradient squared).
   real (kind=double), allocatable, dimension (:,:,:) :: epsByRho ! The
         ! slope of eps with the density.
   real (kind=double), allocatable, dimension (:,:,:) :: epsByGradSq ! The
         ! slope of eps with the square of the gradient.
   real (kind=double), allocatable, dimension (:,:,:) :: gradSq ! The
         ! gradient of the density dotted with itself.
   real (kind=double), allocatable, dimension (:,:,:,:) :: gradRho ! The
         ! gradient of the density: (x y z, point, charge, spin).
   real (kind=double), allocatable, dimension (:) :: meshZeros ! Zeros at
         ! every point, for what the functional is told about the spin.
   real (kind=double), allocatable, dimension (:) :: meshUnused1 ! Answers
   real (kind=double), allocatable, dimension (:) :: meshUnused2 ! of the
   real (kind=double), allocatable, dimension (:) :: meshUnused3 ! functional
         ! that are not used here (the potential of the other spin, and the
         ! two derivatives that belong to the spin difference).

   ! What each term carries at each point (the square bracket of the head
   !   comment, times the weight, summed over the charges): (term, point).
   real (kind=double), allocatable, dimension (:,:) :: termAtPoint

   ! The mesh sums that ride on the pass.
   real (kind=double), allocatable, dimension (:) :: meshSumEnergyTotal
         ! Of eps at the total density against each Gaussian (b_tot).
   real (kind=double), allocatable, dimension (:) :: meshSumPotCore ! Of
         ! the potential at the core density against each Gaussian.
   real (kind=double), allocatable, dimension (:) :: fitTimesOverlap ! M
         ! times the fitted list handed in, to hold against b_tot.

   ! The walk that sums the Gaussians at a point (as makeECMeshAndOverlap).
   integer :: typeOfL ! The potential type of site l.
   integer :: initPotAlphaIndex ! Terms before the first Gaussian of the
         ! type of site l.
   integer :: finPotAlphaIndex  ! The last term of that type.
   integer :: currentNumPotAlphas
   real (kind=double), allocatable, dimension (:) :: currentPotAlphas
   real (kind=double) :: currentNegligLimit ! Squared distance beyond which
         ! even the broadest Gaussian of the type is negligible.
   real (kind=double) :: currentNegligLimitPlus ! Squared length of a
         ! lattice vector beyond which no image can be that near.
   real (kind=double), dimension (dim3) :: pointSiteSep ! Point less site l.
   real (kind=double), dimension (dim3) :: latticeOffset ! The same at the
         ! nearest image of site l.
   real (kind=double) :: latticeOffsetMagSqrd
   real (kind=double), dimension (dim3) :: centreToPoint ! The vector d
         ! from the centre of a Gaussian to the point.
   real (kind=double) :: distSqrd ! Its squared length.
   real (kind=double) :: alphaDistSqrd ! Exponent times distSqrd.
   real (kind=double) :: gaussValue ! The Gaussian at the point.
   real (kind=double), dimension (dim3) :: termSlope ! The derivative of
         ! the energy with respect to the centre of one Gaussian, from its
         ! value (and gradient) at one point.
   real (kind=double), dimension (dim3) :: curvatureDotGrad ! The matrix
         ! of second derivatives of a Gaussian times the gradient of the
         ! density.
   real (kind=double), allocatable, dimension (:) :: gaussCheck ! Each
         ! term's Gaussians summed at the point by this routine's own walk.
   real (kind=double), allocatable, dimension (:,:) :: pointGradient ! The
         ! derivative of the energy with respect to the position of each
         ! point, the atoms held still: (x y z, point).

   ! Part C.
   integer :: endPlane ! The dividing plane that ends the ray in hand.
   integer :: planeSite ! The site behind it.
   real (kind=double) :: lengthSlope ! The slope of the energy with the
         ! length of the ray.
   real (kind=double) :: planeDotRay ! b . u.
   real (kind=double), dimension (dim3) :: lengthByPosition ! The slope of
         ! the length of the ray with the position of the site behind the
         ! plane.

   ! The result of the pass before it becomes a force.
   real (kind=double), allocatable, dimension (:,:) :: derivative ! The
         ! derivative of the energy with respect to the position of each
         ! site: (x y z, site).
   real (kind=double) :: largestMeshSum ! Scale of the last check.
   character (len=120) :: failText ! The text of a failed check.


   ! STEP 1. SETTINGS.

   ! A functional of the gradient needs the gradient rows that the setup
   !   stores only when the table of functionals says so.
   usesGradient = functionalUsesGradient (xcFunctional)
   if (usesGradient .and. (GGA /= 1)) then
      call stopMPI ("exchCorrMeshForce: the functional uses the gradient " &
            & // "of the density, but the setup did not store it.")
   endif
   if (GGA == 1) then
      numOpValues = 4
   else
      numOpValues = 1
   endif

   ! The mesh rules, formed as the two setup routines form them.
   maxRadius     = sqrt(rSampleOut/minPotAlpha)
   maxRadiusSqrd = maxRadius**2
   weightFactor  = (1.0_double - rSampleSpace) / sqrt(rSampleSpace)

   ! Allocate. maxNumRayPoints, of this module, is the largest number of
   !   points of any one site. The plane arrays get a first size only:
   !   gatherRayBounds makes them longer when a site needs more.
   allocate (charge       (potDim,numCharges))
   allocate (fittedEnergy (potDim,numCharges))
   allocate (exactOverlap (potDim,potDim))
   allocate (meshOverlap  (potDim,potDim))
   allocate (lambda       (potDim,numCharges,numSpinHere))
   allocate (rightSides   (potDim,numCharges))
   allocate (boundVectors (dim3,64))
   allocate (boundDistSqrd (64))
   allocate (boundSite     (64))
   allocate (boundFraction (64))
   allocate (rayLength   (numSampleVectors))
   allocate (rayEndPlane (numSampleVectors))
   allocate (firstPointOfRay (numSampleVectors))
   allocate (lastPointOfRay  (numSampleVectors))
   allocate (rayPointRadius (maxNumRayPoints))
   allocate (rayPointWeight (maxNumRayPoints))
   allocate (pointPosition  (dim3,maxNumRayPoints))
   allocate (laidOutWeight  (maxNumRayPoints))
   allocate (lengthFraction (maxNumRayPoints))
   allocate (storedWeight   (maxNumRayPoints))
   allocate (storedGaussians (potDim,maxNumRayPoints,numOpValues))
   allocate (rho            (maxNumRayPoints,numCharges,numSpinHere))
   allocate (rhoWasCut      (maxNumRayPoints,numCharges,numSpinHere))
   allocate (lambdaAtPoint  (maxNumRayPoints,numCharges,numSpinHere))
   allocate (fitAtPoint     (maxNumRayPoints,numCharges,numSpinHere))
   allocate (fitResidual    (maxNumRayPoints,numCharges,numSpinHere))
   allocate (meshEnergy     (maxNumRayPoints,numCharges,numSpinHere))
   allocate (meshPotUp      (maxNumRayPoints,numCharges,numSpinHere))
   allocate (energyByGradSq (maxNumRayPoints,numCharges,numSpinHere))
   allocate (epsByRho       (maxNumRayPoints,numCharges,numSpinHere))
   allocate (epsByGradSq    (maxNumRayPoints,numCharges,numSpinHere))
   allocate (gradSq         (maxNumRayPoints,numCharges,numSpinHere))
   allocate (gradRho   (dim3,maxNumRayPoints,numCharges,numSpinHere))
   allocate (meshZeros   (maxNumRayPoints))
   allocate (meshUnused1 (maxNumRayPoints))
   allocate (meshUnused2 (maxNumRayPoints))
   allocate (meshUnused3 (maxNumRayPoints))
   allocate (termAtPoint (potDim,maxNumRayPoints))
   allocate (meshSumEnergyTotal (potDim))
   allocate (meshSumPotCore     (potDim))
   allocate (fitTimesOverlap    (potDim))
   allocate (currentPotAlphas (maxNumPotAlphas))
   allocate (gaussCheck    (potDim))
   allocate (pointGradient (dim3,maxNumRayPoints))
   allocate (derivative    (dim3,numPotSites))

   meshZeros(:)          = 0.0_double
   energyByGradSq(:,:,:) = 0.0_double
   gradSq(:,:,:)         = 0.0_double
   gradRho(:,:,:,:)      = 0.0_double
   meshSumEnergyTotal(:) = 0.0_double
   meshSumPotCore(:)     = 0.0_double
   derivative(:,:)       = 0.0_double

   ! Gather the charges and the fitted lists by charge.
   charge(:,1)       = chargeTotal(:)
   charge(:,2)       = chargeCore(:)
   fittedEnergy(:,1) = xcEnergyTotal(:)
   fittedEnergy(:,2) = xcEnergyCore(:)


   ! STEP 2. THE SECOND LIST OF COEFFICIENTS, lambda = M^-1 S q.

   ! Read the two overlaps from the setup file. The exact one, S, is read
   !   as the fit of the valence charge reads it in every iteration. Of the
   !   mesh one, M, the setup stored the upper triangle, which is the
   !   triangle the solver reads.
   call h5dread_f (potAlphaOverlap_did,H5T_NATIVE_DOUBLE,&
         & exactOverlap(:,:),potPot,hdferr)
   if (hdferr /= 0) call stopMPI ("exchCorrMeshForce: cannot read the " &
         & // "overlap of the potential Gaussians.")
   call h5dread_f (exchCorrOverlap_did,H5T_NATIVE_DOUBLE,&
         & meshOverlap(:,:),potPot,hdferr)
   if (hdferr /= 0) call stopMPI ("exchCorrMeshForce: cannot read the " &
         & // "overlap on the mesh.")

   do x = 1, numCharges
      rightSides(:,x) = matmul(exactOverlap(:,:),charge(:,x))
   enddo
   call solveDPOSVX (potDim,numCharges,meshOverlap,potDim,rightSides,info)
   if (info /= 0) then
      write (20,*) "exchCorrMeshForce: the solve for the second list of ",&
            & "coefficients failed. INFO = ",info
      call flush (20)
      call stopMPI ("exchCorrMeshForce: solve for lambda failed.")
   endif
   do h = 1, numSpinHere
      lambda(:,:,h) = rightSides(:,:)
   enddo

   ! Read M again, since the solver is not relied on to leave it as it
   !   was, and fill its lower triangle from its upper: the check of step
   !   5 multiplies by the whole matrix.
   call h5dread_f (exchCorrOverlap_did,H5T_NATIVE_DOUBLE,&
         & meshOverlap(:,:),potPot,hdferr)
   if (hdferr /= 0) call stopMPI ("exchCorrMeshForce: cannot read the " &
         & // "overlap on the mesh.")
   do k = 1, potDim
      meshOverlap(k+1:potDim,k) = meshOverlap(k,k+1:potDim)
   enddo


   ! STEP 3. THE PASS OVER THE MESH, one potential site at a time.
   do i = 1, numPotSites

      ! A site whose type has no covalent radius has no mesh.
      if (potTypes(potSites(i)%potTypeAssn)%covalentRadius < smallThresh) cycle

      ! STEP 3a. LAY THE MESH OF THE SITE OUT AGAIN, by the two rules of
      !   this module, exactly as makeECMeshAndOverlap does; and note for
      !   each ray which plane ends it and whose plane that is.
      covalentRadiusHalf = potTypes(potSites(i)%potTypeAssn)%covalentRadius &
            & / 2.0_double
      minRadius = sqrt(rSampleIn / potTypes(potSites(i)%potTypeAssn)% &
            & alphas(potTypes(potSites(i)%potTypeAssn)%numAlphas))
      call findLatticeVector(potSites(i)%cartPos,latticeVector)
      siteOrigin(:) = potSites(i)%cartPos(:) - latticeVector(:)
      call findRayLengths (i,maxRadius,maxRadiusSqrd,boundVectors,&
            & boundDistSqrd,rayLength,rayEndPlane,boundSite,boundFraction)

      numSitePoints = 0
      do j = 1, numSampleVectors

         ! Ask first for the number of points alone, so that a mesh that
         !   has more points than the stored one is caught before anything
         !   is written past the end of an array.
         call layOutRay (rayLength(j),minRadius,covalentRadiusHalf,&
               & weightFactor,numOnRay,numOrdinary)
         if (numSitePoints + numOnRay > maxNumRayPoints) then
            write (20,*) "exchCorrMeshForce: the mesh of potential site ",i,&
                  & " laid out again has more points than the setup stored."
            call flush (20)
            call stopMPI ("exchCorrMeshForce: mesh does not match the setup.")
         endif
         call layOutRay (rayLength(j),minRadius,covalentRadiusHalf,&
               & weightFactor,numOnRay,numOrdinary,rayPointRadius,&
               & rayPointWeight)

         firstPointOfRay(j) = numSitePoints + 1
         do m = 1, numOnRay
            p = numSitePoints + m
            pointPosition(:,p) = rayPointRadius(m) * angSampleVectors(:,j) + &
                  & siteOrigin(:)
            laidOutWeight(p)  = rayPointWeight(m)
            lengthFraction(p) = rayPointRadius(m) / rayLength(j)
         enddo
         numSitePoints     = numSitePoints + numOnRay
         lastPointOfRay(j) = numSitePoints
      enddo

      ! STEP 3b. READ THE STORED MESH OF THE SITE, and hold the mesh just
      !   laid out against it (the first check of DESIGN 44.8).
      call h5dread_f (numPoints_did(i),H5T_NATIVE_INTEGER,&
            & numStoredPoints,numPoints,hdferr)
      if (hdferr /= 0) call stopMPI ("exchCorrMeshForce: cannot read the " &
            & // "number of mesh points.")
      call h5dread_f (radialWeight_did(i),H5T_NATIVE_DOUBLE,&
            & storedWeight(:),points,hdferr)
      if (hdferr /= 0) call stopMPI ("exchCorrMeshForce: cannot read the " &
            & // "weights of the mesh points.")
      call h5dread_f (exchRhoOp_did(i),H5T_NATIVE_DOUBLE,&
            & storedGaussians(:,:,:),potPoints,hdferr)
      if (hdferr /= 0) call stopMPI ("exchCorrMeshForce: cannot read the " &
            & // "Gaussians at the mesh points.")

      if (numSitePoints /= numStoredPoints) then
         write (20,*) "exchCorrMeshForce: potential site ",i," has ",&
               & numSitePoints," mesh points laid out again and ",&
               & numStoredPoints," stored by the setup."
         call flush (20)
         call stopMPI ("exchCorrMeshForce: mesh does not match the setup.")
      endif
      do p = 1, numStoredPoints
         if (abs(laidOutWeight(p) - storedWeight(p)) > &
               & meshTolerance * storedWeight(p)) then
            write (20,*) "exchCorrMeshForce: potential site ",i,", point ",p
            write (20,*) "   weight laid out again: ",laidOutWeight(p)
            write (20,*) "   weight stored:         ",storedWeight(p)
            call flush (20)
            call stopMPI ("exchCorrMeshForce: mesh does not match the setup.")
         endif
      enddo

      ! STEP 3c. THE FUNCTIONS AT EACH POINT.
      do h = 1, numSpinHere
         do x = 1, numCharges
            do p = 1, numStoredPoints

               ! The density, as the cycle forms it (formMeshDensities of
               !   scfExchCorrPot.F90), with the same cut at zero.
               rho(p,x,h) = sum(storedGaussians(:,p,1) * charge(:,x))
               rhoWasCut(p,x,h) = (rho(p,x,h) < 0.0_double)
               if (rhoWasCut(p,x,h)) rho(p,x,h) = 0.0_double

               ! The second list and the fit of eps, as functions.
               lambdaAtPoint(p,x,h) = sum(storedGaussians(:,p,1) * &
                     & lambda(:,x,h))
               fitAtPoint(p,x,h) = sum(storedGaussians(:,p,1) * &
                     & fittedEnergy(:,x))

               ! The gradient of the density and its square, as the cycle
               !   forms them: from the sums as they are, cut or not.
               if (GGA == 1) then
                  do m = 1, dim3
                     gradRho(m,p,x,h) = -2.0_double * sum(potAlphas(:potDim) &
                           & * charge(:,x) * storedGaussians(:,p,m+1))
                  enddo
                  gradSq(p,x,h) = sum(gradRho(:,p,x,h)**2)
               endif
            enddo

            ! Ask the functional, for all the points of the site at once:
            !   the energy of each electron and the potential, and for a
            !   functional of the gradient also the derivative with respect
            !   to the square of the gradient. Zeros stand where the cycle
            !   gives zeros (no spin difference).
            if (usesGradient) then
               call evaluateFunctional (xcFunctional,numStoredPoints,&
                     & rho(:,x,h),meshZeros,meshEnergy(:,x,h),&
                     & potUp=meshPotUp(:,x,h),potDown=meshUnused1,&
                     & gradSqTotal=gradSq(:,x,h),gradTotalDotSpin=meshZeros,&
                     & gradSqSpin=meshZeros,&
                     & energyByGradSqTotal=energyByGradSq(:,x,h),&
                     & energyByGradTotalDotSpin=meshUnused2,&
                     & energyByGradSqSpin=meshUnused3)
            else
               call evaluateFunctional (xcFunctional,numStoredPoints,&
                     & rho(:,x,h),meshZeros,meshEnergy(:,x,h),&
                     & potUp=meshPotUp(:,x,h),potDown=meshUnused1)
            endif

            do p = 1, numStoredPoints

               ! What the fit misses at the point.
               fitResidual(p,x,h) = meshEnergy(p,x,h) - fitAtPoint(p,x,h)

               ! The slopes of eps. The functional returns derivatives of
               !   (rho eps), the energy in a unit volume: the potential is
               !   eps + rho * (slope of eps with rho), and the other
               !   derivative is rho * (slope of eps with the squared
               !   gradient). Where the density was cut off, or is zero,
               !   a small move changes nothing and both slopes are zero.
               if (rho(p,x,h) > 0.0_double) then
                  epsByRho(p,x,h) = (meshPotUp(p,x,h) - meshEnergy(p,x,h)) / &
                        & rho(p,x,h)
                  epsByGradSq(p,x,h) = energyByGradSq(p,x,h) / rho(p,x,h)
               else
                  epsByRho(p,x,h)    = 0.0_double
                  epsByGradSq(p,x,h) = 0.0_double
               endif
            enddo
         enddo
      enddo

      ! The number each term carries at each point (the square bracket of
      !   the head comment times the weight, summed over the charges), and
      !   the two mesh sums that ride on the pass.
      h = 1
      do p = 1, numStoredPoints
         termAtPoint(:,p) = 0.0_double
         do x = 1, numCharges
            termAtPoint(:,p) = termAtPoint(:,p) + storedWeight(p) * &
                  & chargeSign(x) * (fitResidual(p,x,h) * lambda(:,x,h) + &
                  & lambdaAtPoint(p,x,h) * (epsByRho(p,x,h) * charge(:,x) - &
                  & fittedEnergy(:,x)))
         enddo

         meshSumEnergyTotal(:) = meshSumEnergyTotal(:) + storedWeight(p) * &
               & meshEnergy(p,1,h) * storedGaussians(:,p,1)

         ! The potential at the core density against each Gaussian, summed
         !   as the cycle sums the potential at the total density
         !   (evaluateFunctionalOnMesh): a functional of the gradient adds
         !   the piece that comes from moving a derivative onto the
         !   Gaussian.
         meshSumPotCore(:) = meshSumPotCore(:) + storedWeight(p) * &
               & meshPotUp(p,2,h) * storedGaussians(:,p,1)
         if (usesGradient) then
            meshSumPotCore(:) = meshSumPotCore(:) - storedWeight(p) * &
                  & 4.0_double * energyByGradSq(p,2,h) * potAlphas(:potDim) * &
                  & (gradRho(1,p,2,h) * storedGaussians(:,p,2) + &
                  & gradRho(2,p,2,h) * storedGaussians(:,p,3) + &
                  & gradRho(3,p,2,h) * storedGaussians(:,p,4))
         endif
      enddo

      ! STEP 3d. PART B. At each point, walk the sites and their images
      !   exactly as makeECMeshAndOverlap does, so that the same Gaussians
      !   are met as were summed into the stored values.
      do p = 1, numStoredPoints
         pointGradient(:,p) = 0.0_double
         gaussCheck(:)      = 0.0_double
         initPotAlphaIndex   = 0
         finPotAlphaIndex    = 0
         currentNumPotAlphas = 0
         currentNegligLimit  = 0.0_double

         do l = 1, numPotSites
            typeOfL = potSites(l)%potTypeAssn
            pointSiteSep(:) = pointPosition(:,p) - potSites(l)%cartPos(:)

            ! Set what depends on the type, when site l is the first of
            !   its type.
            if (potSites(l)%firstPotType == 1) then
               currentNumPotAlphas = potTypes(typeOfL)%numAlphas
               currentPotAlphas(:currentNumPotAlphas) = &
                     & potTypes(typeOfL)%alphas(:currentNumPotAlphas)
               currentNegligLimit = logElecThresh/currentPotAlphas(1)
               initPotAlphaIndex = finPotAlphaIndex
               finPotAlphaIndex  = initPotAlphaIndex + currentNumPotAlphas
            endif

            call findLatticeVector(pointSiteSep,latticeVector)
            latticeOffset(:) = pointSiteSep(:) - latticeVector(:)
            latticeOffsetMagSqrd = sum(latticeOffset(:)**2)
            currentNegligLimitPlus = currentNegligLimit + &
                  & latticeOffsetMagSqrd + 2.0_double * &
                  & sqrt(currentNegligLimit * latticeOffsetMagSqrd)

            do m = 1, numCellsReal
               if (cellSizesReal(m) > currentNegligLimitPlus) exit
               centreToPoint(:) = latticeOffset(:) - cellDimsReal(:,m)
               distSqrd = sum((latticeOffset(:)-cellDimsReal(:,m))**2)
               if (distSqrd > currentNegligLimit) cycle

               do n = 1, currentNumPotAlphas
                  alphaDistSqrd = currentPotAlphas(n) * distSqrd
                  if (alphaDistSqrd > logElecThresh) exit
                  k = initPotAlphaIndex + n
                  gaussValue = exp(-alphaDistSqrd)
                  gaussCheck(k) = gaussCheck(k) + gaussValue

                  ! The Gaussian is exp(-alpha d^2) with d the vector from
                  !   its centre to the point. Moving the centre changes
                  !   it by 2 alpha d exp(-alpha d^2) for each unit of
                  !   movement; moving the point, by minus that.
                  termSlope(:) = termAtPoint(k,p) * 2.0_double * &
                        & currentPotAlphas(n) * gaussValue * centreToPoint(:)

                  ! A functional of the gradient: eps depends also on the
                  !   square of the gradient of the density, whose change
                  !   is 2 (grad rho) . (change of grad rho). The gradient
                  !   of the Gaussian at the point changes, when its centre
                  !   moves, by minus its matrix of second derivatives,
                  !!   J = exp(-alpha d^2) (-2 alpha 1 + 4 alpha^2 d d),
                  !   so what is needed is J times the gradient of the
                  !   density.
                  if (usesGradient) then
                     h = 1
                     do x = 1, numCharges
                        curvatureDotGrad(:) = -2.0_double * &
                              & currentPotAlphas(n) * gaussValue * &
                              & (gradRho(:,p,x,h) - 2.0_double * &
                              & currentPotAlphas(n) * centreToPoint(:) * &
                              & sum(centreToPoint(:) * gradRho(:,p,x,h)))
                        termSlope(:) = termSlope(:) - 2.0_double * &
                              & storedWeight(p) * chargeSign(x) * &
                              & lambdaAtPoint(p,x,h) * epsByGradSq(p,x,h) * &
                              & charge(k,x) * curvatureDotGrad(:)
                     enddo
                  endif

                  ! Every Gaussian, the point's own site's included, enters
                  !   the derivative with respect to the position of the
                  !   point, which part C needs. Only a Gaussian of another
                  !   site enters part B: its site gains what the point's
                  !   site loses.
                  pointGradient(:,p) = pointGradient(:,p) - termSlope(:)
                  if (l /= i) then
                     derivative(:,l) = derivative(:,l) + termSlope(:)
                     derivative(:,i) = derivative(:,i) - termSlope(:)
                  endif
               enddo ! n (Gaussians of the type)
            enddo ! m (cells)
         enddo ! l (sites)

         ! The second check of DESIGN 44.8: this walk must have summed, for
         !   every term, the value that the setup stored for the point.
         do k = 1, potDim
            if (abs(gaussCheck(k) - storedGaussians(k,p,1)) > meshTolerance &
                  & * max(storedGaussians(k,p,1),1.0e-30_double)) then
               write (20,*) "exchCorrMeshForce: potential site ",i,&
                     & ", point ",p,", term ",k
               write (20,*) "   Gaussians summed again: ",gaussCheck(k)
               write (20,*) "   Gaussians stored:       ",&
                     & storedGaussians(k,p,1)
               call flush (20)
               call stopMPI ("exchCorrMeshForce: mesh does not match the " &
                     & // "setup.")
            endif
         enddo
      enddo ! p (points of the site)

      ! STEP 3e. PART C. For each ray that a dividing plane ends, the slope
      !   of the energy with the length of the ray, times the slope of the
      !   length with the position of the atom behind the plane.
      h = 1
      do j = 1, numSampleVectors
         endPlane = rayEndPlane(j)

         ! A ray that reaches the greatest radius does not change length.
         if (endPlane == 0) cycle

         ! A plane of the site's own image does not move relative to the
         !   site.
         planeSite = boundSite(endPlane)
         if (planeSite == i) cycle

         ! Every weight is proportional to the cube of the length, so it
         !   changes by 3/length of itself for each unit of length; and
         !   every point slides along the ray by its fraction of the
         !   length.
         lengthSlope = 0.0_double
         do p = firstPointOfRay(j), lastPointOfRay(j)
            do x = 1, numCharges
               lengthSlope = lengthSlope + 3.0_double / rayLength(j) * &
                     & storedWeight(p) * chargeSign(x) * &
                     & lambdaAtPoint(p,x,h) * fitResidual(p,x,h)
            enddo
            lengthSlope = lengthSlope + lengthFraction(p) * &
                  & sum(angSampleVectors(:,j) * pointGradient(:,p))
         enddo

         ! The length of the ray is |b|^2 / (b . u), with u its direction
         !   and b the vector to the plane, which is the fraction f of the
         !   vector from site i to the image behind the plane. When that
         !   image moves by a small vector, b moves by f times it, and the
         !   length changes by the vector below dotted with the movement.
         planeDotRay = sum(boundVectors(:,endPlane) * angSampleVectors(:,j))
         lengthByPosition(:) = boundFraction(endPlane) * (2.0_double * &
               & boundVectors(:,endPlane) * planeDotRay - &
               & sum(boundVectors(:,endPlane)**2) * angSampleVectors(:,j)) / &
               & planeDotRay**2
         derivative(:,planeSite) = derivative(:,planeSite) + lengthSlope * &
               & lengthByPosition(:)
         derivative(:,i) = derivative(:,i) - lengthSlope * lengthByPosition(:)
      enddo ! j (rays)
   enddo ! i (sites)


   ! STEP 4. THE FORCE is minus the derivative of the energy.
   forceMesh(:,:numPotSites) = forceMesh(:,:numPotSites) - derivative(:,:)


   ! STEP 5. AFTER THE PASS.

   ! The fitted list handed in must be the fit on the mesh just walked:
   !   M times it must be the mesh sum of eps that the pass formed.
   fitTimesOverlap(:) = matmul(meshOverlap(:,:),xcEnergyTotal(:))
   largestMeshSum = maxval(abs(meshSumEnergyTotal(:)))
   k = maxloc(abs(fitTimesOverlap(:) - meshSumEnergyTotal(:)),dim=1)
   if (abs(fitTimesOverlap(k) - meshSumEnergyTotal(k)) > &
         & fitTolerance * largestMeshSum) then
      write (20,*) "exchCorrMeshForce: the exchange-correlation lists ",&
            & "handed to the force are not those of this mesh."
      write (20,*) "   Worst term: ",k
      write (20,*) "   Mesh overlap times the fitted list: ",&
            & fitTimesOverlap(k)
      write (20,*) "   Mesh sum of the energy:             ",&
            & meshSumEnergyTotal(k)
      call flush (20)
      write (failText,fmt="(a,i0,a)") "exchCorrMeshForce: fitted list " &
            & // "is not of this mesh (term ",k,")."
      call stopMPI (trim(failText))
   endif

   ! The fit of the potential at the core density.
   rightSides(:,1) = meshSumPotCore(:)
   call solveDPOSVX (potDim,1,meshOverlap,potDim,rightSides(:,1:1),info)
   if (info /= 0) then
      write (20,*) "exchCorrMeshForce: the fit of the potential at the ",&
            & "core density failed. INFO = ",info
      call flush (20)
      call stopMPI ("exchCorrMeshForce: fit at the core density failed.")
   endif
   xcPotCore(:) = rightSides(:,1)

   ! Release everything the routine allocated.
   deallocate (charge, fittedEnergy, exactOverlap, meshOverlap, lambda)
   deallocate (rightSides, boundVectors, boundDistSqrd, boundSite)
   deallocate (boundFraction, rayLength, rayEndPlane, firstPointOfRay)
   deallocate (lastPointOfRay, rayPointRadius, rayPointWeight)
   deallocate (pointPosition, laidOutWeight, lengthFraction, storedWeight)
   deallocate (storedGaussians, rho, rhoWasCut, lambdaAtPoint, fitAtPoint)
   deallocate (fitResidual, meshEnergy, meshPotUp, energyByGradSq, epsByRho)
   deallocate (epsByGradSq, gradSq, gradRho, meshZeros, meshUnused1)
   deallocate (meshUnused2, meshUnused3, termAtPoint, meshSumEnergyTotal)
   deallocate (meshSumPotCore, fitTimesOverlap, currentPotAlphas)
   deallocate (gaussCheck, pointGradient, derivative)

end subroutine exchCorrMeshForce


subroutine readExchCorrMeshParameters(readUnit, writeUnit)

   ! Import necessary modules.
   use O_Kinds
   use O_ReadDataSubs

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed parameters.
   integer, intent(in) :: readUnit ! The unit number of the file from which we
                                   ! are reading.
   integer, intent(in) :: writeUnit ! The unit number of the file to which we
                                    ! are writing.

   ! Define local variables.
   real (kind=double), dimension(3) :: tempData

   ! Read the flag requesting that the XC mesh be printed or not.
   call readData(readUnit,writeUnit,printXCMesh,len('PRINT_XC_MESH'),&
         & 'PRINT_XC_MESH')

   ! Read the number of angular sample vectors.
   call readData(readUnit,writeUnit,numSampleVectors,&
         & len('NUM_ANGULAR_SAMPLE_VECTORS'),'NUM_ANGULAR_SAMPLE_VECTORS')

   ! Read the inner and outer weighting factors.
   call readData(readUnit,writeUnit,2,angSampleWeights(:),&
         & len('WTIN_WTOUT'),'WTIN_WTOUT')

   ! Read the parameters for sampling.
   call readData(readUnit,writeUnit,3,tempData(:),&
         & len('RADIAL_SAMPLE-IN_OUT_SPACING'),'RADIAL_SAMPLE-IN_OUT_SPACING')
   rSampleIn    = tempData(1)
   rSampleOut   = tempData(2)
   rSampleSpace = tempData(3)

end subroutine readExchCorrMeshParameters



! Use the generalized spiral set on S2 as described by E.B. Saff and A.B.J.
!   Kuijlaars, "Distributing Many Points on a Sphere", The Mathematical
!   Intelligencer, Vol. 19, #1, 5-11, (1997).  (Last page of text.)
subroutine makeSampleVectors

   ! Import necessary modules.
   use O_Kinds
   use O_Constants, only: pi, dim3

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: k
   real (kind=double), allocatable, dimension (:) :: thetaK;
   real (kind=double), allocatable, dimension (:) :: phiK;
   real (kind=double), allocatable, dimension (:) :: hK;

   ! Allocate space to hold the angular sample vectors.
   allocate (angSampleVectors(dim3,numSampleVectors))

   ! Allocate space to hold thetaK, phiK and hK.
   allocate (thetaK(numSampleVectors))
   allocate (phiK(numSampleVectors))
   allocate (hK(numSampleVectors))

   ! Initialize the values of hK. Note that we make the first and last values
   !   explicitly because some high optimizations might turn them into NaNs.
   hK(1) = -1.0_double
   hK(numSampleVectors) = 1.0_double
   do k = 2, numSampleVectors - 1
      hK(k) = -1.0_double + 2.0_double * &
            & (k-1.0_double) / (numSampleVectors-1.0_double)
   enddo

   ! Obtain the values of thetaK.
   do k = 1, numSampleVectors
      thetaK(k) = acos(hK(k))
   enddo

   ! Obtain the values of phiK.
   phiK(1) = 0.0_double
   phiK(numSampleVectors) = 0.0_double
   do k = 2, numSampleVectors-1
      phiK(k) = phiK(k-1) + 3.6_double/sqrt(real(numSampleVectors,double)) * &
            & 1.0_double / sqrt(1.0_double - hK(k)*hK(k))
      do while (phiK(k) > 2.0_double*pi)
         phiK(k) = phiK(k) - 2.0_double*pi
      enddo
   enddo

   ! Convert the spherical coordinates to xyz vectors and store them.
   do k = 1, numSampleVectors
      angSampleVectors(1,k) = sin(thetaK(k)) * cos(phiK(k))
      angSampleVectors(2,k) = sin(thetaK(k)) * sin(phiK(k))
      angSampleVectors(3,k) = cos(thetaK(k))
   enddo

   ! Deallocate the space that held thetaK, phiK and hK.
   deallocate (thetaK)
   deallocate (phiK)
   deallocate (hK)

end subroutine makeSampleVectors


subroutine getMaxNumRayPoints(numPoints_did,numPoints)

   ! Import necessary library modules.
   use HDF5

   ! Import necessary object modules.
   use O_PotSites, only: numPotSites

   ! Make sure no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer(hid_t),   dimension (:) :: numPoints_did
   integer(hsize_t), dimension (1) :: numPoints

   ! Define local variables.
   integer :: i
   integer :: hdferr

   maxNumRayPoints = 0
   do i = 1, numPotSites

      ! Num ray points for this potSite.
      call h5dread_f (numPoints_did(i),H5T_NATIVE_INTEGER,&
            & numRayPoints,numPoints,hdferr)
      if (hdferr /= 0) stop 'Failed to read numRay Points'

      ! Max of all num ray points read so far.
      maxNumRayPoints = max(maxNumRayPoints,numRayPoints)
   enddo

end subroutine getMaxNumRayPoints


subroutine cleanUpExchCorr

   implicit none

   deallocate (angSampleVectors)

end subroutine cleanUpExchCorr


end module O_ExchangeCorrelation
