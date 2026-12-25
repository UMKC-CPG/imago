!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The measures of reach of the orbitals and of the density (PSEUDOCODE
!   54.11; DESIGN 28.11).
!
! WHY. The basis functions that Imago uses in a solid are made from the
!   orbitals of the atom, and choosing them well needs to know how far
!   each orbital reaches: where its outermost maximum is, where its
!   zero crossings are, and inside what radius most of it lies. These
!   numbers are written to the record of the run (atomRSCF.toml) so
!   that the programs and the people who make basis sets can read them.
!
! FOR EACH BOUND ORBITAL:
!
!!   numNodes, nodeRadii   the zero crossings of P
!!   numTailNodes, tailNodeRadii
!!                         changes of sign of P where it is below
!!                         2e-10 of its largest value: not part of the
!!                         orbital's shape, and kept apart
!!   peakRadius            where the probability is largest
!!   meanRadius            the average of r
!!   rmsRadius             the square root of the average of r^2
!!   radius50, 90, 99      the radius inside which that percentage of
!!                         the probability lies
!!   smallWeight           the share of the electron that is in the
!!                         small component (zero for "schroedinger");
!!                         computed in atomOrbital.f90, not here
!
!   "Probability" is the probability from which the density of the atom
!   is made: both components together for "dirac", and P^2 alone for the
!   other equations. (basisQuality.py, which reports the same measures
!   for basis functions, uses P^2 alone; the record says which is meant.)
!
! FOR EACH OF THREE DENSITIES (all electrons, the core, the valence): the
!   charge, the average radius, and the radii inside which 50, 90, 99
!   and 99.9 percent of the charge lies.
!
!****************************************************************************
module O_AtomMeasures

   ! Import the precision variables.
   use O_Kinds

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: measureEverything
   public :: densityMeasure
   public :: densityAll, densityCore, densityVale

   ! The measures of one density.
   type densityMeasure
      real (kind=double) :: charge
      logical :: hasRadii  ! False for a density with no charge, such as
                           !   the core of an atom that has none.
      real (kind=double) :: meanRadius
      real (kind=double) :: radius50
      real (kind=double) :: radius90
      real (kind=double) :: radius99
      real (kind=double) :: radius999
   end type densityMeasure

   type (densityMeasure) :: densityAll
   type (densityMeasure) :: densityCore
   type (densityMeasure) :: densityVale

contains


! Compute every measure: of each bound orbital, and of the three
!   densities.
subroutine measureEverything

   use O_AtomRSCFData

   implicit none

   ! Define local variables.
   integer :: orbitalIndex

   do orbitalIndex = 1, numOrbitals
      if (orbitals(orbitalIndex)%isBound) then
         call measureOrbital (orbitals(orbitalIndex))
      endif
   enddo

   call measureDensity (radialDensity(:,1), densityAll)
   call measureDensity (coreDensity(:), densityCore)
   call measureDensity (valeDensity(:), densityVale)

end subroutine measureEverything


! The measures of one orbital.
subroutine measureOrbital (orb)

   use O_RadialGrid, only: numRadialPoints, radialPoints, radialPoints2, &
         & bbWhatever
   use O_AtomRSCFData
   use O_AtomGrid, only: runningIntegral, gridIntegral

   implicit none

   ! Define the passed parameters.
   type (orbital), intent (inout) :: orb

   ! Define local variables.
   integer :: k
   integer :: nodeCount
   integer :: tailCount  ! Changes of sign outside the stretch below.
   real (kind=double) :: crossingAt ! Radius of one change of sign.
   integer :: firstPoint ! The first and the last grid point at which
   integer :: lastPoint  !   |P| is above sizeFloor.
   real (kind=double) :: sizeFloor
   integer :: peakPoint
   real (kind=double) :: curvature  ! Second difference at the peak.
   real (kind=double) :: peakOffset ! Peak position, in point numbers,
                                    !   measured from peakPoint.
   real (kind=double), allocatable, dimension (:) :: cumulative

   ! ------------------------------------------------------------------
   ! The zero crossings of P: every pair of neighbouring points at which
   !   P has opposite signs. The radius of each is where the straight
   !   line between the two points crosses zero.
   !
   !   Only the part of the orbital in which P is of a size that means
   !   something is looked at: from the first point to the last at which
   !   |P| is above nodeFloor times its largest value. Beyond that, far
   !   out, a "scalar" orbital with l > 0 changes sign once more (the
   !   function its small part is made from dies away as a power of r
   !   and not as an exponential, and feeds a trace of itself into P
   !   that outlasts P's own tail). That crossing is real, lies where
   !   the orbital is far below a thousand-millionth of its peak, and
   !   says nothing about the shape a basis function has to follow. It
   !   is not thrown away: every change of sign outside the stretch is
   !   kept apart, as a crossing of the tail, with its radius.
   ! ------------------------------------------------------------------
   sizeFloor = nodeFloor * maxval(abs(orb%largeFn(2:orb%practicalInfinity)))
   firstPoint = orb%practicalInfinity
   lastPoint  = 2
   do k = 2, orb%practicalInfinity
      if (abs(orb%largeFn(k)) > sizeFloor) then
         firstPoint = min(firstPoint, k)
         lastPoint  = max(lastPoint, k)
      endif
   enddo

   ! Count first, so that the two lists can be given their lengths. A
   !   pair of points (k, k+1) belongs to the orbital proper if both lie
   !   in the stretch, and to the tail otherwise.
   nodeCount = 0
   tailCount = 0
   do k = 2, orb%practicalInfinity - 1
      if ((orb%largeFn(k) > 0.0_double) .neqv. &
            & (orb%largeFn(k+1) > 0.0_double)) then
         if ((k >= firstPoint) .and. (k < lastPoint)) then
            nodeCount = nodeCount + 1
         else
            tailCount = tailCount + 1
         endif
      endif
   enddo
   orb%numNodes     = nodeCount
   orb%numTailNodes = tailCount
   if (allocated(orb%nodeRadii)) deallocate (orb%nodeRadii)
   if (allocated(orb%tailNodeRadii)) deallocate (orb%tailNodeRadii)
   allocate (orb%nodeRadii(nodeCount))
   allocate (orb%tailNodeRadii(tailCount))

   ! Then the radii.
   nodeCount = 0
   tailCount = 0
   do k = 2, orb%practicalInfinity - 1
      if ((orb%largeFn(k) > 0.0_double) .neqv. &
            & (orb%largeFn(k+1) > 0.0_double)) then
         crossingAt = radialPoints(k) &
               & + (radialPoints(k+1) - radialPoints(k)) * orb%largeFn(k) &
               & / (orb%largeFn(k) - orb%largeFn(k+1))
         if ((k >= firstPoint) .and. (k < lastPoint)) then
            nodeCount = nodeCount + 1
            orb%nodeRadii(nodeCount) = crossingAt
         else
            tailCount = tailCount + 1
            orb%tailNodeRadii(tailCount) = crossingAt
         endif
      endif
   enddo

   ! ------------------------------------------------------------------
   ! The peak of the probability. The largest value on the grid is
   !   refined by the parabola through it and its two neighbours. The
   !   parabola is drawn against the POINT NUMBER, in which the points
   !   are evenly spaced; its top is at a fractional point number, and
   !   the formula of the grid turns that into a radius: with a the
   !   inner scale of the grid, r + a grows by the factor exp(1/B) from
   !   one point to the next, and (r + a) = B dr/di.
   ! ------------------------------------------------------------------
   peakPoint = maxloc(orb%probability(2:numRadialPoints-1), dim=1) + 1
   curvature = orb%probability(peakPoint-1) &
         & - 2.0_double * orb%probability(peakPoint) &
         & + orb%probability(peakPoint+1)
   if (curvature < 0.0_double) then
      peakOffset = 0.5_double * (orb%probability(peakPoint-1) &
            & - orb%probability(peakPoint+1)) / curvature
   else
      peakOffset = 0.0_double
   endif
   orb%peakRadius = radialPoints(peakPoint) + bbWhatever &
         & * radialPoints2(peakPoint) * (exp(peakOffset / bbWhatever) &
         & - 1.0_double)

   ! ------------------------------------------------------------------
   ! The averages, and the radii that enclose a given share.
   ! ------------------------------------------------------------------
   orb%meanRadius = gridIntegral(radialPoints(:) * orb%probability(:))
   orb%rmsRadius  = sqrt(gridIntegral(radialPoints(:)**2 &
         & * orb%probability(:)))

   allocate (cumulative(numRadialPoints))
   call runningIntegral (orb%probability, cumulative)
   orb%radius50 = crossingRadius(cumulative, 0.50_double)
   orb%radius90 = crossingRadius(cumulative, 0.90_double)
   orb%radius99 = crossingRadius(cumulative, 0.99_double)
   deallocate (cumulative)

   ! (orb%smallWeight, which the record lists with these measures, is set
   !   where the orbital is solved: atomOrbital.f90.)

end subroutine measureOrbital


! The measures of one radial density.
subroutine measureDensity (density, measure)

   use O_RadialGrid, only: numRadialPoints, radialPoints
   use O_AtomGrid, only: runningIntegral, gridIntegral

   implicit none

   ! Define the passed parameters.
   real (kind=double), dimension (:), intent (in) :: density
   type (densityMeasure), intent (out) :: measure

   ! Define local variables.
   real (kind=double), allocatable, dimension (:) :: cumulative

   allocate (cumulative(numRadialPoints))
   call runningIntegral (density, cumulative)
   measure%charge = cumulative(numRadialPoints)

   measure%hasRadii   = (measure%charge > 0.0_double)
   measure%meanRadius = 0.0_double
   measure%radius50   = 0.0_double
   measure%radius90   = 0.0_double
   measure%radius99   = 0.0_double
   measure%radius999  = 0.0_double
   if (measure%hasRadii) then
      measure%meanRadius = gridIntegral(radialPoints(:) * density(:)) &
            & / measure%charge
      cumulative(:) = cumulative(:) / measure%charge
      measure%radius50  = crossingRadius(cumulative, 0.50_double)
      measure%radius90  = crossingRadius(cumulative, 0.90_double)
      measure%radius99  = crossingRadius(cumulative, 0.99_double)
      measure%radius999 = crossingRadius(cumulative, 0.999_double)
   endif

   deallocate (cumulative)

end subroutine measureDensity


! The radius at which a running integral first reaches a given value, by
!   a straight line between the two grid points on either side. If it
!   never reaches the value (which rounding can cause for a value close
!   to the whole), the last radius of the grid is returned.
function crossingRadius (cumulative, level)

   use O_RadialGrid, only: numRadialPoints, radialPoints

   implicit none

   ! Define the passed parameters and the result.
   real (kind=double), dimension (:), intent (in) :: cumulative
   real (kind=double), intent (in) :: level
   real (kind=double) :: crossingRadius

   ! Define local variables.
   integer :: i

   crossingRadius = radialPoints(numRadialPoints)
   do i = 2, numRadialPoints
      if (cumulative(i) >= level) then
         crossingRadius = radialPoints(i-1) &
               & + (radialPoints(i) - radialPoints(i-1)) &
               & * (level - cumulative(i-1)) &
               & / (cumulative(i) - cumulative(i-1))
         exit
      endif
   enddo

end function crossingRadius


end module O_AtomMeasures
