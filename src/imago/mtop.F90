!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! The electric polarization of a periodic solid by the Berry-phase method
!   (the "modern theory of polarization"). DESIGN 15, PSEUDOCODE 41.8 to
!   41.13.
!
! WHY A BERRY PHASE. In an infinite crystal the electrons are spread over
!   every cell, so "the dipole moment of one cell" depends on where the
!   cell boundary is drawn and is not a property of the material. What IS
!   well defined is how the occupied Bloch states change as the kpoint is
!   carried across the Brillouin zone. That change is collected as a
!   phase, and the phase gives the average position of the electrons
!   along one lattice direction, as a fraction of the lattice vector.
!
! THE CALCULATION, for one lattice direction (reciprocal axis) at a time:
!
!   1. The kpoint mesh is cut into "strings". A string is a row of
!      kpoints that differ only by equal steps along the chosen
!      reciprocal axis; it closes on itself, because one more step from
!      its last kpoint arrives at its first kpoint displaced by a whole
!      reciprocal lattice vector, which is the same kpoint.
!
!   2. Each step of a string is a "link" from one kpoint to the next.
!      For a link the matrix
!
!!        M(m,n) = < occupied state m at the current kpoint |
!!                   exp(-i b.r) | occupied state n at the next kpoint >
!
!      is formed, where b is the step between the two kpoints. Its
!      determinant is a complex number of magnitude close to one whose
!      argument (angle) says how far the occupied states turned in that
!      step.
!
!   3. The phase of the string is minus the sum of those arguments
!      around the closed string. The arbitrary phase that every computed
!      eigenvector carries cancels, because each kpoint appears once as
!      a bra and once as a ket.
!
!   4. The strings of a direction are combined into one phase, and the
!      three directions give the electronic polarization
!
!!        P_el = - (f / V) * sum over a of (phase_a / 2 pi) * R_a
!
!      in electrons per square bohr, where V is the cell volume, R_a is
!      real lattice vector a, and f is the number of electrons in each
!      occupied state (2 without spin polarization, 1 with it). The ions
!      add (1/V) * sum over atoms of (ion charge) * (position).
!
! THE QUANTUM. A phase is only known up to whole turns, and an ion may be
!   described by any of its periodic images. So the polarization is only
!   defined up to whole multiples of e * R_a / V for each direction a:
!   the "quantum of polarization". The printed value has the whole
!   multiples removed, so each component along the quanta lies between
!   -1/2 and +1/2. Only DIFFERENCES of polarization between two
!   structures are measurable, and a difference must be followed along a
!   path of small changes so that no whole quantum is lost between them.
!
! WHERE THE INPUTS COME FROM. The matrices of exp(-i b.r) between the
!   basis functions (the "k-overlap") were computed and stored by
!   gaussKOverlap (integrals3Terms.F90). The one filed under kpoint k and
!   axis a has its rows (bra) at the kpoint one step BEFORE k on the
!   string and its columns (ket) at k itself. It is NOT Hermitian.
!
!****************************************************************************
module O_MTOP

   ! Import necessary modules.
   use O_Kinds
   use O_Constants

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

contains

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

#ifndef GAMMA

! Compute and report the polarization. inSCF says which data structures
!   hold the eigenvectors and the k-overlap (1: the SCF files, otherwise
!   the post-SCF files). On return every column of xyzP holds the total
!   polarization as printed, in coulombs per square metre; the columns
!   are equal because the total belongs to the whole calculation and not
!   to one spin channel.
subroutine computeMTOPPolarization(inSCF,xyzP)

   ! Import necessary modules.
   use O_Kinds
   use O_TimeStamps
   use O_Constants,   only: pi, eCharge, smallThresh, bohrRad
   use O_Potential,   only: spin
   use O_Populate,    only: electronPopulation
   use O_KPoints,     only: numKPoints, numAxialKPoints, mtopKPMap, kPoints
   use O_Lattice,     only: realVectors, realCellVolume, invRealVectors
   use O_AtomicSites, only: valeDim, computeIonicMoment, xyzIonMoment
   use O_Input,       only: numStates
   use O_MatrixSubs,  only: determinantParts
   use O_SecularEquation, only: valeVale, valeValeKO
   use O_Verboseness, only: isVerbose, VERB_DETAIL, VERB_TRACE

   ! Make sure that no funny variables are used.
   implicit none

   ! Define passed parameters.
   integer, intent(in) :: inSCF
   real(kind=double), dimension(3,2), intent(out) :: xyzP

   ! Define local variables: loop indices and positions on the mesh.
   integer :: axis          ! Reciprocal axis (lattice direction) 1, 2, 3.
   integer :: stringIndex   ! Which string of the current axis.
   integer :: stepIndex     ! Which link of the current string.
   integer :: spinIndex     ! Spin channel.
   integer :: stateIndex    ! Electronic state (band) at a kpoint.
   integer :: kPointIndex   ! A kpoint, for the occupation tests.
   integer :: numSteps      ! Number of kpoints (and links) on a string.
   integer :: stringBase    ! Position before a string's first kpoint in
                            !   the row of mtopKPMap for this axis.
   integer :: firstKPoint   ! The kpoint a string starts and ends at.
   integer :: currKPoint    ! The bra kpoint of the current link.
   integer :: nextKPoint    ! The ket kpoint of the current link.
   integer :: matrixCode    ! Which stored matrix a read should fetch.
   integer :: populationIndex ! Position in electronPopulation.
   integer :: numOccNow     ! Occupied states of the current spin channel.
   integer :: zeroPivot     ! Non-zero when a matrix is singular.
   integer, dimension(3) :: numStrings ! Strings of each axis.
   integer, dimension(2) :: numOcc     ! Occupied states, each channel.

   ! Whether this routine allocated the eigenvector array valeVale (and
   !   so must release it), and which optional output was asked for.
   logical :: valeValeAllocatedHere
   logical :: showDetail, showTrace

   ! occupied(state,kpoint,spin): whether that state holds electrons.
   logical, allocatable, dimension(:,:,:) :: occupied

   ! Eigenvector coefficients (valeDim,numStates,spin) at the bra kpoint
   !   and the ket kpoint of the current link.
   complex(kind=double), allocatable, dimension(:,:,:) :: coeffCurr
   complex(kind=double), allocatable, dimension(:,:,:) :: coeffNext

   ! The matrix of one link between occupied states, and the running
   !   matrix product of the links of a string (one slab per channel).
   complex(kind=double), allocatable, dimension(:,:)   :: linkMat
   complex(kind=double), allocatable, dimension(:,:,:) :: prodLinkMat

   ! The three ways of accumulating the phase of a string. They are the
   !   same in exact arithmetic and differ only in rounding (DESIGN 15.8):
   !     A: multiply the link matrices, take one determinant at the end.
   !     B: multiply the link determinants, take one argument at the end.
   !     C: add the arguments of the link determinants.
   !   C is the one the results are built from; A and B are compared
   !   against it and the largest differences are reported.
   real(kind=double), dimension(2)    :: sumArg  ! Form C, per channel.
   complex(kind=double), dimension(2) :: prodDet ! Form B, per channel.
   real(kind=double) :: argDet, logAbsDet     ! One link's determinant.
   real(kind=double) :: argProduct, unusedLog ! Form A's determinant.
   real(kind=double) :: phaseA, phaseB, phaseC

   ! Per-string results of the current axis, and the bookkeeping that
   !   combineStrings returns for the table of strings.
   real(kind=double), allocatable, dimension(:,:) :: stringPhase
   real(kind=double), allocatable, dimension(:)   :: rawPhase
   integer, allocatable, dimension(:)             :: turns

   ! Per-axis, per-channel results, indexed (axis,spin).
   real(kind=double), dimension(3,2) :: meanPhase  ! Combined phase.
   real(kind=double), dimension(3,2) :: devPhase   ! Standard deviation.
   real(kind=double), dimension(3,2) :: lowPhase   ! Smallest string.
   real(kind=double), dimension(3,2) :: highPhase  ! Largest string.
   real(kind=double), dimension(3,2) :: coherence  ! 1 = strings agree.
   real(kind=double), dimension(3,2) :: minLogAbs  ! Smallest ln|det M|.
   real(kind=double), dimension(3,2) :: maxDiffA   ! Largest |A - C|.
   real(kind=double), dimension(3,2) :: maxDiffB   ! Largest |B - C|.
   integer, dimension(3,2) :: numNoPhaseA ! Strings where A has no phase.
   integer, dimension(3,2) :: numNoPhaseB ! Strings where B has no phase.

   ! The polarization and its parts, in electrons per square bohr.
   !   Vectors are Cartesian (x,y,z).
   real(kind=double) :: electronsPerState      ! f: 2, or 1 with spin.
   real(kind=double), dimension(3,2) :: elecP  ! Electronic, per channel.
   real(kind=double), dimension(3)   :: ionP   ! Ionic.
   real(kind=double), dimension(3)   :: totalP ! As computed.
   real(kind=double), dimension(3)   :: printedP ! Whole quanta removed.
   real(kind=double), dimension(3)   :: fracP  ! Total / quantum, each axis.
   real(kind=double), dimension(3,3) :: quantum ! quantum(:,a) = R_a / V.
   integer, dimension(3) :: quantaRemoved      ! Whole quanta taken out.
   real(kind=double) :: toCoulombPerM2         ! e/bohr^2 to C/m^2.

   ! Record the start of the calculation
   call timeStampStart(33)

   showDetail = isVerbose(VERB_DETAIL)
   showTrace  = isVerbose(VERB_TRACE)

   ! eCharge is in units of 1e-19 C and bohrRad in units of 1e-10 m, so
   !   one electron per square bohr is eCharge*1e-19 / (bohrRad*1e-10)**2
   !   coulombs per square metre: the powers of ten leave a factor of 10.
   toCoulombPerM2 = eCharge * 10.0_double / bohrRad**2

   ! Sum (ion charge) * (position) over the atoms into xyzIonMoment. The
   !   ion charge is the nuclear charge less the core electrons, because
   !   the core electrons are not among the states walked below and are
   !   taken to sit on their nucleus.
   call computeIonicMoment(0)

   ! A string along axis 1 is identified by its position on the other two
   !   axes, so there are as many strings as kpoints in that plane.
   numStrings(1) = numAxialKPoints(2)*numAxialKPoints(3)
   numStrings(2) = numAxialKPoints(1)*numAxialKPoints(3)
   numStrings(3) = numAxialKPoints(1)*numAxialKPoints(2)

   ! The eigenvector array belongs to the solver. After an SCF solve it is
   !   still allocated; after a post-SCF solve it has been released. So it
   !   is allocated here exactly when it is absent, and released at the
   !   end exactly when it was allocated here.
   valeValeAllocatedHere = .not. allocated(valeVale)
   if (valeValeAllocatedHere) then
      allocate (valeVale(valeDim,numStates,spin))
   endif
   allocate (valeValeKO(valeDim,valeDim,3))
   allocate (coeffCurr(valeDim,numStates,spin))
   allocate (coeffNext(valeDim,numStates,spin))
   allocate (occupied(numStates,numKPoints,spin))

   ! Find which states are occupied. electronPopulation is a single list
   !   ordered by kpoint, then spin, then state. Its entries carry the
   !   kpoint weight, so they are not 1 or 2; all that is wanted here is
   !   whether a state holds any electrons at all.
   populationIndex = 0
   do kPointIndex = 1, numKPoints
      do spinIndex = 1, spin
         do stateIndex = 1, numStates
            populationIndex = populationIndex + 1
            occupied(stateIndex,kPointIndex,spinIndex) = &
                  & (electronPopulation(populationIndex) > smallThresh)
         enddo
      enddo
   enddo

   ! The method needs an insulator: the SAME lowest states occupied at
   !   every kpoint, with a gap above them. Otherwise the set of occupied
   !   states is not carried smoothly from one kpoint to the next and the
   !   link matrices are not even square. Count the occupied states at the
   !   first kpoint and demand that pattern everywhere.
   numOcc(:) = 0
   do spinIndex = 1, spin
      numOcc(spinIndex) = count(occupied(:,1,spinIndex))
      do kPointIndex = 1, numKPoints
         do stateIndex = 1, numStates
            if (occupied(stateIndex,kPointIndex,spinIndex) .neqv. &
                  & (stateIndex <= numOcc(spinIndex))) then
               write (20,*) "Polarization: the occupied states are not the"
               write (20,*) "  same lowest states at every kpoint, so the"
               write (20,*) "  system is not an insulator on this mesh."
               write (20,*) "  kpoint ",kPointIndex," spin ",spinIndex
               write (20,*) "  state  ",stateIndex," is occupied: ",&
                     & occupied(stateIndex,kPointIndex,spinIndex)
               write (20,*) "  occupied states at kpoint 1: ",&
                     & numOcc(spinIndex)
               stop "Polarization needs the same occupied states at all k."
            endif
         enddo
      enddo
      if (numOcc(spinIndex) == 0) then
         write (20,*) "Polarization: no occupied states, spin ",spinIndex
         stop "Polarization needs at least one occupied state."
      endif
   enddo

   allocate (linkMat(maxval(numOcc(1:spin)),maxval(numOcc(1:spin))))
   allocate (prodLinkMat(maxval(numOcc(1:spin)),maxval(numOcc(1:spin)),spin))
   allocate (stringPhase(maxval(numStrings(:)),spin))
   allocate (rawPhase(maxval(numStrings(:))))
   allocate (turns(maxval(numStrings(:))))

   minLogAbs(:,:)   = 0.0_double
   maxDiffA(:,:)    = 0.0_double
   maxDiffB(:,:)    = 0.0_double
   numNoPhaseA(:,:) = 0
   numNoPhaseB(:,:) = 0
   meanPhase(:,:)   = 0.0_double

   write (20,*)
   write (20,fmt="(a)") " Electric polarization by the Berry-phase method"
   write (20,fmt="(a,2i6)") " Occupied states at every kpoint, by spin:",&
         & numOcc(1:spin)

   if (showTrace) then
      write (20,*)
      write (20,fmt="(a)") " Trace: one row for each link of each string."
      write (20,fmt="(a)") "   arg and |det| are of the determinant of the"
      write (20,fmt="(a)") "   link matrix; sum is the running sum of arg."
      write (20,fmt="(a)") "  axis string  link  from    to spin" // &
            & "          arg        |det|          sum"
   endif

   do axis = 1, 3

      numSteps = numAxialKPoints(axis)

      do stringIndex = 1, numStrings(axis)

         ! Row "axis" of mtopKPMap lists the kpoints string by string, so
         !   this string occupies the numSteps positions after stringBase.
         stringBase  = (stringIndex - 1) * numSteps
         firstKPoint = mtopKPMap(axis,stringBase + 1)

         ! Begin at the first kpoint: read its eigenvectors (matrix code
         !   0 asks for eigenvectors and no integral matrix).
         do spinIndex = 1, spin
            call readStates(spinIndex,firstKPoint,0)
         enddo
         coeffCurr(:,:,:) = valeVale(:,1:numStates,1:spin)

         ! Start the three accumulations: a sum at zero, a product at
         !   one, and a matrix product at the identity matrix.
         sumArg(:)  = 0.0_double
         prodDet(:) = cmplx(1.0_double,0.0_double,double)
         prodLinkMat(:,:,:) = cmplx(0.0_double,0.0_double,double)
         do stateIndex = 1, size(prodLinkMat,1)
            prodLinkMat(stateIndex,stateIndex,:) = &
                  & cmplx(1.0_double,0.0_double,double)
         enddo

         do stepIndex = 1, numSteps

            ! This link runs from currKPoint to nextKPoint. The last link
            !   returns to the first kpoint of the string, which closes
            !   the loop. The k-overlap of a link is filed under its KET
            !   kpoint, and axis+2 is the matrix code of the k-overlap of
            !   this axis. For the closing link the same matrix is read
            !   from the second family of datasets (code axis+5), which
            !   holds the same numbers; see DESIGN 15.5.
            currKPoint = mtopKPMap(axis,stringBase + stepIndex)
            if (stepIndex < numSteps) then
               nextKPoint = mtopKPMap(axis,stringBase + stepIndex + 1)
               matrixCode = axis + 2
            else
               nextKPoint = firstKPoint
               matrixCode = axis + 5
            endif

            ! Read the k-overlap of this link together with the
            !   eigenvectors at its ket kpoint. The k-overlap does not
            !   depend on spin, so it is read with the first channel and
            !   the second channel reads eigenvectors only.
            call readStates(1,nextKPoint,matrixCode)
            if (spin == 2) then
               call readStates(2,nextKPoint,0)
            endif
            coeffNext(:,:,:) = valeVale(:,1:numStates,1:spin)

            do spinIndex = 1, spin
               numOccNow = numOcc(spinIndex)

               ! The link matrix between the occupied states, and the
               !   argument and log-magnitude of its determinant.
               call linkMatrix (valeDim,numStates,numOccNow,&
                     & valeValeKO(:,:,axis),coeffCurr(:,:,spinIndex),&
                     & coeffNext(:,:,spinIndex),&
                     & linkMat(1:numOccNow,1:numOccNow))
               call determinantParts (linkMat(1:numOccNow,1:numOccNow),&
                     & numOccNow,argDet,logAbsDet,zeroPivot)
               if (zeroPivot /= 0) then
                  write (20,*) "Polarization: a link matrix is singular."
                  write (20,*) "  axis ",axis," string ",stringIndex,&
                        & " link ",stepIndex
                  write (20,*) "  from kpoint ",currKPoint," to kpoint ",&
                        & nextKPoint," spin ",spinIndex
                  write (20,*) "  The occupied states at the two kpoints"
                  write (20,*) "  have no overlap in some combination."
                  stop "Polarization: singular link matrix."
               endif

               ! Form C: add the argument.
               sumArg(spinIndex) = sumArg(spinIndex) + argDet

               ! Form B: multiply by the determinant, rebuilt from its
               !   magnitude and argument.
               prodDet(spinIndex) = prodDet(spinIndex) * exp(logAbsDet) * &
                     & cmplx(cos(argDet),sin(argDet),double)

               ! Form A: multiply the link matrices in the order walked.
               prodLinkMat(1:numOccNow,1:numOccNow,spinIndex) = matmul(&
                     & prodLinkMat(1:numOccNow,1:numOccNow,spinIndex),&
                     & linkMat(1:numOccNow,1:numOccNow))

               ! Keep the smallest determinant magnitude seen on this
               !   axis. A value well below one says the mesh step is too
               !   coarse for the states to be followed reliably.
               minLogAbs(axis,spinIndex) = &
                     & min(minLogAbs(axis,spinIndex),logAbsDet)

               if (showTrace) then
                  write (20,fmt="(i6,i7,i6,i6,i6,i5,3f13.8)") axis,&
                        & stringIndex,stepIndex,currKPoint,nextKPoint,&
                        & spinIndex,argDet,exp(logAbsDet),sumArg(spinIndex)
               endif
            enddo

            ! The ket of this link is the bra of the next one, so each
            !   kpoint's eigenvectors are read only once per string.
            coeffCurr(:,:,:) = coeffNext(:,:,:)
         enddo

         ! The string is closed. Its phase is MINUS the accumulated
         !   argument, brought into the interval (-pi, +pi].
         do spinIndex = 1, spin
            numOccNow = numOcc(spinIndex)

            phaseC = wrapPhase(-sumArg(spinIndex))
            stringPhase(stringIndex,spinIndex) = phaseC

            ! Form B has no argument if its product has underflowed to
            !   exactly zero, which can happen on a long string.
            if (abs(prodDet(spinIndex)) > 0.0_double) then
               phaseB = wrapPhase(-atan2(aimag(prodDet(spinIndex)),&
                     & real(prodDet(spinIndex),double)))
               maxDiffB(axis,spinIndex) = max(maxDiffB(axis,spinIndex),&
                     & abs(wrapPhase(phaseB - phaseC)))
            else
               numNoPhaseB(axis,spinIndex) = numNoPhaseB(axis,spinIndex)+1
            endif

            ! Form A likewise has no phase if the product of the link
            !   matrices has become exactly singular by underflow.
            call determinantParts (&
                  & prodLinkMat(1:numOccNow,1:numOccNow,spinIndex),&
                  & numOccNow,argProduct,unusedLog,zeroPivot)
            if (zeroPivot == 0) then
               phaseA = wrapPhase(-argProduct)
               maxDiffA(axis,spinIndex) = max(maxDiffA(axis,spinIndex),&
                     & abs(wrapPhase(phaseA - phaseC)))
            else
               numNoPhaseA(axis,spinIndex) = numNoPhaseA(axis,spinIndex)+1
            endif
         enddo
      enddo ! stringIndex

      ! Combine the strings of this axis into one phase per channel.
      do spinIndex = 1, spin
         rawPhase(1:numStrings(axis)) = &
               & stringPhase(1:numStrings(axis),spinIndex)
         call combineStrings (stringPhase(1:numStrings(axis),spinIndex),&
               & numStrings(axis),meanPhase(axis,spinIndex),&
               & devPhase(axis,spinIndex),lowPhase(axis,spinIndex),&
               & highPhase(axis,spinIndex),coherence(axis,spinIndex),&
               & turns(1:numStrings(axis)))

         if (showDetail) then
            write (20,*)
            write (20,fmt="(a,i2,a,i2)") " Detail: the strings of axis ",&
                  & axis,", spin ",spinIndex
            write (20,fmt="(a)") "   Each string is named by its first"//&
                  & " kpoint (index, then Cartesian"
            write (20,fmt="(a)") "   components in 1/bohr). The phase"//&
                  & " as computed lies in (-pi,+pi];"
            write (20,fmt="(a)") "   whole turns are then added to"//&
                  & " place every string near the others."
            write (20,fmt="(a)") " string kpoint       kx         ky"//&
                  & "         kz    computed turns       placed"
            do stringIndex = 1, numStrings(axis)
               firstKPoint = mtopKPMap(axis,(stringIndex-1)*numSteps + 1)
               write (20,fmt="(i7,i7,3f11.6,f12.8,i6,f13.8)") stringIndex,&
                     & firstKPoint,kPoints(:,firstKPoint),&
                     & rawPhase(stringIndex),turns(stringIndex),&
                     & stringPhase(stringIndex,spinIndex)
            enddo
         endif
      enddo
   enddo ! axis

   ! From phases to the polarization. Each occupied state holds
   !   electronsPerState electrons, and an electron has charge -1 in
   !   these units, hence the minus sign.
   electronsPerState = 2.0_double / real(spin,double)
   elecP(:,:) = 0.0_double
   do spinIndex = 1, spin
      do axis = 1, 3
         elecP(:,spinIndex) = elecP(:,spinIndex) - &
               & (electronsPerState / realCellVolume) * &
               & (meanPhase(axis,spinIndex) / (2.0_double * pi)) * &
               & realVectors(:,axis)
      enddo
   enddo

   ionP(:)   = xyzIonMoment(:) / realCellVolume
   totalP(:) = ionP(:)
   do spinIndex = 1, spin
      totalP(:) = totalP(:) + elecP(:,spinIndex)
   enddo

   ! The quantum of direction a is the lattice vector R_a divided by the
   !   cell volume (times the electron charge, which is 1 here). Write
   !   the total as a combination of the three quanta, and remove the
   !   whole multiples. invRealVectors(:,a) dotted with a Cartesian
   !   vector gives its component along lattice vector a, as a fraction
   !   of that vector.
   do axis = 1, 3
      quantum(:,axis) = realVectors(:,axis) / realCellVolume
      fracP(axis) = realCellVolume * sum(totalP(:)*invRealVectors(:,axis))
      quantaRemoved(axis) = nint(fracP(axis))
      fracP(axis) = fracP(axis) - real(quantaRemoved(axis),double)
   enddo
   printedP(:) = 0.0_double
   do axis = 1, 3
      printedP(:) = printedP(:) + fracP(axis) * quantum(:,axis)
   enddo

   xyzP(:,1) = printedP(:) * toCoulombPerM2
   xyzP(:,2) = xyzP(:,1)

   ! Report to the log.
   if (showDetail) then
      call writeIonDetail (realCellVolume,toCoulombPerM2)
   endif

   write (20,*)
   write (20,fmt="(a)") " Phase of each lattice direction, combined"//&
         & " over its strings (radians)"
   write (20,fmt="(a)") "  axis spin strings         mean      std dev"//&
         & "       lowest      highest  coherence"
   do axis = 1, 3
      do spinIndex = 1, spin
         write (20,fmt="(i6,i5,i8,4f13.8,f11.8)") axis,spinIndex,&
               & numStrings(axis),meanPhase(axis,spinIndex),&
               & devPhase(axis,spinIndex),lowPhase(axis,spinIndex),&
               & highPhase(axis,spinIndex),coherence(axis,spinIndex)
      enddo
   enddo

   write (20,*)
   write (20,fmt="(a)") " Quality of the links, and agreement of the"//&
         & " three ways of accumulating"
   write (20,fmt="(a)") " a string's phase (C: sum of arguments, used"//&
         & " above; A: one determinant"
   write (20,fmt="(a)") " of the matrix product; B: argument of the"//&
         & " product of determinants)"
   write (20,fmt="(a)") "  axis spin    min |det|    max |A-C|"//&
         & "    max |B-C|  strings without A, B"
   do axis = 1, 3
      do spinIndex = 1, spin
         write (20,fmt="(i6,i5,3es13.4,2i10)") axis,spinIndex,&
               & exp(minLogAbs(axis,spinIndex)),maxDiffA(axis,spinIndex),&
               & maxDiffB(axis,spinIndex),numNoPhaseA(axis,spinIndex),&
               & numNoPhaseB(axis,spinIndex)
      enddo
   enddo

   write (20,*)
   write (20,fmt="(a)") " Phase / (2 pi): the average position of the"//&
         & " electrons along each lattice"
   write (20,fmt="(a)") " vector, as a fraction of that vector"
   do spinIndex = 1, spin
      write (20,fmt="(a,i2,3f14.10)") "   spin",spinIndex,&
            & meanPhase(:,spinIndex) / (2.0_double * pi)
   enddo

   write (20,*)
   write (20,fmt="(a)") " Polarization: x, y, z in e/bohr^2, then"//&
         & " x, y, z in C/m^2"
   do spinIndex = 1, spin
      call writeElectronicLine (20,spinIndex)
   enddo
   call writeCommonLines (20)
   write (20,fmt="(a,3i6)") " Whole quanta removed, by direction:  ",&
         & quantaRemoved(:)
   write (20,fmt="(a)") " The polarization is defined only up to whole"//&
         & " multiples of the quanta."
   write (20,fmt="(a)") " The quantum used for direction a is e * R_a / V"//&
         & " (R_a: lattice vector,"
   write (20,fmt="(a)") " V: cell volume). Only differences between"//&
         & " structures are measurable."

   ! Write the output files, one per spin channel.
   !   Only the first line of a file belongs to its channel; the rest
   !   are properties of the whole calculation (the ions have no spin,
   !   and the total sums both channels), so they are the same in both
   !   files and each file can be read on its own.
   do spinIndex = 1, spin
      call writeElectronicLine (179+spinIndex,spinIndex)
      call writeCommonLines (179+spinIndex)
      flush (179+spinIndex)
   enddo

   ! Release what was allocated here. On the SCF path the eigenvector
   !   array is the solver's and is left for the solver's own cleanup.
   deallocate (valeValeKO)
   deallocate (coeffCurr)
   deallocate (coeffNext)
   deallocate (occupied)
   deallocate (linkMat)
   deallocate (prodLinkMat)
   deallocate (stringPhase)
   deallocate (rawPhase)
   deallocate (turns)
   if (valeValeAllocatedHere) then
      deallocate (valeVale)
   endif

   ! Record the end of the calculation
   call timeStampEnd(33)

   contains

      ! Read, for one spin channel and one kpoint, the eigenvectors and
      !   the integral matrix named by the code (0: none) from whichever
      !   set of files this run uses.
      subroutine readStates (readSpin,readKPoint,readCode)

         use O_SecularEquation, only: readDataSCF, readDataPSCF

         implicit none

         integer, intent(in) :: readSpin, readKPoint, readCode

         if (inSCF == 1) then
            call readDataSCF(readSpin,readKPoint,numStates,readCode)
         else
            call readDataPSCF(readSpin,readKPoint,numStates,readCode)
         endif

      end subroutine readStates


      ! Write the electronic polarization of one spin channel as a
      !   labelled line. With spin polarization the label names the
      !   channel; without it there is only one channel to name.
      subroutine writeElectronicLine (writeUnit,channel)

         implicit none

         integer, intent(in) :: writeUnit, channel

         character(len=24) :: electronicLabel

         if (spin == 2) then
            write (electronicLabel,fmt="(a,i1)") "electronic, spin ",channel
         else
            electronicLabel = "electronic"
         endif
         call writeVectorLine (writeUnit,electronicLabel,elecP(:,channel))

      end subroutine writeElectronicLine


      ! Write the labelled lines that belong to the whole calculation
      !   and not to one spin channel.
      subroutine writeCommonLines (writeUnit)

         implicit none

         integer, intent(in) :: writeUnit

         integer :: direction
         character(len=24) :: quantumLabel

         call writeVectorLine (writeUnit,"ionic",ionP(:))
         call writeVectorLine (writeUnit,"total, as computed",totalP(:))
         call writeVectorLine (writeUnit,"total, as printed",printedP(:))
         do direction = 1, 3
            write (quantumLabel,fmt="(a,i1)") "quantum, direction ",&
                  & direction
            call writeVectorLine (writeUnit,quantumLabel,&
                  & quantum(:,direction))
         enddo
         write (writeUnit,fmt="(1x,a24,3es17.8)") &
               & "total / quantum         ",fracP(:)

      end subroutine writeCommonLines


      ! One labelled line: a Cartesian vector in electrons per square
      !   bohr, then the same vector in coulombs per square metre.
      subroutine writeVectorLine (writeUnit,label,vector)

         implicit none

         integer, intent(in) :: writeUnit
         character(len=*), intent(in) :: label
         real(kind=double), dimension(3), intent(in) :: vector

         character(len=24) :: paddedLabel

         paddedLabel = label
         write (writeUnit,fmt="(1x,a24,6es17.8)") paddedLabel,vector(:),&
               & vector(:) * toCoulombPerM2

      end subroutine writeVectorLine

end subroutine computeMTOPPolarization


! Reduce an angle by whole turns into the interval from -pi (excluded) to
!   +pi (included).
function wrapPhase (angle)

   use O_Kinds
   use O_Constants, only: pi

   implicit none

   real(kind=double) :: wrapPhase
   real(kind=double), intent(in) :: angle

   wrapPhase = angle - 2.0_double * pi * &
         & real(ceiling((angle - pi) / (2.0_double * pi)),double)

end function wrapPhase


! Form the matrix of one link between the occupied states,
!
!!    M = C_bra^H  T  C_ket
!
!   where T is the k-overlap of the link in the basis of the Bloch sums
!   (rows for the bra kpoint, columns for the ket kpoint), C_bra and
!   C_ket hold the eigenvector coefficients of the occupied states at the
!   two kpoints as columns, and ^H is the conjugate transpose. Element
!   (m,n) is the matrix element of exp(-i b.r) between occupied state m
!   at the bra kpoint and occupied state n at the ket kpoint.
!
! The bra coefficients are conjugated because a bra is the complex
!   conjugate of a wave function. The k-overlap itself is neither
!   conjugated nor transposed: it is not Hermitian, and doing either
!   would exchange the roles of the two kpoints.
subroutine linkMatrix (valeDim,numStates,numOcc,kOverlap,coeffBra,&
      & coeffKet,linkMat)

   use O_Kinds
   use zgemmInterface

   implicit none

   ! Define passed parameters.
   integer, intent(in) :: valeDim   ! Number of basis functions.
   integer, intent(in) :: numStates ! States stored at each kpoint.
   integer, intent(in) :: numOcc    ! Occupied states: the lowest numOcc.
   complex(kind=double), dimension(valeDim,valeDim), &
         & intent(in) :: kOverlap
   complex(kind=double), dimension(valeDim,numStates), &
         & intent(in) :: coeffBra, coeffKet
   complex(kind=double), dimension(numOcc,numOcc), intent(out) :: linkMat

   ! Define local variables.
   complex(kind=double), allocatable, dimension(:,:) :: kOverlapTimesKet
   complex(kind=double) :: one, zero

   one  = cmplx(1.0_double,0.0_double,double)
   zero = cmplx(0.0_double,0.0_double,double)

   ! First T times the occupied columns of C_ket ...
   allocate (kOverlapTimesKet(valeDim,numOcc))
   call zgemm ('N','N',valeDim,numOcc,valeDim,one,kOverlap,valeDim,&
         & coeffKet,valeDim,zero,kOverlapTimesKet,valeDim)

   ! ... then the conjugate transpose ('C') of the occupied columns of
   !   C_bra times that.
   call zgemm ('C','N',numOcc,numOcc,valeDim,one,coeffBra,valeDim,&
         & kOverlapTimesKet,valeDim,zero,linkMat,numOcc)

   deallocate (kOverlapTimesKet)

end subroutine linkMatrix


! Combine the phases of the strings of one lattice direction.
!
! Each string's phase arrives in (-pi,+pi], but a phase is only known up
!   to whole turns (multiples of 2 pi). Two strings whose phases are
!   really close together can therefore arrive nearly 2 pi apart, one
!   just below +pi and the other just above -pi, and a plain average of
!   the two would land near zero: wrong by half a turn. So the strings
!   are first placed on a common turn.
!
! To do that without favouring any string, each phase is treated as a
!   point on the unit circle, (cos, sin). The direction of the SUM of
!   those points is the "centre" (a circular mean), and it does not
!   depend on which turn any phase was reported on. Each phase is then
!   moved by whole turns to lie within pi of the centre, after which the
!   ordinary mean, standard deviation, lowest and highest are meaningful.
!
! The length of the summed vector divided by the number of strings is
!   the "coherence": 1 when all the strings agree, and near 0 when they
!   are spread all the way round the circle. In the latter case there is
!   no meaningful centre and the mean should not be trusted; the number
!   is returned so the reader can judge. Nothing here looks at the ions.
!
! The standard deviation divides by the number of strings and not by one
!   less: the strings are the whole mesh, not a sample of a larger set.
subroutine combineStrings (phase,numPhases,mean,stdDev,low,high,&
      & coherence,turns)

   use O_Kinds
   use O_Constants, only: pi

   implicit none

   ! Define passed parameters.
   integer, intent(in) :: numPhases
   real(kind=double), dimension(numPhases), intent(inout) :: phase ! In:
         ! as computed. Out: moved by whole turns onto a common turn.
   real(kind=double), intent(out) :: mean, stdDev, low, high, coherence
   integer, dimension(numPhases), intent(out) :: turns ! Turns added.

   ! Define local variables.
   integer :: i
   real(kind=double) :: sumCos, sumSin, centre

   sumCos = sum(cos(phase(:)))
   sumSin = sum(sin(phase(:)))
   coherence = sqrt(sumCos**2 + sumSin**2) / real(numPhases,double)
   centre = atan2(sumSin,sumCos)

   do i = 1, numPhases
      turns(i) = nint((centre - phase(i)) / (2.0_double * pi))
      phase(i) = phase(i) + 2.0_double * pi * real(turns(i),double)
   enddo

   mean   = sum(phase(:)) / real(numPhases,double)
   stdDev = sqrt(sum((phase(:) - mean)**2) / real(numPhases,double))
   low    = minval(phase(:))
   high   = maxval(phase(:))

end subroutine combineStrings


! Show how the ionic part of the polarization is built, atom by atom:
!   each atom's ion charge (nuclear charge less its core electrons), its
!   Cartesian position, the product of the two divided by the cell
!   volume, and the running sum, which ends at the ionic polarization.
!   The charges and positions are formed exactly as computeIonicMoment
!   (atomicSites.f90) forms them.
subroutine writeIonDetail (cellVolume,toCoulombPerM2)

   use O_Kinds
   use O_AtomicSites, only: numAtomSites, atomSites, coreDim
   use O_PotTypes, only: potTypes
   use O_ElementData, only: coreCharge

   implicit none

   ! Define passed parameters.
   real(kind=double), intent(in) :: cellVolume
   real(kind=double), intent(in) :: toCoulombPerM2

   ! Define local variables.
   integer :: atom
   real(kind=double) :: nuclearCharge, ionCharge
   real(kind=double), dimension(3) :: contribution, runningSum

   write (20,*)
   write (20,fmt="(a)") " Detail: the ionic polarization, atom by atom"
   write (20,fmt="(a)") "   charge = nuclear charge less core electrons;"//&
         & " position in bohr;"
   write (20,fmt="(a)") "   contribution = charge * position / cell"//&
         & " volume, in e/bohr^2"
   write (20,fmt="(a)") "   atom  charge   position x, y, z   then"//&
         & "   contribution x, y, z   then   running sum x, y, z"

   runningSum(:) = 0.0_double
   do atom = 1, numAtomSites
      nuclearCharge = potTypes(atomSites(atom)%atomTypeAssn)%nucCharge
      ionCharge = nuclearCharge
      if (coreDim /= 0) then
         ionCharge = nuclearCharge - sum(coreCharge(:,int(nuclearCharge)))
      endif
      contribution(:) = ionCharge * atomSites(atom)%cartPos(:) / cellVolume
      runningSum(:) = runningSum(:) + contribution(:)
      write (20,fmt="(i7,f8.2,3f11.6,6es14.6)") atom,ionCharge,&
            & atomSites(atom)%cartPos(:),contribution(:),runningSum(:)
   enddo
   write (20,fmt="(a,3es14.6)") "   ionic polarization (C/m^2):",&
         & runningSum(:) * toCoulombPerM2

end subroutine writeIonDetail

#endif

end module O_MTOP
