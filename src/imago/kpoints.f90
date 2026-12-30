!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_KPoints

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

   integer :: kPointStyleCode ! In all cases the kpoint information is read from
         !   a separate file than the imago.dat file. This separates the atomic
         !   description (basis and potential) in the imago.dat file and the
         !   kpoint mesh in a separate file. The code value in that file will
         !   cause the kpoints to be set up in different ways. If 0 then the
         !   kpoints will be read as an explicit list. If 1 then the kpoints
         !   will be read as a mesh definition along
         !      with a specific shift.
         !   If 2 then the kpoints will be read as a minimum density that
         !      will be applied along each axis. Additionally a specific
         !      shift is also read in.
   integer :: kPointIntgCode ! For each kpoint mesh it may be possible to use a
         !   variety of different integration methods from simple histograms to
         !   linear analytic tetrahedron (LAT) integration, etc. There are some
         !   constraints to be aware of. If the kpoints are given in the form of
         !   a regular grid (not necessarily square) then any LAT method can be
         !   used. A regular grid will certainly be present for kPointStyleCode
         !   values of 1 and 2, but for kPointStyleCode 0 it is possible that
         !   the mesh will not be regular. It is the responsibilty of the user
         !   to know whether or not a LAT method can be used if they provide the
         !   kPoints as an explicit list with kPointStyleCode 0. If
         !   kPointIntgCode=0 then the histogram method will be used. If
         !   kPointIntgCode=1 then the LAT method will be used.
   integer :: numKPoints ! The number of kpoints in the system.
   integer :: numPaths ! The number of discontinuous high-sym. KP paths.
   integer :: numPathKP ! Number of kpoints that will be used to create the
         !   path between the high symmetry kpoints.
   integer :: isCartesian ! 1 = yes, 0 = no (Are the high symmetry kpoints
         !   given in cartesian coordinates?)
   integer :: numTotalHighSymKP ! Total number of high symmetry kpoints over
         !   all paths.
   integer, dimension (dim3) :: numAxialKPoints ! Number of kpoints along each
         !   of the a, b, c axes defining the kpoint mesh. This is only used
         !   if the kPointStyleCode equals 1 or 2.
   integer, dimension (dim3) :: numAxialMTOP_KP ! Number of kpoints along
         !   each of the a,b,c axes defining the kpoint mesh. This is only
         !   used if either doMTOP_SCF or doMTOP_PSCF flag is set to 1.
   integer, allocatable, dimension (:) :: numHighSymKP ! Number of high
         !   symmetry kpoints that define the vertices of each path to be taken
         !   for the band diagram.
   integer, allocatable, dimension (:,:) :: mtopKPMap ! Map between the
         !   desired sequence of kpoints for MTOP calculations and the one-
         !   dimensional list of kpoints.
   integer, allocatable, dimension (:,:) :: prevKPoint ! For each kpoint
         !   (first index) and each of the a,b,c axes (second index), the
         !   kpoint that sits one mesh step BEFORE it on its MTOP string
         !   along that axis. The first kpoint of a string takes the last
         !   kpoint of the same string as its predecessor, because the
         !   string is a closed loop across the Brillouin zone. Built with
         !   mtopKPMap and only used for MTOP calculations.
   real (kind=double) :: minKPointDensity ! The minimum number of kpoints per
         !   unit reciprocal-space volume (Bohr^-3). The total kpoint count is
         !   at least minKPointDensity * recipCellVolume, distributed as
         !   uniformly as possible across the three axes. Only used when
         !   kPointStyleCode equals 2.
   real (kind=double), dimension (dim3) :: kPointShift ! Fractional amount to
         !   shift the kpoint mesh by along each of the a,b,c axes. This is
         !   only used if the kPointStyleCode equals 1 or 2.
   logical :: isAutoShift ! True when the kp file requested an
         !   automatic shift (the sentinel -1 -1 -1); resolveShift
         !   then selects the shift from the resolved counts and the
         !   point group (DESIGN 3.9).  Set in readKPoints.
   real (kind=double), dimension (dim3) :: kPointShiftMTOP ! Fractional amount
         !   to shift the kpoint mesh by along each of the a,b,c axes. This is
         !   only used if either doMTOP_SCF or doMTOP_PSCF flag is set to 1.
   real (kind=double), allocatable, dimension (:) :: kPointWeight ! The
         !   weight assigned to each kpoint.
   real (kind=double), allocatable, dimension (:,:) :: kPoints ! The acutal
         !   kpoints.  The first dimension holds the three cartesian xyz
         !   coordinates.  The second dimension is the index over the number
         !   of kpoints.
   real (kind=double), allocatable, dimension (:,:,:) :: highSymKP ! These
         !   are the high symmetry kpoints of the requested path.  The first
         !   dimension holds the three space coordinates of the kpoints
         !   to be indexed by the second dimension (numHighSymKP). The last
         !   dimension indexes which discrete path these points define.
   real (kind=double), allocatable, dimension (:) :: pathKPointMag ! Distance
         !   magnitudes of kpoints on the path for band diagrams.
   complex (kind=double), allocatable, dimension (:,:) :: phaseFactor ! The
         !   cosine and sine of the dot product between each kpoint and each
         !   real space superlattice vector.
   character*1, allocatable, dimension (:,:) :: highSymKPChar ! The characters
         !   that identify each point on the high symmetry kpoint paths.
   integer :: numPointOps ! Number of point group operations for IBZ
         !   symmetry reduction. Read from the kpoint input file for style
         !   codes 1 and 2. These are the rotational parts of the space
         !   group operations (translations stripped). The number read
         !   is the number on file; computeRealPointOps, the first
         !   routine to use the operations, resets it to the number that
         !   the loaded lattice has, which is smaller for a supercell
         !   with unequal repeat counts. Every array of operations is
         !   indexed from 1 to this number.
   real (kind=double), allocatable, dimension (:,:,:) :: convAbcPointOps
         !   The 3x3 rotation matrices for each point group operation,
         !   in their conventional-cell-abc fractional form as written
         !   in share/spaceDB/<sg> and carried verbatim by the kp file
         !   (makeinput.py applies no producer-side transform). Each
         !   file row is read into the matching array ROW, so the array
         !   holds the standard crystallographic R (acting as r' = R*r),
         !   NOT its transpose. computeRealPointOps conjugates these
         !   into the loaded direct basis (R_loaded = T^{-1} R T,
         !   T = Lc^{-1} L) and computeRecipPointOps takes the inverse
         !   transpose for the reciprocal basis. Dimensions:
         !   (3, 3, numPointOps).  See DESIGN 2.7.
   real (kind=double), allocatable, dimension (:,:) :: convAbcFracTrans
         !   The translation vector for each point group operation, in
         !   the same on-disk conventional-cell-abc fractional form as
         !   convAbcPointOps above.  For symmorphic space groups all
         !   entries are zero; for non-symmorphic groups (e.g. Fd-3m)
         !   some operations carry non-zero translations (screw axes,
         !   glide planes).  Conjugated into the loaded real lattice's
         !   abc basis by computeRealPointOps and consumed by
         !   buildAtomPerm to form the real-space atom mapping
         !   r_B = R * r_A + t.  Dimensions: (3, numPointOps).
   real (kind=double), dimension (3, 3) :: convLattice
         !   The conventional-cell matrix in Bohr, read from the kp
         !   file's CONV_LATTICE block.  Each CONV_LATTICE line is one
         !   conventional lattice vector, so the ROWS are the vectors
         !   (the transpose of the column-vector matrix Lc that
         !   computeRealPointOps builds the change of basis T = Lc^{-1}
         !   L from). Note this row layout is the TRANSPOSE of
         !   O_Lattice's realVectors, whose columns are the vectors.
         !   It is the one conventional cell even when the skeleton
         !   asked for a supercell. Style code 0, which has no such
         !   block, sets it to the loaded cell in this same row layout.
         !   See DESIGN 2.7.
   character (len=4) :: cellMode
         !   Cell-mode flag read from the kp file's CELL_MODE block --
         !   'full' when the skeleton asked for the conventional cell,
         !   'prim' when it asked for a primitive reduction. It is a
         !   record of that request and is echoed to the output; no
         !   routine selects a path from it, because the change of
         !   basis in computeRealPointOps is formed from the two
         !   lattices themselves. Style code 0 sets it to 'full'. See
         !   DESIGN 2.7.
   real (kind=double), allocatable, dimension (:,:,:) :: abcRecipPointOps
         !   The point group operations converted to reciprocal-space abc
         !   coordinates using the real and reciprocal lattice vectors.
         !   Computed by computeRecipPointOps. Dims: (3,3,numPointOps).
   real (kind=double), allocatable, dimension (:,:,:) :: abcRealPointOps
         !   The point group operations transformed into the basis of the
         !   real-space lattice currently loaded in O_Lattice. That
         !   lattice may be the full conventional cell or a primitive
         !   reduction of it -- whichever the skeleton's `full`/`prim`
         !   flag and applySpaceGroup produced. Computed by
         !   computeRealPointOps. This is the real-space sibling of
         !   abcRecipPointOps: rotations stored here act on atom
         !   positions expressed in fractional coordinates of that real
         !   lattice; rotations stored in abcRecipPointOps act on kpoints
         !   expressed in fractional coordinates of the matching
         !   reciprocal lattice. buildAtomPerm consumes these.
         !   Dimensions: (3, 3, numPointOps).
   real (kind=double), allocatable, dimension (:,:,:) :: xyzRealPointOps
         !   The same point group operations again, in CARTESIAN form.
         !   Needed because the momentum operator is a vector: when an
         !   optical matrix element computed at an irreducible kpoint is
         !   unfolded onto a member of that point's star, its three
         !   Cartesian components MIX, and permuting atoms is not enough
         !   (DESIGN 13). A fractional vector f sits at Cartesian r = L f
         !   with L the lattice vectors as columns, so these are
         !   L R_abc L^-1 built from abcRealPointOps by
         !   computeXyzPointOps. Dimensions: (3, 3, numPointOps).
   real (kind=double), allocatable, dimension (:,:) :: abcRealFracTrans
         !   Per-operation fractional translation vectors transformed
         !   into the same real-space abc basis as abcRealPointOps -- the
         !   basis of whichever cell O_Lattice currently holds, not
         !   necessarily a primitive one. buildAtomPerm forms
         !   r_B = R * r_A + t entirely in that basis, so both the
         !   rotation matrix and the translation vector must already live
         !   in it before the routine runs. Dimensions: (3, numPointOps).
   integer :: numFullMeshKP ! The total number of kpoints in the full uniform
         !   mesh BEFORE IBZ reduction. This is the product of
         !   numAxialKPoints(1) * numAxialKPoints(2) * numAxialKPoints(3). Only
         !   set when the mesh is built internally (style codes 1, 2).
   integer, allocatable, dimension (:) :: fullKPToIBZKPMap
         !   Maps each full-mesh kpoint index (1..numFullMeshKP) to its IBZ
         !   representative kpoint index (1..numKPoints). Used by LAT
         !   integration to unfold eigenvalues from the IBZ to the full mesh:
         !   eigenValues(band, fullKPToIBZKPMap(k), spin). Only allocated when
         !   the mesh is built internally (style codes 1, 2).
   integer, allocatable, dimension (:) :: &
         & fullKPToIBZOpMap
         !   For each full-mesh kpoint index (1..numFullMeshKP), the index of
         !   the point group operation R such that R(k_IBZ) = k_full -- i.e.,
         !   the forward-direction operation that maps the IBZ representative to
         !   this full-mesh kpoint. For an IBZ representative itself, the stored
         !   value is 1 (the identity operation, which is always first in the
         !   space group database). Used together with atomPerm to distribute
         !   eigenvector-dependent properties (Q*, bond order) across the star
         !   of each IBZ kpoint. Only allocated for style codes 1 and 2.
   integer :: numTetrahedra ! The total number of tetrahedra tiling the
         !   reciprocal cell. Equal to 6 * numTetraDiagonals * nA * nB * nC.
   integer :: numTetraDiagonals ! How many of a grid box's four long diagonals
         !   the box is cut along. Each diagonal yields six tetrahedra that
         !   tile the box, so cutting along all four and giving every
         !   tetrahedron a quarter weight averages four valid decompositions.
         !   That average is what the crystal point group carries onto itself;
         !   a single diagonal is not, because an operation can send the chosen
         !   diagonal to one of the other three (DESIGN 1.2). Read from the
         !   kpoint file, so the SCF and PSCF phases each carry their own
         !   value. 4 by default; 1 selects the cheaper single-cut form, which
         !   is sound for a totals-only run and for the SCF occupation path.
   integer :: symmetrizeLATPartials ! 1 = average atom-resolved tetrahedron
         !   results over the point group before writing them; 0 = leave them
         !   as integrated. On by default. This is what makes symmetry-
         !   equivalent atoms come out equal on lattices where the
         !   decomposition alone cannot manage it, hexagonal and rhombohedral
         !   among them, and it is an integration setting rather than an
         !   output one: averaging the result over the group is the same
         !   operation as averaging each k-point's weight over its star
         !   (DESIGN 1.7). Read from the kpoint file beside the two above.
   real (kind=double) :: tetraVol ! The BZ fraction for each tetrahedron: 1 /
         !   numTetrahedra. Note this needs no separate factor for the
         !   diagonal count: more tetrahedra make it proportionally smaller,
         !   which is exactly the share each decomposition should carry.
   integer, allocatable, dimension (:,:) :: tetrahedra
         !   The four corner kpoint indices for each tetrahedron. Dimensions:
         !   (4, numTetrahedra). Indices reference the full uniform mesh
         !   (1..numFullMeshKP), NOT the IBZ-reduced list.

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains

subroutine readKPoints(readUnit, writeUnit)

   ! Include the modules we need
   use O_Kinds
   use O_Constants, only: dim3

   ! Import necessary subroutine modules.
   use O_ReadDataSubs

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! passed parameters
   integer, intent(in)    :: readUnit   ! The unit number of the file from
                                        ! which we are reading.
   integer, intent(in)    :: writeUnit  ! The unit number of the file to which
                                        ! we are writing.

   ! Define the local variables used in this subroutine.
   integer :: i ! Loop index variable.
   integer :: counter ! Dummy variable to read the kpoint index number.

   ! Read the kpoint definition style code. I.e., how the mesh should be
   !   constructed.
   call readData(readUnit,writeUnit,kPointStyleCode,len('KPOINT_STYLE_CODE'),&
         & 'KPOINT_STYLE_CODE')

   ! Read the code that defines the type of integration method to be used.
   !   I.e., Weighted sums, tetrahedral, etc.
   call readData(readUnit,writeUnit,kPointIntgCode,len('KPOINT_INTG_CODE'),&
         & 'KPOINT_INTG_CODE')

   ! Read how many of each grid box's four long diagonals to cut along when
   !   building tetrahedra, and whether to average atom-resolved tetrahedron
   !   results over the point group before writing them. Both are properties
   !   of the kpoint integration and both are read here rather than from the
   !   main input file so that the SCF and PSCF phases, which read separate
   !   kpoint files, can choose independently. They are read unconditionally
   !   to keep one file format, and simply go unused when the Gaussian
   !   integration method was requested.
   call readData(readUnit,writeUnit,numTetraDiagonals,&
         & len('NUM_TETRA_DIAGONALS'),'NUM_TETRA_DIAGONALS')
   call readData(readUnit,writeUnit,symmetrizeLATPartials,&
         & len('SYMMETRIZE_LAT_PARTIALS'),'SYMMETRIZE_LAT_PARTIALS')

   ! Refuse a diagonal count that the decomposition has no meaning for. Only
   !   1 and 4 are sensible: 4 averages every distinct way of cutting a box
   !   and is what makes the decomposition point-group invariant, while 1 is
   !   the historical single-cut form. Values of 2 or 3 would average an
   !   arbitrary subset of the diagonals, which is neither cheaper in any
   !   useful sense nor symmetric, so they are rejected rather than quietly
   !   accepted (DESIGN 1.2).
   if ((kPointIntgCode == 1) .and. (numTetraDiagonals /= 1) .and. &
         & (numTetraDiagonals /= 4)) then
      write (writeUnit,*) 'NUM_TETRA_DIAGONALS must be 1 or 4, not ',&
            & numTetraDiagonals
      write (writeUnit,*) 'Use 4 (the default) for a decomposition that the'
      write (writeUnit,*) 'crystal point group carries onto itself, or 1 for'
      write (writeUnit,*) 'the cheaper single-cut form.'
      call flush (writeUnit)
      stop 'readKPoints: invalid NUM_TETRA_DIAGONALS'
   endif

   ! Depending on kPointStyleCode we will read the associated relevant data.
   if (kPointStyleCode == 0) then ! Read an explicit list of kpoints.

      ! Read the number of kpoints.
      call readData(readUnit,writeUnit,numKPoints,len('NUM_BLOCH_VECTORS'),&
            & 'NUM_BLOCH_VECTORS')

      ! Read the number of kpoints requested on each axis.
      call readData(readUnit,writeUnit,3,numAxialKPoints,&
            & len('NUM_AXIAL_KPOINTS'),'NUM_AXIAL_KPOINTS')

      ! Allocate space to hold the kpoints and their weighting factors.
      allocate (kPoints(dim3,numKPoints))
      allocate (kPointWeight(numKPoints))

      ! Read past the 'NUM_WEIGHT_KA_KB_KC' header.
      call readAndCheckLabel(readUnit,writeUnit,len('NUM_WEIGHT_KA_KB_KC'),&
            & 'NUM_WEIGHT_KA_KB_KC')

      ! Note that the values read in here are in terms of a,b,c fractional
      !   coordinates. Later, after the reciprocal lattice has been initialized
      !   these values will be changed into x,y,z cartesian coordinates.
      do i = 1, numKPoints
         read (readUnit,*) counter, kPointWeight(i), kPoints(1:dim3,i)
         write (writeUnit,fmt="(i5,1x,4f15.8)") counter, kPointWeight(i), &
               & kPoints(1:dim3,i)
      enddo
      call flush (writeUnit)

   elseif (KPointStyleCode == 1) then
      ! Read axial kpoint counts, a shift, and the point group operations needed
      !   for IBZ symmetry reduction. This format is produced by makeinput.py
      !   mesh mode (-kp/-scfkp/-pscfkp).

      ! Read the number of kpoints along each a,b,c axis.
      call readData(readUnit,writeUnit,3,&
            & numAxialKPoints,len('NUM_KP_A_B_C'),&
            & 'NUM_KP_A_B_C')

      ! Read the fractional distance that the uniform mesh should be shifted
      !   away from the origin along each a,b,c axis.
      call readData(readUnit,writeUnit,3,kPointShift,&
            & len('KP_SHIFT_A_B_C'),&
            & 'KP_SHIFT_A_B_C')

      ! An all -1 shift is the AUTO sentinel: imago selects the
      !   shift later, once the counts are known (DESIGN 3.9).  A
      !   real shift lies in [0,1), so the sentinel is unmistakable.
      isAutoShift = all(abs(kPointShift(:) + 1.0_double) < 1.0e-6_double)

      ! Read the number of point group operations for IBZ reduction.
      !   These are the rotational parts of the space group symmetry
      !   operations, expressed in their on-disk conventional-cell-abc
      !   fractional form -- byte-identical to share/spaceDB/<sg>.
      !   computeRealPointOps and computeRecipPointOps rebase them
      !   into the loaded-cell abc basis at runtime.
      call readData(readUnit,writeUnit,numPointOps,&
            & len('NUM_POINT_OPS'),'NUM_POINT_OPS')

      ! Read the point group operation matrices and their per-operation
      !   translation vectors. Each operation is a 3x3 conv-abc rotation
      !   matrix followed by a 3-component conv-abc fractional
      !   translation. The file may contain blank lines between
      !   operations for readability.
      allocate (convAbcPointOps(3,3,numPointOps))
      allocate (convAbcFracTrans(3,numPointOps))
      call readAndCheckLabel(readUnit,writeUnit,&
            & len('POINT_OPS'),'POINT_OPS')
      do i = 1, numPointOps
         ! Skip any blank line before this operation. The first
         !   operation has no blank line before it, but subsequent
         !   ones do.
         if (i > 1) read (readUnit,*)
         ! Read each file row of the matrix into the matching ROW of
         !   the Fortran array, so convAbcPointOps(:,:,i) holds the
         !   standard crystallographic rotation R exactly as written
         !   in share/spaceDB (column-vector convention: a position
         !   transforms as r' = R*r). The translator routines
         !   computeRealPointOps / computeRecipPointOps then conjugate
         !   this R into the loaded direct and reciprocal bases; see
         !   DESIGN 2.7 for the single, un-transposed op convention.
         read (readUnit,*) convAbcPointOps(1,:,i)
         read (readUnit,*) convAbcPointOps(2,:,i)
         read (readUnit,*) convAbcPointOps(3,:,i)
         ! Read the per-operation conv-abc fractional translation.
         !   Symmorphic groups carry all-zero translations; non-
         !   symmorphic groups (e.g. Fd-3m) carry non-zero values
         !   here (screw axes, glide planes).
         read (readUnit,*) convAbcFracTrans(:,i)
         do counter = 1, 3
            write (writeUnit,fmt="(3f14.8)") &
                  & convAbcPointOps(counter,:,i)
         enddo
         write (writeUnit,fmt="(3f14.8)") &
               & convAbcFracTrans(:,i)
         write (writeUnit,*)
      enddo
      call flush (writeUnit)

      ! Read the conventional-cell matrix (Bohr).  Rows are
      !   conventional lattice vectors, columns are xyz, matching
      !   the row layout of O_Lattice's realVectors.  Required by
      !   the per-routine change-of-basis matrix C =
      !   invRealVectors^T * convLattice (see DESIGN 2.7 and the
      !   computeRealPointOps docstring).
      call readAndCheckLabel(readUnit,writeUnit,&
            & len('CONV_LATTICE'),'CONV_LATTICE')
      do counter = 1, 3
         read (readUnit,*) convLattice(counter,:)
         write (writeUnit,fmt="(3f18.12)") &
               & convLattice(counter,:)
      enddo
      call flush (writeUnit)

      ! Read the cell-mode flag.  'full' means the skeleton asked
      !   for the conventional cell, 'prim' for a primitive
      !   reduction.  It is kept as a record of the request; the
      !   change of basis is formed from the lattices and does not
      !   depend on it.
      call readAndCheckLabel(readUnit,writeUnit,&
            & len('CELL_MODE'),'CELL_MODE')
      read (readUnit,*) cellMode
      write (writeUnit,fmt="(a)") trim(cellMode)
      call flush (writeUnit)

      ! The kpoint mesh will be constructed later, once implicit information
      !   such as the reciprocal lattice has been obtained.

   elseif (KPointStyleCode == 2) then
      ! Read density-based kpoint specification: a minimum volume density,
      !   a shift, and the point group operations needed for IBZ symmetry
      !   reduction.

      ! Read the minimum volume density of kpoints (kpoints per unit reciprocal-
      !   space volume). Note: the file label says LINE_DENSITY for historical
      !   reasons but the value is actually a volume density.
      call readData(readUnit,writeUnit,minKPointDensity,&
            & len('MIN_KP_LINE_DENSITY'),&
            & 'MIN_KP_LINE_DENSITY')

      ! Read the fractional shift for the mesh along each a,b,c axis.
      call readData(readUnit,writeUnit,3,kPointShift,&
            & len('KP_SHIFT_A_B_C'),&
            & 'KP_SHIFT_A_B_C')

      ! An all -1 shift is the AUTO sentinel: imago selects the
      !   shift later, once the counts are known (DESIGN 3.9).  A
      !   real shift lies in [0,1), so the sentinel is unmistakable.
      isAutoShift = all(abs(kPointShift(:) + 1.0_double) < 1.0e-6_double)

      ! Read the number of point group operations for IBZ reduction.
      !   These are the rotational parts of the space group symmetry
      !   operations along with their per-operation translations,
      !   expressed in their on-disk conventional-cell-abc fractional
      !   form -- byte-identical to share/spaceDB/<sg>.
      !   computeRealPointOps and computeRecipPointOps rebase them
      !   into the loaded-cell abc basis at runtime.
      call readData(readUnit,writeUnit,numPointOps,&
            & len('NUM_POINT_OPS'),'NUM_POINT_OPS')

      ! Read the point group operation matrices and their per-operation
      !   translation vectors. Each operation is a 3x3 conv-abc rotation
      !   matrix followed by a 3-component conv-abc fractional
      !   translation.
      allocate (convAbcPointOps(3,3,numPointOps))
      allocate (convAbcFracTrans(3,numPointOps))
      call readAndCheckLabel(readUnit,writeUnit,&
            & len('POINT_OPS'),'POINT_OPS')
      do i = 1, numPointOps
         ! Skip any blank line before this operation. The first operation has
         !   no blank line before it, but subsequent ones do.
         if (i > 1) read (readUnit,*)
         ! Read each file row of the matrix into the matching ROW of
         !   the Fortran array, so convAbcPointOps(:,:,i) holds the
         !   standard crystallographic rotation R as written in
         !   share/spaceDB (acting as r' = R*r). See DESIGN 2.7.
         read (readUnit,*) convAbcPointOps(1,:,i)
         read (readUnit,*) convAbcPointOps(2,:,i)
         read (readUnit,*) convAbcPointOps(3,:,i)
         ! Read the conv-abc fractional translation for this operation.
         read (readUnit,*) convAbcFracTrans(:,i)
         do counter = 1, 3
            write (writeUnit,fmt="(3f14.8)") &
                  & convAbcPointOps(counter,:,i)
         enddo
         write (writeUnit,fmt="(3f14.8)") &
               & convAbcFracTrans(:,i)
         write (writeUnit,*)
      enddo
      call flush (writeUnit)

      ! Read the conventional-cell matrix (Bohr).  See the matching
      !   block in the style-code-1 branch above for the layout
      !   convention and the role of this block under DESIGN 2.7.
      call readAndCheckLabel(readUnit,writeUnit,&
            & len('CONV_LATTICE'),'CONV_LATTICE')
      do counter = 1, 3
         read (readUnit,*) convLattice(counter,:)
         write (writeUnit,fmt="(3f18.12)") &
               & convLattice(counter,:)
      enddo
      call flush (writeUnit)

      ! Read the cell-mode flag.  See the matching block in the
      !   style-code-1 branch above for the role of this flag.
      call readAndCheckLabel(readUnit,writeUnit,&
            & len('CELL_MODE'),'CELL_MODE')
      read (readUnit,*) cellMode
      write (writeUnit,fmt="(a)") trim(cellMode)
      call flush (writeUnit)

      ! The kpoint mesh will be constructed later, once implicit information
      !   such as the reciprocal lattice has been obtained.
   endif


   ! Note: tetrahedra generation for LAT (kPointIntgCode==1) is deferred to
   !   initializeKPoints, after the mesh is built and numAxialKPoints is
   !   fully determined.

end subroutine readKPoints


subroutine readSYBDKPoints(readUnit, writeUnit)

   ! Include the modules we need
   use O_Kinds
   use O_Constants, only: dim3
   use O_ReadDataSubs
   use O_WriteDataSubs

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Passed parameters
   integer, intent(in)    :: readUnit   ! The unit number of the file from which
                                        ! we are reading.
   integer, intent(in)    :: writeUnit  ! The unit number of the file to which
                                        ! we are writing.

   ! Define the local variables used in this subroutine.
   integer :: i, j ! Loop index variable.

   ! A band structure is often plotted as a contiguous path of points in k-space
   !   connecting specific high-symmetry k-points. However, it is not a
   !   requirement. If one so chooses, the band structure can be plotted using a
   !   series of paths that do not have to be contiguous with each other. See
   !   Setyawan and Curtarolo, "High-throughput electronic band structure
   !   calculations: Challenges and tools", Comp. Mat. Sci., vol. 49, pages
   !   299-312, (2010).

   ! Hence, we first read in the number of distcontinuous paths to plot, the
   !   number of kpoints to use across all paths, and whether or not the set
   !   of all kpoints are given in Cartesian coordinates or not.
   call readData(readUnit,writeUnit,numPaths,numPathKP,isCartesian,&
                    len('SYBD_INPUT_DATA'),'SYBD_INPUT_DATA')
   write (writeUnit,*) 'Number of discrete paths         = ',numPaths
   write (writeUnit,*) 'Number of path K-Points          = ',numPathKP
   write (writeUnit,*) '1 = cart, 0 = fract:             = ',isCartesian
   call flush (writeUnit)

   ! Allocate space to hold the number of high symmetry kpoints that will
   !   exist for each path. E.g., there may be 6 kpoints that define the first
   !   path and only 2 kpoints that define the second path.
   allocate (numHighSymKP(numPaths))

   ! Read the number of high symmetry kpoints that define the vertices for
   !   each path.
   call readData(readUnit,writeUnit,numPaths,numHighSymKP(:),0,'')

   ! Compute the total number of high symmetry kpoints over all paths.
   numTotalHighSymKP = sum(numHighSymKP)

   write (writeUnit,*) 'Number of high symmetry K-Points = ',numTotalHighSymKP
   call flush (writeUnit)
   
   ! Allocate space to hold the high symmetry kpoints and their identifying
   !   characters.
   allocate (highSymKP(dim3,maxval(numHighSymKP),numPaths))
   allocate (highSymKPChar(maxval(numHighSymKP),numPaths))

   ! Read the high symmetry kpoints for each path.
   do i = 1, numPaths
   
      ! Read the coordinates of the high symmetry kpoints.
      do j = 1, numHighSymKP(i)
         call readData(readUnit,writeUnit,3,highSymKP(:,j,i),0,'')
      enddo
   enddo

   ! Read the set of characters identifying the high symmetry kpoints.
   do i = 1, numPaths
      do j = 1, numHighSymKP(i)
         call readData(readUnit,writeUnit,highSymKPChar(j,i),0)
      enddo
   enddo
   call writeData(writeUnit)

end subroutine readSYBDKPoints


subroutine readMTOPKPoints(readUnit, writeUnit)

   ! Include the necessary modules
   use O_Kinds
   use O_ReadDataSubs

   implicit none

   ! Passed parameters
   integer, intent(in) :: readUnit   ! The unit number of the file to read
   integer, intent(in) :: writeUnit  ! The unit number of the file to write

   ! Read input data
   call readAndCheckLabel(readUnit, writeUnit, len('MTOP_INPUT_DATA'), &
         & 'MTOP_INPUT_DATA')
   call readData(readUnit, writeUnit, 3, numAxialMTOP_KP(:), 0, '')
   call readData(readUnit, writeUnit, 3, kPointShiftMTOP(:), 0, '')
   call flush(writeUnit)

end subroutine readMTOPKPoints


! This converts kpoints from abc fractional (of the recip space cell) to
!   cartesian xyz (of the recip space cell).
subroutine convertKPointsToXYZ

   ! Include the modules we need
   use O_Kinds
   use O_Lattice, only: recipVectors

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the local variables used in this subroutine.
   integer :: i ! Loop index variables.
   real (kind=double) :: kPointX, kPointY, kPointZ

   ! Do the conversion. We must use a temp variable since each kpoint component
   !   is used to calculate the other components of that kpoint. I.e., we are
   !   *overwriting* the abc fractional coordinates with xyz Cartesian. The
   !   units are inverse bohr radii.
   write (20,*) 'Kpoints in x,y,z cartesian form in recip space cell are:'
   do i = 1, numKPoints
      kPointX = dot_product(kPoints(:,i),recipVectors(1,:))
      kPointY = dot_product(kPoints(:,i),recipVectors(2,:))
      kPointZ = dot_product(kPoints(:,i),recipVectors(3,:))
      kPoints(1,i) = kPointX
      kPoints(2,i) = kPointY
      kPoints(3,i) = kPointZ

      write (20,100) i,kPoints(:,i)
   enddo

   100 format (i5,3f15.8)
end subroutine convertKPointsToXYZ


! This subroutine will compute the k dot r phase factors for each kpoint and
!   real space cell in the superlattice.
subroutine computePhaseFactors

   ! Include the modules we need
   use O_Kinds
   use O_Lattice, only: numCellsReal, cellDimsReal

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the local variables used in this subroutine.
   integer :: i,j
   real (kind=double) :: dotProduct

   ! First we allocate space to hold the matrix
   allocate (phaseFactor(numKPoints,numCellsReal))

   ! Assign the values as the dot product of kpoints and celldims.
!write(22,*) "Real Imaginary"
!write(24,*) "Real Imaginary"
   do i = 1, numCellsReal
      do j = 1, numKPoints
         dotProduct = dot_product(kPoints(:,j),cellDimsReal(:,i))
         phaseFactor(j,i) = cmplx(cos(dotProduct),sin(dotProduct),double)
!if ((j==2) .or. (j==26)) then
!write(20,*) "i,j",i,j,real(phaseFactor(j,i),double),aimag(phaseFactor(j,i))
!write(20,*) "cDR",cellDimsReal(:,i)
!endif
      enddo
   enddo

end subroutine computePhaseFactors


subroutine makePathKPoints

   ! Import necessary modules
   use O_Kinds
   use O_Constants, only: dim3
   use O_Lattice, only: recipVectors
   use O_TimeStamps

   ! Make sure that there are not accidental variable declarations.
   implicit none


   ! Define local parameters used in this subroutine
   integer :: i,j,k ! Loop index variables
   integer :: kPointCounter
   integer :: numSegmentKPoints
   real (kind=double) :: averageDelta
   real (kind=double), dimension (3) :: tempKPoint
   real (kind=double), dimension (3) :: segmentDelta
   real (kind=double), allocatable, dimension (:,:,:) :: symKPDistVect
   real (kind=double), allocatable, dimension (:,:)   :: symKPDistMag

   ! Begin the kpoint path creation.
   call timeStampStart(21)


   ! The main purpose of this subroutine is going to be to replace the kpoints
   !   specified in fort.15 with the kpoints defined by the path in the input
   !   file.  So, we begin by redefining the number of kpoints in the system.
   numKPoints = numPathKP

   ! Decallocate the kpoints and weights that may have been read in.
   if (allocated(kPointWeight)) then
      deallocate (kPointWeight)
      deallocate (kPoints)
   endif

   ! Reallocate the kpoint storage with the new parameters.  Note that the
   !   weights are going to store the magnitudes and not the usual kpoint
   !   weights.
   allocate (kPointWeight (numPathKP))
   allocate (kPoints      (dim3,numPathKP))

   ! Allocate space to hold the magnitudes along the path for each point.
   allocate (pathKPointMag (numPathKP))

   ! Allocate space for details of highly symmetric kpoints.
   allocate (symKPDistVect (3,maxval(numHighSymKP),numPaths))
   allocate (symKPDistMag  (maxval(numHighSymKP),numPaths))


   ! Convert the kpoints from fractional coordinates to cartesian if needed.
   !   Normally, the kpoints are given in fractional coordinates of the
   !   reciprocal space cell. This will convert the coordinates to Cartesian
   !   coordinates.
   if (isCartesian /= 1) then

      do i = 1, numPaths
         do j = 1, numHighSymKP(i)
            tempKPoint(:) = highSymKP(1,j,i) * recipVectors(:,1) + &
                          & highSymKP(2,j,i) * recipVectors(:,2) + &
                          & highSymKP(3,j,i) * recipVectors(:,3)
            highSymKP(:,j,i) = tempKPoint(:)
!write (20,*) "j,i = ",j,i
!write (20,fmt="(a,3f15.8)") "highSymKP(:,j,i)",highSymKP(:,j,i)
         enddo
      enddo
   endif

   ! Identify distances between each consecutive symmetric kpoint on the path.
   !   Note that when transitioning from one path to the next, the distance
   !   between those two kpoints should be zero.
   do i = 1, numPaths
      do j = 1, numHighSymKP(i)
         if ((i == 1) .and. (j == 1)) then ! First point on first path
            symKPDistVect(:,1,i) = 0.0_double
            symKPDistMag(1,i)    = 0.0_double
         elseif (j == 1) then ! First point on any path after the first path
               ! needs to be equal in position and magnitude to the last point
               ! on the previous path. This will signify to later programs and
               ! subroutines that we have started a new path.
            symKPDistVect(:,1,i) = symKPDistVect(:,numHighSymKP(i-1),i-1)
            symKPDistMag(1,i)    = symKPDistMag(numHighSymKP(i-1),i-1)
         else
            symKPDistVect(:,j,i) = highSymKP(:,j,i) - highSymKP(:,j-1,i)
            symKPDistMag(j,i) = symKPDistMag(j-1,i) &
                  + sqrt(sum(symKPDistVect(:,j,i)**2))
         endif
!write (20,*) "j,i = ",j,i
!write (20,fmt='(a,3f15.8)') "symKPDistVect(:,j,i)",symKPDistVect(:,j,i)
!write (20,*) "symKPDistMag(j,i)",symKPDistMag(j,i)
      enddo
   enddo

   ! Consider the special case where the number of requested path kpoints is
   !   equal to the number of highly symmetric kpoints provided.
   if (numPathKP == sum(numHighSymKP(:))) then

      ! Copy the highly symmetric kpoint coordinates to the path kpoints.
      kPointCounter = 0
      do i = 1, numPaths
         do j = 1, numHighSymKP(i)
            kPointCounter = kPointCounter + 1
            kPoints(:,kPointCounter)     = highSymKP(:,j,i)
            pathKPointMag(kPointCounter) = symKPDistMag(j,i)

            ! Record the index number of the other high symmetry k points.
            write (20,*) 'HIGH SYMMETRY K POINT INDEX NUMBER :',i
         enddo
      enddo

   else

      ! Determine the scaling factor for the distance between kpoints in a
      !   given segment between highly symmetric kpoints. This is the most
      !   most distant kpoint magnitude divided by the number of kpoints.
      averageDelta = symKPDistMag(numHighSymKP(numPaths),numPaths) / &
            & (numPathKP - 1)
!write (20,*) "numPaths = ",numPaths
!write (20,*) "numHighSymKP = ",numHighSymKP(:)
!write (20,*) "averageDelta = ",averageDelta

      ! Initialize a kpoint counter
      kPointCounter = 0

      do i = 1, numPaths
         do j = 1, numHighSymKP(i)
            if (j /= 1) then

               ! Determine the number of k points to use for the current
               !   segment between highly symmetric k points (j) and (j-1) of
               !   this path.
               numSegmentKPoints = int((symKPDistMag(j,i) - &
                     & symKPDistMag(j-1,i)) / averageDelta)

               ! Check that this number of segment kpoints will not take us
               !   over the limit. If it does, then reduce the number of
               !   points in this segment.
               if (kPointCounter + numSegmentKPoints > numPathKP) then
                  numSegmentKPoints = numPathKP - kPointCounter
               endif
!write (20,*) "j,i = ",j,i
!write (20,*) "numSegmentKPoints = ",numSegmentKPoints
!write (20,*) "symKPDistMag(j,i) = ",symKPDistMag(j,i)
!write (20,*) "symKPDistMag(j-1,i) = ",symKPDistMag(j-1,i)
!call flush(20)
   
               ! If there are not going to be any segment kpoints for this
               !   segment then cycle to the next symmetric kpoint. This is
               !   most commonly the case when we start a new path.
               if (numSegmentKPoints >= 1) then
   
                  ! Get the size of the x,y,z deltas for this segment
                  segmentDelta(:) = symKPDistVect(:,j,i) / numSegmentKPoints
      
                  ! Loop to assign the k point positions for this segment
                  do k = 1, numSegmentKPoints - 1
      
                     ! Increment the K point counter
                     kPointCounter = kPointCounter + 1
      
                     ! Store the position of the next kpoint on this segment by
                     !   adding the above determined delta to the last known
                     !   path kpoint.
                     kPoints(:,kPointCounter) = &
                           & kPoints(:,kPointCounter - 1) + segmentDelta(:)
      
                     ! Calculate the magnitude of the vector for the above path
                     !   KPoint.
                     pathKPointMag(kPointCounter) = &
                           & pathKPointMag(kPointCounter - 1) + &
                           & sqrt(sum(segmentDelta(:)**2))
                  enddo
               endif
            endif
   
            ! Now, record the j-th high symmetry k point. For the first kpoint
            !   (where i==1 and j==1) this will happen first, before the code
            !   segment above.
   
            ! Increment the K point counter.
            kPointCounter = kPointCounter + 1
   
            ! Record the index number of the high symmetry k point.
            write (20,*) 'HIGH SYMMETRY K POINT INDEX NUMBER :',kPointCounter
   
            ! Store the position of the high symmetry k point in the path array.
            kPoints(:,kPointCounter) = highSymKP(:,j,i)
   
            ! Calculate the magnitude of the vector for this high symm KPoint.
            if ((i==1) .and. (j==1)) then
               pathKPointMag(kPointCounter) = 0.0_double
            elseif (j==1) then
               pathKPointMag(kPointCounter) = pathKPointMag(kPointCounter - 1)
            else
               pathKPointMag(kPointCounter) = &
                     & pathKPointMag(kPointCounter - 1) + &
                     & sqrt(sum(segmentDelta(:)**2))
            endif
         enddo
      enddo
   endif

   ! Assign weighting factors to each kpoint on the path so that they are all
   !   equal.
   kPointWeight(:) = 2.0_double / kPointCounter

   ! Use the newly calculated number of kpoints for all future program parts.
   numPathKP   = kPointCounter
   numKPoints  = kPointCounter

   ! Record the index, magnitude and position of each kpoint on the path.
   do i = 1, kPointCounter
      write (20,fmt="(i5,4f8.3,f18.12)") i,pathKPointMag(i),kPoints(:,i),&
            & kPointWeight(i)
   enddo

   deallocate (symKPDistVect)
   deallocate (symKPDistMag)

   ! Finish the kpoint path creation.
   call timeStampEnd(21)

end subroutine makePathKPoints


subroutine initializeKPointMesh(applySymmetry)

   ! Define used modules.
   use O_Kinds
   use O_Constants

   ! Make sure no funny variables are created.
   implicit none

   ! Define passed parameters.
   integer, intent (in) :: applySymmetry

   ! Define local variables.
   integer :: i, j, k, m, n
   integer :: numMeshKPoints
   integer :: numFoldedKPoints
   integer :: isMatch
   integer, dimension (3) :: loopIndex
   integer, allocatable, dimension(:) :: kPointTracker
   real (kind=double) :: kpThresh
   real (kind=double) :: weightSum
   real (kind=double) :: initWeight
   real (kind=double) :: coordDiff
         ! Along one axis, the fractional-coordinate difference
         !   between a rotated kpoint and a candidate mesh point.
         !   Reduced modulo a reciprocal lattice vector (i.e.
         !   modulo 1) for the periodic match below.  Distinct
         !   from abcDelta, which is the mesh step size.
   real (kind=double), dimension(3) :: abcDelta
   real (kind=double), dimension(3) :: foldedKPoint
   real (kind=double), allocatable, dimension(:,:) :: &
         & abcMeshKPoints
   real (kind=double), allocatable, dimension(:) :: &
         & foldedWeight
   real (kind=double), allocatable, dimension(:,:) :: &
         & abcFoldedKPoints

   ! Define the threshold for when two kpoints are considered symmetrically
   !   equivalent under point group operations.
   kpThresh = 0.00001_double

   ! Compute the number of uniform mesh points.
   numMeshKPoints = product(numAxialKPoints(:))

   ! Initialize the total weight to 2. (Two electrons per state by default.
   !   Spin-polarized calculations account for the single electron per state
   !   separately via the 'spin' variable.)
   weightSum = 2.0_double

   ! Compute the mesh step size in fractional units.
   abcDelta(:) = 1.0_double / numAxialKPoints(:)

   ! Allocate space for the uniform mesh.
   allocate (abcMeshKPoints(3,numMeshKPoints))

   ! Create the initial uniform mesh in fractional units of the abc reciprocal
   !   space cell, measured from the origin: on each axis the points are
   !   (m + shift)/n for m = 0..n-1 (DESIGN 3.9, PSEUDOCODE 4c.4).  With
   !   this convention a zero shift contains Gamma and a half shift excludes
   !   it for every count, odd or even, and a single point with zero shift
   !   IS Gamma.  There is deliberately no -1/2 offset: the fold below
   !   compares points modulo a reciprocal lattice vector, so an offset
   !   would change nothing for even counts, but for odd counts it would
   !   swap which shift contains Gamma and put a lone point at the zone
   !   corner.  (The classic Monkhorst-Pack grid, (2m-n+1)/(2n), is the
   !   half-shift member of this family.)
   numMeshKPoints = 0
   do i = 1, numAxialKPoints(1)
      loopIndex(1) = i
      do j = 1, numAxialKPoints(2)
         loopIndex(2) = j
         do k = 1, numAxialKPoints(3)
            numMeshKPoints = numMeshKPoints + 1
            loopIndex(3) = k
            abcMeshKPoints(:,numMeshKPoints) = &
                  & (loopIndex(:) - 1.0_double + kPointShift(:)) &
                  & * abcDelta(:)
         enddo
      enddo
   enddo

   ! Deallocate any previously allocated kpoint arrays.
   if (allocated(kPoints)) then
      deallocate(kPoints)
      deallocate(kPointWeight)
   endif
   if (allocated(fullKPToIBZKPMap)) then
      deallocate(fullKPToIBZKPMap)
   endif
   if (allocated(fullKPToIBZOpMap)) then
      deallocate(fullKPToIBZOpMap)
   endif

   ! Record the full mesh size for tetrahedra generation and eigenvalue
   !   unfolding.
   numFullMeshKP = numMeshKPoints

   ! If symmetry reduction is not requested, copy the full mesh directly. Build
   !   identity mappings (every point is its own IBZ representative under the
   !   identity operation).
   if (applySymmetry == 0) then
      allocate(kPoints(3,numMeshKPoints))
      allocate(kPointWeight(numMeshKPoints))
      kPoints(:,:) = abcMeshKPoints(:,:)
      kPointWeight(:) = weightSum &
            & / real(numMeshKPoints,double)
      numKPoints = numMeshKPoints
      allocate(fullKPToIBZKPMap(numMeshKPoints))
      allocate(fullKPToIBZOpMap(numMeshKPoints))
      do i = 1, numMeshKPoints
         fullKPToIBZKPMap(i) = i
         fullKPToIBZOpMap(i) = 1
      enddo
      deallocate(abcMeshKPoints)
      return
   endif

   ! ----------------------------------------------- IBZ symmetry reduction
   ! (fold the mesh). ----------------------------------------------- The
   ! algorithm applies each point group operation to each mesh kpoint.
   !   If the rotated kpoint matches another mesh kpoint (within kpThresh),
   !   those two points are symmetry-equivalent. The matching point is
   !   removed from further consideration and its weight is added to the
   !   irreducible representative.

   ! Allocate working arrays for the folding process. We allocate the full
   !   mesh size because we do not yet know how many irreducible points
   !   there will be.
   allocate (kPointTracker(numMeshKPoints))
   allocate (abcFoldedKPoints(3,numMeshKPoints))
   allocate (foldedWeight(numMeshKPoints))
   allocate (fullKPToIBZOpMap(numFullMeshKP))

   ! Compute the initial weight of each uniform mesh kpoint.
   initWeight = weightSum / real(numMeshKPoints,double)

   ! Initialize the kpoint tracker. Each mesh point starts as its own
   !   representative (tracker(i) == i). When a point is found to be equivalent
   !   to an earlier one, its tracker is set to the negative of the IBZ index of
   !   that representative.
   do i = 1, numMeshKPoints
      kPointTracker(i) = i
   enddo

   ! Initialize the count of irreducible kpoints.
   numFoldedKPoints = 0

   ! Consider each mesh kpoint in turn.
   do i = 1, numMeshKPoints

      ! Skip points already matched to an earlier IBZ representative.
      if (kPointTracker(i) /= i) cycle

      ! This is a new irreducible kpoint. The identity operation (always index 1
      !   in the space group database) maps this IBZ representative to itself.
      numFoldedKPoints = numFoldedKPoints + 1
      kPointTracker(i) = -numFoldedKPoints
      fullKPToIBZOpMap(i) = 1
      foldedWeight(numFoldedKPoints) = initWeight
      abcFoldedKPoints(:,numFoldedKPoints) = &
            & abcMeshKPoints(:,i)

      ! If this is the last mesh point, no further comparisons are needed.
      if (i == numMeshKPoints) cycle

      ! Apply each point group operation to this kpoint and look for matches
      !   among the remaining unmatched mesh points.
      do m = 1, numPointOps

         ! Compute the folded (rotated) kpoint by applying point group operation
         !   m.
         do n = 1, 3
            foldedKPoint(n) = &
                  & sum(abcRecipPointOps(n,:,m) &
                  & * abcMeshKPoints(:,i))
         enddo

         ! Compare against remaining unmatched points.
         do j = i + 1, numMeshKPoints
            if (kPointTracker(j) /= j) cycle

            ! Two kpoints coincide when their fractional difference
            !   is integral -- they then differ by a reciprocal
            !   lattice vector and are the same physical point.
            !   Testing (coordDiff - anint(coordDiff)) is basis-
            !   independent and catches wrapped coincidences that a
            !   raw difference misses for non-orthogonal cells,
            !   where a rotated point routinely leaves the cell
            !   (DESIGN 3.10 / PSEUDOCODE 4c.5).  For orthogonal
            !   cells no image escapes, so this reduces to the raw
            !   comparison and changes nothing.
            isMatch = 1
            do k = 1, 3
               coordDiff = foldedKPoint(k) - abcMeshKPoints(k,j)
               if (abs(coordDiff - anint(coordDiff)) &
                     & > kpThresh) then
                  isMatch = 0
                  exit
               endif
            enddo

            ! If matched, absorb this point's weight and mark it as folded.
            !   Record that operation m maps the IBZ representative to this
            !   full-mesh kpoint (forward direction: m(k_IBZ) = k_full(j)).
            if (isMatch == 1) then
               foldedWeight(numFoldedKPoints) = &
                     & foldedWeight(numFoldedKPoints) &
                     & + initWeight
               kPointTracker(j) = -numFoldedKPoints
               fullKPToIBZOpMap(j) = m
            endif

         enddo ! j (remaining mesh points)
      enddo ! m (point group operations)
   enddo ! i (mesh points)

   ! Copy the irreducible kpoints into the module-level kPoints and kPointWeight
   !   arrays.
   allocate(kPoints(3,numFoldedKPoints))
   allocate(kPointWeight(numFoldedKPoints))
   kPoints(:,1:numFoldedKPoints) = &
         & abcFoldedKPoints(:,1:numFoldedKPoints)
   kPointWeight(1:numFoldedKPoints) = &
         & foldedWeight(1:numFoldedKPoints)
   numKPoints = numFoldedKPoints

   ! Build the full-to-IBZ mapping from kPointTracker. kPointTracker(i) ==
   !   -ibzIndex for every mesh point. Convert to positive IBZ indices.
   allocate(fullKPToIBZKPMap(numFullMeshKP))
   do i = 1, numFullMeshKP
      fullKPToIBZKPMap(i) = -kPointTracker(i)
   enddo

   ! Clean up working arrays.
   deallocate(abcMeshKPoints)
   deallocate(kPointTracker)
   deallocate(abcFoldedKPoints)
   deallocate(foldedWeight)

end subroutine initializeKPointMesh


subroutine initializeKPoints (inSCF)

   ! Define used modules.
   use O_Kinds
   use O_CommandLine, only: doSYBD_SCF, doSYBD_PSCF, doMTOP_SCF, doMTOP_PSCF
   use O_Lattice, only: realVectors
         ! Used by the style-code-0 trivial-identity setup to seed
         !   convLattice with the currently-loaded cell, so that
         !   the change of basis in computeRealPointOps is the
         !   identity (see DESIGN 2.7).

   ! Prevent accidental variable definition.
   implicit none

   ! Declare passed parameters.
   integer, intent(in) :: inSCF

   ! Define local variables.
   integer :: i ! Loop index for identity-map setup (style code 0).
   integer, dimension(3) :: axisClass
         ! Symmetry class of each reciprocal axis: axes coupled by
         !   the point group share a class and must share a count
         !   (DESIGN 3.8).  Filled by computeAxisClasses in both
         !   mesh style codes.  In the density branch (style 2) it
         !   drives selectAxialCounts; in both branches it is
         !   emitted as RESOLVED_KP_CLASSES so the producer's Python
         !   axis-class port can be checked against imago's own
         !   answer (PSEUDOCODE 4c.7, 4d.5).
   logical :: builtAxialMesh
         ! True only when a mesh style-code branch (1 or 2) built
         !   the uniform mesh and filled axisClass.  The SYBD and
         !   MTOP branches take precedence over the file's style
         !   code and build their own k-point sets without touching
         !   axisClass, so the RESOLVED_KP_* records below key on
         !   this flag, not on kPointStyleCode (PSEUDOCODE 4d.5).

   ! The considerations for this operation are:

   ! At this point an SCF or PSCF kpoint input file has been read in. The
   !   imago.dat file has been read in. Implicit information has been computed.
   !   The lattices have been initialized.

   ! If either doSYBD_SCF or doSYBD_PSCF variable was set, then we need to
   !   shift to use the defined SYBD kpoints regardless of any other setting.

   ! If either doMTOP_SCF or doMTOP_PSCF variable was set, then we need to
   !   shift to use the defined MTOP kpoints regardless of any other setting.
   !   The MTOP kpoints are a uniform mesh given as a number of kpoints in
   !   each of the a,b,c directions along with the amount of shift from the
   !   origin.

   ! If none of doSYBD_SCF, doSYBD_PSCF, doMTOP_SCF, and doMTOP_PSCF are set,
   !   then we turn to the kpoints as defined in the kpoint input file.
   !   Otherwise, if one of the above situations was true, then there is
   !   nothing left to do and we can leave this subroutine.

   ! If the kpoint style was set to zero, then the kpoints were explicitly
   !   provided in the kpoint input file, the number of kpoints was set,
   !   the kpoint weights were set, and the kpoint values themselves were
   !   set. Therefore, there is nothing left to do and we can leave this
   !   subroutine.

   ! If the kpoint style was set to one, then the number of kpoints in each
   !   a,b,c direction were provided along with the amount of shift that
   !   should be applied to the mesh. Therefore, it is necessary to create
   !   a mesh from this information and reduce it by symmetry.

   ! If the kpoint style was set to two, then the density of kpoints was
   !   provided along with the amount of shift that should be applied to the
   !   mesh. Therefore, it is necessary to create a mesh from this information
   !   and reduce it by symmetry.

   ! Proceed:

   ! Check for the above sequence of situations.  Only the two
   !   mesh style-code branches at the end resolve a mesh under
   !   the point group and fill axisClass; every other branch
   !   leaves this flag false so the RESOLVED_KP_* records are
   !   not written for it (PSEUDOCODE 4d.5).
   builtAxialMesh = .false.
   if ((doSYBD_SCF == 1) .and. (inSCF == 1)) then
      call ignoreLATOnPath
      call makePathKPoints
   elseif ((doSYBD_PSCF == 1) .and. (inSCF == 0)) then
      call ignoreLATOnPath
      call makePathKPoints
   elseif ((doMTOP_SCF == 1) .and. (inSCF == 1)) then
      call checkMTOPMeshCounts
      numAxialKPoints(:) = numAxialMTOP_KP(:)
      kPointShift(:) = kPointShiftMTOP(:)
      call initializeKPointMesh(0) ! Do not apply symmetry.
      call convertKPointsToXYZ
      call makeMTOPIndexMap
   elseif ((doMTOP_PSCF == 1) .and. (inSCF == 0)) then
      call checkMTOPMeshCounts
      numAxialKPoints(:) = numAxialMTOP_KP(:)
      kPointShift(:) = kPointShiftMTOP(:)
      call initializeKPointMesh(0) ! Do not apply symmetry.
      call convertKPointsToXYZ
      call makeMTOPIndexMap
   elseif (kPointStyleCode == 0) then

      ! Warn that decomposition properties may not be correct with an explicit
      !   k-point list. The code sets up trivial identity IBZ maps (each k-point
      !   is its own IBZ representative with star size 1 and identity
      !   permutation), so the machinery works, but the results are only
      !   physically correct if the user-supplied list is a complete symmetric
      !   mesh.
      write (20,*)
      write (20,*) '================================'
      write (20,*) '=          WARNING             ='
      write (20,*) '================================'
      write (20,*) 'Style-code-0 k-points (explicit'
      write (20,*) 'list) are in use. Decomposition'
      write (20,*) 'properties (effective charge,'
      write (20,*) 'bond order, partial DOS, partial'
      write (20,*) 'optical properties) may'
      write (20,*) 'NOT be correct unless the list'
      write (20,*) 'is a complete symmetric mesh.'
      write (20,*) 'Use -kp or -kpd in makeinput.py'
      write (20,*) 'for guaranteed correct results.'
      write (20,*) '================================'
      write (20,*)

      call convertKPointsToXYZ

      ! Set up trivial identity IBZ infrastructure so that the star-distribution
      !   code in computeBond works uniformly for all style codes. Each k-point
      !   is its own IBZ representative (star size 1) with the identity point
      !   group operation.
      numPointOps = 1
      allocate (convAbcPointOps(3, 3, 1))
      convAbcPointOps(:,:,1) = 0.0_double
      convAbcPointOps(1,1,1) = 1.0_double
      convAbcPointOps(2,2,1) = 1.0_double
      convAbcPointOps(3,3,1) = 1.0_double
      allocate (convAbcFracTrans(3, 1))
      convAbcFracTrans(:,1) = 0.0_double

      ! Style code 0 never sees a CONV_LATTICE / CELL_MODE block on
      !   disk because there are no real symmetry operations to
      !   rebase. Default the flag to 'full' and the conventional
      !   lattice to the loaded cell, written in the layout of the
      !   block it stands in for: one lattice vector per ROW, which
      !   is the transpose of realVectors (whose columns are the
      !   vectors). The change of basis T in computeRealPointOps is
      !   then the identity and the single identity op passes through
      !   unchanged. See DESIGN 2.7 and PSEUDOCODE 4b.2.
      cellMode = 'full'
      convLattice(:,:) = transpose(realVectors(:,:))

      ! Build the real-abc twin of the (trivial) identity operation in
      !   the basis of whichever cell is currently loaded. For a single
      !   identity op the transform is a no-op, but invoking
      !   computeRealPointOps unconditionally keeps every code path that
      !   consumes abcRealPointOps free of style-code special cases.
      call computeRealPointOps

      ! The Cartesian twin, for the same reason: with an explicit kpoint
      !   list every operation index is the identity, so the rotation is a
      !   no-op, but the array must exist for its consumers to index
      !   without asking which style code produced the mesh.
      call computeXyzPointOps

      numFullMeshKP = numKPoints
      allocate (fullKPToIBZKPMap(numKPoints))
      allocate (fullKPToIBZOpMap(numKPoints))
      do i = 1, numKPoints
         fullKPToIBZKPMap(i) = i
         fullKPToIBZOpMap(i) = 1
      enddo
   elseif (kPointStyleCode == 1) then
      ! Real first: computeRecipPointOps derives the reciprocal ops
      !   as the inverse transpose of the direct (real) ops.  The
      !   counts came from the file; resolveShift then resolves an
      !   AUTO shift request from those counts (DESIGN 3.9).
      call computeRealPointOps
      call computeRecipPointOps
      call computeXyzPointOps
      ! Unlike the density branch, the counts are already fixed, so
      !   the axis classes are not needed to SELECT them.  They are
      !   computed here only so the run can emit RESOLVED_KP_CLASSES
      !   below -- imago's own account of how the point group
      !   couples the reciprocal axes, against which the producer's
      !   Python port of this computation is checked (PSEUDOCODE
      !   4c.7, 4d.5).
      call computeAxisClasses(axisClass)
      call resolveShift
      call initializeKPointMesh(1) ! Apply symmetry.
      call convertKPointsToXYZ
      builtAxialMesh = .true.
   elseif (kPointStyleCode == 2) then
      ! Reciprocal operations FIRST: the axis classes and the
      !   symmetry-compatible count selection both need them
      !   (DESIGN 3.7 / 3.8; PSEUDOCODE 4d.3).  This reorders the
      !   former counts-first flow.  resolveShift runs after the
      !   counts, since the shift choice depends on their parity.
      call computeRealPointOps
      call computeRecipPointOps
      call computeXyzPointOps
      call computeAxisClasses(axisClass)
      call selectAxialCounts(axisClass)
      call resolveShift
      call initializeKPointMesh(1) ! Apply symmetry.
      call convertKPointsToXYZ
      builtAxialMesh = .true.
   endif

   ! Emit the resolved mesh to the main output so that imago.py
   !   can recover it without re-deriving the fold (PSEUDOCODE
   !   4d.5; parsed by imago.py's _harvest_result, PSEUDOCODE
   !   12.5).  RESOLVED_KP_MESH is the full uniform mesh's axial
   !   counts; RESOLVED_KP_COUNT is the number of k-points
   !   actually computed -- the IBZ size after symmetry folding,
   !   the full-mesh size otherwise.  RESOLVED_KP_CLASSES is the
   !   axis-class label vector: three integers whose equality
   !   pattern says which reciprocal axes the point group couples
   !   (DESIGN 3.8).  It exists to validate the producer's Python
   !   axis-class port against imago's own answer (PSEUDOCODE
   !   4c.7), not for the run itself.  Each record follows imago's
   !   label/value convention: the tag alone on its line, the
   !   value on the next line (as KPOINT_STYLE_CODE and the other
   !   kp tags are written).  Only the mesh style-code branches
   !   (1 and 2) resolve a mesh under the point group and fill
   !   axisClass, so only they write the records: an explicit-
   !   list run (style 0) builds no axial mesh, and the SYBD and
   !   MTOP branches replace the loaded set with a path or a full
   !   string mesh without computing axis classes (DESIGN 2.6).
   !   Keying on the file's style code would let those branches
   !   print an axisClass nobody filled.  In every such case the
   !   harvester records all three as absent (DESIGN 6.1.2).
   if (builtAxialMesh) then
      write (20,*) 'RESOLVED_KP_MESH'
      write (20,*) numAxialKPoints(1), numAxialKPoints(2), &
            & numAxialKPoints(3)
      write (20,*) 'RESOLVED_KP_COUNT'
      write (20,*) numKPoints
      write (20,*) 'RESOLVED_KP_CLASSES'
      write (20,*) axisClass(1), axisClass(2), axisClass(3)
   endif

   ! If the LAT integration method was requested, generate the tetrahedra
   !   and compute the BZ integration weight per tetrahedron. This must
   !   happen after the mesh is built (so that numAxialKPoints is set).
   !   Tetrahedra reference the full uniform mesh, not the IBZ-reduced
   !   kpoints.
   if (kPointIntgCode == 1) then
      call generateTetrahedra
      call computeTetraVol
   endif

   ! Compute the phase factors.
   call computePhaseFactors

end subroutine initializeKPoints


subroutine ignoreLATOnPath

   ! A band-structure path is not a zone integral (DESIGN 1.6f).  The
   !   SYBD branches replace the loaded k-point set with a 1-D path of
   !   equal weights, and the Fermi estimate for the plot is the
   !   equal-weight fill of the path's own eigenvalues; there is no
   !   uniform mesh, no IBZ fold and no tetrahedra for tetrahedron
   !   integration to act on.  The LAT request nevertheless arrives
   !   with the k-point FILE, which is written per deck and cannot know
   !   which job will read it, so it is switched off HERE, at one
   !   place, before any consumer runs: the tetrahedra block at the
   !   end of initializeKPoints and the LAT branch of populateStates
   !   (which reads the IBZ map only a mesh build allocates) then take
   !   the standard path without guards of their own.  MTOP is not
   !   switched -- its full mesh gets identity IBZ maps and genuine
   !   tetrahedra from initializeKPointMesh(0).

   ! Make sure that no funny variables are defined.
   implicit none

   if (kPointIntgCode == 1) then
      write (20,*) 'Band-structure path: the LAT integration request'
      write (20,*) 'in the k-point file is ignored (a path is not a'
      write (20,*) 'zone integral). Occupations for the Fermi estimate'
      write (20,*) 'come from the equal-weight fill along the path.'
      kPointIntgCode = 0
   endif

end subroutine ignoreLATOnPath


subroutine kPointGroupName (onPath, onMTOP, groupName)

   ! Build the 17-character name of the k-point-dependent data group in
   !   an SCF or PSCF HDF5 file (DESIGN 2.6).  The name records which
   !   k-point set produced the data so that a later run on a different
   !   set does not silently read another set's matrices.  Both HDF5
   !   initializers obtain the name here, passing their own pass's
   !   SYBD and MTOP flags, so the SCF and PSCF files always agree on
   !   its form.  The three forms are:
   !!   mesh   : nnnnn_nnnnn_nnnnn   the three axial counts
   !!   MTOP   : nnnn_nnnn_nnnn_MP   the MTOP counts, tagged
   !!   path   : nnnn_XYZ...         numPathKP, then the high-symmetry
   !!                                point letters in path order, cut
   !!                                off at the 17th character
   !   The path letters are appended one at a time by substring
   !   assignment: a formatted internal write that lists the
   !   destination among its own output items is not legal Fortran and
   !   overflows the 17-character record on the very first append.
   !   Everything read here is loaded before either HDF5 initializer
   !   runs: the path data by readSYBDKPoints inside parseInput, the
   !   axial counts by initializeKPoints.

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent(in) :: onPath   ! 1 when this pass walks a SYBD path.
   integer, intent(in) :: onMTOP   ! 1 when this pass runs MTOP strings.
   character(len=17), intent(out) :: groupName

   ! Define local variables.
   integer :: pathIndex, vertexIndex ! Loop indices over the SYBD paths and
                                     !   the high-symmetry vertices of each.
   integer :: charCount ! Number of characters of groupName filled so far.

   if (onPath == 1) then
      write (groupName,fmt="(i4.4,a1)") numPathKP, "_"
      charCount = 5
      pathLoop: do pathIndex = 1, numPaths
         do vertexIndex = 1, numHighSymKP(pathIndex)
            charCount = charCount + 1
            groupName(charCount:charCount) = &
                  & highSymKPChar(vertexIndex,pathIndex)
            if (charCount == 17) exit pathLoop
         enddo
      enddo pathLoop
   elseif (onMTOP == 1) then
      write (groupName,fmt="(i4.4,a1,i4.4,a1,i4.4,a3)") &
            & numAxialKPoints(1), "_", numAxialKPoints(2), "_", &
            & numAxialKPoints(3), "_MP"
   else
      write (groupName,fmt="(i5.5,a1,i5.5,a1,i5.5)") &
            & numAxialKPoints(1), "_", numAxialKPoints(2), "_", &
            & numAxialKPoints(3)
   endif

end subroutine kPointGroupName


subroutine checkMTOPMeshCounts

   ! Refuse a modern-theory-of-polarization mesh with a non-
   !   positive count on any axis.  The MTOP branches of
   !   initializeKPoints build a FULL, unreduced mesh from
   !   numAxialMTOP_KP, and initializeKPointMesh divides by each
   !   count to get the mesh spacing, so a zero here is a division
   !   by zero that a release build sails through into garbage.
   !   makeinput writes MTOP_INPUT_DATA from the post-SCF mesh
   !   request, and a deck whose post-SCF group is Gamma carries
   !   the '0 0 0' sentinel there -- a mesh with no strings for
   !   the Berry phase to walk.  imago.py refuses -mtop/-scfmtop
   !   on such a deck before imago starts (DESIGN 3.6); this is
   !   the in-program check for a hand-edited input, so the
   !   failure is loud and names its cause.

   ! Make sure that no funny variables are defined.
   implicit none

   if (any(numAxialMTOP_KP(:) < 1)) then
      write (20,*) 'MTOP_INPUT_DATA mesh counts must all be positive, not',&
            & numAxialMTOP_KP(:)
      write (20,*) 'A modern-theory-of-polarization run walks strings of'
      write (20,*) 'k-points on a full mesh; a Gamma-only (0 0 0) request'
      write (20,*) 'has no strings. Regenerate the input with a post-SCF'
      write (20,*) 'k-point mesh (makeinput.py -pscfkp or -pscfkpd).'
      call flush (20)
      stop 'checkMTOPMeshCounts: non-positive MTOP mesh count'
   endif

end subroutine checkMTOPMeshCounts


subroutine computeAxisClasses(axisClass)

   ! Assign each reciprocal axis a symmetry class.  Two axes are
   !   coupled when some point group operation, written in the
   !   reciprocal abc basis, has a nonzero entry linking them off
   !   the diagonal -- it sends one axis onto the other.  The
   !   transitive closure of coupling gives the classes, and axes
   !   in one class must share a k-point count for the uniform mesh
   !   to be carried onto itself by the group (DESIGN 3.8 /
   !   PSEUDOCODE 4c.1).  A cubic group couples all three axes; a
   !   hexagonal or tetragonal group couples the two in-plane axes
   !   and frees the principal one; orthorhombic and triclinic
   !   groups couple nothing.

   use O_Kinds

   implicit none

   ! Output: the class label of each of the three axes.  A label
   !   is the smallest axis index belonging to that class.
   integer, dimension(3), intent(out) :: axisClass

   ! Local variables.
   integer :: m ! Loop index over the point group operations.
   integer :: i, j ! Loop indices over the three axes.
   logical :: changed ! Whether the last relaxation pass merged.
   logical, dimension(3,3) :: coupled ! coupled(i,j): i,j linked.
   real (kind=double) :: opThresh ! Below this an entry is zero.

   ! A signed-permutation entry is exactly +/-1, so anything above
   !   a small floor is a genuine off-diagonal coupling.
   opThresh = 1.0e-9_double

   ! Build the symmetric coupling matrix over all operations.
   coupled(:,:) = .false.
   do m = 1, numPointOps
      do i = 1, 3
         do j = 1, 3
            if ((i /= j) .and. &
                  & (abs(abcRecipPointOps(i,j,m)) > opThresh)) then
               coupled(i,j) = .true.
               coupled(j,i) = .true.
            endif
         enddo
      enddo
   enddo

   ! Start each axis in its own class, then relax: whenever two
   !   coupled axes carry different labels, give both the smaller.
   !   Repeat until stable so a transitive chain (axis 1 coupled to
   !   2, and 2 to 3) collapses into a single class.
   do i = 1, 3
      axisClass(i) = i
   enddo
   changed = .true.
   do while (changed)
      changed = .false.
      do i = 1, 3
         do j = 1, 3
            if (coupled(i,j) .and. &
                  & (axisClass(j) < axisClass(i))) then
               axisClass(i) = axisClass(j)
               changed = .true.
            endif
         enddo
      enddo
   enddo

end subroutine computeAxisClasses


subroutine selectAxialCounts(axisClass)

   ! Turn the requested volume density into symmetry-compatible,
   !   as-isotropic-as-possible axial k-point counts (DESIGN 3.7 /
   !   PSEUDOCODE 4c.2).  Axes sharing a class share a count, so the
   !   uniform mesh is carried onto itself by the point group;
   !   subject to that, the counts track the reciprocal axis
   !   lengths so the inter-point spacing is as uniform as the
   !   integers allow.  Sets the module array numAxialKPoints.

   use O_Kinds
   use O_Lattice, only: recipCellVolume, recipMag

   implicit none

   ! Input: each axis's symmetry class (from computeAxisClasses).
   integer, dimension(3), intent(in) :: axisClass

   ! Local variables.
   integer :: i, j ! Loop indices over the three axes.
   integer :: memberCount ! Number of axes in a class.
   integer :: bestClass ! Class whose increment evens spacing best.
   integer, dimension(3) :: trialCounts ! Counts with one class up.
   real (kind=double) :: uniformSpacing ! Common target spacing h.
   real (kind=double) :: densityFloor ! Full-mesh point floor.
   real (kind=double) :: classSum ! Sum of continuous counts, a class.
   real (kind=double) :: bestSpread ! Smallest trial spacing spread.
   real (kind=double) :: thisSpread ! One trial's spacing spread.
   real (kind=double), dimension(3) :: contCount ! Continuous counts.
   real (kind=double), dimension(3) :: sharedCount ! Class-averaged.

   ! The Gamma sentinel (a non-positive density) is a single point
   !   at the origin; guard it here even though it is resolved
   !   upstream (DESIGN 3.6).
   if (minKPointDensity <= 0.0_double) then
      numAxialKPoints(:) = 1
      return
   endif

   ! Continuous isotropic counts: at a common spacing h the count
   !   along axis i is |b_i| / h, and the product meets the density
   !   (h chosen so product(|b_i|/h) = recipCellVolume*density).
   uniformSpacing = (product(recipMag(:)) &
         & / (recipCellVolume * minKPointDensity)) &
         & ** (1.0_double / 3.0_double)
   contCount(:) = recipMag(:) / uniformSpacing

   ! Force one shared real count per class.  Coupled axes already
   !   have equal |b_i|, so the mean only absorbs round-off.
   do i = 1, 3
      classSum = 0.0_double
      memberCount = 0
      do j = 1, 3
         if (axisClass(j) == axisClass(i)) then
            classSum = classSum + contCount(j)
            memberCount = memberCount + 1
         endif
      enddo
      sharedCount(i) = classSum / real(memberCount, double)
   enddo

   ! Round each axis to the nearest positive integer.  Members of
   !   one class shared a value, so they round alike and the mesh
   !   stays symmetry-compatible.
   numAxialKPoints(:) = max(1, nint(sharedCount(:)))

   ! Raise WHOLE classes until the full mesh meets the density
   !   floor.  Never bump a single axis inside a multi-axis class
   !   -- that would break symmetry compatibility.  At each step
   !   pick the class whose increment leaves the three axis
   !   spacings closest together (the most isotropic choice).
   densityFloor = minKPointDensity * recipCellVolume
   do while (real(product(numAxialKPoints(:)), double) &
         & < densityFloor)
      bestSpread = huge(1.0_double)
      bestClass = 1
      do i = 1, 3
         ! Consider each class once, at its smallest-index axis.
         if (axisClass(i) /= i) cycle
         trialCounts(:) = numAxialKPoints(:)
         do j = 1, 3
            if (axisClass(j) == i) then
               trialCounts(j) = trialCounts(j) + 1
            endif
         enddo
         thisSpread = spacingSpread(trialCounts)
         if (thisSpread < bestSpread) then
            bestSpread = thisSpread
            bestClass = i
         endif
      enddo
      do j = 1, 3
         if (axisClass(j) == bestClass) then
            numAxialKPoints(j) = numAxialKPoints(j) + 1
         endif
      enddo
   enddo

end subroutine selectAxialCounts


function spacingSpread(counts) result(spread)

   ! The gap between the widest and narrowest inter-point spacing
   !   across the three axes, |b_i| / counts(i).  A smaller spread
   !   is a more isotropic mesh, so selectAxialCounts increments
   !   the class that minimizes it (PSEUDOCODE 4c.2).

   use O_Kinds
   use O_Lattice, only: recipMag

   implicit none

   integer, dimension(3), intent(in) :: counts
   real (kind=double) :: spread

   real (kind=double), dimension(3) :: spacing

   spacing(:) = recipMag(:) / real(counts(:), double)
   spread = maxval(spacing(:)) - minval(spacing(:))

end function spacingSpread


function isShiftInvariant(shift) result(invariant)

   ! True when shifting the mesh by `shift` leaves it carried onto
   !   itself by every point group operation, i.e. (D M D^{-1} - I)
   !   s is an integer vector for each reciprocal operation M, with
   !   D = diag(numAxialKPoints) (DESIGN 3.8/3.9; PSEUDOCODE 4c.3).
   !   A shift that fails this biases the sampling and defeats the
   !   IBZ reduction, so selectShift keeps only invariant shifts.

   use O_Kinds

   implicit none

   real (kind=double), dimension(3), intent(in) :: shift
   logical :: invariant

   integer :: m ! Loop index over the point group operations.
   integer :: i, k ! Loop indices over the three axes.
   real (kind=double) :: component ! One entry of (D M D^-1 - I) s.
   real (kind=double) :: shiftThresh ! Integer-closeness tolerance.

   shiftThresh = 1.0e-9_double
   invariant = .true.

   do m = 1, numPointOps
      ! v = (D M D^{-1} - I) s, component by component.  The (i,k)
      !   entry of D M D^{-1} is (nA_i / nA_k) * M(i,k).
      do i = 1, 3
         component = -shift(i)   ! the -I s contribution
         do k = 1, 3
            component = component + abcRecipPointOps(i,k,m) &
                  & * real(numAxialKPoints(i), double) &
                  & / real(numAxialKPoints(k), double) &
                  & * shift(k)
         enddo
         if (abs(component - anint(component)) > shiftThresh) then
            invariant = .false.
            return
         endif
      enddo
   enddo

end function isShiftInvariant


subroutine selectShift(shift)

   ! Choose the Monkhorst-Pack shift (DESIGN 3.9; PSEUDOCODE 4c.3).
   !   The Gamma-centered shift (0 0 0) is invariant under every
   !   point group, so it is the universally safe default.  A
   !   half-shift is a candidate only on an axis with an even count
   !   greater than one; among the shift vectors that pass the
   !   invariance test, take the one with the most half-components,
   !   which folds the mesh deepest and tends to converge fastest.

   use O_Kinds

   implicit none

   real (kind=double), dimension(3), intent(out) :: shift

   integer :: i ! Loop index over the three axes.
   integer :: a, b, c ! 0/1 half-offset selectors per axis.
   integer :: halves ! Number of half-components in a candidate.
   integer :: bestHalves ! Most half-components seen so far.
   logical, dimension(3) :: halfAllowed ! Even, multi-point axis.
   real (kind=double), dimension(3) :: candidate

   ! A half-shift only makes sense on an even, multi-point axis (a
   !   single-point axis takes no shift, DESIGN 3.6).
   do i = 1, 3
      halfAllowed(i) = (numAxialKPoints(i) > 1) .and. &
            & (mod(numAxialKPoints(i), 2) == 0)
   enddo

   ! Gamma-centered is always valid; start there and improve.
   shift(:) = 0.0_double
   bestHalves = 0

   ! Enumerate the eight {0, 1/2} combinations, skipping a half on
   !   any axis that does not allow it.
   do a = 0, 1
      if ((a == 1) .and. (.not. halfAllowed(1))) cycle
      do b = 0, 1
         if ((b == 1) .and. (.not. halfAllowed(2))) cycle
         do c = 0, 1
            if ((c == 1) .and. (.not. halfAllowed(3))) cycle
            candidate(1) = 0.5_double * real(a, double)
            candidate(2) = 0.5_double * real(b, double)
            candidate(3) = 0.5_double * real(c, double)
            if (isShiftInvariant(candidate)) then
               halves = a + b + c
               if (halves > bestHalves) then
                  bestHalves = halves
                  shift(:) = candidate(:)
               endif
            endif
         enddo
      enddo
   enddo

end subroutine selectShift


subroutine resolveShift

   ! Resolve the mesh shift now that the counts are known (DESIGN
   !   3.9; PSEUDOCODE 4d.3).  An AUTO request is selected from the
   !   counts and point group; an explicit shift is honored, but an
   !   axis carrying a single point takes no shift (DESIGN 3.6), and
   !   a non-invariant explicit shift draws a warning since it
   !   reduces poorly -- an override is the user's prerogative.

   use O_Kinds

   implicit none

   integer :: i ! Loop index over the three axes.

   if (isAutoShift) then
      call selectShift(kPointShift)
   else
      do i = 1, 3
         if (numAxialKPoints(i) == 1) then
            kPointShift(i) = 0.0_double
         endif
      enddo
      if (.not. isShiftInvariant(kPointShift)) then
         write (20,*) 'WARNING: the explicit k-point shift is ', &
               & 'not invariant under the cell point group; ', &
               & 'symmetry reduction may be incomplete (DESIGN 3.9).'
      endif
   endif

end subroutine resolveShift


subroutine makeMTOPIndexMap

   ! Use necessary modules

   ! Make sure no variables are accidentally declared.
   implicit none

   ! Declare local variables.
   integer :: kPointCount
   integer :: i,j,k
   integer :: axis          ! Loop index over the a,b,c axes.
   integer :: numSteps      ! Number of kpoints on one string of an axis.
   integer :: numStrings    ! Number of strings that run along an axis.
   integer :: stringIndex   ! Loop index over the strings of an axis.
   integer :: stringBase    ! Map position just before a string begins.
   integer :: stepIndex     ! Loop index over the kpoints of one string.
   integer :: currKPoint    ! The kpoint whose predecessor is being set.

   ! Allocate space to hold the MTOP index map.
   allocate (mtopKPMap(3,numKPoints))

   ! Build a map between the linear list of kpoints as they were created in
   !   the initializeKPointMesh subroutine and the order in which the c-axis
   !   strings of kpoints are needed for MTOP calculations.
   kPointCount = 0
   do i = 1, numAxialKPoints(1)
      do j = 1, numAxialKPoints(2)
         do k = 1, numAxialKPoints(3)
            kPointCount = kPointCount + 1
            mtopKPMap(3,kPointCount) = kPointCount
         enddo
      enddo
   enddo

   ! Build a map between the linear list of kpoints as they were created in
   !   the initializeKPointMesh subroutine and the order in which the b-axis
   !   strings of kpoints are needed for MTOP calculations.
   kPointCount = 0
   do i = 1, numAxialKPoints(1)
      do j = 1, numAxialKPoints(3)
         do k = 1, numAxialKPoints(2)
            kPointCount = kPointCount + 1
            mtopKPMap(2,kPointCount) = getIndexFromIndices(i,k,j)
         enddo
      enddo
   enddo

   ! Build a map between the linear list of kpoints as they were created in
   !   the initializeKPointMesh subroutine and the order in which the a-axis
   !   strings of kpoints are needed for MTOP calculations.
   kPointCount = 0
   do i = 1, numAxialKPoints(2)
      do j = 1, numAxialKPoints(3)
         do k = 1, numAxialKPoints(1)
            kPointCount = kPointCount + 1
            mtopKPMap(1,kPointCount) = getIndexFromIndices(k,i,j)
         enddo
      enddo
   enddo

!write(20,*) "AXIS1"
!do i = 1,kPointCount
!   write(20,*) "i map kp",i,mtopKPMap(1,i), kPoints(:,i)
!enddo
!write(20,*) "AXIS2"
!do i = 1,kPointCount
!   write(20,*) "i map kp",i,mtopKPMap(2,i), kPoints(:,i)
!enddo
!write(20,*) "AXIS3"
!do i = 1,kPointCount
!   write(20,*) "i map kp",i,mtopKPMap(3,i), kPoints(:,i)
!enddo

   ! Build the predecessor table (PSEUDOCODE 41.3, DESIGN 15.4).
   !
   ! A Berry-phase calculation walks strings of kpoints. Each string is a
   !   straight line of kpoints along one reciprocal axis, and it is a
   !   CLOSED line: one more mesh step beyond its last kpoint arrives at
   !   its first kpoint displaced by a whole reciprocal lattice vector,
   !   which is the same kpoint as far as the Bloch functions can tell.
   !   So every kpoint on a string has a well defined predecessor, and
   !   the predecessor of the first kpoint is the last one.
   !
   ! Two consumers need to ask "which kpoint comes just before this one
   !   along this axis?" without walking a string to find out. The
   !   integrals that connect a kpoint to its predecessor are filed under
   !   the later of the two, and both the core orthogonalization of those
   !   integrals and their assembly from atom pairs need quantities that
   !   belong to the earlier one. This table answers the question
   !   directly, and it is the only place that the wrap-around rule at
   !   the end of a string is written down.
   !
   ! Each row of mtopKPMap was filled above by a counter that ran without
   !   a break from 1 to numKPoints, one whole string after another. So
   !   string number stringIndex of an axis occupies the consecutive map
   !   positions stringBase+1 through stringBase+numSteps.
   allocate (prevKPoint(numKPoints,3))

   do axis = 1, 3

      ! Every string along this axis has one kpoint per mesh division of
      !   the axis, and the strings together use each kpoint exactly once.
      numSteps   = numAxialKPoints(axis)
      numStrings = numKPoints / numSteps

      do stringIndex = 1, numStrings

         stringBase = (stringIndex - 1) * numSteps

         do stepIndex = 1, numSteps

            currKPoint = mtopKPMap(axis,stringBase + stepIndex)

            ! The first kpoint of the string wraps around to the last.
            !   When numSteps is 1 this makes a kpoint its own
            !   predecessor, which is correct: such a string is a single
            !   step from the kpoint back to itself across one whole
            !   reciprocal lattice vector.
            if (stepIndex == 1) then
               prevKPoint(currKPoint,axis) = &
                     & mtopKPMap(axis,stringBase + numSteps)
            else
               prevKPoint(currKPoint,axis) = &
                     & mtopKPMap(axis,stringBase + stepIndex - 1)
            endif
         enddo
      enddo
   enddo

end subroutine makeMTOPIndexMap


! Given the a,b,c indices of a kpoint in the full kpoint mesh, this function
!   will return then index of the same kpoint in the linear list of kpoints.
function getIndexFromIndices(a,b,c)

   implicit none

   ! Passed parameters.
   integer, intent(in) :: a, b, c
   integer :: getIndexFromIndices

   ! The linear list of kpoints is created by nested loops over kpoints in
   !   the a, b, c axes in that order. Hence, the c-axis kpoints iterate
   !   fastest through the linear list, followed by the b-axis kpoints. So
   !   the linear list index is the current c index + nAKP(2) times the
   !   number of full lines on the c-axis we passed to get to the current
   !   b-axis point, followed by nAKP(2)*nAKP(3) times the number of full
   !   c,b planes we passed to get to the current a-axis point.
   getIndexFromIndices = c + (b-1)*numAxialKPoints(3) + &
         & (a-1)*numAxialKPoints(2)*numAxialKPoints(3)

end function getIndexFromIndices


! Generate the tetrahedra that tile the reciprocal cell. The uniform
!   Monkhorst-Pack mesh defines a grid of nA x nB x nC parallelepipeds, each
!   with 8 corners. Six tetrahedra sharing any one of the box's four long
!   diagonals tile that box exactly (Bloechl 1994), and which diagonal is
!   chosen is free. The mesh is periodic, so indices wrap with modular
!   arithmetic.
!
!   A box corner is a triple of zeros and ones saying whether to step one grid
!   cell along each axis. A long diagonal runs from some corner to its
!   opposite, reached by changing all three coordinates. Walk from one end to
!   the other changing ONE coordinate at a time: the four corners visited are
!   a tetrahedron, and the six orders in which the three coordinates can be
!   changed give the six tetrahedra of that diagonal, each containing both
!   ends. That is the rule this routine implements, and starting the walk at
!   (0,0,0) reproduces the classic table exactly:
!
!!   corners of the box at grid position (a, b, c)
!!     M1 = (a,   b,   c  )   M5 = (a+1, b+1, c  )
!!     M2 = (a+1, b,   c  )   M6 = (a+1, b,   c+1)
!!     M3 = (a,   b+1, c  )   M7 = (a,   b+1, c+1)
!!     M4 = (a,   b,   c+1)   M8 = (a+1, b+1, c+1)
!!
!!   the six tetrahedra sharing diagonal M1-M8
!!     T1: M1, M2, M5, M8     T4: M1, M4, M7, M8
!!     T2: M1, M3, M5, M8     T5: M1, M4, M6, M8
!!     T3: M1, M3, M7, M8     T6: M1, M2, M6, M8
!
!   Why every box is cut FOUR ways by default. All six tetrahedra of a box
!   share one diagonal, and a box has four of them. A symmetry operation that
!   carries the chosen diagonal onto a different one therefore produces a
!   decomposition with nothing in common with the original, so the crystal
!   point group does not carry the decomposition onto itself. Quantities
!   summed over the whole mesh do not notice, because they sum over exactly
!   the set the asymmetry permutes; quantities resolved onto individual atoms
!   do, and come out unequal for atoms that must be equivalent. Cutting each
!   box along every diagonal and giving each tetrahedron a quarter weight
!   averages four valid decompositions into one that IS invariant. See
!   DESIGN 1.2, and note the caller controls this through numTetraDiagonals.
!
!   The tetrahedra indices reference the full uniform mesh (1..numFullMeshKP),
!   not the IBZ-reduced list.
subroutine generateTetrahedra

   implicit none

   ! Define local variables.
   integer :: a, b, c, t
   integer :: nA, nB, nC
   integer :: whichDiagonal ! Which of the box's long diagonals is being cut
         !   along, 1 to numTetraDiagonals.
   integer :: firstAxis, secondAxis ! The two axes changed, in order, on the
         !   walk from one end of the diagonal to the other. The third axis
         !   is whichever remains and is changed last, which is what lands the
         !   walk on the opposite corner.
   integer, dimension(3) :: startCorner    ! The end of the diagonal the walk
         !   begins from.
   integer, dimension(3) :: oppositeCorner ! The far end of that diagonal.
   integer, dimension(3) :: secondCorner   ! After changing firstAxis.
   integer, dimension(3) :: thirdCorner    ! After also changing secondAxis.
   integer, allocatable, dimension(:) :: tetraPerPoint
         !   How many tetrahedra each mesh point belongs to, used by the
         !   construction check at the end of this routine.
   integer :: corner    ! Corner loop index for that check.
   integer :: expectedPerPoint

   ! The four long diagonals of a box, named by the corner each one starts
   !   from. Their opposite ends are (1,1,1), (0,1,1), (1,0,1) and (1,1,0), so
   !   these four cover every diagonal exactly once. Taking the FIRST
   !   numTetraDiagonals of them means that asking for a single diagonal
   !   reproduces the historical decomposition tetrahedron for tetrahedron,
   !   which is what makes such a run comparable with results computed before
   !   this routine cut boxes more than one way.
   integer, dimension(3,4), parameter :: diagonalStarts = reshape( &
         & (/ 0, 0, 0,   1, 0, 0,   0, 1, 0,   0, 0, 1 /), (/3, 4/))

   ! Local shorthand for the axial kpoint counts.
   nA = numAxialKPoints(1)
   nB = numAxialKPoints(2)
   nC = numAxialKPoints(3)

   ! Compute the total number of tetrahedra: six per diagonal cut along, one
   !   set of cuts per grid cell.
   numTetrahedra = 6 * numTetraDiagonals * nA * nB * nC

   ! Record what was built. Which decomposition is in use changes every
   !   tetrahedron-integrated number in the run, so it belongs in the log
   !   beside the mesh it was built from rather than being inferred later
   !   from the input file.
   write (20,fmt="(a,i2,a,i10,a)") &
         & " Tetrahedra: cutting each grid box along ",numTetraDiagonals,&
         & " diagonal(s) gives ",numTetrahedra," tetrahedra."
   call flush (20)

   ! Allocate the membership counter used by the construction check at the
   !   end of this routine. See there for what it is for.
   allocate (tetraPerPoint(numFullMeshKP))
   tetraPerPoint(:) = 0

   ! Allocate the tetrahedra array.
   if (allocated(tetrahedra)) deallocate(tetrahedra)
   allocate (tetrahedra(4, numTetrahedra))

   ! Build the tetrahedra by visiting every grid cell and cutting it along
   !   each requested diagonal in turn.
   t = 0
   do a = 1, nA
      do b = 1, nB
         do c = 1, nC
            do whichDiagonal = 1, numTetraDiagonals

               ! Both ends of this diagonal. The far end is reached by
               !   changing all three coordinates, which is what makes it a
               !   diagonal of the box rather than of a face or an edge.
               startCorner(:) = diagonalStarts(:, whichDiagonal)
               oppositeCorner(:) = 1 - startCorner(:)

               ! Walk from one end to the other, one coordinate at a time.
               !   The six ordered choices of the first two axes give the six
               !   tetrahedra; the third axis is whatever is left, and
               !   changing it last is what lands the walk on the far end.
               do firstAxis = 1, 3
                  do secondAxis = 1, 3
                     if (secondAxis == firstAxis) cycle

                     secondCorner(:) = startCorner(:)
                     secondCorner(firstAxis) = &
                           & 1 - secondCorner(firstAxis)

                     thirdCorner(:) = secondCorner(:)
                     thirdCorner(secondAxis) = &
                           & 1 - thirdCorner(secondAxis)

                     ! The four corners visited, in walk order, are the
                     !   tetrahedron. Order within a tetrahedron carries no
                     !   meaning downstream: every consumer sorts the corner
                     !   eigenvalues before using them.
                     t = t + 1
                     tetrahedra(1, t) = boxCornerIndex( &
                           & a, b, c, startCorner)
                     tetrahedra(2, t) = boxCornerIndex( &
                           & a, b, c, secondCorner)
                     tetrahedra(3, t) = boxCornerIndex( &
                           & a, b, c, thirdCorner)
                     tetrahedra(4, t) = boxCornerIndex( &
                           & a, b, c, oppositeCorner)

                  enddo ! secondAxis
               enddo ! firstAxis

            enddo ! whichDiagonal
         enddo ! c
      enddo ! b
   enddo ! a

   ! Check the construction before anything integrates with it (PSEUDOCODE
   !   1). Every mesh point must belong to the same number of tetrahedra,
   !   since the same cuts are made in every box and the mesh is periodic:
   !   24 per diagonal cut along. A wrong count means the walk is building
   !   something other than the intended decomposition -- most likely
   !   duplicates, which would make the extra diagonals silently worthless
   !   because four copies of one decomposition at a quarter weight each
   !   give back exactly the original. That failure produces output
   !   identical to the single-diagonal form, which is indistinguishable
   !   from "the setting had no effect" unless this check is here.
   do t = 1, numTetrahedra
      do corner = 1, 4
         tetraPerPoint(tetrahedra(corner, t)) = &
               & tetraPerPoint(tetrahedra(corner, t)) + 1
      enddo
   enddo

   expectedPerPoint = 24 * numTetraDiagonals
   if ((minval(tetraPerPoint(:)) /= expectedPerPoint) .or. &
         & (maxval(tetraPerPoint(:)) /= expectedPerPoint)) then
      write (20,*) 'ERROR: the tetrahedron construction is wrong.'
      write (20,fmt="(a,i8,a,i8)") ' Mesh points belong to between ',&
            & minval(tetraPerPoint(:)),' and ',maxval(tetraPerPoint(:))
      write (20,fmt="(a,i8,a)") ' tetrahedra, but every one should belong &
            &to ',expectedPerPoint,'.'
      call flush (20)
      stop 'generateTetrahedra: construction check failed'
   endif

   write (20,fmt="(a,i8,a)") &
         & " Construction check passed: every mesh point belongs to ",&
         & expectedPerPoint," tetrahedra."
   call flush (20)

   deallocate (tetraPerPoint)

end subroutine generateTetrahedra


! Convert one corner of the grid box at (a, b, c) into a full-mesh kpoint
!   index. The offset is a triple of zeros and ones saying whether to step one
!   grid cell along each axis. The mesh is periodic -- the Brillouin zone is a
!   torus -- so stepping off the far edge wraps around to the near one, which
!   is what the modular arithmetic does.
function boxCornerIndex(a, b, c, offset)

   implicit none

   ! Define the function return value.
   integer :: boxCornerIndex

   ! Define passed parameters.
   integer, intent(in) :: a, b, c
   integer, dimension(3), intent(in) :: offset

   ! Define local variables.
   integer :: nA, nB, nC

   ! Local shorthand for the axial kpoint counts.
   nA = numAxialKPoints(1)
   nB = numAxialKPoints(2)
   nC = numAxialKPoints(3)

   ! Step along each axis if this corner calls for it, wrapping at the mesh
   !   edge. Note mod(a, nA) + 1 steps from a to a+1 and wraps nA back to 1,
   !   which is the 1-based form of adding one modulo nA.
   boxCornerIndex = getIndexFromIndices( &
         & merge(mod(a, nA) + 1, a, offset(1) == 1), &
         & merge(mod(b, nB) + 1, b, offset(2) == 1), &
         & merge(mod(c, nC) + 1, c, offset(3) == 1))

end function boxCornerIndex


! Compute the BZ integration weight for each tetrahedron. Every tetrahedron
!   carries the same fraction 1/numTetrahedra of the zone, and that one
!   expression covers both decompositions without knowing which was built.
!   With a single diagonal the tetrahedra tile the zone once and each is
!   1/(6 nA nB nC) of it. With all four they tile it four times over, so each
!   is a quarter of that -- which is exactly the share it should carry, since
!   the four cuts are being averaged rather than added. Nothing downstream
!   needs to know how many diagonals were used, and nothing downstream asks.
subroutine computeTetraVol

   use O_Kinds

   implicit none

   tetraVol = 1.0_double &
         & / real(numTetrahedra, double)

end subroutine computeTetraVol


! Build the reciprocal-space point group operations
!   (abcRecipPointOps) used by initializeKPointMesh for runtime IBZ
!   symmetry reduction. They act on kpoints expressed in fractional
!   reciprocal coordinates of whichever cell is loaded in O_Lattice.
!
! Method. computeRealPointOps has already conjugated each operation
!   into the loaded cell's DIRECT (real-space) fractional basis,
!   storing R_loaded in abcRealPointOps. The reciprocal-space
!   representation of the same operation is its INVERSE TRANSPOSE,
!
!     R_recip = (R_real)^{-T},
!
!   because a reciprocal (k-point) fractional vector is contravariant
!   while a direct fractional vector is covariant: if a direct vector
!   transforms as r' = R r, the dual reciprocal vector transforms as
!   g' = R^{-T} g. This routine therefore depends on
!   computeRealPointOps having run first (the caller orders them so),
!   and needs no lattice matrices of its own.
!
! Why this replaced the old code. The previous version conjugated
!   the conv-abc operation by the SAME change-of-basis used for the
!   real-space ops and asserted the two reps were identical. That is
!   true only for cubic-like cells, whose abc rotations are signed
!   permutation matrices satisfying R = R^{-T}; for hexagonal,
!   trigonal, and other non-orthogonal cells the two reps genuinely
!   differ, and the old code folded the wrong star of kpoints. See
!   DESIGN 2.7.
subroutine computeRecipPointOps

   ! Import necessary modules.
   use O_Kinds

   ! Make sure no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: i ! Loop index over point group operations.
   real (kind=double), dimension (3,3) :: invDirectOp
         !   The inverse of one loaded-basis direct (real) operation.
         !   Its transpose is the matching reciprocal-space operation.

   ! Allocate storage for the reciprocal-space operations.
   allocate (abcRecipPointOps(3,3,numPointOps))

   ! The reciprocal-space representation of a point operation is the
   !   INVERSE TRANSPOSE of its direct-space representation: k-point
   !   (reciprocal) fractional coordinates transform contravariantly,
   !   while direct-space fractional coordinates transform
   !   covariantly. abcRealPointOps already holds the direct-space
   !   operations in the loaded cell's basis, so for each operation
   !     R_recip = (R_real)^{-T}.
   !   This requires computeRealPointOps to have run first (the
   !   caller orders them so). It supersedes the former assumption
   !   that the direct and reciprocal abc reps are identical -- true
   !   only for cubic-like cells, where the abc rotations are signed
   !   permutation matrices and equal their own inverse transpose,
   !   but false for hexagonal/trigonal and other non-orthogonal
   !   cells. See DESIGN 2.7.
   do i = 1, numPointOps
      call invert3x3(abcRealPointOps(:,:,i), invDirectOp)
      abcRecipPointOps(:,:,i) = transpose(invDirectOp)
   enddo

end subroutine computeRecipPointOps


! Convert the on-disk point group operations and their fractional
!   translation vectors (read into convAbcPointOps and
!   convAbcFracTrans from the kp file in conv-abc form) into the
!   basis of the real-space lattice currently held in O_Lattice.
!   The resulting abcRealPointOps and abcRealFracTrans act directly
!   on atom positions expressed in fractional real-space
!   coordinates of that same lattice, which is how buildAtomPerm
!   represents them internally (see atomicSites.f90 step 1).
!
! Input convention. The operations arrive here byte-identical to
!   share/spaceDB/<sg>: each rotation matrix and per-operation
!   translation vector is in the natural axes of the conventional
!   crystallographic setting and acts on conv-abc fractional
!   vectors directly. No producer-side similarity transform has
!   been applied; the entire basis change happens here on the
!   consumer side. See DESIGN 2.7 for the motivation behind
!   locating the conjugation here.
!
! Output convention. Whichever cell ended up in O_Lattice after
!   the input pipeline (the full conventional cell when the
!   skeleton's flag is `full`, a primitive reduction when it is
!   `prim`, and either of them repeated when the skeleton asked for
!   a supercell), the conjugation below uses realVectors together
!   with the conventional cell read from the kp file's CONV_LATTICE
!   block. The result is correct for any cell imago can describe.
!
! Mathematics. Let the loaded and conventional lattice vectors be
!   the COLUMNS of L (= realVectors) and Lc respectively. A
!   Cartesian point x has loaded fractional coordinates L^{-1} x and
!   conventional fractional coordinates Lc^{-1} x, so the change of
!   basis carrying loaded fractional to conventional fractional is
!
!     T = Lc^{-1} * L   (r_conv = T * r_loaded).
!
!   convLattice stores Lc's vectors as ROWS (one per CONV_LATTICE
!   line), so Lc = transpose(convLattice). A direct-space operation
!   acting as r' = R r is covariant, so it conjugates as
!
!     R_loaded = T^{-1} * R_conv * T,
!     t_loaded = T^{-1} * t_conv.
!
!   No cell-shape, centering, or symmetry assumption enters, so the
!   routine is correct for every cell type imago can describe. (The
!   former code used C = invRealVectors^T * convLattice, which is
!   not this T and was correct only for cubic-like cells; see
!   DESIGN 2.7.)
!
! One path for every cell. T is formed from the two lattices and
!   the cellMode flag is not consulted. When the loaded cell is the
!   conventional cell T is the identity; when it is a primitive
!   reduction T is the centering matrix; when a supercell was
!   applied T carries the repeat counts as well.
!
! Which operations are kept (DESIGN 2.7; PSEUDOCODE 4b.3). A
!   supercell made of plain copies is the same crystal, so every
!   operation of the space group still sends atoms onto atoms. That
!   is not enough to use it. The kpoint mesh belongs to the
!   reciprocal lattice of the LOADED cell, and an operation may fold
!   that mesh only if it maps the loaded lattice onto itself. Take a
!   cubic crystal doubled along a alone: the four-fold rotation about
!   c turns the doubled axis into an undoubled one. The bands of the
!   supercell at a point k are the bands of the crystal at k and at
!   k plus each reciprocal vector of the supercell, and the rotation
!   carries those vectors off the supercell's reciprocal lattice, so
!   the bands at the rotated point are a different set. Folding by
!   that rotation would give two inequivalent kpoints one weight.
!
!   An operation maps the loaded lattice onto itself exactly when
!   R_loaded is a matrix of whole numbers. That is the test applied
!   below. The operations that pass are closed under multiplication
!   and inversion, so they are a group: the part of the point group
!   that the supercell preserves. They keep their order, numPointOps
!   becomes their number, and the two counts are reported.
!
! What this does NOT hide. Without a supercell T is the identity or
!   a centering matrix, and R_loaded is then a matrix of whole
!   numbers whatever the cell lengths and angles are. So a cell that
!   lacks the symmetry its space group claims loses no operation
!   here; it is stopped by the orthogonality check of
!   computeXyzPointOps, as before.
!
! Relationship to computeRecipPointOps above. This routine produces
!   the direct-space (real) operations; computeRecipPointOps then
!   takes their inverse transpose to get the reciprocal-space twin,
!   so kpoint folding via abcRecipPointOps and atom permutation via
!   abcRealPointOps descend from a single source of operations and a
!   single change-of-basis step T.
subroutine computeRealPointOps

   ! Import necessary modules.
   use O_Kinds
   use O_Lattice, only: realVectors

   ! Make sure no funny variables are defined.
   implicit none

   ! Define local variables.
   integer :: i ! Loop index over point group operations.
   real (kind=double), dimension (3,3) :: convVecCols
         !   The conventional lattice with its vectors as COLUMNS
         !   (Lc). convLattice stores those vectors as ROWS (each kp
         !   file CONV_LATTICE line is one vector), so Lc is its
         !   transpose. realVectors already stores the loaded
         !   vectors as columns (L).
   real (kind=double), dimension (3,3) :: convVecColsInv
         !   Lc^{-1}, used to build the change-of-basis matrix.
   real (kind=double), dimension (3,3) :: loadedToConv
         !   T = Lc^{-1} * L. Carries a loaded-cell fractional vector
         !   to a conventional-cell fractional vector: r_conv =
         !   T * r_loaded.
   real (kind=double), dimension (3,3) :: convToLoaded
         !   T^{-1}, the conjugating factor that carries a conv-abc
         !   operation into the loaded-cell basis.
   real (kind=double), dimension (3,3) :: loadedOp
         !   R_loaded = T^{-1} R_conv T for the operation in hand, as
         !   the arithmetic gives it.
   real (kind=double), dimension (3,3) :: wholeNumberOp
         !   loadedOp with every entry rounded to the nearest whole
         !   number. This is what is stored when the operation is kept.
   real (kind=double), dimension (3,3) :: identityOp
         !   The identity, for the check that it is the first kept.
   integer :: numOpsOnFile ! Operations the kpoint file held.
   integer :: numKept ! Operations that the loaded lattice has.
   logical :: identityIsFirst ! Result of the check on operation 1.

   ! How far an entry of R_loaded may lie from a whole number and the
   !   operation still be kept. It sits far above the round-off of the
   !   conjugation (about 1e-12, set by the 12 decimals of the
   !   CONV_LATTICE block) and far below the smallest departure a
   !   dropped operation shows: such an operation carries an entry of
   !   1/n for a repeat count n, or a half or a third from a
   !   centering matrix. mesh_climb.py uses the same number.
   real (kind=double), parameter :: wholeNumberTol = 1.0e-6_double

   ! Remember how many operations the kpoint file held. numPointOps
   !   itself becomes the number KEPT before this routine returns.
   numOpsOnFile = numPointOps

   ! Allocate storage for both transformed quantities at the size of
   !   the file's list. When some operations are dropped the tail of
   !   each array is simply unused: every reader indexes them from 1
   !   to numPointOps. The arrays are freed in cleanUpKPoints
   !   alongside the other point-group tables.
   allocate (abcRealPointOps(3, 3, numOpsOnFile))
   allocate (abcRealFracTrans(3, numOpsOnFile))

   ! Form the loaded<->conv change of basis T once. This is done for
   !   every cell alike: T comes out as the identity when the loaded
   !   cell is the conventional cell, as the centering matrix when it
   !   is a primitive reduction, and with the repeat counts in it
   !   when a supercell was applied to either.
   convVecCols = transpose(convLattice)
   call invert3x3(convVecCols, convVecColsInv)
   loadedToConv = matmul(convVecColsInv, realVectors)
   call invert3x3(loadedToConv, convToLoaded)

   ! Conjugate each operation into the loaded cell's fractional basis:
   !     R_loaded = T^{-1} * R_conv * T
   !     t_loaded = T^{-1} * t_conv
   !   Direct-space fractional coordinates are covariant, so this
   !   ordinary similarity is the correct transform for an operation
   !   acting as r' = R*r. The reciprocal twin (the inverse
   !   transpose) is built in computeRecipPointOps. See DESIGN 2.7.
   numKept = 0
   do i = 1, numOpsOnFile
      loadedOp = matmul(convToLoaded, &
            & matmul(convAbcPointOps(:,:,i), loadedToConv))

      ! Keep the operation only if the loaded lattice has it, which
      !   is so exactly when every entry of R_loaded is a whole
      !   number. An operation that fails is a symmetry of the
      !   crystal but not of this (super)cell's lattice, and must
      !   not be used to fold the kpoint mesh.
      wholeNumberOp = anint(loadedOp)
      if (maxval(abs(loadedOp - wholeNumberOp)) > wholeNumberTol) cycle

      numKept = numKept + 1

      ! Store the whole numbers themselves, not the floating-point
      !   result that lay within tolerance of them, so that a kept
      !   operation is exact whatever the cell.
      abcRealPointOps(:,:,numKept) = wholeNumberOp
      abcRealFracTrans(:,numKept) = matmul( &
            & convToLoaded, convAbcFracTrans(:,i))

      ! Move the on-disk forms down beside it, so that one index
      !   means the same operation in all four arrays. numKept never
      !   exceeds i, so nothing still to be read is overwritten.
      convAbcPointOps(:,:,numKept) = convAbcPointOps(:,:,i)
      convAbcFracTrans(:,numKept)  = convAbcFracTrans(:,i)
   enddo

   ! The identity is the first operation of every space-group file
   !   and is always a matrix of whole numbers, so it must have been
   !   kept and must still be first. initializeKPointMesh relies on
   !   that: it records operation 1 for every irreducible kpoint.
   identityOp(:,:) = 0.0_double
   do i = 1, 3
      identityOp(i,i) = 1.0_double
   enddo
   identityIsFirst = .false.
   if (numKept > 0) then
      identityIsFirst = all(abcRealPointOps(:,:,1) == identityOp(:,:))
   endif
   if (.not. identityIsFirst) then
      write (20,*) 'ERROR in computeRealPointOps: the identity is not'
      write (20,*) 'the first point group operation kept. Operations'
      write (20,*) 'kept: ',numKept,' of ',numOpsOnFile
      call flush (20)
      stop 'computeRealPointOps: identity is not the first operation'
   endif

   ! From here on the count is the number of operations kept.
   numPointOps = numKept

   ! Say how many were kept, and what a smaller number means.
   write (20,fmt="(a,i4,a,i4)") " Point group operations kept: ",&
         & numKept," of ",numOpsOnFile
   if (numKept < numOpsOnFile) then
      write (20,*) 'The loaded cell does not have the others.'
      write (20,*) 'This is expected for a supercell with unequal'
      write (20,*) 'repeat counts. For any other cell it means'
      write (20,*) 'that the CONV_LATTICE of the kpoint file does'
      write (20,*) 'not belong to the cell that was loaded.'
   endif
   call flush (20)

end subroutine computeRealPointOps


! Build the CARTESIAN form of the point group operations (DESIGN 13.4;
!   PSEUDOCODE 21.2).
!
! Why a third form is needed when two already exist. abcRealPointOps acts
!   on atom positions in fractional coordinates and abcRecipPointOps acts
!   on kpoints in fractional coordinates; both are what you want for
!   anything indexed by site or by kpoint. The optical matrix elements are
!   different in kind: the momentum operator is a VECTOR, and its three
!   Cartesian components mix under an operation,
!
!     P_i(Rk) = sum_j R_ij P_j(k)
!
!   so unfolding an optical matrix element from an irreducible kpoint onto
!   a member of its star means rotating those components. A fractional
!   rotation cannot do that job: it acts on the wrong kind of index.
!
! The conversion. A vector with fractional coordinates f sits at Cartesian
!   position r = L f, where L holds the lattice vectors as COLUMNS -- which
!   is exactly how O_Lattice stores realVectors. (Note the kpoint file's
!   CONV_LATTICE block uses the transpose of that layout, one vector per
!   ROW; confusing the two is a standing trap in this file.) So the same
!   operation expressed in Cartesian coordinates is
!
!     R_xyz = L R_abc L^-1
!
! This starts from abcRealPointOps rather than from the on-disk
!   convAbcPointOps so that it inherits the full/prim cell-mode handling
!   computeRealPointOps has already done, instead of repeating that branch
!   and risking the two drifting apart.
subroutine computeXyzPointOps

   ! Import necessary modules.
   use O_Kinds
   use O_Lattice, only: realVectors

   implicit none

   ! Define local variables.
   integer :: opIdx  ! Point group operation loop index.
   integer :: row, col
   real (kind=double), dimension (3,3) :: realVectorsInv
         !   L^-1, the Cartesian-to-fractional direction.
   real (kind=double), dimension (3,3) :: shouldBeIdentity
         !   R R^T for the orthogonality check below.
   real (kind=double) :: worstDeviation

   ! The orthogonality tolerance. These matrices are built from a handful
   !   of multiplications of numbers of order one, so anything beyond a few
   !   parts in 10^10 is a real defect and not accumulated round-off.
   real (kind=double), parameter :: orthogonalityTol = 1.0e-10_double

   allocate (xyzRealPointOps(3, 3, numPointOps))

   call invert3x3(realVectors, realVectorsInv)

   do opIdx = 1, numPointOps
      xyzRealPointOps(:,:,opIdx) = matmul(realVectors, &
            & matmul(abcRealPointOps(:,:,opIdx), realVectorsInv))
   enddo

   ! Check the result before anything is built on it. A symmetry operation
   !   is a rigid motion, so its Cartesian form must be orthogonal: R R^T
   !   is the identity. That is NOT automatic here -- it holds only because
   !   the operation really is a symmetry of the lattice that was loaded --
   !   so a failure means either the conjugation above is wrong or the cell
   !   does not have the symmetry its space group claims.
   !
   ! This check earns its place because every downstream symptom of getting
   !   it wrong looks like a physics result. A non-orthogonal rotation
   !   still produces a spectrum, still integrates to something plausible,
   !   and differs from the truth by an amount a reader would sooner blame
   !   on k-point convergence.
   worstDeviation = 0.0_double
   do opIdx = 1, numPointOps
      shouldBeIdentity = matmul(xyzRealPointOps(:,:,opIdx), &
            & transpose(xyzRealPointOps(:,:,opIdx)))
      do row = 1, 3
         shouldBeIdentity(row,row) = shouldBeIdentity(row,row) &
               & - 1.0_double
      enddo
      do row = 1, 3
         do col = 1, 3
            worstDeviation = max(worstDeviation, &
                  & abs(shouldBeIdentity(row,col)))
         enddo
      enddo
   enddo

   if (worstDeviation > orthogonalityTol) then
      write (20,*) 'ERROR: the Cartesian point group operations are not'
      write (20,*) 'orthogonal. R R^T departs from the identity by ',&
            & worstDeviation
      write (20,*) 'A symmetry operation is a rigid motion, so this means'
      write (20,*) 'either the loaded cell does not have the symmetry its'
      write (20,*) 'space group claims, or the conventional lattice given'
      write (20,*) 'in the kpoint file does not match that cell.'
      call flush (20)
      stop 'computeXyzPointOps: rotations are not orthogonal'
   endif

   write (20,fmt="(a,i4,a,e12.5)") &
         & " Cartesian point ops built: ",numPointOps,&
         & ", worst departure from orthogonality ",worstDeviation
   call flush (20)

end subroutine computeXyzPointOps


! Invert a 3x3 real matrix using cofactor expansion.  Used by
!   computeRealPointOps to form the change of basis T = Lc^{-1} L
!   and its inverse, by computeRecipPointOps to invert each
!   operation, and by computeXyzPointOps to invert the lattice.
!
! A non-singular convLattice and realVectors are preconditions of
!   the calling code, so a singular matrix here means the kp file's
!   CONV_LATTICE block is corrupt or the loaded real lattice has
!   collapsed -- either points to an input problem rather than a
!   bug in this routine.  The check uses |det| < 1.0e-14 as the
!   singularity threshold, matching the producer-side check that
!   used to live in makeinput.py's _inv_3x3 helper.
subroutine invert3x3(matrixIn, matrixOut)

   ! Import necessary modules.
   use O_Kinds

   implicit none

   ! Passed parameters.
   real (kind=double), dimension(3,3), intent(in)  :: matrixIn
   real (kind=double), dimension(3,3), intent(out) :: matrixOut

   ! Local variables.
   real (kind=double) :: det
         !   Determinant of matrixIn.  Used to check for
         !   singularity and to divide out of the cofactor matrix.
   real (kind=double) :: invDet
         !   Reciprocal of det, cached so each output entry is a
         !   single multiply.

   ! Compute the determinant via expansion along the first row.
   det = matrixIn(1,1) * (matrixIn(2,2)*matrixIn(3,3) &
       &                - matrixIn(2,3)*matrixIn(3,2)) &
       & - matrixIn(1,2) * (matrixIn(2,1)*matrixIn(3,3) &
       &                  - matrixIn(2,3)*matrixIn(3,1)) &
       & + matrixIn(1,3) * (matrixIn(2,1)*matrixIn(3,2) &
       &                  - matrixIn(2,2)*matrixIn(3,1))

   if (abs(det) < 1.0e-14_double) then
      write (20,*) 'invert3x3: singular matrix (|det| =', &
            & abs(det), '); check kp file CONV_LATTICE and the'
      write (20,*) 'loaded real lattice.  This is an input/state'
      write (20,*) 'problem rather than a bug in invert3x3.'
      stop
   endif

   invDet = 1.0_double / det

   ! Cofactor / adjugate construction: matrixOut(i,j) = (-1)^{i+j}
   !   * minor(j,i) / det.  Note the transpose: the (i,j) entry
   !   of the inverse comes from the (j,i) cofactor.
   matrixOut(1,1) =  (matrixIn(2,2)*matrixIn(3,3) &
                  & - matrixIn(2,3)*matrixIn(3,2)) * invDet
   matrixOut(1,2) = -(matrixIn(1,2)*matrixIn(3,3) &
                  & - matrixIn(1,3)*matrixIn(3,2)) * invDet
   matrixOut(1,3) =  (matrixIn(1,2)*matrixIn(2,3) &
                  & - matrixIn(1,3)*matrixIn(2,2)) * invDet
   matrixOut(2,1) = -(matrixIn(2,1)*matrixIn(3,3) &
                  & - matrixIn(2,3)*matrixIn(3,1)) * invDet
   matrixOut(2,2) =  (matrixIn(1,1)*matrixIn(3,3) &
                  & - matrixIn(1,3)*matrixIn(3,1)) * invDet
   matrixOut(2,3) = -(matrixIn(1,1)*matrixIn(2,3) &
                  & - matrixIn(1,3)*matrixIn(2,1)) * invDet
   matrixOut(3,1) =  (matrixIn(2,1)*matrixIn(3,2) &
                  & - matrixIn(2,2)*matrixIn(3,1)) * invDet
   matrixOut(3,2) = -(matrixIn(1,1)*matrixIn(3,2) &
                  & - matrixIn(1,2)*matrixIn(3,1)) * invDet
   matrixOut(3,3) =  (matrixIn(1,1)*matrixIn(2,2) &
                  & - matrixIn(1,2)*matrixIn(2,1)) * invDet

end subroutine invert3x3


subroutine cleanUpKPoints

   implicit none

   deallocate (kPointWeight)
   deallocate (kPoints)
   deallocate (numHighSymKP)
   deallocate (highSymKP)
   deallocate (highSymKPChar)

   if (allocated(pathKPointMag)) then
      deallocate(pathKPointMag)
   endif

   ! Only allocated in setup.
   if (allocated(phaseFactor)) then
      deallocate (phaseFactor)
   endif

   ! Only allocated for MTOP.
   if (allocated(mtopKPMap)) then
      deallocate (mtopKPMap)
   endif
   if (allocated(prevKPoint)) then
      deallocate (prevKPoint)
   endif

   ! On-disk conv-abc operations and their per-op translations.
   !   Allocated for every style code (style 0 sets up a single
   !   identity operation in memory; styles 1 and 2 read them from
   !   the kp file).
   if (allocated(convAbcPointOps)) then
      deallocate (convAbcPointOps)
   endif
   if (allocated(convAbcFracTrans)) then
      deallocate (convAbcFracTrans)
   endif
   if (allocated(abcRecipPointOps)) then
      deallocate (abcRecipPointOps)
   endif
   if (allocated(abcRealPointOps)) then
      deallocate (abcRealPointOps)
   endif
   if (allocated(abcRealFracTrans)) then
      deallocate (abcRealFracTrans)
   endif
   if (allocated(xyzRealPointOps)) then
      deallocate (xyzRealPointOps)
   endif

   ! Only allocated when the mesh is built internally (style codes 1, 2) with or
   !   without IBZ reduction.
   if (allocated(fullKPToIBZKPMap)) then
      deallocate (fullKPToIBZKPMap)
   endif
   if (allocated(fullKPToIBZOpMap)) then
      deallocate (fullKPToIBZOpMap)
   endif

   ! Only allocated when kPointIntgCode == 1 (LAT).
   if (allocated(tetrahedra)) then
      deallocate (tetrahedra)
   endif

end subroutine cleanUpKPoints


end module O_KPoints
