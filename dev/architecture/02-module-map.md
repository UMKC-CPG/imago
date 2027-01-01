## 2. Module Map

Modules directly affected by the current development:

- **O_KPoints** (`kpoints.f90`): Stores the k-point mesh,
  weights, and phase factors. Declares `kPointIntgCode`
  (0=Gaussian, 1=LAT). LAT data already implemented:
  `numTetrahedra`, `tetraVol`, `tetrahedra(:,:)`,
  `fullKPToIBZKPMap(:)`, `generateTetrahedra`,
  `computeTetraVol`, `initializeKPointMesh` (with IBZ
  folding). Phase F addition for correct IBZ unfolding of
  eigenvector-dependent quantities: `fullKPToIBZOpMap(:)`,
  recording which point group operation mapped each
  full-mesh k-point to its IBZ representative.
- **O_AtomicSites** (`atomicSites.f90`): Holds the atomic
  site list and, as the other half of the Phase F IBZ
  unfolding infrastructure, the atom permutation tables:
  `atomPerm(:,:)` (the image atom of each site under each
  point group operation), `invAtomPerm(:,:)` (its inverse),
  and the `buildAtomPerm` / `buildInvAtomPerm` routines that
  construct them from the point operations and the
  fractional atom positions. The tables live here rather
  than with the k-points because they are a property of the
  structure; the k-point side supplies only the operation
  index. `buildAtomPerm` additionally enforces the closure
  that every type-level sum depends on -- it accepts an
  image atom only within the source atom's type and stops
  fatally otherwise -- so that closure is verified at
  startup rather than assumed (DESIGN 2.3).
- **O_Optc / O_OptcSpectra** (`optc.F90`, `optcSpectra.F90`):
  Compute and write the optical properties, both the total
  spectra and the partial (POPTC) decomposition of the
  momentum matrix element between a *pair* of groups.
  `computePOPTCPairs` builds the decomposition index that
  assigns every basis function to a partial, accumulates
  the pair matrix per transition per k-point, and applies
  the IBZ star average to it; `printSpectrumPOPTC` writes
  the resulting spectra in the same partial ordering. The
  star average consumes `atomPerm` from O_AtomicSites and
  `fullKPToIBZOpMap` / `fullKPToIBZKPMap` from O_KPoints --
  the same pair of inputs `bond.F90` uses, applied to both
  indices of the pair matrix instead of one. The offered
  decompositions and their numbering are DESIGN 11; the
  unfolding is DESIGN 2.5 and PSEUDOCODE 7a.

  Brillouin-zone integration is presently Gaussian
  unconditionally: `getOptcCond` and `getOptcCondPOPTC` in
  O_OptcSpectra smear each transition and weight it by
  `kPointWeight`, and this is the one consumer that does not
  branch on `kPointIntgCode`. It will gain a LAT pathway
  alongside, as a separate accumulation routine rather than
  an internal branch, because the LAT loop inverts the
  nesting (DESIGN 12.2).

  Taking it on restructures this pair of modules to match
  the DOS path rather than imitate it. `optcCond` and
  `optcCondPOPTC` move to module scope in O_OptcSpectra, the
  house pattern that O_OptcTransitions already follows with
  `transitionProb`; `printOptcResults` splits into
  `computeOptcSpectra`, which sets up and selects the
  pathway, and `printOptcSpectra`, which writes the files;
  and `subroutine optc` in `imago.F90` calls the two in
  turn, exactly where `subroutine dos` makes the same
  choice. The accumulators are renamed to
  `accumulateOptcCond` and `accumulateOptcCondPOPTC` with
  `_LAT` counterparts, since they accumulate into an array
  handed to them rather than getting anything.
  That pathway adds two dependencies, and they land on
  O_OptcSpectra rather than on O_Optc, because the
  accumulation routines live there: the tetrahedra and
  `tetraVol` from O_KPoints, and `bloechlCornerDOSWt` from
  O_MathSubs, which it feeds the four corner values of the
  band-energy DIFFERENCE rather than of a band.

  The two pathways share the momentum matrix elements and
  the decomposition index, and diverge in how the resulting
  transition strengths are indexed, filtered, ranged and
  occupied. The shared part -- the `conjWaveMomSum`
  construction, which is the expensive one -- is extracted
  into a routine both producers call, so that neither
  duplicates it. DESIGN 12.
- **O_DOS** (`dos.F90`): Two DOS paths: `computeIterationTDOS`
  (in-SCF convergence monitoring) and `computeDOS` (full
  TDOS/PDOS post-processing). Will gain a LAT branch in
  `computeDOS` dispatched on `kPointIntgCode`.
- **bond.F90**: Computes bond order and effective charge
  (Q*). Already uses `electronPopulation_LAT` when
  `kPointIntgCode == 1`. Phase F additions: the
  accumulation loop will buffer per-IBZ-kpoint
  projections and distribute them across the star of
  each IBZ k-point using `atomPerm` and
  `fullKPToIBZOpMap` from O_KPoints, giving correct
  per-atom Q* and per-pair bond order under IBZ
  reduction.
- **populate.F90** (`O_Populate`): Computes
  `electronPopulation` (Gaussian/Fermi-filling path)
  which folds in `kPointWeight`.
  `computeElectronPopulation_LAT` (already implemented)
  produces `electronPopulation_LAT` using tetrahedra
  data from O_KPoints. Both occupation arrays serve the
  same downstream consumers (bond order, effective
  charge); the integration method (`kPointIntgCode`)
  selects which one is used. Upstream of bond order and
  effective charge.
- **makeKPoints** (`makekpoints.F90`): Legacy standalone
  program that generates explicit k-point lists with IBZ
  reduction (`foldMesh`). Separate executable, not linked
  into imago. Being retired -- its mesh-building and IBZ
  reduction capabilities have been ported into imago's
  `initializeKPointMesh`. Retained only for backward
  compatibility; new workflows should not depend on it.
- **basisContract** (`src/atomicBasis/`): Separate executable,
  not linked into imago (section 17). Solves the one-electron
  equation of the atom -- Schroedinger, scalar-relativistic or
  Dirac -- in a list of Gaussians and in a fitted potential, and
  writes the solutions as basis functions. Three of its modules
  hold nothing specific to it and are meant for every program
  of the directory: `O_AtomicLabels` (kappa, j, state counts),
  `O_RadialMoments` (the one integral every matrix element
  reduces to) and `O_RadialTerms` (radial functions as lists of
  terms, and the integral between two of them). The other six
  are its own: `O_ContractData`, `O_ContractInput`,
  `O_ContractMatrices`, `O_ContractSolve`, `O_ContractResults`,
  `O_ContractOutput`. It uses the shared `O_Kinds`,
  `O_Constants`, `O_ReadDataSubs` and `O_WriteDataSubs`, and
  LAPACK. The test program `radialIntegralTest` in the same
  directory links the engine's `imagoGaussIntegrals` library.
- **atomRSCF** (`src/atomicBasis/`): Separate executable, not
  linked into imago (section 17.6). Solves one atom
  self-consistently on a radial grid -- Schroedinger,
  scalar-relativistic or Dirac -- and writes its potential for
  `gaussFit`, with a record of the physics asked for and of how
  far each orbital reaches. Its modules: `O_AtomRSCFData`,
  `O_AtomInput`, `O_AtomGrid` (integrals over the grid),
  `O_AtomRadialEq` (the three equations as one pair),
  `O_AtomOrbital` (one orbital), `O_AtomXC` (the choice of
  functional, and the functionals not yet in
  `O_XCFunctionals`), `O_AtomPotential`, `O_AtomMeasures`,
  `O_AtomOutput`. It shares `O_AtomicLabels` and
  `O_AtomicPhysics` (equation names, the speed of light) with
  `basisContract`, `O_RadialGrid` with `atomSCF` and
  `contract`, and `O_XCFunctionals` with the engine (section
  18). The test program `atomXCTest` drives `O_AtomXC` alone.
  The two source files shared with the engine,
  `src/xcFunctionals.f90` here and the `imagoGaussIntegrals`
  library above, are the only ties between this directory and
  the engine.
- **makeinput.py** (`src/scripts/makeinput.py`): Top-level
  orchestrator that prepares all input files for Imago. For
  k-points it supports three pipelines:
  1. *Mesh mode* (`-kp`, `-scfkp`, `-pscfkp`): writes a
     style-code-1 k-point file with axial counts and shift.
     Imago builds the full mesh internally and reduces to
     the IBZ, giving it full access to the mesh topology
     and symmetry maps needed for correct decomposition
     properties.
  2. *Density mode* (`-kpd`, `-scfkpd`, `-pscfkpd`):
     writes a style-code-2 k-point file with density and
     shift. Imago computes axial counts from the density
     and reciprocal cell geometry, then builds and reduces
     the mesh identically to mesh mode.
  3. *Explicit mode* (style code 0 in the k-point file):
     a pre-built list of k-points with weights, read
     directly by Imago with no internal mesh construction.
     Supported for special cases (e.g., hand-crafted
     k-point sets), but Imago emits a prominent warning
     that decomposition properties (effective charge, bond
     order, partial DOS, partial optical properties) will
     not be correct unless the user has taken extreme care
     to provide a symmetric mesh. Not produced by makeinput.
- **makegroups.py** (`src/scripts/makegroups.py`): the
  bispectrum type-grouping helper (8.9, DESIGN 5.10).  A
  Fortran-side descriptor can only come from a completed
  Imago run, so grouping atoms by bispectrum is a *sequence*
  -- makeinput (no grouping) -> `imago -loen -scf no` ->
  read the enriched `fort.21` -> bucket with `BispecMatcher`
  -> rewrite the skeleton with explicit per-element species
  tags -- orchestrated outside `makeinput.py`.  This script
  owns that sequence and is **dual-mode**: an importable
  `group_by_bispectrum(...)` the producer
  (`build_initial_potentials.py`) calls, plus a `__main__`
  CLI for manual use.  `makeinput.py` stays a plain
  input-writer that reads whatever explicit types the
  skeleton already carries; the bispectrum reasoning never
  enters it.  Reduce grouping remains in `makeinput.py` for
  now (the two environment schemes are deliberately
  asymmetric); the long-term direction is for `makegroups.py`
  to absorb *all* type assignment (reduce, target, block),
  leaving `makeinput.py` purely an input-writer.
- **symmetry.py** (`src/scripts/symmetry.py`): the first
  focused module split out of `structure_control.py` at the
  symmetry seam (Section 7).  It owns reading a cell's
  conventional-cell-abc space-group point operations (and
  fractional translations) from `share/spaceDB/<sg>` -- the
  single `read_conv_abc_point_ops(...)` that both `makeinput.py`
  (the k-point-file writer, for `buildAtomPerm`'s fractional
  translations) and `build_initial_potentials.py` (the
  initial-potential producer, for the mesh climb's axis
  classes, DESIGN 3.12) read through, so one parser of the
  spaceDB operation file serves both and cannot drift.
  `StructureControl` exposes a thin accessor delegating here.
  Future symmetry concerns (supercell construction, atom
  permutation tables) migrate into this module as Section 7's
  split proceeds.
- **The SCF HDF5 module family** (`hdf5SCF.F90` and the six
  section files `hdf5SCFIntg.F90`, `hdf5SCFElec.f90`,
  `hdf5SCFExco.f90`, `hdf5SCFEigVal.f90`, `hdf5SCFEigVec.F90`,
  `hdf5SCFPotRho.f90`; the PSCF family mirrors it): the layout
  follows the HDF5 file itself. `O_SCFHDF5` is the sole owner
  of the FILE -- its id, property list, k-point group and the
  shared attribute dataspace -- and every open or close of the
  file in the program happens in this one module; the section
  modules own the groups, datasets and attributes of their
  subtree and receive shared context DOWNWARD as arguments,
  never reaching back up (the `use` arrows run from
  `O_SCFHDF5` into the sections only). The parallelization
  work (Section 6.5, DESIGN 9.5) extends the pattern rather
  than bending it: the term-stage file lifecycle
  (suspend/resume, the shared file-name builder, and the
  lock-disciplined per-term write) lives in `hdf5SCF.F90` with
  the other file-level operations, while each section exports
  its object NAMES as public parameters beside the code that
  creates them, so a by-name reopen cannot drift from the
  creation spelling. The PSCF family departs from the mirror
  in one respect: beside the handles of the file of the state
  a call computes, its file owner and its eigenvector and
  eigenvalue sections each hold a second set, prefixed
  `groundPACS`, for the ground state's post-SCF file, which a
  near-edge transition call opens read only to take its
  initial states from (DESIGN 49, PSEUDOCODE 80.5). No other
  job opens the second set, and the ownership rule is the
  same for both: the file is opened and closed in
  `O_PSCFHDF5` alone.
- **O_HDF5Utils** (`hdf5Utils.f90`, new): the small shared
  layer beneath both file owners, holding only operations
  about HDF5 files in general -- the lock-retry open (the
  file lock is the write mutex of DESIGN 9.5) and the
  close-every-remaining-object sweep that makes "the file is
  truly closed" a guarantee. `O_SCFHDF5` uses it now; the
  PSCF owner uses it when post-SCF parallelization arrives,
  which is also the natural moment to unify the two owners'
  duplicated file-name construction here.
- **O_XCFunctionals** (`src/xcFunctionals.f90`): the
  exchange-correlation functionals that the engine and the
  atomic program `atomRSCF` both compile, so that the atom
  that makes a basis and the solid that uses it are held to
  one coding (section 18). It holds `ceperleyAlder`,
  `vonBarthHedin`, `wigner` and `hedinLundqvist` (the last
  two for equal spin populations only, 18.8), `pbe` with
  its two parts `pbeExchange` and `pbeCorrelation` (a
  functional of the gradient, coded for equal spin
  populations only), and for the atom `exchangeUnpol` and
  `exchangeRelCorrection`. Each routine takes the density
  and the spin difference at one point (and `pbe` the three
  numbers of 18.2 besides) and returns an energy and the
  potentials of the two spin directions, in Hartree; it
  keeps no state and uses only `O_Kinds` and `O_Constants`.
  In the engine its one caller is `makeExchCorrPot` of
  `scfExchCorrPot.F90` (the step of `makeSCFPot` that
  section 19 moved there), for every code of
  `xc_code.dat`; no functional is coded anywhere else in
  the engine.
  The test program `xcFunctionalTest`
  (`src/imago/auxiliary/`) links it alone.

---

