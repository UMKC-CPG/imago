## 14. Electric Polarization by the Berry-Phase Method

*Serves VISION Goal 8. The method is specified in DESIGN 15
and PSEUDOCODE 41.*

The polarization calculation is not a new subsystem. It is
grafted onto the running engine at three places -- the
supplementary integral stage, the integral section of the HDF5
files, and the post-processing dispatch -- and an
implementation that predates this document chain already
occupies all three. This section records where the calculation
sits, which modules own which part of it, and what moves as the
existing code is brought under the chain. It fixes no
algorithm; where a statement below depends on mathematics, it
points at DESIGN.

Everything here describes the exact method that VISION Goal 8
takes as its starting position. That goal leaves room for a
deliberate approximation where one buys real efficiency, and
14.6 names the places where the structure below would change
if one were adopted.

### 14.1 Where the Calculation Sits

**Job types.** Two, both already wired through `imago.py`:
`-scfmtop` (job 111), which runs the polarization directly
after a self-consistent calculation on the same k-points, and
`-mtop` (job 211), which runs it as a post-SCF property from a
converged potential.

**Build.** The multi-k-point (complex) build only. The method
walks strings of k-points, and the Gamma-point build has one
k-point and therefore no string. `imago.py` refuses the job on
a Gamma-point deck, and the engine stops on a non-positive mesh
count (DESIGN 2.6).

**K-points.** A full, unreduced uniform mesh, built by
`initializeKPointMesh` from the three counts under
`MTOP_INPUT_DATA` in the input file, which `makeinput.py`
writes from the post-SCF mesh. Symmetry reduction is skipped
because a string needs every one of its points, and the atom
permutation tables are skipped with it (DESIGN 2.6). The same
branch of `initializeKPoints` builds `mtopKPMap`, the table
that lists the k-points of each string in walking order for
each of the three axes. It is complete before any integral is
computed, which matters to 14.3.

**Parallel posture.** The calculation is serial and runs on the
root rank. The supplementary integral stage that feeds it is
root-only by the run shape of DESIGN 9.5, and the
post-processing dispatch is root-only as a whole. 14.6 records
what would change that.

### 14.2 Data Flow

The calculation has three stages, and the boundary between
each pair is a file, not a shared array.

```
supplementary integral stage          (root, after the main
  gaussKOverlap                        integrals are done)
    primitive integrals   O_GaussianIntegrals
    lattice sum, phases   O_IntgSaving, O_KPoints
    core projection       O_Orthogonalization,
                          coreValeOL from O_Integrals
        |
        v
HDF5 integral section     atomKOverlap group: per k-point,
                          per axis, a real and an imaginary
                          dataset, each a FULL square matrix
        |
        v
polarization stage                    (root, in the property
  computeMTOPPolarization              dispatch)
    k-overlap, eigenvectors   readDataSCF / readDataPSCF
    occupations               O_Populate
    string order              mtopKPMap from O_KPoints
    ionic part                O_AtomicSites
        |
        v
log (unit 20) and fort.180 / fort.181, which imago.py
renames to the polarization output files
```

**The k-overlap is the only integral family stored unpacked.**
Every other valence-valence matrix the engine writes is
Hermitian and is stored as one packed triangle. The overlap
between basis functions at two different k-points is not
Hermitian (DESIGN 15.3 shows why), so it is stored whole, and it has its own dataset shape, its own
dataspace and its own reader (`readMatrix`, where the others
use `readPackedMatrix`). That asymmetry is deliberate and must
survive any tidying of the HDF5 sections.

**The k-overlap is indexed by one k-point but belongs to
two.** Each stored matrix connects a k-point to its neighbour
one mesh step along one axis. The dataset is filed under a
single k-point index, and which of the two that index names is
a convention the producer and the consumer must share. It is
the later of the two, the one the step leads to (DESIGN 15.4).
The point here is that the convention crosses a file boundary,
so it is part of the file format and not an implementation
detail of either side.

### 14.3 Module Map Additions

- **O_MTOP** (`mtop.F90`): the polarization stage. It walks the
  strings, forms the overlap of the occupied states between
  neighbouring k-points, accumulates the phase of each string,
  combines the strings, adds the ionic part and writes the
  result. It uses `O_SecularEquation` (the readers and the
  arrays they fill), `O_Populate`, `O_KPoints`, `O_Lattice`,
  `O_AtomicSites`, `O_MatrixSubs` and `O_Verboseness`. It owns
  no integral and no file handle.
- **O_Integrals3Terms** (`integrals3Terms.F90`): owns
  `gaussKOverlap`, beside the dipole and momentum integrals
  that share its three-component arrays. The k-overlap differs
  from those two in the way that governs everything below: they
  are Hermitian and it is not.
- **O_IntgSaving** (`intgSaving.F90`) and
  **O_Orthogonalization** (`intgOrtho.F90`): the assembly of
  atom-pair blocks into the full matrices, and the projection
  of the core out of the valence block. Both were written for
  Hermitian matrices, and their k-overlap variants were derived
  from the Hermitian ones by filling the second triangle with
  the conjugate transpose of the first. The k-overlap gets
  assembly and projection routines of its own that make no such
  assumption, and the Hermitian routines are left exactly as
  they are for the consumers that rely on them. One path per
  kind of matrix, not one path with a flag: a flag is how the
  Hermitian assumption leaked across in the first place. The
  choice is about the interface and not about speed. A flag
  is tested once per atom pair or per k-point, never inside
  the loops over orbitals, so it costs nothing either way.
  But the non-Hermitian projection needs arguments the
  Hermitian one has no use for (the next entry), and a shared
  routine would make every Hermitian caller pass them.
- **The core projection needs two k-points, and one new
  array.** The valence basis is orthogonalized to the core
  separately at every k-point, so projecting the core out of a
  matrix that connects two k-points needs the core-valence
  overlap `coreValeOL` at both. `O_Integrals` already holds it
  for every k-point and keeps it allocated through the
  supplementary stage, so nothing new is computed; what is new
  is that the projection reads a neighbour's slab. It also
  needs the valence-core block of the k-overlap as a matrix in
  its own right, where the Hermitian integrals obtain it from
  the core-valence block by conjugate transpose. That array
  joins `coreCore`, `coreVale` and `valeVale` in
  `O_Integrals3Terms`.
- **O_KPoints** (`kpoints.f90`): owns `mtopKPMap` and the
  routine that builds it. The integral stage now needs to know
  each k-point's neighbour along each axis as well, for two
  purposes: the projection above, and the form of the
  assembly that computes each atom pair once (DESIGN 15.6).
  That is the same information as
  `mtopKPMap` read the other way round, and `O_KPoints` owns
  whichever form the integral stage consumes, so the definition
  of "the next k-point along this axis, wrapping at the end of
  the string" exists in one module.
- **The HDF5 integral sections** (`hdf5SCFIntg.F90`,
  `hdf5PSCFIntg.F90`): own the `atomKOverlap` group, its
  datasets and its completion attribute, under the ownership
  rules of Section 2. There is one family of datasets and it
  serves every link of a string, including the last, where
  the walk wraps around the Brillouin zone: DESIGN 15.5 shows
  that the wrap-around link needs no different matrix.
- **O_SecularEquation** (`secularEqn.F90`): `readDataSCF` and
  `readDataPSCF` deliver the k-overlap for one axis (matrix
  codes 3 to 5) into
  `valeValeKO`, and the eigenvectors of one k-point into the
  caller's slab under the contract of DESIGN 2.8. The
  polarization stage allocates `valeValeKO`; the module only
  declares it.
- **O_MatrixSubs** (`matrixSubs.F90`): owns the determinant of
  a complex matrix. Two routines of that name exist today, a
  subroutine here and a function inside `O_MTOP`, and they do
  not compute the same thing. One survives, here, where the
  other general matrix helpers live.
- **imago.py** and **makeinput.py**: unchanged in structure.
  `makeinput.py` writes the mesh counts; `imago.py` routes the
  two job types and renames the output files. What the output
  file contains is a DESIGN matter, and `imago.py` follows it.

### 14.4 Dependency Graph Additions

```
imago.F90 (top-level dispatcher)
  +-- O_Integrals3Terms (integrals3Terms.F90)
  |     gaussKOverlap, in the supplementary integral stage
  |     +-- O_GaussianIntegrals (KOverlap2CIntg)
  |     +-- O_IntgSaving (non-Hermitian block assembly)
  |     +-- O_Orthogonalization (two-k-point core projection)
  |     +-- O_Integrals (coreValeOL, every k-point)
  |     +-- O_KPoints (phaseFactor, the mesh step, each
  |     |     k-point's neighbour along each axis)
  |     +-- O_SCFIntegralsHDF5 / O_PSCFIntegralsHDF5
  |           (atomKOverlap datasets)
  +-- O_MTOP (mtop.F90)
        +-- O_SecularEquation (readDataSCF / readDataPSCF,
        |     valeVale, valeValeKO)
        +-- O_Populate (electronPopulation: which states
        |     are occupied)
        +-- O_KPoints (mtopKPMap, numAxialKPoints)
        +-- O_Lattice (realVectors, realCellVolume)
        +-- O_AtomicSites (ionic moment, valeDim)
        +-- O_MatrixSubs (complex determinant)
        +-- O_Verboseness (isVerbose; the `detail` and
              `trace` categories)
```

No arrow runs from the integral stage to `O_MTOP` or back. The
two meet only in the file, which is what lets `-mtop` reuse
k-overlap datasets a previous run already completed.

### 14.5 Diagnostics and Stray Files

The existing implementation writes its diagnostics
unconditionally, to the log and to roughly two dozen bare
Fortran units that surface as `fort.NN` files in the scratch
directory and then block later jobs there (`dev/campaigns/debug.md`
records the clean-up this forces). Under this section the
polarization stage writes to three places only: the log, the
output files of 14.2, and nothing else. What the log receives
is layered (DESIGN 15.11). A short summary is always printed,
including one number per direction that measures whether the
mesh is fine enough: how far the overlap matrices of the
links fall short of unitary. The construction of the answer
from its parts prints under the `detail` category of Section
12, and the link-by-link record under `trace`; both are
silent unless asked for.

### 14.6 Cost, and Where an Approximation Would Enter

Three costs follow from the structure above. They are recorded
so that a later decision to approximate is made against stated
numbers, as VISION Goal 8 requires.

1. **Twice the pair integrals.** A Hermitian matrix needs each
   atom pair once; a non-Hermitian one needs both orderings,
   or else a relation that derives one ordering from the
   other. DESIGN 15.6 specifies both: every ordered pair
   first, as the reference, and then each pair once, using
   such a relation, accepted when it reproduces the
   reference. The relation lives inside the k-overlap
   assembly routine of 14.3 and changes no module boundary.
2. **Memory at assembly.** The stage holds the k-overlap for
   every k-point and all three axes at once, as full complex
   matrices over the valence and core states together: 48
   bytes times the square of (valence plus core dimension)
   times the number of k-points (DESIGN 15.12). On an
   unreduced mesh that product grows quickly. The stage could
   instead be organized one axis at a time, or one k-point at
   a time, at the price of repeating the lattice sum's set-up.
   Not decided here; see 14.7.
3. **Root-serial stages, and where parallel work should go.**
   Both stages run on root alone. The atom-pair loop of
   `gaussKOverlap` has the same shape as the two-centre loops
   that DESIGN 9.9 deals across ranks, and the strings of the
   polarization stage are independent of one another, so both
   have a natural axis. Neither is the place to start, and
   the measurement says why. On four serial runs (5 to 54
   atoms, 2 to 1728 k-points) the polarization stage is 0.3
   to 0.6 percent of the run and the k-overlap integrals a
   few percent; the rest is the SCF and, on the post-SCF
   path, the Hamiltonian integrals (up to 31 percent) and the
   solves on the full mesh the method requires. The order of
   work recorded here, with its reasons in DESIGN 9.9:

   - *First, nothing specific to this property.* The
     post-SCF path is root-serial in its entirety, and the run
     shape that brings the workers into it is designed and
     deferred in DESIGN 9.9. That step parallelizes the
     Hamiltonian integrals and the post-SCF solves, which is
     where a polarization run's post-SCF time is, and it is
     the prerequisite for dealing anything else on that path.
     Meanwhile the SCF entry point (`-scfmtop`) already runs
     its SCF in parallel and needs no post-SCF pass.
   - *Then the k-overlap integrals,* as one more member of
     the atom-pair family, once the choice between dealing
     atom pairs and dealing k-points has been made (DESIGN
     9.9). That choice is about memory before it is about
     time: see item 2 above.
   - *Last the polarization stage,* which should inherit the
     mechanism by which workers read eigenvectors and integral
     matrices that DESIGN 9.10 settles for the analysis
     family, and not acquire one of its own.

The core projection is the place an approximation is most
likely to be proposed, because using one k-point's projection
for both sides of the matrix -- which is what the existing
code does -- reads no neighbour's slab. If that is ever
adopted it removes one of the additions in 14.3: the
neighbour's slab of `coreValeOL` named in the core-projection
entry. Two others stay. The neighbour lookup that `O_KPoints`
supplies to the integral stage is still needed by the
assembly that computes each atom pair once, and the
valence-core array follows from the matrix being
non-Hermitian and not from the choice of k-point. Any such
approximation must first be measured against the exact form,
as VISION Goal 8 requires.

### 14.7 Open Architectural Questions

- **Memory organization of the integral stage** (14.6 item 2):
  all axes and k-points at once as today, or one axis or one
  k-point at a time. This wants a size estimate for the
  largest system the method is expected to serve before it is
  settled.
- **Output files** -- settled, recorded here because it has an
  architectural edge. The stage writes one file per spin
  channel, `fort.180` and for a spin-polarized run `fort.181`,
  as every other property of the engine does, and `imago.py`
  already stores them under its spin-up and spin-down names.
  The script is therefore unchanged. What each file contains
  is DESIGN 15.11.
- **Spin-polarized runs**: the existing code assumes both spin
  channels have the same number of occupied states. Whether
  the two channels are walked together or one after the other
  decides how much eigenvector memory the stage holds, and it
  interacts with the slab contract of DESIGN 2.8.
