## 6. Compute Architecture Direction

> **Measured on imago 2026-08-18/19** (`dev/campaigns/performance.md`,
> "Baseline" and "Coarse time map"; the record of the numbers lives
> there, this section carries only what they decide). Two operations
> account for 72-86 % of every run above toy size: the ONE-TIME
> three-centre electronic-potential integrals and the PER-ITERATION
> secular solve, the solve's share growing with system size (9 % ->
> 62 % along the complex column at 8 -> 1296 atoms, the endpoint at
> ONE k-point; 27-37 % at 243-1296 atoms real). The
> real-space grid work that an earlier draft of 6.5 called "the
> cheap, proven win and the right first target" is 1-3 % of the medium
> cells. Section 6.8 holds the table; 6.5 and 6.6 are written from it.
> The programmer's ruling on that evidence (2026-08-18): go straight
> for distributed-memory MPI with the ELPA eigensolver -- the dominant
> use case is large cells at one k-point -- with in-node threading as
> a companion inside a rank, not a separate stage. The intra-node
> directions 6.1-6.4 (precision, SIMD, GPU) stand but follow it.

### 6.1 Configurable Precision

The program will support compilation in both double
precision (64-bit) and single precision (32-bit) via a
compile-time kind parameter (e.g., `wp` for "working
precision") defined in `kinds.f90`. All floating-point
declarations, literal constants, and MPI/HDF5 type tags
must use this parameter so that a single preprocessor
flag or CMake option switches the entire build.

**Motivation.** Single precision doubles SIMD throughput
on CPU (8 floats vs. 4 doubles in AVX-256) and is
essential for GPU performance, where double-precision
throughput is 2x slower on data-center GPUs and up to
32x slower on consumer hardware.

**Numerical stability.** Single precision provides only
~7 significant digits, which raises concerns in
accumulation loops where small contributions are added
to large sums. The lattice loop in the integral engine
(`gaussOverlapOL` and siblings in `integrals.F90`) sums
contributions from nearest to farthest replicated cells;
far-away terms are individually small but collectively
significant. At double precision this is safe (~15
digits of headroom). At single precision, compensated
(Kahan) summation or smallest-first accumulation order
may be required for specific accumulation sites.
Stability analysis must accompany the precision switch,
targeting at minimum the lattice-sum accumulators and
the eigenvalue solver interface.

### 6.2 Inner-Loop Vectorization

The alpha-pair iteration inside the lattice loop of
`gaussOverlapOL` (and the analogous nuclear and
three-center routines) is currently control-flow-
dominated: a `do while (.true.)` loop with mode
switching, early exits, and per-pair negligibility
tests. This structure prevents SIMD vectorization.

**Target restructure.** Separate the selection phase
(which alpha pairs survive the `alphaDist` threshold for
a given atom pair and lattice distance) from the compute
phase (evaluate the Gaussian overlap integral). The
selection phase produces a packed list of surviving alpha
pair indices; the compute phase processes that list in a
tight, branchless loop amenable to SIMD.

This "gather, filter, compute in bulk" pattern is the
same restructure needed for GPU offload, so the two
goals reinforce each other.

### 6.3 GPU Offload

Long-term, the integral engine and eigenvalue solver are
candidates for GPU acceleration. The restructured inner
loops from 6.2 translate almost directly to GPU kernels:
the packed alpha-pair list becomes a kernel launch over
surviving pairs. Single precision from 6.1 is required
to achieve full GPU throughput.

**Practical path:**
1. Introduce `wp` kind parameter (6.1) and validate
   numerical stability at single precision.
2. Restructure alpha-pair loops into gather/compute
   phases (6.2); verify SIMD vectorization on CPU.
3. Offload the compute phase to GPU (OpenACC, CUDA
   Fortran, or OpenMP target) as a later step.

Each phase is independently useful: phase 1 halves
memory footprint and improves cache behavior; phase 2
speeds up CPU execution; phase 3 adds GPU capability.

**Which kernels, and in what order (assessed 2026-11-04).**
The measured cost structure (6.8) ranks the candidates: the
secular solve first, because ELPA (6.6) already carries GPU
kernels and the change is a build and a flag; the
three-centre integrals second, the larger gain but a kernel
rewrite in the 6.2 shape; the electrostatic setup and the
rest only after those two, when they become the floor. The
reasoning, the memory limits, and the regime where offload
does not pay at all are in `dev/campaigns/performance.md` ("GPU
prospects").

### 6.4 Reference: Prior Vectorized Integrals

An earlier vectorized implementation exists outside this
repository at:

```
/home/rulisp/lewis/CPG/cpg-repo/v34/src/olcao/
  integralsSCF.vec.F90    (SCF integrals)
  integralsPSCF.vec.F90   (post-SCF integrals)
  gaussIntegrals.vec.f90  (vectorized primitives)
```

The vectorized `gaussIntegrals.vec.f90` primitives are
also tracked in this repo under `src/imago/`
`src/imago/`.

These files demonstrate the gather/compute separation
described in 6.2. The alpha-pair selection loop
(branchy, scalar) collects surviving pairs into
`lmAlphaPairs` organized by angular momentum type. A
packing step linearizes them into `orderedAlphaPairs`
with `segIndices` marking contiguous same-type regions.
A single batched call (`overlap2CIntgVec`) then
processes all pairs, enabling SIMD over the contiguous
segments. This pattern is the starting point for the
restructure in A4.

### 6.5 Distributed-Memory Parallelism (MPI)

The directions above (6.1-6.4) attack *intra-node*
performance. This section addresses *intra-problem*
scaling across nodes: distributing one large secular
problem over many MPI ranks so a system too large for a
single node's memory still runs. This is the first of the
two parallel axes named in VISION Goal 7; the second,
inter-problem throughput, is the flight layer of section
9.

A sibling branch of the common-ancestor OLCAO code (see 6.7)
located where MPI must reach into the algorithm; the 2026-08-18
measurement (6.8) says which of those seams carry the time. In
that order:

- **The three-centre electronic-potential integrals** (the
  `Electronic Potential Integrals` stage, `elecPotGaussOverlap` in
  `integrals.F90`) -- 37-45 % of every medium run and the largest
  single stage on every deck. Computed ONCE per run. Its structure
  is a loop over the potential terms (`potDim` of them: every alpha
  of every potential type; 32 for a two-type glass, more for
  crystals with more types), and for each term one full
  valence-by-valence matrix is assembled over all atom pairs and
  lattice cells (`gaussOverlapEP`), orthogonalized to the core
  (`ortho`) and written to its OWN HDF5 dataset carrying a
  completion attribute. Terms are independent of one another, and
  within a term the atom pairs are independent of one another, so
  the stage offers TWO orthogonal decompositions, and both have
  been tried in the ancestor codes (6.7):
  - **By potential term.** Each rank takes a subset of the terms,
    computes complete matrices for them, orthogonalizes and writes
    its own datasets: no reduction, no exchange of partial
    matrices, and the per-term completion attribute already makes
    the stage restartable term by term. Width `potDim`. Its
    weakness: terms are NOT equal in cost -- a diffuse alpha (small
    exponent) reaches many more (atom pair, lattice cell) entries
    than a tight one (the `anyElecPotInteraction` mask that prunes
    pairs per term is exactly the record of that inequality) -- so
    an equal COUNT of terms per rank is not an equal share of work.
  - **By atom pair within a term.** Each rank takes a range of the
    packed pair index (`numAtomSites*(numAtomSites+1)/2` pairs) and
    accumulates its pairs' contributions into a DISTRIBUTED matrix
    (the polcao effort of 6.7 did this with Global Arrays; the
    upolcao design of DESIGN 9.3-9.4 does it with a block-cyclic
    layout and a few redundantly computed pairs). Width is the pair
    count, so it scales with the cell, and it produces the matrix
    already distributed for the solve. Its weakness is the mirror
    image: pairs are not equal in cost either (basis size,
    neighbours within the cutoff), and the accumulation is a
    communication pattern rather than a private write.
  The choice between the two (or their two-dimensional product:
  terms across one axis of the process grid, pair blocks across
  the other) was a DESIGN 9 decision resting on one measurement,
  the per-term and per-pair cost distributions on the medium
  decks (campaigns/performance.md "PA1 cost distributions"). DECIDED
  2026-08-18, BY TERM (DESIGN 9.5): per-term costs are mild and
  monotone in the alpha exponent (max/mean 1.5-1.6), and on
  multi-k-point cells most of the stage is the per-term
  core-orthogonalization and dataset write OUTSIDE the pair loop
  -- work a term distribution carries to the ranks for free and
  a pair distribution would leave serial. The load balance is
  decided with it: a STATIC deal of terms, most-diffuse
  (costliest) first; a dynamic work queue is unnecessary at the
  measured imbalance, and the pair-level split under 9.4 (with
  the two-dimensional product it enables) is the later
  refinement for rank counts above `potDim`. Output through
  serial HDF5 works for the first version (ranks write disjoint
  datasets in turn); collective parallel HDF5 (DESIGN 9.7) is a
  later optimization, not a prerequisite.
- **The secular solve** -- the generalized eigenproblem
  `H c = e S c`, per iteration, per k-point, per spin. 27-46 % of the
  medium runs and the share that GROWS with size, as N^3 must
  overtake the integrals' pair count. This is the scaling wall and
  the subject of 6.6: ELPA over a block-cyclic layout (DESIGN 9.3),
  with k-point and spin as an outer, communication-free
  distribution when there are several of either. Note that at the
  sizes measured (valence dimension 12528 for the 1296-atom glass:
  1.26 GB real, 2.5 GB complex -- corrected 2026-08-23 from the
  run logs, which report valeDim directly; the earlier figure of
  5184 was that deck's numSTATES, the first of the three
  NUM_STATES_TO_USE values, not its matrix dimension) the matrix
  still fits one node many times over -- the driver for
  distributing the solve is TIME, not memory, until the dimension
  reaches tens of thousands.
- **Valence charge density** (`Valence Charge Density`, per
  iteration) -- the third cost, 5-14 %; it consumes the eigenvectors
  the solve produces and parallelizes over the same distribution.
- **Real-space grid work** -- the site and grid loops in `elecStat`
  and `exchCorr` (`Make SCF Potential`, `Electrostatic Matrices`).
  Embarrassingly parallel by the one-dimensional load balance plus
  `MPI_REDUCE` of DESIGN 9.2 -- and, on imago, 1-3 % of a medium run
  (the electrostatic setup is 14 % of the 243-atom glass, once). It
  is the LAST target, not the first; the earlier draft of this list
  had it first on inherited authority, and the measurement reversed
  that.
- **The atom-pair loop family** (added 2026-08-25; DESIGN 9.9) --
  the two-centre integral stages (overlap, kinetic, mass velocity,
  nuclear potential) of the SCF setup and EVERY integral stage of
  the post-SCF setup (`intgPSCF`: the overlap again, the full
  Hamiltonian `gaussOverlapHamPSCF`, and the dipole, momentum and
  k-overlap property integrals). All share one loop over atom
  pairs accumulating into full in-memory matrices that root then
  orthogonalizes and writes. A few percent of an SCF run at the
  medium sizes, N-squared in growth; but on the post-SCF path the
  Hamiltonian stage carries the ENTIRE three-centre cost with no
  term axis, so a band-structure or optical run's setup is
  root-serial in full today. The deal is the 9.2 pattern on the
  packed pair index with a sum-onto-root reduce, taken in two
  steps (programmer's ruling, 2026-08-25): the SCF-path stages
  first, with no change to the run shape; then the post-SCF path,
  which changes the RUN SHAPE -- every rank enters `intgPSCF` for
  the integral stages and then serves `bandPSCF`'s solves, which
  the k-point deal of DESIGN 9.6 already distributes. The
  sum-onto-root form holds a full copy of every matrix on every
  rank and is accepted for TODAY's cells only: the stated target
  of 10,000 atoms and more (6.9) makes a full copy impossible per
  rank, so the block-cyclic assembly of DESIGN 9.4 -- nothing
  assembled whole -- is the destination, and the first form is
  built so that its pair partition carries over into it.
- **The post-SCF analysis family** (added 2026-08-26; DESIGN
  9.10) -- the density of states, bond order, optical, dipole and
  field programs that run after the eigenpairs exist. One shape
  for all of them: per spin and k-point, read that k-point's
  eigenvectors and integral matrices from root's file, contract
  them state by state, add into accumulators that are plain sums
  over k-points and states. Root-serial in full today, on both
  entry points. Designed on the PDOS first (programmer's choice):
  the projection is a matrix product in disguise (`T = S C`, one
  GEMM per k-point in place of a strided intrinsic sum per
  state-and-basis-function pair -- the largest gain, single-core,
  taken first and measured on its own), then a deal chosen by
  DESIGN 9.6's rule -- whole k-points to ranks when k-points are
  plentiful, contiguous blocks of STATES within every k-point
  when they are not, which is what gives a one-k-point cell of
  10,000 atoms an axis with width -- and a sum-onto-root combine.
  Run shape ruled 2026-08-26: no server; root shuts the solve
  servers right after the last solve and every rank calls the
  analysis routines in lockstep, root alone reading and writing
  the file. The state deal holds the full overlap on every rank,
  the same stepping stone as the pair family with the same
  expiry: at the target sizes the product becomes a PBLAS
  operation on the block-cyclic layout with the eigenvectors
  left where ELPA put them.

Two patterns to name so they are not mistaken for progress: the
replicate-and-broadcast form (rank 0 computes, `MPI_BCAST` makes
every rank consistent) is correct and gives NO speedup; and a
serial LAPACK solve on a broadcast copy of the full matrix on every
rank is the same thing for the eigenproblem. Both are what the
sibling branch stopped at (6.7).

Build and runtime shape. The MPI lifecycle, the one-dimensional
load balancer and the process-grid helper belong in one module
(`O_MPI` -- `mpi.f90` in the sibling branch, `mpi.F90` here, the
capital F carrying the preprocessor guard; `use mpi_f08`); imago
does not yet carry it, and introducing it is the first code-level
step. The toolchain exists and is verified (`BUILD.md`, "Parallel
toolchain"): the `cpgp` conda environment (`dev/env/cpgp.yml`)
supplies openmpi, MPI-enabled HDF5 (`h5pfc`), ScaLAPACK and ELPA on
the same gfortran/OpenBLAS family as the serial build; the
`gfortran-mpi` preset (`IMAGO_MPI`, `IMAGO_ELPA`) builds the
unchanged serial source against it and reproduces the serial
baselines, so the parallel work starts from a binary that is
already known to be right at one rank. A parallel run is launched
by `imago.py` through the existing `IMAGO_EXE` hook (`mpirun -np`
inside a batch script is the group's precedent).

**Ranks only: one thread per rank (programmer's ruling,
2026-08-28).** The parallelism model is pure MPI. Threads are
NOT a parallel axis: every rank runs one thread
(`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` by policy), and
every phase that must go faster is distributed over ranks,
never over threads within a rank. This reverses the
companion-threads position held here since 2026-08-18, and the
measurements are why. A monolithic MPI job holds a FIXED rank
count for its whole life -- the world size is set at `mpirun`
launch and the allocation cannot be reshaped mid-run -- so it
cannot trade ranks for threads between phases. Yet the phases
pull opposite ways under one fixed split: the setup integrals,
the electrostatic setup and the eigensolve all want ranks (the
solve is thread-proof -- 16 OpenBLAS threads bought ZHEGV four
percent, campaigns/performance.md "PA4-A"), while the one phase that
wanted threads was the valence-density build, whose rank-k
recast (DESIGN 9.6, PSEUDOCODE 31) speeds up under threaded
BLAS. Serving both at once is impossible with a fixed split,
so the ruling removes the conflict at its root: make the
valence build want ranks too, and the whole run collapses to a
single resource number. The payoffs are a one-axis resource
request (DESIGN 14, the resource specification), scaling that
crosses nodes where threads cannot, and one parallelism story
to document and hand on rather than a per-problem
ranks-by-threads tuning.

Two consequences follow, each its own work item. First, the
valence-density build must be DISTRIBUTED over ranks rather
than left to threaded BLAS: the rank-k recast (PSEUDOCODE 31)
stays as the per-rank kernel, and its state-axis deal --
optional under the retired companion-threads position --
becomes REQUIRED (DESIGN 9.6, amended). Second, thread-
oriented code this ruling strands -- the OpenMP-over-atom-pairs
companion named just above, any thread-count knob, any unused
OpenMP directive -- is to be surveyed and REMOVED, so a dead
option cannot sit in the source and confuse a later reader.
The build still links a threaded BLAS; this ruling is a
runtime policy and a design commitment, not a rebuild.

### 6.6 Eigensolver Backend Abstraction

The secular solve must sit behind one interface with
swappable backends, chosen by problem size and available
hardware:

- **Serial LAPACK** (`ZHEGV` / `DSYGV`) -- today's path, correct
  for systems that fit one node, and the one-rank backend of the
  parallel binary (with OpenBLAS threads inside the rank).
- **Distributed: ELPA** -- DECIDED 2026-08-18 (programmer's ruling;
  the toolchain carries it, `elpa_init`/`elpa_allocate` verified on
  the cluster). ELPA consumes the block-cyclic BLACS layout of
  DESIGN 9.3, solves the GENERALIZED problem by a Cholesky
  transformation followed by its two-stage tridiagonalization, and
  outperforms ScaLAPACK's `PZHEGVX` on the dense generalized
  problem typical of an LCAO method; one API spans CPU and GPU.
  ScaLAPACK stays linked beneath it (ELPA requires it) and remains
  available for the layout utilities (`numroc`, descriptors) and
  as a fallback, not as the solver.
- **GPU** -- via ELPA's GPU backend, or a vendor solver (cuSOLVER /
  MAGMA) for the single-node case; later.

This is the single most important architectural boundary for
parallelization. The sibling branch *declared* a ScaLAPACK
generalized-eigensolver interface (`PZHEGVX`) but never called it;
imago defines the boundary cleanly -- one call site that takes H
and S in whatever layout the backend needs and returns eigenpairs
-- and completes the distributed arm with ELPA rather than
inheriting an unfinished stub. What the measurement adds (6.8): at
today's sizes the solve is distributed for TIME (its share is 46 %
at 135 atoms and rising), so the interface must be cheap to enter
and leave per iteration; the redistribution of H and S from
whatever layout the integral stage produced into the block-cyclic
one, and of the eigenvectors back out, is part of the solve's cost
and belongs inside the boundary where it can be measured. Because
the abstraction names CPU and GPU backends behind one call site, it
is also where VISION's "device placement is per-kernel" principle
(Principle 14) is realized for the most expensive kernel in the
program.

### 6.7 Reference: the upolcao and polcao MPI Explorations

Two earlier parallel efforts on the common-ancestor OLCAO code
live outside this repository, and they took the two decompositions
of 6.5's first bullet:

```
~/olcao/src/polcao/     the earlier effort (J. Currie): atom-pair
                        distribution of the integral routines
~/olcao/src/upolcao/    the later effort: MPI lifecycle, grid
                        parallelism, block-cyclic design
```

**polcao** split every SCF integral routine (overlap, kinetic,
nuclear, and the electronic-potential contributions) over ranks BY
ATOM PAIR: `loadBalMPI` deals a contiguous range of the packed pair
index `numAtomSites*(numAtomSites+1)/2` to each rank, each rank
computes only its pairs, and the contributions accumulate into
distributed matrices held in Global Arrays, with block-cyclic
descriptors for the core-valence orthogonalization; the
electronic-potential term loop stays serial with all ranks working
each term's pairs (`ga_sync` per term). Its `parallelSubs.F90`
carries the load balancer, the packed/unpacked pair-index maps and
the distributed-write helpers, and its own header says what it is:
a summer's blitz, results-first, with several implementations of
the same balancing idea. What it proves: the pair decomposition
works end to end and yields the matrix already distributed. What
it leaves open: the pair-cost imbalance. Its Global Arrays
dependency is NOT carried forward (programmer's ruling,
2026-08-18): the later upolcao work re-implemented, in plain MPI
and the block-cyclic layout, the parts of Global Arrays polcao
actually used -- the distributed matrix, the local/global index
mapping, the accumulation into it -- so the dependency had already
been retired before imago; imago's distributed matrices live in
the block-cyclic BLACS layout of DESIGN 9.3, which ScaLAPACK and
ELPA consume directly and the `cpgp` toolchain already provides.
polcao is mined for its decomposition and its index maps, not for
its communication layer.

**upolcao** is the later branch:

It is *not* a parent of imago and *not* a merge source.
upolcao branched from an older serial OLCAO to add MPI,
while imago rebranded and further developed that same
ancestor on a separate path. The two have since diverged
file by file, so upolcao is mined for design, not
cherry-picked.

What is real and reusable:
- `mpi.f90` -- MPI lifecycle (`initMPI` / `closeMPI` /
  `stopMPI`), a one-dimensional load balancer
  (`loadBalMPI`), a most-square process-grid helper, and
  a parallel-HDF5 attribute check (`checkAttributeHDF5`).
- Genuine grid parallelism in `elecStat` and `exchCorr`
  (the `loadBalMPI` + `MPI_REDUCE` pattern of 6.5).
- ScaLAPACK interface declarations (`PZHEGVX`, `pzgemm`,
  `pdgemm`, `numroc`, a BLACS descriptor type) that are
  tedious to write correctly and reusable as-is.
- The block-cyclic distribution reasoning in `mpi.f90`'s
  header, including the deliberate decision to recompute
  a few atom pairs redundantly rather than communicate
  partial sub-matrices (transcribed in DESIGN section 9).

What is design-only and must not be mistaken for working
code:
- `createProcessGrid` and `createBlockCyclicDistribution`
  are empty stubs.
- The ScaLAPACK eigensolver interface has *zero* call
  sites; the SCF solve still runs serial LAPACK on a
  broadcast copy of the full matrix, on every rank.
- The integral and secular paths use replicate-and-
  broadcast, which is correct but does not scale.

The honest summary: upolcao finished the grid-parallel
half and left the distributed-linear-algebra half as an
elaborate design with stubs. imago can take the finished
half directly and treat the unfinished half as a vetted
design study rather than a starting implementation. On the
measurement in 6.8 the finished half is also the half that
matters least: what upolcao parallelized is 1-3 % of an imago
run, and what it left as stubs is where the time is.

### 6.8 Measured Cost Structure (2026-08-18)

The record -- decks, environment, repeats, the per-operation
tables -- is `dev/campaigns/performance.md` ("Benchmark deck set", "Baseline",
"Coarse time map"); it is produced by `dev/tools/timemap.py` from
the operation stamps every run already writes. This section keeps
only the shape of the result, because the shape is what the
architecture rests on. Share of the run's wall time, serial, one
core, plain SCF from the initial potential:

    deck (atoms, variant)      3-centre  secular  valence  grid
                               integrals solve    density  work
    BN 8, complex, 4 k           66 %      9 %      5 %     8 %
    BN 8, real, Gamma            77 %    0.6 %    0.3 %     8 %
    KNbO3 40, complex, 4 k       37 %     37 %     14 %     8 %
    KNbO3 135, complex, 4 k      40 %     46 %      9 %     2 %
    SiO2 243, real, Gamma        45 %     27 %      5 %    17 %*
    SiO2 1296, real, Gamma       35 %     37 %      3 %    22 %*
    SiO2 1296, complex, 1 k      22 %     62 %      3 %    11 %*

(* dominated by the once-per-run electrostatic-matrix setup, not
a repeated loop: 14.5 % at 243 atoms, and ~12050 s at 1296 atoms
on BOTH variants -- real-space work, independent of k -- which is
21 % of the real run and 11 % of the complex one.) The stamps
cover more than 99.8 % of every run, so the table is complete,
and every repeat reproduced its wall time to under 1 % on the
medium cells.

What the shape decides:

1. Two costs, of two kinds. The three-centre integrals are paid
   ONCE per run; the solve is paid every iteration and every
   k-point. Parallelizing the first removes a fixed cost;
   parallelizing the second removes a cost that scales with the
   iteration count and, through N^3, with size. Both must be done;
   6.5 orders them by their share and 6.6 owns the second.
2. The solve overtakes the integrals as the cell grows, and at
   1296 atoms it has: 9 -> 14 -> 37 -> 46 -> 62 % along the
   complex column (the 62 % at ONE k-point), 37 % real at Gamma.
   The large pair, being the same cell real and at one shifted
   k-point, also gives the real-vs-complex cost ratio directly:
   whole run 1.93x, solve 3.27x, three-centre integrals 1.17x.
3. The grid work is not where the time is. The inherited claim in
   an earlier draft of 6.5 was reasonable for the sibling code and
   is wrong for imago; DESIGN 9.2's load balancer stays valid as a
   design and moves to the end of the queue. One caveat the large
   pair adds: the once-per-run electrostatic-matrix SETUP grows
   with size (21 % of the 1296-atom real run) and becomes the
   serial Amdahl bound once the integrals and the solve are
   distributed -- it is the `elecStat` work upolcao already
   parallelized (6.7), so the last target is last, not never.
4. What A3-A6 target -- the alpha-pair inner loops of the integral
   engine, precision, SIMD, GPU -- is inside the largest stage, so
   those directions are not displaced by this measurement; they
   are intra-node work on the same stage that MPI distributes
   between nodes, and they follow it in time (banner above).

### 6.9 The Scaling Ceiling (assessed 2026-08-23)

6.5-6.8 order the parallel work by where the time is TODAY, at
one to two thousand atoms. This subsection answers a different
question the programmer asked: what stands between imago and a
ten-thousand-atom calculation held in distributed memory across
many nodes. The answer is worth recording because it is not
"more of 6.5" -- the arithmetic permits the calculation, and the
program's structure is what does not.

**The arithmetic permits it.** Scaling from the measured
1296-atom glass (valence dimension 12528, core dimension 3024,
5184 states, 32 potential terms), a 10,000-atom cell of the same
composition gives a valence dimension near 97,000, core
dimension near 23,000, and about 40,000 states. The potential
term count does NOT grow: it is set by the number of potential
TYPES times their alphas, so it stays at 32 for a two-type
glass however large the cell.

    quantity at ~10,000 atoms          size (real / gamma)
    one full square matrix              75 GB
    one packed matrix                   37.6 GB
    the 35 stored integral matrices     1.32 TB  (~230 GB on
                                                  disk at the
                                                  measured 5.7x)
    the eigenvector block               31 GB
    the core-valence block              18 GB

Spread over a thousand ranks the integrals are 1.3 GB each and
the solve's working set is a few hundred MB each. MEMORY IS NOT
THE OBSTACLE, provided nothing is ever assembled whole.
Extrapolating the MEASURED ELPA time (155 s per solve at
dimension 12528 on eight cores) by the cubic law and allowing
for imperfect scaling puts one diagonalization near a quarter
hour on a thousand cores and a twelve-iteration run near three
hours of solving. That is an extrapolation, not a measurement,
and it will be optimistic -- but it describes a real calculation
on an ordinary allocation, not a fantasy.

**The structure does not permit it.** Four facts, counted in the
source rather than estimated:

1. **The whole-matrix assumption is pervasive.** 48 sites
   allocate a full square valence matrix, and the full valence
   matrices are referenced more than 350 times across 14 files
   (integrals, secular equation, valence density, DOS, bond,
   optical, field). At dimension 97,000 each such allocation
   wants 75 GB in ONE process. Some would still fit on a large
   node, which is worse than failing: the run would proceed with
   one process holding everything and the rest waiting.
2. **The parallel increments built so far inherit that
   assumption.** PA3 through PA5a distribute WORK while keeping
   root the custodian of DATA: root assembles each Hamiltonian,
   ships pieces out, collects results, writes. Even the ELPA arm
   has root unpack a complete matrix and scatter it, and the
   valence-density design of DESIGN 9.6 ships wave functions the
   same way. This is correct at today's sizes and does not
   extend. The hard wall is near 15,000-20,000 atoms, where one
   matrix exceeds any node; the practical wall -- where root's
   serial custody dominates the run -- arrives well before it.
3. **The FILE is the interface between stages, not merely
   storage.** The integral stage writes matrices, the solve
   reads them back to assemble H, the valence density reads them
   again. No stage hands a matrix to the next in memory. An
   in-memory calculation therefore replaces the layer through
   which every stage talks to every other; it is not an
   optimization applied to the present flow.
4. **The integral stage's width is capped at the term count.**
   PA3 divides by potential term, and that count is fixed by the
   type count -- 32 for a two-type glass. On a thousand ranks,
   968 would idle. DESIGN 9.4's pair decomposition stops being a
   refinement at this scale and becomes mandatory.

Three further consequences follow. RESTART is currently free
(completion attributes in the file) and would have to be rebuilt
on collective checkpoint writes, which reopens DESIGN 9.7's
chunk-alignment question from the write side. EVERYTHING AFTER
THE SCF LOOP -- DOS, bond, optical -- is serial and reads the
eigenvector block through one process. And MULTI-NODE OPERATION
IS UNTESTED: we have verified that a job launches across two
nodes and that ELPA's handshake completes, and nothing else. No
calculation has ever run across nodes.

**What is already right.** The distributed eigensolver is in and
working, and it is the piece that matters most. The
electrostatic setup already divides on an axis that grows with
the atom count. The messaging layer, the control protocol for
waking ranks into a distributed region, and the file
suspend/resume discipline all exist and are exercised. DESIGN
9.4 already commits to the born-distributed strategy; nothing
implements it.

**The judgment.** Ten thousand atoms is not a continuation of
the present campaign but a second one that would replace parts
of the first: the k-point deal, the scatter-based ELPA path and
the valence-density deal would each be reworked rather than
extended, because all three rest on a custodian that the target
forbids. That is not an argument against doing it; it is an
argument for deciding it deliberately and sizing it honestly.
The prerequisite measurement is one we have never taken -- a
real multi-node run at TODAY's sizes -- since every number above
assumes the interconnect and the parallel filesystem behave
across nodes on the evidence of a single handshake.

Finally, a fork this subsection names rather than assumes past:
at ten thousand atoms and beyond it is a genuine question
whether DENSE matrices are the right representation at all. The
basis is local orbitals, so the matrices are increasingly sparse
with cell size, and 6.10 measures how sparse they already are.

### 6.10 How Sparse the Matrices Already Are (measured 2026-08-23)

Because the basis is LOCAL orbitals, a pair of atoms beyond some
separation contributes nothing above the negligibility threshold
and its block of the matrix is exactly zero. The consequence is
a crossover rather than a gradient: while the cell is SMALLER
than the interaction range every atom reaches every other and
the matrix is dense; once the cell exceeds it, the nonzero count
PER ROW stops growing, and from there the fill fraction falls as
1/N. 6.9 asks whether dense matrices are the right
representation at ten thousand atoms, and this subsection
measures where that crossover actually sits. Counted directly
from stored matrices of two glass decks -- exact zeros, and
elements above 1e-8 of each matrix's own peak.

    deck / matrix           fill    nonzeros   atoms in
                                    per row      range
    243 atoms  overlap     95.8 %     2,251        233
    1296 atoms overlap     31.8 %     3,981        412
    1296 atoms nuclear     33.2 %     4,164        431
    1296 atoms kinetic     37.0 %     4,639        480

**The 243-atom cell is too small to have any sparsity to
exploit.** Its 233 atoms in range out of 243 say that every atom
sees every other. That is not a property of the material but of
the cell: the cell vectors (which are in BOHR) give half-widths
of 7.5, 7.5 and 8.2 Angstroms, and the interaction radius
implied by the 1296-atom count -- 412 atoms at that deck's
0.0787 atoms per cubic Angstrom -- is about 10.8 Angstroms. The
1296-atom cell's smallest half-width, 11.9 Angstroms, only just
exceeds it. So THE CROSSOVER IS AT ROUGHLY 900 ATOMS FOR THIS
MATERIAL, and the largest cell we run sits just past it.

Projecting with the per-row count held fixed at about 4,000
gives 16 % fill near 2,600 atoms, 4 % near 10,000, and 1 % near
40,000. That projection rests on TWO measured sizes, one of
which is range-limited by its own cell, so the saturated per-row
count is really established at a single size; a third deck near
2,500-5,000 atoms, where the count should be unchanged, is what
would confirm it. The radius is also material-dependent -- it
follows from the basis functions' extent and the threshold, so a
material with more diffuse valence orbitals reaches further.

**The matrices are not one population.** The stored potential
terms span a thirty-fold range, monotone in the alpha exponent
and visible both in fill and in how well each compresses on
disk: the most diffuse term of a type is 30.7 % full
(compressing 3.3x), the middle of the series 16.2 %, and the
tightest 1.1 % (compressing 54x). The long-ranged terms are a
small minority of the set.

Three architectural consequences, none of them decided here:

1. **Sparsity would pay first where the measured bottleneck
   actually is.** At 4 % fill the ten-thousand-atom integral set
   falls from the 1.3 TB of 6.9 to under 60 GB, and the 44 GB
   per iteration the SCF loop currently inflates (DESIGN 9.7)
   falls with it. That is a storage and I/O win available
   WITHOUT changing any algorithm.
2. **It does not by itself help the solve.** ELPA consumes dense
   block-cyclic matrices, so a sparse Hamiltonian handed to it
   gains nothing in arithmetic. Sparse storage that expands to
   dense blocks only at the solve is coherent and is probably
   the first step; making the SOLVE exploit sparsity is a change
   of method, not of data structure.
3. **The program already computes the sparsity pattern and
   throws it away.** The `anyElecPotInteraction` (pair, cell)
   negligibility mask of DESIGN 9.5 is exactly the record of
   which blocks are nonzero. Storing in a sparse format would be
   using information imago already has.

One thing that will NOT become sparse: the Coulomb interaction
is genuinely long-ranged and no threshold makes it local. imago
already handles that separately, by the reciprocal-space
treatment in the electrostatic setup -- which is WHY the stored
potential terms can be short-ranged at all. The long-range
problem is already factored out of these matrices.

Open directions, named so they are weighed rather than drifted
into: numerical thresholding beyond the present mask (measured
here to buy a further 30 % on the overlap at 1e-8 of peak);
hierarchical low-rank treatment of the far field, which
approximates rather than discards distant blocks; iterative
subspace solvers that need only sparse products; and
density-matrix methods that avoid eigenvectors altogether and
are the only route to genuine linear scaling -- with the caveat
that their nearsightedness argument requires a gap, and imago
deliberately targets metals as well as insulators.

---

