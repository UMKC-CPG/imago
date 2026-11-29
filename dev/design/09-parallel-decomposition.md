## 9. Parallel Decomposition

### 9.1 Overview and Motivation

This section pins down the data-distribution algorithms for
parallelizing a single imago calculation across MPI ranks --
the intra-problem axis of VISION Goal 7, architected in
ARCHITECTURE 6.5-6.8. Two decisions that earlier drafts left
open are now made and recorded here: the distributed
eigensolver is ELPA (ARCHITECTURE 6.6, ruled 2026-08-18 with
the toolchain verified), and the order of implementation
follows the measured cost structure of ARCHITECTURE 6.8
rather than the sibling branch's inherited ordering -- the
three-centre electronic-potential term distribution first
(9.5), the eigensolver boundary second (9.6), the grid
balancer (9.2) LAST, since the loops it serves are 1-3 % of
a medium run. The block-cyclic scheme (9.3) and the
redundant-pair work assignment (9.4) are kept: the solve
requires the first, and the second becomes the pair-level
refinement of the integral stage when rank counts exceed the
term count. Remaining open choices are collected in 9.8.

Two measured inputs anchor this section (dev/PERFORMANCE.md
"Baseline", "Coarse time map", "PA1 cost distributions",
2026-08-18): (a) the three-centre stage and the secular
solve are 72-86 % of every run above toy size; (b) within
the three-centre stage, per-term costs vary only mildly
(max/mean 1.5-1.6, monotone in the alpha exponent), per-row
pair costs likewise (max/mean about 2), and the atom-pair
loop is only 16 % of the stage on a complex multi-k-point
cell -- the balance is the per-term core-orthogonalization
and write, which a term distribution carries with it for
free and a pair distribution would leave serial.

### 9.2 One-Dimensional Grid Load Balance

The real-space site loops in electrostatics and exchange-
correlation are independent per site, so they parallelize by
handing each rank a contiguous range of site indices and
reducing the partial results. Given a quantity `toBalance`
to divide among `mpiSize` ranks:

```
jobsPer   = toBalance / mpiSize       (integer divide)
remainder = mod(toBalance, mpiSize)
```

Each rank receives `jobsPer` sites, and the highest
`remainder` ranks each take one additional site so that no
work is dropped when the division is uneven. The rank then
loops over its `[initialIdx, finalIdx]` range and the
partials are combined with `MPI_REDUCE` under `MPI_SUM`.
This is the `loadBalMPI` algorithm from the sibling branch
and the lowest-risk parallelism imago can adopt. An earlier
draft called it the recommended first increment; the
2026-08-18 measurement demoted it to LAST (ARCHITECTURE 6.8:
the loops it serves are 1-3 % of a medium run). The
algorithm stands unchanged for when its turn comes, and it
doubles as the deal used for the term distribution of 9.5.
Its first exercise (re-ordered forward 2026-08-22; see 9.8)
is the once-per-run ELECTROSTATIC SETUP, whose site loops
accumulate into potDim-sized arrays small enough that the
reduction is trivial: every rank takes its contiguous site
range, partial accumulators are combined with `MPI_REDUCE`
under SUM on root, and root writes the datasets exactly as
today. The workers enter through the solve server's control
protocol (9.6's dispatch mechanism, one more code), which by
then is the standing pattern for waking them into any
distributed region.

### 9.3 Block-Cyclic Matrix Distribution

The interaction-integral and Hamiltonian matrices are
distributed across a two-dimensional process grid in a
block-cyclic pattern -- the layout that distributed dense
linear algebra (ScaLAPACK, ELPA) requires for load balance.
The matrix is tiled into equal blocks, and the blocks are
dealt out to ranks cyclically in both dimensions so that, as
an elimination front sweeps the matrix, every rank stays
busy rather than idling once its corner is consumed. A naive
contiguous split would leave all but one rank idle near the
end of a factorization, which is why the cyclic deal is not
optional.

The process grid is chosen as close to square as the rank
count allows -- a perfect square when possible, otherwise
the most balanced integer factorization of the rank count --
because square grids minimize communication volume in the
factorization. Each rank allocates only its local portion of
the matrix and maintains a descriptor that maps local
(row, col) indices back to global matrix indices and forward
again. The `MatrixDescriptor` type and the most-square grid
helper from the sibling branch's `mpi.f90` are the concrete
starting point.

### 9.4 Work Assignment: Redundant Atom Pairs

A subtlety distinguishes *computing* the matrix from
*distributing* it. Each matrix block draws contributions
from atom-pair orbital interactions, and an atom pair's sub-
matrix generally will not align with block boundaries. Three
strategies were weighed in the sibling branch:

1. Each rank computes only the elements it owns. Rejected:
   an atom pair straddling a block boundary forces different
   ranks to compute different orbital-orbital interactions
   of the *same* pair, demanding intricate partial-
   computation logic.
2. Distribute atom pairs once, then communicate the stray
   elements each rank computed but does not own. Rejected:
   each pair is computed once, but the communication
   bookkeeping is again costly and error-prone.
3. **Adopted:** distribute atom pairs so each rank computes
   every element its own blocks need, accepting that a few
   atom pairs are computed by more than one rank. Each rank
   keeps the elements that fall in its blocks and discards
   the rest.

Strategy 3 trades a little redundant arithmetic for *no
communication and simple logic* during assembly -- the right
trade when integral evaluation is cheap relative to
interconnect cost. This decision is inherited from upolcao's
design and is the recommended starting point; it is revisited
only if profiling shows the redundant computation dominates.
Its place in the sequence: it serves the PAIR-level
refinement of the integral stage (9.5) and the assembly of
distributed H and S for the solve (9.6), not the first
implementation, which distributes whole terms.

### 9.5 Three-Centre Term Distribution

The three-centre electronic-potential integral stage is
distributed BY POTENTIAL TERM. This is the decided first
parallel increment (ARCHITECTURE 6.5/6.8), and the decision
rests on the PA1 measurement rather than symmetry with the
other decompositions: per-term costs are mild and
predictable (max/mean 1.5-1.6, monotone in the alpha
exponent), and 27-84 % of the stage -- the larger figure on
multi-k-point cells -- is per-term work OUTSIDE the atom-pair
loop (the core-orthogonalization and dataset write), which a
term distribution carries to the ranks for free and a pair
distribution would leave serial.

**The serial stage as it exists (seam inventory).** The
stage is `elecPotGaussOverlap(packedVVDims, did, aid)` in
`integrals.F90`, called ONCE from the SCF setup path of
`imago.F90` (after `makeAlphaPotDist`). Its inputs, who
makes them, and when:

- `potDim` (module `O_Potential`), `potTypes` (`O_PotTypes`),
  `potSites` (`O_PotSites`): loaded unconditionally by the
  input-parsing pass before any integral work. A "term" is
  one (potential type, alpha) pair; the term index
  `currentIterCount` runs 1..`potDim` in the doubly nested
  loop over potential sites carrying `firstPotType == 1` and
  their types' alphas. The term's identity is posted in the
  module variables `currPotAlpha`, `currPotNumber`,
  `currPotElement`, `currAlphaNumber`, `currMultiplicity`
  before the per-term worker runs.
- `did(numKPoints, potDim)` = `atomPotOverlap_did` and
  `aid(potDim)` = `atomPotTermOL_aid`: HDF5 dataset and
  completion-attribute handles, allocated and created by
  `initSCFIntegralHDF5` (`hdf5SCFIntg.F90`) inside the
  k-point group during HDF5 setup -- one dataset per (k-point,
  term), one attribute per term.
- The per-term worker `gaussOverlapEP` assembles the full
  valence-valence (plus core-valence, core-core) matrices for
  its term over all atom pairs and lattice cells, then calls
  `ortho(4, packedVVDims, did(:,term), aid(term))`, which
  core-orthogonalizes and writes the term's datasets and
  finally sets the term's completion attribute.
- Restart already exists at term granularity: the term loop
  reads `aid(term)` first and skips completed terms. The
  parallel design inherits this unchanged -- the completion
  attribute is the unit of both restart and distribution.

**The distribution** (deal corrected 2026-08-20: drafting the
pseudocode showed the earlier sentence contradicted itself --
`loadBalMPI` deals CONTIGUOUS blocks, so applying it to a
cost-sorted list would give the first rank every costly term
and the last rank every cheap one, the opposite of the
largest-first balance it claimed). The deal is a SNAKE over
the cost order: sort the `potDim` terms most-diffuse-first
(ascending alpha exponent, the cost proxy the measurement
licensed) and deal them to ranks in boustrophedon rounds
(0,1,..,N-1 then N-1,..,1,0 and repeat), which equalizes rank
loads under any cost monotone in the exponent. ASSIGNMENT
order and ITERATION order are then deliberately different:
each rank walks the terms it was dealt in ORIGINAL term-index
order (type-major, most-diffuse-first within a type), because
that order is what the `anyElecPotInteraction` inheritance
below assumes. Each rank runs the EXISTING term loop body for
its terms: same worker, same `ortho` compute, same datasets.
No partial matrices ever cross ranks. Completion attributes
make the result identical to a serial run's file, term by
term.

**HDF5 discipline (first version; mechanism decided
2026-08-20).** The datasets are disjoint per term, so ranks
never write the same object, but the serial HDF5 library
requires that a FILE not be open for writing by several
processes at once -- and enforces it with its own file lock
(the PA2 acceptance run demonstrated the lock working on this
filesystem: worker opens fail with errno 11 while a writer
holds the file). That lock IS the mutex. Per term, a rank
computes and packs the full k-point set of matrices into a
buffer with the file CLOSED, then opens the file (retrying,
with HDF5's error stack silenced, until the lock is granted),
opens the term's datasets and attribute BY NAME (the same
deterministic names `initSCFIntegralHDF5` created and
`accessSCFIntegralHDF5` already reconstructs for restart),
writes, sets the completion attribute, and closes. Only the
write time is ever serialized, no MPI token protocol exists,
and a one-rank run degenerates to open-write-close with no
contention. For the discipline to work the file must be open
by NOBODY between writes, which sets the stage's file
lifecycle: root (which alone ran the setup writes, see the
run shape below) CLOSES the file before the term loop, every
rank writes its terms under the lock, and root REOPENS it
through the existing restart access path after the stage-end
barrier -- the barrier is required, since an early root
reopen would hold the lock against every rank still writing.
Restart keeps its meaning: root reads the `potDim` completion
attributes before closing and broadcasts the done-mask, and
the snake deal runs over the undone terms only. How large the
serialized write time is has NOT been measured: PA1 stamped
whole `gaussOverlapEP` calls and the pair-loop rows, so what
it bounds is the combined ortho-plus-write remainder of the
stage (27 % on the real/Gamma glass, 84 % on the complex
multi-k cell), and the write-only fraction inside that
remainder is unknown. PA3 therefore stamps the writes and the
lock waits per rank and validates this discipline against
those numbers rather than assuming it; if the write dominates
the remainder on multi-k-point cells, the collective form of
9.7 moves up the queue. The collective parallel-HDF5 form is
otherwise 9.7's calibration, not a prerequisite.

**Run shape at this increment.** Everything that touches the
HDF5 file outside the term stage stays on root. The
replicated, file-free setup (input parsing, lattice,
k-points, basis, alpha distance tables) runs on every rank;
`initHDF5_SCF` and the cheap integral stages that write
through its held handles (overlap, kinetic energy, mass
velocity, nuclear potential -- together a few percent of a
run) are root-only; the term stage is the one distributed
region; and after its barrier the workers have nothing left
-- they skip to the end of `subroutine Imago` and park at the
PA2 certificate barrier while root alone runs the remaining
setup and the whole SCF iteration. Their cores idle there:
that is the honest, accepted cost of distributing one stage
at a time, it is bounded by the stage's share of the run
(ARCHITECTURE 6.8), and PA4 -- the solve, the largest share
at scale -- is what retires it. The acceptance metric for
PA3 is therefore the STAGE stamp falling with rank count,
not the whole-run wall time.

**One cross-term coupling to break.** The serial loop shares
`anyElecPotInteraction` -- the (pair, cell) negligibility
bitmask -- across the alphas of one type: each alpha inherits
the bits its predecessors cleared and prunes its work with
them. The mask is an optimization at the NEGLIGIBILITY FLOOR
(a bit is cleared when a pair/cell contributed nothing above
the threshold -- which is below-threshold, not exactly zero),
so each rank simply rebuilds its own mask for the types it
touches; a rank that holds a type's tighter alphas without
its diffuse ones loses some pruning and no correctness. The
inheritance also survives ownership GAPS, which is why the
iteration order above matters: a bit cleared by a more
diffuse alpha is validly cleared for every tighter alpha of
that type, whether or not the rank owns the alphas in between
-- so a rank walking its owned terms in original order keeps
nearly all of the serial pruning, resetting the mask only
when it crosses into a new type. This is the only coupling
between terms; everything else a term reads is constant input
data.

One measured consequence (2026-08-20, the first multi-rank
acceptance run): because a rank's mask lacks the clearings
that unowned alphas of its types would have made, it COMPUTES
sub-threshold contributions the serial walk skipped -- so a
multi-rank run's term matrices agree with serial to the
negligibility floor (relative 1e-13 observed; slightly MORE
arithmetic than serial, never less), not to the bit. Serial
and the one-rank parallel run keep the full inheritance and
remain bit-identical. The acceptance criterion follows the
physics, and bit-exactness is meaningful only WITHIN one
build: the serial and MPI builds link different OpenBLAS
builds whose results differ in the last bit, an effect
independent of this design (measured 2026-08-20: about 1e-15
absolute, plus the eigenvector gauge it triggers). So: at one
rank, h5diff must be exactly clean against the SAME build's
serial-shaped run (the bare singleton and `mpirun -np 1` must
be bit-identical to each other, and the serial binary must be
bit-identical to the pre-change serial binary); above one
rank, the comparison basis is the same build's one-rank file,
and the term data must agree within a tolerance safely above
the floor and below anything physical (1e-10 relative), with
the derived outputs (iteration trace, energies)
digit-identical against the recorded baselines and the
eigenVECTOR datasets excluded from the file comparison --
floor-level jitter in H rotates degenerate eigenvectors
arbitrarily (the standard gauge freedom) while every
invariant built from them is checked through the
digit-identical outputs.

**Pair-level refinement (later).** When ranks exceed
`potDim`, or a single term must go faster, the atom-pair
loop within a term splits by the packed pair index under 9.4
(each rank computes the pairs its blocks need, redundantly
at block edges) -- or, cheaper and first, OpenMP threads
inside the rank cover the pair loop while ranks stay at term
granularity. The PA1 row measurement (max/mean about 2, flat
in the row index) says a contiguous pair-range split is
adequate when that day comes.

### 9.6 The Eigensolver Boundary

The secular solve sits behind ONE call site with swappable
backends (ARCHITECTURE 6.6): serial LAPACK (today's
`solveZHEGV` / `solveDSYGV`) for one rank, ELPA (decided
2026-08-18) for the distributed case. This subsection names
the seams the boundary must respect.

**The serial solve as it exists (seam inventory).**
`secularEqnSCF(spinDirection, numStates)` in
`secularEqn.F90`, called per spin from the SCF iteration
loop of `imago.F90`:

- It loops k-points INTERNALLY (`do i = 1, numKPoints`),
  and per k-point: reads the packed nuclear-potential matrix
  (`readPackedMatrix` from `atomNPOverlap_did(i)`), then
  accumulates kinetic energy, optionally mass-velocity, and
  the `potDim` potential terms weighted by
  `potCoeffs(j, spinDirection)` (`readPackedMatrixAccum`
  from `atomPotOverlap_did(i,j)`) -- so H is assembled FROM
  THE HDF5 FILE each iteration, with the iteration's
  potential coefficients; the integral datasets of 9.5 are
  its direct input.
- The packed H is unpacked into the module array
  `valeVale(valeDim, valeDim, spin)` (complex) or
  `valeValeGamma` (real), S likewise into `valeValeOL`;
  `solveZHEGV(valeDim, numStates, H, S, eigvals)` (or
  `solveDSYGV`) destroys its inputs and returns the lowest
  `numStates` eigenpairs; eigenvectors and eigenvalues are
  written to the HDF5 eigen datasets
  (`eigenVectors_did(i, spin)`, per-k-point completion
  attributes -- the existing per-k-point restart unit).

**The boundary.** One routine -- working name
`solveSecular(H_desc, S_desc, numStates, eigvals, eigvecs)`
-- owns everything between "packed H and S exist" and
"eigenpairs exist where the writer expects them", including
any redistribution. Backends:

- **Serial (one rank per problem):** exactly today's path,
  one thread per rank under the ranks-only ruling
  (ARCHITECTURE 6.5); it serves the k-point deal, each rank
  solving whole k-points. The lever for a single large solve
  is ELPA across ranks (below), not threads within a rank.
- **ELPA (one problem across ranks):** the block-cyclic
  layout of 9.3; the generalized problem is reduced via
  ELPA's Cholesky path and solved by its two-stage
  tridiagonalization; ScaLAPACK supplies the layout
  utilities beneath it. The redistribution of H and S INTO
  the block-cyclic layout (from rank-0 assembly at first;
  from distributed assembly once 9.5's pair refinement
  exists) and of the eigenvectors back OUT lives inside the
  boundary, so its cost is measured with the solve's.

**The outer, communication-free level.** k-points and spins
are independent solves consuming the same integral file.
When `numKPoints * spin >= ranks`, whole solves are dealt to
ranks (each running the serial backend) before any single
solve is distributed -- for the multi-k complex runs this is
the entire win at small rank counts. The per-k-point
completion attributes already make that deal restartable.
The choice between "many serial solves" and "one distributed
solve" is by problem: it is the per-kernel device-placement
principle (VISION 14) applied one level up.

**The dispatch mechanism (decided 2026-08-21, from the seam
inventory).** Root is the sole holder of the HDF5 file (the
PA3 run shape), so the outer deal moves MATRICES, not file
access: root assembles each k-point's packed H and S from its
handles exactly as today, ships the pair to the k-point's
owner rank, the owner unpacks and solves with the serial
backend, and ships the eigenvalues plus the lowest numStates
eigenvector columns back; root writes them to the file and
into the module arrays, so populate, the density, and every
later consumer see exactly the serial state. The payloads are
small against the solve (packed H+S about 2 x 16 B x
valeDim(valeDim+1)/2 per k-point; the eigenvector block
valeDim x numStates), and root overlaps its own solves with
the workers' by dealing first and solving its own share
while it waits. Between the term stage and the certificate
barrier the workers run a SOLVE SERVER loop -- receive a
task or a shutdown, solve, reply -- replacing the PA3
parking; the root-serial remainder of the run shrinks to
what root alone still does between solves. Two deliberate
deferrals: spin-polarized runs deal each spin's k-points in
turn (the spin pairing would double the width but requires
restructuring mainSCF's spin loop; revisit if spin-polarized
multi-k runs matter), and k-points of atoms carrying
Hubbard-U terms are not dealt out -- the UJ correction
couples the solve to the previous iteration's density matrix
on root, so root solves those itself until the UJ path is
distributed.

**Staging.** PA4 lands in two accepted stages: (A) the
boundary and the outer deal above -- the entire win for the
multi-k decks -- with the serial backend on every rank; then
(B) the ELPA backend behind the same boundary, with the
block-cyclic layout of 9.3, the process-grid helper, and the
redistribution inside the boundary -- the win for the
one-k-point large cells. The valence-density distribution
rides the same k-point deal and follows as its own accepted
step once A is in; the paragraphs below say what that step
actually reaches, which the seam inventory narrowed.

**The valence density (the tail step; seam read 2026-08-23).**
`makeValenceRho` is called once per SCF iteration from the
root-only `mainSCF`, after `populateStates`, and loops the
k-points internally. Per k-point it does two things of quite
different character. (a) It ACCUMULATES the density matrix from
the eigenvectors: `numStates` rank-1 updates (`zher` / `dsyr`)
into a `valeDim` x `valeDim` matrix, the optional Hubbard-U
phase-one update, the spin recombination, and a pack. (b) It
CONTRACTS that packed density against the overlap, the nuclear
potential, the kinetic energy, the optional mass velocity and
all `potDim` potential matrices, each READ FROM ROOT'S FILE,
accumulating `potRho` and the traces. Every accumulator is an
`intent(inout)` running sum over k-points, so a deal that keeps
the k-point ORDER of those sums reproduces the serial result
exactly -- this stage can be BIT-exact above one rank, unlike
9.5's mask floor or the cross-algorithm floor of the ELPA arm.

Only (a) can move UNDER STAGE A'S RUN SHAPE, and both reasons
are properties of that shape rather than limits of the code.
Workers hold no HDF5 handles because 9.5 left them holding none
inside the SCF loop, not because they cannot hold any: 9.5's
term stage already has every worker opening the file and
writing its own datasets under the file lock. And the traffic
figure prices ROOT SHIPPING the matrices, which is one way an
owner could come to have them and not the only way. Priced that
way it is decisive: shipping (b)'s `potDim + 4` packed matrices
to an owner costs about 1.4 GB per k-point on the 4-k-point
medium deck (65 packed matrices of 21 MB each at valeDim 1620,
complex) against roughly 21 MB for the eigenvector block, a
ratio of sixty-five to one. So stage A SPLITS the body: root
ships the k-point's eigenvector block and its occupations, the
owner accumulates and packs the density and ships the packed
matrix back, and root contracts as today. That is stage A's
shape one stage later -- distributed compute, root-serial file
work, and the stage bounded by what root still does. What lifts
the restriction is 9.7's whole-dataset read deal, and the
one-k-point paragraphs below are where that matters.

Two limits, recorded rather than discovered later. FIRST, the
deal's width is `numKPoints`, so the one-k-point case -- the
dominant use and the largest deck -- gains nothing from it,
exactly as it gained nothing for the solve. Its axis lies
inside one k-point rather than across k-points, and the block
after this paragraph says what the candidates are and in what
order they are tried. That is a SECOND stage and is
deliberately not specified here. SECOND, the split between (a)
and (b) has never been measured; PA1's precedent is that the
decomposition axis is chosen on a measurement and not on
symmetry, so the first stage stamps (a) and (b) separately and
the second stage's design waits on that reading -- it is that
reading which chooses among the three candidates below.

**The split, measured (2026-08-23; PSEUDOCODE 30, PERFORMANCE
"Valence density split and thread sweep").** The reading is
now taken, and it DEMOTES the k-point deal. On the 4-k-point
medium cell the accumulate half (a) is 1.0 s of a 10.6 s call
and the integral reads are 8.4 s -- 79 % -- because (b)
re-reads every one of the `potDim + 3` datasets for EVERY
k-point. The deal reaches only (a), so its ceiling on that
deck is about 13 s of a 1494 s run: under one percent. It is
therefore not the whole win for the multi-k decks; the win
there is the READS, and the reads are what candidate (ii)
below and the read-once cache remove, for multi-k and
one-k-point cells alike. The eigenvector re-read (region R)
is exactly zero at one k-point and 4.8 % of the call at four,
so it is not a design concern. PSEUDOCODE 29 stays specified
but is DEFERRED behind candidates (i) and (ii), and is worth
coding only if (a) still shows on a multi-k deck after both.
Hubbard-U k-points stay on root as they do for the solve, and
the deal is skipped entirely on a force-computing iteration,
because the force block consumes the UNPACKED density matrix
that the split does not ship back.

**The one-k-point case (amended 2026-08-23, from a second
reading of (a)).** Stage B was sketched above as the state loop
inside (a): each rank accumulating a subset of states into a
private matrix, with one reduction of the packed density to
combine them. Reading the accumulation code closely says that
sketch is the LAST of three candidates rather than the first,
and that taken by itself it can lose.

What (a) actually is, in the code, is `numStates` separate
`zher`/`dsyr` calls -- one per state, each streaming the whole
`valeDim` x `valeDim` upper triangle through memory to do work
proportional to that same area. It is a BLAS level-2 loop. On
the large cell each call touches about 628 MB, and several
thousand states carry occupation above the skip threshold,
which puts the accumulation near four terabytes of memory
traffic against under a teraflop of arithmetic: roughly an
eighth of a flop per byte moved. Those two figures were
arithmetic from the array shapes when first written; the
stamps of PSEUDOCODE 30 have since confirmed them exactly
(2026-08-23): 3456 updates on a 628 MB triangle, 4.34 TB of
traffic against 542 GFLOP, 128 s per call on one core --
33.9 GB/s and 4.2 GFLOP/s, an eighth of a flop per byte. The
thread sweep says the same thing from the other side: eight
BLAS threads return 2.52x at 31 % efficiency, with run-to-run
spread growing to 19 %. It is a bandwidth-limited loop, not a
compute-limited one, and that changes what dividing it is
worth.
Ranks on one node share one memory system, so splitting the
states among them divides work that was not the constraint,
while giving each rank a full square accumulator of its own
(1.26 GB real, 2.5 GB complex on the large cell -- ten
gigabytes across eight ranks where there had been one matrix)
and adding a 628 MB reduction that did not exist before. The
sketch can therefore finish SLOWER than the serial loop on a
single node, and the reduction only grows across nodes. This is
PA4-A's threading lesson in another costume: the axis was
picked from the loop's shape instead of from where its time
goes.

So the one-k-point case has three candidates, tried in this
order. None is specified here; each needs its own seam
inventory when it is, and (ii)'s in particular has to settle
the file lifecycle against 9.7's.

(i) RECAST (a) AS A RANK-K UPDATE. The `numStates` rank-1
updates of one matrix are mathematically a single symmetric
rank-k update -- the eigenvector columns scaled by their
occupations and multiplied against themselves in one call.
The same flop count, level 3 instead of level 2, and memory
traffic cut by roughly the state count. It goes
first for three reasons: it is a SERIAL win, at one rank, with
no message passing anywhere in it; it converts (a) into a
compute-limited operation, which is the precondition for any
distribution of (a) paying at all; and once (a) is
compute-limited, candidate (iii) is just this operation blocked
by columns, so the fast serial form and the parallel form
become one change rather than two. Two things it must handle.
Occupations are not all non-negative: the Bloechl corner
correction shifts weight between corners and its terms sum to
zero, so an individual corner's weight can go below zero, and
the column scaling therefore separates the positive-weight
columns from the negative-weight ones and issues two rank-k
updates, one added and one subtracted. And the
negligible-occupation skip stops being a cycle inside the loop
and becomes a gather of the columns that survive it.

(ii) DEAL (b) BY DATASET. This is 9.7's whole-dataset read deal
applied here, and it fits (b) more exactly than it fits the
assembly. The contraction against each stored matrix is a dot
product returning ONE number into a running sum, and every
accumulator the stage produces is fed by EXACTLY ONE dataset:
the charge-density trace by the overlap, the nuclear-potential
trace by the nuclear potential, the kinetic-energy trace by the
kinetic energy, the mass-velocity trace by the mass velocity,
and each `potRho` slot by its own potential dataset. A deal
over datasets therefore leaves no accumulator shared between
two ranks, and what would elsewhere be a reduction is a gather
of disjoint slots -- `potDim + 4` doubles per spin. Its
per-iteration traffic is one broadcast of the packed density
(628 MB on the large cell, milliseconds within a node) and it
divides the stage's reading by the rank count. Its width is the
dataset count, about 35 per k-point, so unlike the k-point deal
it is a real width at one k-point.

Measured, (ii) is not a follow-on to (i) but its PARTNER. The
reads cost 30.5 s per call at every thread setting -- nothing
in them is threaded -- which is 19 % of the stage today and
the largest region left once (i) lands; on the multi-k medium
cell they are 79 % of the call before anything is done. The
same 35 datasets are read a second time each iteration by the
assembly above, so removing the reads pays twice. The simplest
form of (ii) is the read-once cache of 9.7 held on root alone:
no deal, no dependence on PF8. The dealt form spreads the
memory across ranks and divides the contract arithmetic as
well. The two compose -- a dealt cache is a cache that each
rank fills with its own datasets -- and the section that
specifies (ii) chooses the form on PF8's reading. (i) is
listed first only because it is serial and smaller, not
because it matters more.

(iii) THE STATE AXIS. Under the ranks-only ruling
(ARCHITECTURE 6.5, 2026-08-28) this is REQUIRED, not
conditional. Threads are retired as the intra-node lever, so
once (i) has made (a) compute-limited, blocking it across ranks
is the ONLY remaining way to accelerate it on one node: each
rank takes a range of the occupation-scaled columns, issues its
partial rank-k update into a private accumulator, and the
accumulators reduce onto root. The private matrices and the
reduction are now paid for something that scales, which they
were not when (a) was the bandwidth-limited level-2 loop above
-- the recast of (i) is exactly what earns them. It is still
taken last of the three, after (i) makes it worthwhile and (ii)
removes the reads.

**What this costs in exactness (the claim relaxed, not
abandoned).** The bit-exactness claimed above is worth being
precise about, because it comes from two independent places and
only one of them is at risk. Stage A's deal reorders nothing,
and candidate (ii)'s dataset deal shares no accumulator, so for
both a parallel run is bit-identical to a serial run of the
SAME code at every rank count. That is the claim that does work
for us -- it is what catches a defect in a deal -- and it is
kept whole. What candidate (i) changes is the SERIAL arithmetic
itself: a rank-k update sums a state's contributions in a
different order than a sequence of rank-1 updates does. So the
recast moves the serial baseline once, deliberately, in a step
of its own, and is compared against the old baseline at a
tolerance MEASURED on the accepted decks and reported, the way
9.2's reduce floor was measured rather than chosen for comfort.
Everything downstream of the recast returns to zero tolerance,
and the recast is blocked in a fixed column order so that its
serial and parallel forms agree with each other bit for bit.
MEASURED 2026-08-25 (PERFORMANCE "The rank-k density build,
accepted"): the floor against the old baseline is 9e-11
absolute on the small decks, 2.7e-10 on `sio2_243_med_g`,
5e-9 on aluminium under the tetrahedron method and 1.6e-7 on
`knbo3_333_med_c` (thirteen complex iterations over four
k-points), with every printed energy and iteration line
identical on every deck; the parallel path's own floor did
not move. One qualification the measurement added: the
library's threaded `dsyrk` sums in a thread-dependent order,
so the recast's serial and parallel forms agree bit for bit
only at EQUAL thread counts -- across thread counts the file
differs at 1e-10 on the 243-atom glass, a floor recorded
beside the others.
Candidate (iii) is the one that would genuinely break
parallel-equals-serial, since combining private matrices
reorders sums the serial code adds in state order; that is a
further reason it is taken last of the three, and its
acceptance criterion has to be settled when it is specified
rather than inherited from here (a measured tolerance, as
(i)'s was, not the zero the bit-exact deals keep).

Two serial optimizations the seam exposes, kept apart from each
other because they pay in opposite places. The second is
ADOPTED (2026-08-23) as the first form of candidate (ii), and
it subsumes the first. WITHIN one call, (b) re-reads the same
`potDim + 4` datasets for every k-point, so reading each once
and contracting it against all k-points' packed densities would
cut that read volume by `numKPoints`, at the cost of holding
`numKPoints` packed densities at once -- which means it saves
exactly nothing in the one-k-point case the paragraphs above
are about. ACROSS calls, those same datasets are constant for
the whole run: the integral stage fixes them before the first
iteration and (b) re-reads all of them on every iteration
after, about 22 GB per iteration on the large cell. Holding
them instead is 9.7's read-once cache; it is largest exactly
where the loop inversion is worthless, and candidate (ii) is
how such a cache gets filled and held in parallel. The cache
subsumes the inversion: once the datasets are resident there
is no read left to invert the loop around, and the per-k-point
contraction order -- which is what keeps the stage bit-exact
-- is untouched. The measurement prices the cache at about
60 s per iteration on the large cell (two consumers at 30 s
each, about 11 minutes per run) and at 79 % of the valence
stage on the 4-k-point medium cell.

### 9.7 Parallel HDF5 Alignment

The distributed matrices are written to and read from HDF5
collectively. For compression and write efficiency the on-
disk chunk size should align with the block-cyclic block
size, so each rank's write touches whole chunks rather than
splitting them. The exact collective-write pattern against
compressed chunks needs measurement -- one chunk per block
per rank, versus larger chunks filled by several ranks'
collective contributions -- and is flagged as an open
calibration in 9.8. It is NOT a prerequisite for 9.5, whose
first version writes disjoint per-term datasets in turn
through serial HDF5.

**The layout as it actually is (read from the code
2026-08-23).** The calibration above was written before anyone
had looked at what `initSCFIntegralHDF5` creates. It creates
the packed valence-valence datasets chunked and DEFLATE-
compressed at level 1, and the chunk is the WHOLE DATASET
unless `packedVVDims(1) * packedVVDims(2)` exceeds 250 million
elements, in which case the second extent alone is capped. That
threshold is not reached by anything we run: it engages above
valence dimension 22,000 real and 15,800 complex, and the
largest benchmark cell is 12,528. So for every deck in the
benchmark set, EVERY packed matrix on disk is a single
compressed chunk.

Three consequences follow, and they answer the read half of
this section's calibration outright.

**FIRST: sub-matrix collective reads are foreclosed, and not
by the filesystem.** A compression chunk is all-or-nothing --
to obtain any element the library must fetch and inflate the
whole chunk. Under this layout a rank that wants the block-
cyclic tiles it owns would fetch and inflate the entire matrix
to get them, so N ranks reading N disjoint shares would do N
times the work of one rank reading it once. Collective reads
at the granularity of matrix PIECES are therefore not available
until the chunking changes, and changing it is not free: the
same datasets are written per-term by 9.5, and the completion
attributes that make the term stage restartable are attached to
them. This is a property of the stored layout, not a
performance guess, and it retires "one chunk per block per
rank" as an option for the reads until the layout question is
reopened deliberately.

**SECOND: the existing per-term WRITE pattern is already
aligned.** Because each term's dataset is one chunk, 9.5's
open-write-close of a whole term writes whole chunks by
construction. That is very likely why PA3 measured the
write-in-turn discipline as benign (writes about 4 % of
compute, lock waits under four seconds). The write half of this
section's calibration is thus answered in the affirmative for
the current increment: the alignment it asked for already
holds, by accident of the chunk sizing rather than by design,
and it should be recorded as a requirement so a later change to
the chunk rule does not quietly break it.

**THIRD: whether the cost is inflation or the storage is NOT
yet decided, and the arithmetic says so.** The stored volumes
are measured (PERFORMANCE.md "Integral storage layout and read
cost"): on the 4-k-point medium cell the assembly's 64 datasets
per k-point are 1.345 GB uncompressed and 0.185 GB on disk,
compressing 7.3-fold; on the 1296-atom real cell the density
step's 35 datasets are 21.97 GB uncompressed and 3.85 GB on
disk, 5.7-fold. PA4-A measured root's assembly at about 12
seconds per call on the medium cell, and that call covers all
FOUR k-points, so it is about 3 seconds per k-point: roughly
448 MB/s of uncompressed output, or 62 MB/s off the device.
Both readings are inside the plausible band for their
mechanism -- DEFLATE level 1 inflates at a few hundred MB/s per
core, and 62 MB/s is slow for this filesystem but not
impossible across 64 separate small reads. So the honest
position is that the mechanism is UNDETERMINED. An earlier
draft of this paragraph asserted inflation on an arithmetic
slip (it read the 12 seconds as one k-point's worth and
concluded 26 MB/s, which no storage here would explain); the
corrected numbers do not support that confidence. The test is
cheap and is TODO PF8. The distinction matters because
inflation is processor work that divides across ranks
perfectly, while storage bandwidth on a shared filesystem
divides much less predictably.

DECIDED 2026-08-24 (PF8; PERFORMANCE "The integral-read cost is
inflation, not storage"): it is INFLATION. Read whole through
the program's own call, a 628 MB dataset costs 1.23 s warm when
stored DEFLATE-1 at 3.3x and 0.075 s when stored uncompressed;
cold reads add a few hundredths of a second. So the
whole-dataset deal below divides the cost ideally, the cache
removes it, and a third option is on record -- storing the
integrals uncompressed, which makes every read a copy at the
expense of 5.7x the disk.

**What the aligned unit of work is.** If the cost is
inflation, then the natural division is not a piece of a matrix
but a WHOLE MATRIX. The datasets are independent, there are
about 35 of them per k-point, and each is exactly one chunk, so
dealing whole datasets to ranks aligns with the storage
exactly, wastes nothing, and needs no layout change. It is also
a shape this project has already built twice: it is 9.5's term
deal applied to reads instead of writes, and the file-open
discipline it needs is 9.5's -- root suspends the file, every
rank opens it READ-ONLY (concurrent readers are not the case
the file lock exists to prevent), reads its own datasets, and
root reopens after a barrier.

**The question underneath the whole calibration.** The integral
matrices do not change after the integral stage produces them,
yet the SCF loop reads them TWICE per iteration -- once when
9.6's assembly builds H, once when the valence density
contracts against them -- for about 44 GB of inflation per
iteration on the large cell, all of it re-deriving data that
was fixed before the first iteration began. Holding them in
memory instead removes the cost from BOTH consumers rather than
parallelizing it -- and it is the one direction that does not
depend on what PF8 finds, since a read not taken costs nothing
whichever mechanism would have paid for it. The arithmetic
permits it: about 22 GB
uncompressed for the largest cell, under 3 GB per rank across
eight ranks, against a measured peak resident set of 7.5 GB for
the headline run. 9.8 already lists "root's per-iteration
assembly cached in memory" as a solve refinement; what the read
above adds is that the SAME cache serves the valence density,
which roughly doubles what it is worth, and that a
whole-dataset deal is how a cache gets filled in parallel. The
two directions are therefore one direction, and neither is
adopted here -- this section records what the layout permits,
not what will be built.

**What this does NOT fix, so it is not mistaken for a cure.**
Distributing the eigensolver's output so the solution stays
spread across ranks (9.4's endgame) removes DATA MOVEMENT --
the gather of eigenvectors onto root and the redistribution
back out -- and lets the density matrix be built where its
inputs already are. It does not remove file reading, and in the
single-k-point gamma build there is no eigenvector re-read to
remove in the first place: those wave functions stay resident
in memory from the solve. The reads discussed above are of the
stored INTEGRALS, which the eigensolver never touches. The two
questions are independent and both must be answered.

Finally, the measurement this section was waiting on has been
taken (2026-08-23; PSEUDOCODE 30, PERFORMANCE "Valence density
split and thread sweep"), and it makes these paragraphs
FIRST-order rather than second. On the large one-k-point cell
the building half does dominate today -- 128 s of a 161 s call
-- but it does so as a bandwidth-bound level-2 loop that 9.6's
candidate (i) turns into a level-3 one, after which the 30.5 s
of reads is the largest thing left in the stage. On the
4-k-point medium cell the reads are 79 % of the call before
anything is done, because the routine re-reads every dataset
per k-point. So the read-once cache is adopted (9.6, closing
paragraph), and the only question still open here is PF8's:
whether the cache's dealt form divides decompression work or
disk time.

**Built 2026-08-29: the serial cache, valence consumer only.**
Under a time constraint the cheap, low-risk half of the two
directions above is taken first -- the read-once cache in its
SERIAL, root-only form, serving the ONE consumer in
`makeValenceRho` (region I of PSEUDOCODE 30), not yet the shared
cache that would also serve 9.6's H assembly. The dealt fill is
deferred for a concrete seam reason read from the code today:
the worker ranks do not hold the integral HDF5 handles at all.
`initHDF5_SCF` -- which opens the SCF file and resolves
`atomPotOverlap_did` and its siblings -- runs under
`if (mpiRank == 0)`, and a worker's handle arrays are left
unallocated by design (imago.F90 notes the worker "passes its
unallocated handle"). So a worker cannot read a dataset today;
the dealt fill first needs the suspend / all-ranks-open-READ-
ONLY / resume protocol this section already names, which is its
own increment with its own file-lock risk. The serial cache
needs none of that: root already holds every handle, so it
reads each dataset once on the first iteration and copies it
from memory on every iteration after, and region I falls to a
memory copy. It is a NODE-SCALE interim -- one full copy of the
integrals resident on root, about 13 GB at a thousand atoms and
22 GB on the 1296-atom cell -- and it does NOT address the
>10,000-atom memory wall, where the integrals, like every other
`valeDim^2` matrix, must instead live distributed (9.4). A size
guard keeps it from being taken when that copy would not fit.
PSEUDOCODE 37 carries the mechanics and the seam inventory.

### 9.8 Open Design Questions

- ~~**Distributed eigensolver backend.**~~ **DECIDED
  2026-08-18: ELPA** (ARCHITECTURE 6.6; toolchain built and
  the API handshake verified on the cluster). ScaLAPACK
  remains beneath it for layout utilities, not as the
  solver.
- **Device-placement expression in Fortran.** How the per-
  kernel CPU/GPU boundary (VISION Principle 14) is expressed
  -- OpenACC, OpenMP target, CUDA Fortran, or a library
  boundary such as ELPA -- is open and will likely differ
  per kernel. Which kernels are worth placing, and in what
  order, is assessed in `dev/PERFORMANCE.md` ("GPU
  prospects", 2026-11-04): the solve through ELPA's library
  boundary first, then a single prototyped three-centre
  kernel to decide the rest.
- **Parallel-HDF5 chunk/block strategy.** PARTLY ANSWERED
  2026-08-23 by reading the layout (9.7): every packed matrix
  is a single compressed chunk at every size we run, which
  forecloses sub-matrix collective READS until the chunking
  changes and means 9.5's per-term writes are already
  chunk-aligned. What remains open is the direction 9.7's
  reading points to -- whole-dataset deals and a read-once
  in-memory cache of the constant integrals, serving the
  assembly and the valence density together -- and the
  mechanism question underneath it, whether the read cost is
  DEFLATE inflation or the storage, which the measured volumes
  leave genuinely open and TODO PF8 settles.
- **Implementation order** -- SETTLED 2026-08-18 by the
  measurement (ARCHITECTURE 6.8): term distribution (9.5),
  then the eigensolver boundary (9.6), then valence charge
  density on the solve's distribution, then grid work (9.2)
  last. RE-ORDERED 2026-08-22, again by measurement: with the
  term stage dealt and the solve under ELPA, the once-per-run
  ELECTROSTATIC SETUP is the remaining serial ceiling (12050 s
  at 1296 atoms, k-independent, both variants) and exceeds the
  post-ELPA solve -- so its distribution (the 9.2 pattern on
  its site loops) comes NEXT, ahead of the valence density and
  of the cheap solve refinements (root's per-iteration
  assembly cached in memory; the constant overlap's Cholesky
  reused), which follow it; the grid work in the per-iteration
  SCF potential loop stays last. RE-ORDERED A THIRD TIME
  2026-08-23, by the valence split measurement (9.6, 9.7):
  the two remaining root-serial stages -- the valence density
  and the once-per-run two-centre integrals (overlap, kinetic,
  nuclear) -- become the ceiling as soon as the rank count
  rises, so they come next, and the valence step is taken in
  the order 9.6 now gives: (1) the rank-k recast of the
  density-matrix build, serial; (2) the read-once integral
  cache serving both the assembly and the valence density,
  root-held first and dealt by dataset once PF8 says which
  cost it divides; then (3) the two-centre integral stages by
  atom pair. The k-point deal of the valence build (PSEUDOCODE
  29) is deferred behind (1) and (2); the state axis is last,
  if ever. PF7's toolchain pin precedes any new baseline. The
  validation gate between
  stages is unchanged: each stage must reproduce the serial
  benchmark results (energies to print precision, HDF5 content
  by h5diff under the measured criteria of 9.5) before the
  next begins, and replicate-and-broadcast forms are never
  counted as progress. Step (3), the two-centre stages by
  atom pair, is designed in 9.9 (2026-08-25), which also
  brings the post-SCF integral stages -- root-serial in their
  entirety today -- under the same deal.

### 9.9 The Atom-Pair Loop Family: One Deal for Every Two-Centre Stage

**What the family is.** Seven integral stages share one loop
shape, written seven times in `integrals.F90`: an outer loop
over atom sites `i`, an inner loop over sites `j >= i`, a
negligibility test on the pair's separation against the
alpha-distance table (most distant pairs cycle at once), a
sum over the real-space lattice cells within the pair's
reach, and at the end of the pair a call to `saveCurrentPair`
that adds the pair's block into three FULL in-memory
matrices: valence-valence, core-valence and core-core, one
per k-point, complex in the general build and real in the
Gamma build. After the last pair the stage's `ortho` routine
core-orthogonalizes those matrices, packs them, writes one
dataset per k-point and sets the stage's completion
attribute. The seven are, on the SCF setup path,
`gaussOverlapOL` (overlap), `gaussOverlapKE` (kinetic),
`gaussOverlapMV` (mass velocity, relativistic runs only) and
`gaussOverlapNP` (nuclear potential); and on the post-SCF
path, `gaussOverlapOL` again, `gaussOverlapHamPSCF` and the
property integrals `gaussOverlapDM`, `gaussOverlapMM` and
`gaussKOverlap` (`integrals3Terms.F90`, same shape). The
three-centre term stage (9.5) is the one integral loop NOT in
this family: its outermost axis is the potential term, and it
is already dealt on that axis.

**Why one design serves them all, and why now.** Two facts
from the code and one from the measurements. First, the
accumulators are private per pair: `saveCurrentPair` writes
the pair's block into rows and columns owned by that pair
alone, so any partition of the PAIRS across ranks produces
partial matrices whose SUM is the serial matrix, exactly --
the same arithmetic in the same order within each pair, and
only the order in which pairs are added differs. Second, the
work after the loop (`ortho` and the write) needs the WHOLE
matrix and the HDF5 handles, both of which live on root. So
the natural first form is the one 9.2 gave the electrostatic
setup and PA5a proved: deal the loop's index range, let every
rank run the EXISTING loop body over its share into its own
private accumulators, `reduceSumMPI` the accumulators onto
root, and let root finish the stage as today. Third, the
measurement: these stages are "a few percent" of an SCF run
on the medium decks (overlap 3.6 s, kinetic 3.4 s, nuclear
20.9 s of 660 s on `sio2_243_med_g`) and scale as the pair
count, N-squared, so they grow into the root-serial ceiling
at the large size exactly as 9.8's third re-ordering says --
but the reason to design them NOW is the post-SCF path. There
the same loop shape carries the ENTIRE Hamiltonian:
`gaussOverlapHamPSCF` folds every potential term into the
pair loop (a loop over all `numPotSites` inside every pair,
for every spin), because the post-SCF program needs one
Hamiltonian at the converged potential rather than `potDim`
term matrices to be recombined per iteration. That stage has
no term axis to deal, it is the whole cost of a band-structure
or optical run's setup, and today it is root-serial with the
workers parked at the certificate barrier. A pair deal is the
only decomposition it admits, and the one design covers the
SCF stages as a by-product. DECIDED 2026-08-25: this
increment codes the SCF-path stages only; the post-SCF path
needs a run-shape change (below) and is taken as its own
later step, using the same deal.

**Seam inventory (read from `imago.F90` and `integrals.F90`
at `658af0e`).**

- The loop's inputs are all replicated setup state, alive on
  every rank when the stage runs: `numAtomSites`, the site and
  type tables (`O_AtomicSites`, `O_AtomicTypes`), the basis
  (`initializeAtomSite` copies a site's alphas and basis
  functions from `O_Basis`), the lattice (`O_Lattice`'s cell
  lists and `findLatticeVector`), the alpha-distance tables
  (`makeAlphaDist`, `makeAlphaNucDist`, `makeAlphaPotDist`;
  on the SCF path these are called OUTSIDE root's guard, so
  every rank already holds them), and for the Hamiltonian
  stage the converged potential coefficients (`initPotCoeffs`,
  read from file by root today) and the potential site tables.
- The accumulators. On the SCF path `allocateIntegralsSCF`
  (`valeVale(valeDim,valeDim,numKPoints)`,
  `coreValeOL(coreDim,valeDim,numKPoints)`,
  `coreCore(coreDim,coreDim,numKPoints)`, complex; the Gamma
  forms real and two-dimensional) is called on EVERY rank
  (`imago.F90:389`, outside the guard), so the workers already
  own zeroed copies. On the post-SCF path `intgPSCF` runs on
  root only (`imago.F90:108`), so `allocateIntegralsPSCF`,
  `reallocateIntegralsPSCF` (which swaps the overlap
  accumulators for the spin-resolved Hamiltonian ones,
  `valeValeHam(valeDim,valeDim,numKPoints,spin)`) and the
  `3Terms` allocations exist on root alone -- the run-shape
  change below moves them to every rank. Memory per rank is
  the accumulators' size, the same the serial program already
  needs on root: 2.5 GB for the complex valence block of the
  1296-atom deck at one k-point, times `numKPoints` on
  multi-k decks, times `spin` for the Hamiltonian. The deal
  does not reduce memory; that is 9.4's later job.
- The outputs. Each stage's `ortho` consumes the reduced
  accumulators on root and writes through handles root holds
  from `initHDF5_SCF` / `initHDF5_PSCF`; the completion
  attribute it sets is the restart gate, read at the stage's
  entry. Both stay root-only and unchanged.
- One cross-stage coupling, already handled: after the SCF
  overlap stage root broadcasts `coreValeOL` (PSEUDOCODE 25.1)
  because the term stage's `ortho` on the workers needs it. It
  keeps working -- root broadcasts the REDUCED matrix -- and
  the post-SCF path acquires the same need: the post-SCF
  `ortho` routines run on root, so no new broadcast there.
- `mpi.F90`: `reduceSumMPI` is a real rank-1/rank-2 generic
  today. The family needs complex rank-3 and rank-4 instances
  (`valeVale`, `valeValeHam`) and real rank-2/rank-3 ones for
  the Gamma build -- the same `MPI_IN_PLACE` sum onto root,
  new specific procedures under the existing generic name.
- Dispatch. On the SCF path no control message is needed:
  the two-centre stages run BEFORE the term stage, where the
  workers are still executing `setupSCF` in lockstep, so
  every rank simply calls the stage routine as it calls the
  term stage. On the post-SCF path the workers are at the
  certificate barrier; the run shape below brings them into
  `intgPSCF` instead.

**The deal.** The unit is the PAIR, indexed in the packed
upper-triangular order the loop already walks (`i` outer,
`j >= i` inner; `numAtomSites (numAtomSites + 1) / 2` pairs).
`loadBalMPI` over that count gives each rank a contiguous
range of packed pair indices, which the loop converts to its
`(i, j)` bounds (first and last pair of the range; the rows
between are whole). Contiguity is chosen over a snake for a
reason the PA1 row measurement supplies: the cost of an outer
row `i`, summed over its pairs, has max/mean about 2 and is
FLAT in the row index (the negligibility cutoff, not the
shrinking triangular row length, decides how many pairs do
work), so a contiguous split of the packed index -- which
gives every rank about the same NUMBER of pairs -- balances
within that factor, and the per-rank loop seconds the stage
logs (as PA3 and PA5a log theirs) are what confirm it. If the
logged imbalance ever exceeds the row measurement's factor,
a snake over rows is the recorded refinement; it costs one
index map and nothing else.

**The flow, per stage, on every rank.**

```
root: read the completion attribute (as today); if done,
      skip the stage -- on the SCF path every rank must take
      the same branch, so root broadcasts the verdict
all ranks:
   loadBalMPI (numPairs) -> my [firstPair, lastPair]
   zero my accumulators
   run the EXISTING pair-loop body over my range
         -- same negligibility test, same lattice sum, same
         -- saveCurrentPair; only the outer bounds change
   record my loop seconds
reduceSumMPI each accumulator onto root
gather the per-rank loop seconds; root logs one line
root: ortho, pack, write, set the attribute -- as today
```

The one-rank run and the serial build take today's path with
one difference: the pair loop is entered through the range
bounds, which at width one are `(1, numPairs)` -- the identity
deal, and `reduceSumMPI` is the identity. Within a rank the
pairs are added in the serial order; across ranks the reduce
adds the partial matrices in rank order. So a one-rank file
is BIT-IDENTICAL to serial, and a multi-rank file agrees with
it at the floating-point reassociation floor of the pair sum
-- the same floor class as PA5a's, measured by
`h5maxdiff.py` and recorded, not chosen.

**Run shape on the post-SCF path (ARCHITECTURE 6.5) --
DEFERRED to its own step.** Today `intgPSCF` and everything
after it is root's alone. When the post-SCF step is taken,
the integral stages inside it -- the overlap, the
Hamiltonian, and the property integrals -- become the
post-SCF path's distributed region: every rank enters
`intgPSCF`, runs the replicated setup it contains
(`parseInput` on the post-SCF input, `makeAlphaDist` and its
siblings, the allocations, `initPotCoeffs`), takes its share
of every pair loop, and reduces; root alone opens the
post-SCF HDF5 file (`initHDF5_PSCF`), runs the `ortho`
routines, and writes. After the last integral stage the
workers leave `intgPSCF` and, exactly as after the SCF term
stage, go to the solve server: `bandPSCF`'s solves are the
k-point deal of 9.6 already (PSEUDOCODE 26 serves both entry
points), so a band-structure run gains the dealt setup AND
the dealt solves from the same run shape. The DOS, bond and
optical post-processing stay root-serial; they are the
family after that. The SCF-path increment is shaped so this
step adds the run shape and nothing else: the dealt loop is
written once, inside each stage routine, and the post-SCF
stages call it exactly as the SCF stages do.

**What this is not, and how long it lasts (DECIDED
2026-08-25).** It is not 9.4. Strategy 3 of 9.4 -- each rank
computing the pairs its block-cyclic blocks need and keeping
only those elements -- produces the matrix already
DISTRIBUTED for a distributed solve and never assembles it
anywhere. The deal here keeps a FULL copy of every
accumulator on EVERY rank: each rank fills only its pairs'
blocks, and the copies are summed onto root, so total memory
is the serial program's times the rank count -- 8 x 2.5 GB
at eight ranks on the 1296-atom complex deck, a fifth of a
node. It buys the stage's wall time, not its memory. The
programmer accepted that for the cells run TODAY and no
longer: the stated destination is cells of 10,000 atoms and
more, where ARCHITECTURE 6.9's arithmetic puts one full
matrix at 75 GB real and twice that complex -- impossible per
rank, and possible at all only if nothing is ever assembled
whole. So the full-copy form is a STEPPING STONE with a
known expiry, and it is built to be replaced cheaply: the
pair partition (`loadBalMPI` over the packed pair index and
the `(i, j)` bounds it yields), the per-rank walk of the
existing loop body, and the per-rank timing all carry over
unchanged into 9.4's form; what changes there is only WHERE
a pair's block lands (`saveCurrentPair` writing into the
rank's own block-cyclic tiles instead of a private full
copy, with the edge pairs computed redundantly as 9.4
prescribes) and the combine (none -- the matrix is already
where the solve wants it, and `ortho` and the write become
distributed operations of their own). The reduction this
form costs -- one sum of the accumulators per stage, 2.5 GB
at the largest current deck, seconds on a node -- is stamped
per rank so that its growth with cell size is on record when
the expiry is called.

**The k-overlap as a member of the family (recorded
2026-11-28; nothing here is coded).** `gaussKOverlap` is
listed above with the property integrals, and since the
polarization work of Section 15 it differs from its siblings
in four ways that a deal must respect. Its matrix is not
Hermitian, so it has FOUR accumulators, not three: the
valence-core block `valeCoreKO` is independent of the
core-valence block (15.7). Each accumulator carries all three
reciprocal axes as well as every k-point. A pair is stored
by `saveKOverlapPair`, and a pair of two different atoms
also stores its partner, the same atoms in the opposite
order, built from the same integrals (15.6 form B). And the
stage finishes in `orthoKOverlap`, which reads the
core-valence overlap of TWO k-points for each matrix and
writes full matrices, not packed triangles.

None of that breaks the property the deal rests on. An
unordered pair still writes only blocks that belong to it --
its own and its partner's -- so any partition of the pairs
across ranks gives partial accumulators whose sum is the
serial result, and the flow above applies with four reduces
in place of three.

What it changes is the cost of that flow. The deal above
keeps a full copy of every accumulator on every rank. For
this stage one copy is 48 bytes times the square of (valence
plus core dimension) times the number of k-points (15.12),
already recorded as the stage's known limit on one rank
(ARCHITECTURE 14.6); a pair deal multiplies it by the rank
count and adds a reduce of the same size. The k-overlap
therefore has a second possible deal that its siblings do
not need, and the two are set side by side:

```
                     deal the atom pairs   deal the k-points
integrals            divided by ranks      repeated on every rank
phase factors,       divided by ranks      divided by ranks
  storing, projection
memory, all ranks    serial times ranks    serial
combine              one reduce of the     none: each rank holds
                       full accumulators     finished matrices of
                                             its own k-points
what root receives   the accumulators,     one finished valeDim
                       then projects and     square matrix per
                       writes                k-point and axis
```

Dealing the k-points works because nothing in a matrix filed
under one k-point depends on another k-point's accumulators:
the lattice sum for k uses the phase factors of k and of its
predecessor, both replicated, and the projection uses two
slabs of `coreValeOL`, which every rank can hold. Its cost is
that the primitive integrals, which do not depend on the
k-point at all, are computed once per rank.

Which is better depends on the kind of run. The serial
measurement (Section 15's decks) shows the stage dominated by
the integrals on larger cells with few k-points, where the
half-pair form gained a factor of 1.5, and by the per-k-point
phase work on small cells with dense meshes, where it gained
nothing. A pair deal is the better use of ranks in the first
regime and is affordable there, because few k-points means
small accumulators. In the second regime the accumulators are
what is large, and a k-point deal divides the work that
dominates without multiplying the memory. NOT DECIDED: the
choice waits on which regime polarization runs are expected
to be limited by, and it may be that the stage should offer
both.

**Order of work for the polarization run (recorded
2026-11-28).** Measured serially on four decks, the two
stages specific to the polarization are a small part of the
run: the k-overlap integrals a few percent, the polarization
stage 0.3 to 0.6 percent. The post-SCF Hamiltonian integrals
are up to 31 percent, and the rest is the SCF. So:

1. The post-SCF run shape deferred above comes first. It is
   not specific to the polarization, it is what a `-mtop` run
   gains most from, and without it no worker is present on
   the post-SCF path to deal anything to. The SCF entry point
   (`-scfmtop`) is the route that is parallel today, its
   property integrals excepted: they run on root after the
   term stage (`imago.F90`, the guarded block that calls
   `gaussOverlapDM`, `gaussOverlapMM` and `gaussKOverlap`).
2. The k-overlap joins the family after that, by whichever
   of the two deals above is chosen.
3. The polarization stage itself is left serial until 9.10's
   mechanism for workers to read eigenvectors and integral
   matrices exists, and then takes its strings as the unit:
   the strings of a direction are independent, equal in
   length, and each needs only its own k-points' data. It is
   not a member of 9.10's family as that family is defined,
   because it couples each k-point to its neighbour on the
   string, but it has the same read pattern and should use
   the same reader.

These percentages were measured on one core. No multi-rank
polarization run has been made.

**Acceptance (carried into the PSEUDOCODE section).** Serial
and one-rank bit-identical to the pre-change serial binary on
the small pair and `sio2_243_med_g`; multi-rank files clean
against the same-build one-rank file at the measured floor,
energies and iteration traces digit-identical; every stage's
per-rank loop seconds and reduce seconds logged and the stage
stamp falling with rank count. The post-SCF step, when taken,
adds its own: a band-structure run (`-sybd`) and an optical
run (`-optc`) at np 1 and np 4 producing digit-identical
spectra against the serial run -- the first parallel post-SCF
result this project will have.

### 9.10 The Post-SCF Analysis Family: PDOS First

**What the family is.** After the eigenpairs exist, imago's
analysis programs -- the density of states (`dos.F90`), the
bond order and effective charge (`bond.F90`, `bond3C.F90`),
the optical properties (`optc.F90`, `optcSpectra.F90`), the
dipole moments (`dimo.F90`) and the field (`field.F90`) --
all have one shape: for every spin and every k-point, read
that k-point's eigenvectors and one or more integral matrices
from the file root holds, contract them state by state, and
add the result into accumulators that are plain sums over
k-points and over states. Nothing is carried from one k-point
or one state to the next. They run on root alone today, on
both entry points (`dos(1)` after `mainSCF`, `imago.F90:63`;
`dos(0)` in the post-SCF block, `:113`), while the workers
wait. This subsection designs their parallel form on the
PDOS, the member the programmer chose first (2026-08-26),
and names what the other members inherit from it. It is
written to scale on BOTH axes the programmer asked for:
many k-points at moderate basis size, and one k-point at the
basis sizes of 6.9's target cells.

**The PDOS as it exists (seam inventory, read from
`dos.F90`, `secularEqn.F90`, `populate.F90` and `imago.F90`
at `6367aaa`).** `dos(inSCF)` (`imago.F90:1134`) opens the
output units 60/70/80 (61/71/81 for spin two) with
`status='new'`, calls `populateStates`, shifts the
eigenvalues by `occupiedEnergy`, and calls
`computeTDOS_LAT` (tetrahedron path, eigenvalues only) and
`computeDOS(inSCF)`. Inside `computeDOS`, per spin `h` and
per k-point `i`, three steps:

1. READ: `readDataSCF(h, i, numStates, 1)` or
   `readDataPSCF(...)` (`secularEqn.F90:1462/1606`) reads the
   packed overlap from `atomOverlap_did(i)` (or the post-SCF
   sibling), unpacks it into `valeValeOL(valeDim, valeDim)`,
   and reads the eigenvectors of that k-point and spin from
   `eigenVectors_did(:, i, h)` into
   `valeVale(:, :numStates, h)`. Root's handles; root's
   memory.
2. PROJECT: for every state `j` and every basis function
   `mu`, the Mulliken weight `P(mu, j) = Re[ conj(C(mu, j))
   * sum_nu S(nu, mu) C(nu, j) ]` (`dos.F90:700-729`),
   formed as an explicit `valeDim`-long `sum` per `(j, mu)`
   pair with a temporary vector rebuilt each time:
   `numStates * valeDim^2` multiply-adds as strided intrinsic
   sums, no BLAS. The weight is binned by `pdosIndex(mu)`
   into `pdosAccum` (one entry per channel: type-orbital,
   atom, atom-orbital or atom-orbital-m by `detailCodePDOS`),
   and feeds `electronNumber(l, k)` and
   `localizationIndex(j)`. The tetrahedron path
   (`computeProjections_LAT`, `:1623`) computes the same
   weight and stores it in `projArr(channel, j, i)` instead.
3. BROADEN or INTEGRATE: the Gaussian path adds
   `pdosAccum * exp(...)` into `pdosComplete(channel,
   energyPoint)` over the window where the exponent is under
   50 (`:733-767`); the tetrahedron path sweeps (state,
   tetrahedron, energy point) over `projArr` with Bloechl
   corner weights (`integratePDOS_LAT`, `:1831`). Then the
   symmetrizations (1.7, PSEUDOCODE 23), the electron-count
   normalization and the writes -- cheap and root's.

Who holds what, and when:

- `energyEigenValues(numStates, numKPoints, spin)`: a module
  array of `O_SecularEquation`, allocated on ROOT ONLY
  (`secularEqn.F90:135` SCF, `:825` post-SCF); root receives
  every dealt k-point's eigenvalues from its owner
  (`:444`, PSEUDOCODE 26.3), so after the last solve root
  holds them all and no worker holds any. Shifted in place by
  `shiftEnergyEigenValues` (`:1295`). Small (numStates times
  k-points times spin doubles): a broadcast.
- `occupiedEnergy` and `electronPopulation(numStates *
  numKPoints * spin)`: produced by `populateStates` on root
  from the eigenvalues (`populate.F90:163/276`); the second
  is read by `computeDOS` only for the electron-count
  normalization. Root computes them as today and broadcasts
  the scalar and the vector.
- `kPointWeight`, `numKPoints`, `kPointIntgCode`, the
  tetrahedron tables, `numPointOps`, `symmetrizeLATPartials`
  (`O_KPoints`); `atomSites`, `atomTypes`, `valeDim`,
  `numAtomSites` (`O_AtomicSites`, `O_AtomicTypes`); the
  input settings `numStates`, `sigmaDOS`, `eminDOS`,
  `emaxDOS`, `deltaDOS`, `detailCodePDOS` (`O_Input`): all
  set by `parseInput` and the setup that follows it. On the
  SCF path `parseInput(1)` (`imago.F90:295`) and the setup
  through `makeAlphaNucDist` run on EVERY rank, before root's
  guard at `:374`, so the workers hold them. On the post-SCF
  path `parseInput(0)` is called INSIDE `intgPSCF`
  (`:817`), which is root's alone today -- the workers hold
  nothing of the post-SCF input until the run-shape step of
  9.9 brings them into `intgPSCF`. That settles the order:
  the SCF-path entry (`dos(1)`) is the first increment, and
  the post-SCF entry follows 9.9's run-shape step, exactly
  as the two-centre stages were ordered.
- `invAtomPerm` and `channelPermTable`: the first is built
  by the symmetry setup (every run but SYBD, 2.6), the
  second from it inside `computeDOS`; whether the first is
  built on every rank is to be VERIFIED at PSEUDOCODE time
  (it is consumed only by root's symmetrization, so a worker
  without it is harmless as long as the guard
  `allocated(invAtomPerm)` at `dos.F90:489` is evaluated on
  root and the verdict broadcast, not evaluated per rank).
- The channel bookkeeping (`cumulNumDOS`, `pdosIndex`,
  `numAtomStates`, `cumulDOSTotal`, `energyScale`): computed
  in `computeDOS` from replicated data; every rank computes
  its own identical copy.
- The file handles (`eigenVectors_did`, `atomOverlap_did`
  and their post-SCF siblings) and the output units: root's
  alone, as in 9.9.
- The accumulators: `pdosComplete(cumulDOSTotal,
  numEnergyPoints)`, `electronNumber(maxNumValeStates,
  numAtomSites)`, `localizationIndex(numStates)` -- all
  additive over k-points and states; `projArr(cumulDOSTotal,
  numStates, numKPoints)` on the tetrahedron path, each
  `(state, k-point)` column written by exactly one
  contribution.

**Where the time is (arithmetic, not yet measured -- the
baseline is step (a) below).** On `sio2_1296_large_g`,
`valeDim = 12528` and `numStates = 5184`: step 2 is 1.6 x
10^12 real multiply-adds per spin per k-point. Written as it
is, each `(j, mu)` pair streams three `valeDim`-long vectors,
about 20 TB of memory traffic per spin per k-point -- tens of
minutes at Gamma and twice that in the complex build, on one
core, memory-bound. Step 3 is of order 10^10 operations and
step 1 is one k-point's read. So the PDOS on a large cell is
the projection, and the projection is a matrix product in
disguise.

**Step 0 -- the serial recast, before any deal (the
PSEUDOCODE 31 lesson).** `T = S C` is ONE `zgemm` / `dgemm`
per k-point (`valeDim x valeDim` times `valeDim x numStates`;
`T` is a new `valeDim x numStates` workspace, 1 GB complex on
the large deck), and the weight is then element-wise,
`P(mu, j) = Re( conj(C(mu, j)) T(mu, j) )`: the same flop
count at BLAS-3 speed -- tens of seconds on one core, seconds
on eight threads. The same MATRIX-PRODUCT SHAPE is the core
of every family member, but their contractions differ, so
each is written in the form its own contraction needs rather
than as one literal routine. The `T = S C` form here is
written ONCE as a shared "project the states onto the basis"
routine (`projectStatesOntoBasis`) that PDOS calls, and that
any later member whose product is `S C` may reuse. Bond order
and the effective charge instead form the occupation-weighted
density matrix `D_w = C C^H` with one `zherk` / `dsyrk` per
Bloechl sign group and read the Mulliken populations off
`Re[D_w o conj(S)]` (PSEUDOCODE 38); the optical transitions
form `conjWaveMomSum = P_c^T conj(C_fin)`, the momentum matrix
against the final-state block, in their own producer
(PSEUDOCODE 39). Each is a BLAS-3 recast of the same
memory-bound loop, but only PDOS routes through the shared
routine. The recast changes the arithmetic, so it carries a
floating-point floor against today's output; that floor is
measured and recorded on its own (the 31.8 pattern) before
the deal is layered on top, so that each effect is cited
independently.

**Step 1 -- the deal, chosen by 9.6's rule.** Two axes, both
exact partitions of the sums:

- MANY K-POINTS (`numKPoints * spin >= mpiSize`): deal whole
  k-points, `loadBalMPI` over the k-point index (or 9.6's
  round deal, which is the same partition with restart
  bookkeeping the analysis does not need). A rank needs `S_k`
  and `C_k` for its own k-points and nothing else. Root reads
  each k-point's packed `S` and `C` from the file exactly as
  today and SHIPS them to the owner -- 9.6's dispatch:
  matrices move, file access does not. Total traffic is the
  file volume once.
- FEW K-POINTS (`numKPoints * spin < mpiSize`): deal STATES,
  in contiguous column blocks of `C_k`, within every k-point,
  all ranks in lockstep over k-points. Root reads `S_k` and
  `C_k`, broadcasts the packed `S_k`, and scatters each rank
  its block of columns (contiguous in column-major storage:
  one `MPI_Scatterv`). Each rank computes `T_r = S C_r` for
  its columns and everything downstream for its states.

The state axis is the right second axis for three reasons.
The broadening is per state, so a rank that owns states owns
everything after the projection for them: its `pdosAccum`,
its slice of `localizationIndex`, its contribution to
`pdosComplete` and `electronNumber`. On the tetrahedron path
it owns `projArr(:, its states, k)` outright. And it is the
axis 9.6 already named for the valence density, so one
vocabulary and one partition helper serve both. The rule is
9.6's because the reason is 9.6's: with plentiful k-points a
k-point deal ships every matrix once, while a state deal
would broadcast every `S_k` to every rank and synchronize per
k-point -- cost that exceeds the work when the matrices are
small; with one k-point the state deal is the ONLY axis with
width.

**Step 2 -- the combine.** Every rank accumulates into
private copies of `pdosComplete`, `electronNumber` and
`localizationIndex`, one `reduceSumMPI` of each onto root
after the k-point loop (per spin), and root then normalizes,
symmetrizes and writes exactly as today. `pdosComplete` is
the largest: `cumulDOSTotal x numEnergyPoints` doubles,
hundreds of megabytes at the finest detail codes on the
large deck, seconds to reduce. On the tetrahedron path
`projArr` is gathered onto root by slab (k-point slabs under
the k-point deal, state slabs under the state deal -- each
element written by exactly one rank, so the gather is
exact), and the tetrahedron sweep runs on root first; it is
per-state independent too, so it can be dealt on the state
axis later if a stamp ever shows it.

**Step 3 -- the run shape (DECIDED 2026-08-26: every rank
calls the analysis routines in lockstep).** The analysis
does not sit behind a server the way the solves do. Root
shuts the solve servers as soon as the last solve is done --
directly after `mainSCF` on the SCF path (the shutdown loop
at `imago.F90:86-89` moves up), and after `bandPSCF` on the
post-SCF path -- and then EVERY rank runs the same
`if (doDOS...) call dos(...)` sequence, workers included,
the way every rank runs the two-centre stages in PSEUDOCODE
32: no control message, the routine itself is the dispatch.
Inside, root does the file reads and the writes and
broadcasts the small things the workers lack (the shifted
eigenvalues, `occupiedEnergy`, `electronPopulation`, the
`invAtomPerm` verdict); the progress dots and the
diagnostics on unit 20 stay root's. `cleanUpSCF` and
`closeHDF5_SCF` remain root's, after the family. A worker
that reaches an analysis routine whose flag is off skips it
with root, because the flags come from the replicated input.
This is the shape 9.9 deferred for `intgPSCF`, and the
post-SCF analysis entry is sequenced BEHIND that step (the
input seam above); the SCF-path entry needs nothing but the
moved shutdown.

**Memory and expiry, stated as 9.9 states them.** Under the
state deal every rank holds the full `S_k` (1.26 GB real,
2.5 GB complex at 1296 atoms) plus its block of `C_k` and
its `T_r`: the same full-copy stepping stone the programmer
accepted for the two-centre stages, with the same expiry. At
10,000 atoms `S` is 75 GB real and 150 GB complex (6.9) and
cannot be held per rank; the destination is `T = S C` as a
PBLAS product on the block-cyclic layout of 9.3, with `C`
arriving from ELPA already distributed and never assembled
whole, and the weights formed on the tiles each rank owns.
The state partition, the per-rank accumulate-and-reduce and
the per-rank timing carry over unchanged; only where `S`
lives and what multiplies it change.

**Exactness.** One rank equals the serial build bit for bit
(identity deal, reduce a no-op or a sum of one term). Across
ranks the reduce reassociates a sum over k-points or over
states, so the multi-rank result carries a floating-point
floor -- PA5a's situation, not PSEUDOCODE 32's zero floor,
because every accumulator element here is a genuine sum over
many contributions. The tetrahedron path's `projArr` gather
IS exact, and its integration then runs on root in the
serial order, so its PDOS is bit-identical across rank
counts up to the `electronNumber` and `localizationIndex`
reductions. Acceptance: electron counts and integrated areas
to print precision, the spectra at a measured and recorded
tolerance against the serial run, and the `DOS` stage stamp
falling with rank count on both regimes.

**Order of work.** (a) A measured baseline: `-dos` runs with
the stage stamp on `sio2_243_med_g`, `knbo3_333_med_c` and
`sio2_1296_large_g`, both PDOS paths where the deck allows,
so the recast has a number to beat and the "where the time
is" paragraph above becomes a record rather than an estimate.
(b) The serial GEMM recast, its own PSEUDOCODE section and
floor measurement. (c) The moved shutdown and the two-axis
deal on the SCF-path entry, its own PSEUDOCODE section with
the inventory above re-verified. (d) The post-SCF entry, once
9.9's run-shape step exists. (e) Bond order and optical on
the shared projection routine and the same deal: one kernel,
one deal, one run shape for the family.

**Found in the reading, outside this design (to be checked
before (b) touches the code).** `readDataSCF` and
`readDataPSCF` read the eigenvectors into slab `h` of
`valeVale(:, :, h)` (`secularEqn.F90:1590`, `:1735`), but
`computeDOS` allocates ONE slab for the post-SCF case
(`dos.F90:319`, `valeVale(valeDim, numStates, 1)`) and reads
slab 1 for every spin (`:702`). For spin two that is an
out-of-bounds write on the post-SCF path and, on the SCF
path (where `secularEqnSCF` allocated `spin` slabs), a
spin-down PDOS broadened over spin-down eigenvalues but
projected with SPIN-UP eigenvectors. `bond.F90:154`,
`bond3C.F90:157` and `optc.F90:931` allocate the same single
slab. Not run to confirm; recorded here so it is not lost.

### 9.11 The Stage Timing Report

**What it is for.** A reader of a parallel run's log has three
questions about every stage: where did the time go, was the
work evenly dealt, and would more ranks shorten it. The report
answers those in words and a handful of numbers. Timing output
that has to be decoded is not read, and timing that is not read
changes no decision -- so the form of the report is part of its
purpose, not a finish applied afterward.

**The model.** A *stage* is one operation of `O_TimeStamps`
(the overlap integrals, the electrostatic matrices, ...): the
work between a start stamp and its end stamp. Inside a stage
the report distinguishes three kinds of time, all measured on
the wall clock:

- A **dealt phase**: work every rank does a share of at once
  (a pair loop, a reduce). Each rank times its own share, so
  the phase has one number per rank.
- A **rank-0-only phase**: work that only rank 0 does while
  the others wait or idle (orthogonalizing, packing, writing a
  matrix). One number.
- The **stage wall time** `W`: rank 0's clock from the start
  stamp to the end stamp. Rank 0 is the right clock because
  every stage ends with rank 0, and the stage stamps a user
  already reads are rank 0's.

**The quantities reported per stage.**

- For each dealt phase: the minimum, mean and maximum over
  ranks, and **max / mean** -- the balance figure. 1.0 is a
  perfect deal; 2.0 says the slowest rank took twice the
  average, and the phase ran at half the speed an even deal
  would give.
- For each rank-0-only phase: its seconds.
- **Not timed**: `W` minus rank 0's own seconds in every dealt
  phase, minus every rank-0-only phase. It is printed always.
  A small value certifies that the phases account for the
  stage; a large one says the stage holds work nobody put a
  clock on (or rank 0 waiting for slower ranks), which is
  itself a finding.
- **Serial share**: the rank-0-only seconds as a percentage of
  `W`. This is the part of the stage that adding ranks cannot
  shorten. It is deliberately the measured floor and not an
  Amdahl projection: the not-timed remainder is NOT counted as
  serial, because what it holds is unknown.

A phase may instead carry a **count** per rank (the number of
potential terms a rank was dealt, say). Counts are summarized
the same way and take no part in the time arithmetic.

**Three levels of detail,** governed by ARCHITECTURE 12:

1. The *stage summary*, written inside the stage's own banner
   just above its end stamp. Category `timing`, on by default.
2. The *per-rank table*, one row per rank, written with the
   summary. Category `ranktiming`, off by default.
3. The *end-of-run table*, one row per stage that ran, written
   once after all the work and before the method citations:
   how many times the stage ran, its total wall time, its share
   of the run, its serial share, and the worst balance figure
   seen. Category `timing`. This is the table a user reads to
   choose a rank count for the next run.

A stage with no recorded phases (most of them, today) writes no
summary and appears in the end-of-run table with its calls and
wall time alone. So the table is complete for the run from the
first day, and each stage gains its phase columns when someone
instruments it.

**What is deliberately not here.**

- No per-call history. A stage that runs every SCF iteration
  accumulates totals; the per-iteration spread stays in the
  stamps.
- No nesting. A stage timed inside another stage (none is,
  today) would be counted in both rows of the end-of-run
  table, and the "share of run" column would no longer sum to
  the run. The table's total row is therefore the run's own
  wall time, measured separately, never the column sum.
- No CPU time, only wall time: a rank blocked in a reduce is
  costing the user wall time, and that is what they are
  deciding about.

**Seam inventory (read at c663ac7).**

- `timeStampStart` / `timeStampEnd` (`timeStamps.f90`) -- the
  stage boundaries. Called by EVERY rank in the stages that
  all ranks run in lockstep (the two-centre and three-centre
  integral stages) and by rank 0 alone where the workers sit
  in the task server (the electrostatic stage). Their writes
  to unit 20 reach the log only on rank 0; a worker's unit 20
  is discarded (or is its own rank log). They keep no state
  today: each formats `date_and_time` and returns.
- The per-rank seconds -- each rank's own `system_clock`
  difference around its share, already taken at every site,
  and gathered onto rank 0 by `gatherTimesMPI` (`mpi.F90`),
  which is a collective call: every rank must make it, in the
  same order. Rank 0 allocates the receiving array.
- The sites that produce per-rank times today, and what each
  writes: `reducePairStage` (`integrals.F90`), used by the
  overlap, kinetic-energy, mass-velocity and nuclear-potential
  stages -- loop and reduce seconds, two raw lines; the
  three-centre stage `elecPotGaussOverlap` -- compute, lock
  wait, write seconds and a term count, a fixed-width table
  written AFTER its end stamp; `neutralAndNuclearQPot` and
  `residualQ` (`elecStat.f90`) -- loop seconds, one raw line
  each, both inside the single electrostatic stage.
- The rank-0-only work those stages do after the dealt part:
  `orthoOL` / `ortho` in the two-centre stages; the dataset
  writes in the electrostatic sub-stages. Nothing times these
  today.
- `mpiRank`, `mpiSize` (`O_MPI`) -- set at start-up; 0 and 1 in
  the serial build, where `gatherTimesMPI` copies rank 0's
  vector across.
- `isVerbose` (`O_Verboseness`) -- initialized in
  `parseCommandLine` before the first stamp, so it is valid at
  every point the report prints.
- The end of the run (`Imago` in `imago.F90`): after the last
  post-SCF call, `printMethodsBlock` writes the citations,
  then unit 20 is closed, then the barrier and the `fort.2`
  certificate. The end-of-run table must be written before
  the close (a write to the closed unit silently truncates
  the log) and is placed before the citations.
- Readers of the present lines: none. `dev/tools/timemap.py`
  reads only the `Date is` stamps, whose form is unchanged.

---

