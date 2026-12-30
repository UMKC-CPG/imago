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
Hubbard-U k-points stay on root as they do for the solve. A run
that asks for the force is dealt like any other: the force is a
stage after the cycle that forms the density matrices it needs
for itself (DESIGN 42.6, PSEUDOCODE 70.7), so nothing in
`makeValenceRho` consumes the unpacked density matrix.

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

