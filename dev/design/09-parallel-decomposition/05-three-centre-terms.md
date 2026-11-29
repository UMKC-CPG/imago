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

