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

