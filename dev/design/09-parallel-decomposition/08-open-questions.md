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
  order, is assessed in `dev/campaigns/performance.md` ("GPU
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

