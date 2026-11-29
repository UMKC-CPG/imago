## PERFORMANCE AND PARALLELIZATION

> Campaign ledger: `dev/campaigns/performance.md`.  ARCHITECTURE section 6
> was REWRITTEN from the 2026-08-18 measurement (6.5, 6.6, new
> 6.8): the three-centre potential integrals and the secular
> solve carry 72-86 % of a run, the grid work 1-3 %, and the
> programmer ruled to go straight for MPI + ELPA.  A3-A6 (the
> intra-node targets) stand but follow that work.  The parallel
> implementation tasks are PA1-PA5 below; PF1-PF4 are the
> measurement harness that produced the ruling.
>
> **Read `dev/campaigns/performance.md` first.**  It records the state of
> both campaigns, the tool inventory measured on this machine
> (notably: valgrind and gprof yes, `perf` NO), the benchmark
> deck set, the baselines and the time map.

- [x] PF1. Establish a profiling build and a benchmark deck set,
  and capture a baseline for BOTH variants.  Optimization
  without a fixed, versioned set of representative inputs
  measures noise, and improvement claims against no recorded
  baseline are unfalsifiable.  Needs a small deck (callgrind
  runs 20-50x slow, so it must finish in seconds), a medium one
  as the honest profile target, and a large one that hurts.
  `imagoG` and `imago` are different programs and need separate
  baselines.  See campaigns/performance.md Phase P0 and open question 2.
  **DONE 2026-08-18** (`9d7cdad`, `57eee98`): presets
  `gfortran-profile`/`gfortran-gprof`; six decks under
  `jobs/bench/` (BN small, KNbO3 135-atom and SiO2-243 medium,
  SiO2-1296 large, both variants); baselines for small and
  medium recorded with a sub-1 % noise floor; the large pair's
  numbers are added when they land.

- [x] PF2. Produce the coarse time map, at the level of the 34
  operations `O_TimeStamps` already names.  This is the cheapest
  possible answer to "where does the time go" and it is enough to
  TEST the two claims ARCHITECTURE 6.5 inherited from a sibling
  code base but never measured on imago: that the real-space grid
  loops in `elecStat` and `exchCorr` are "the cheap, proven win
  and the right first target", and that the secular solve is "the
  actual scaling wall".  If the grid loops turn out to be five
  percent of runtime then the right first target is the wrong
  first target, and that is worth knowing before any restructure.
  **First reading 2026-08-18** (`dev/tools/timemap.py`, `57eee98`):
  the grid loops ARE the five-percent case (1-3 % on the medium
  cells) and the solve is the scaling wall, but the three-centre
  integrals are the largest single stage; ARCHITECTURE 6.5 was
  reordered accordingly and 6.8 holds the table.
  **CLOSED 2026-08-20 with the large-pair reading**: at 1296
  atoms the solve is 62 % of the complex run at ONE k-point and
  37 % of the real run (solve complex/real ratio 3.27x, whole
  run 1.93x), and the once-per-run electrostatic setup (21 %/
  11 %) is the emerging serial Amdahl bound -- PA5's eventual
  case.  Table in ARCHITECTURE 6.8; record in campaigns/performance.md
  "Coarse time map".

- [ ] PF3. Decide whether `O_TimeStamps` becomes real accumulating
  timers.  Today it writes wall-clock start and end STRINGS for
  each operation: a progress indicator, not a profile.  It counts
  no calls and accumulates no cost.  Extending it is the only
  measurement option that survives into production runs and into
  a parallel code -- callgrind and gprof both become awkward the
  moment MPI enters, and this campaign exists to lead into MPI.
  So this is likely the backbone rather than an afterthought.

- [ ] PF4. Sweep for parallelization hazards: mutable `SAVE` and
  module state, non-reentrant routines, race-prone I/O.
  `dev/campaigns/debug.md` already defines the PARALLEL-HAZARD tag for
  exactly these.  They block threading regardless of where the
  time goes, so this is static work that can run in parallel with
  PF1-PF3 rather than behind them.

- [x] PF5. Settle the sequencing question: does the bug campaign
  run before, alongside, or after the performance campaign?

  **SETTLED 2026-08-09: BUGS FIRST.**  The `dev/campaigns/debug.md` doctrine
  holds -- squash the bugs in the serial code before a parallel
  version is developed, because bugs are far harder to find and
  reproduce in a parallel environment.  So campaigns/debug.md Phases 1, 2
  and 3 are the active work; this campaign waits behind them.

  Nothing here is blocked from STARTING, only from ACTING.
  Profiling finds no bugs and changes no code, so PF1 and PF4 can
  run alongside the bug hunt if there is appetite.  What must wait
  is restructuring -- A3 through A6 -- since that rewrites the
  very code the bug campaign is reading.

  Note the shared infrastructure: campaigns/debug.md Phase 3 needs
  representative decks to run under valgrind and PF1 needs them to
  profile.  They are largely the same decks, so whichever campaign
  designates them first should do it for both.

- [ ] PF6. Do NOT install profiling tools yet; investigated
  2026-08-09 and the conclusion was to wait.  `gprof` and
  `callgrind` are already present and cover P0 through P2 with no
  new package.  Recorded here so the question is not reopened
  from scratch:

  - `perf_event_paranoid` is **2**, which PERMITS unprivileged
    user-space profiling.  Policy is not the obstacle.
  - The conda and pip package named `perf` is a TRAP: it is
    Victor Stinner's Python microbenchmark library (versions
    1.5-1.6, `py27`/`py36` builds), not Linux perf.
  - Real perf ships in a kernel-versioned RPM and needs root.
    A reasonable ask of an administrator, and it would work on
    arrival -- but the moment to ask is when a callgrind run on a
    production deck proves too slow, so the request carries a
    measurement rather than a preference.
  - The `gperftools/v2.17.2` module has `lib/libprofiler.so` but
    an EMPTY `bin/` -- no `pprof`, so it samples into a file
    nothing here can read.  Worth remembering anyway: it samples
    via SIGPROF in user space and would survive a stricter
    `perf_event_paranoid` than this machine sets.

- [ ] PF7. Close out the toolchain speed difference between the
  two conda environments.  ROOT CAUSE FOUND 2026-08-23 and
  recorded in campaigns/performance.md ("The two toolchains are not equally
  fast"): the `cpgp` build emits glibc VECTOR math calls
  (`_ZGVbN2v_exp` and friends, NEEDED `libmvec.so.1`) and the
  `cpg` build emits only scalar `libm`, because the two
  environments carry different conda-forge builds of gfortran
  15.2.0 (`-7` against `-20`) configured against different
  sysroots.  A one-loop probe measured 3.1x on `exp` with
  identical results to every printed digit; the electrostatic
  setup, being exp-bound, showed 1.7x end to end.  It is not a
  flag imago sets -- both builds compile at `-O3 -fimplicit-none
  -Wall`.
  **ATTRIBUTION CLOSED 2026-08-24** (job 16771227, `jobs/pf7`;
  campaigns/performance.md "The two toolchains are not equally fast",
  closing block): the same commit built through each
  environment's wrapper and run on the same node gives the
  electrostatic setup at 101.6 s against 58.6 s (1.73x) and
  EVERY other stage within 1 % -- the exchange-correlation mesh
  and the three-centre integrals do not move -- with energies
  identical to every digit. The mechanism is the sysroot: glibc
  2.28 in `cpgp` ships `math-vector-fortran.h` (pre-included by
  the compiler), glibc 2.17 in `cpg` predates libmvec. The
  headline correction is therefore exactly the 3.2x already
  stated. NEW ITEM from the same log: both builds target
  `-march=x86-64` (no AVX) -- a candidate free speedup for the
  compiler-generated loops, to be tested with `-march=x86-64-v3`
  on the 243 deck once the pin is settled.
  **PIN TAKEN 2026-08-25: `cpg` RAISED IN PLACE** to
  `sysroot_linux-64 2.28` (compiler unchanged; three orphan
  `libx11-*-cos7` packages that pinned 2.17 removed; record in
  campaigns/performance.md's closing block of the same section). Job
  16783290 (`jobs/pf7/pf7b.sbatch`) runs the raised toolchain
  at default flags and, separately, with `-march=x86-64-v3`,
  on `sio2_243` in one job so the AVX2 effect is isolated.
  What remains:

  - [x] Pin both environments to one compiler build, or upgrade
    `cpg`'s.  DONE by the raise above; `dev/env/cpgp.yml` and
    BUILD.md now state the sysroot rule.
  - [x] Rebuild the serial preset against it and re-run
    `sio2_243_med_g`.  DONE 2026-08-25 (job 16784017,
    exclusive): `Electrostatic Matrices` 58.7 s against the old
    101.6 s, every other stage within 1 %.  The raised `cpg` is
    the serial baseline toolchain from here on.
  - [x] Measure `-march=x86-64-v3` on its own.  DONE 2026-08-25
    (same job): 1.14x on the three-centre integrals, 1.17x on
    the electrostatic setup, 1.08x whole run, BLAS stages
    unmoved, energies identical (campaigns/performance.md, same section,
    with a provenance caveat that the repeat from a committed
    tree removes).
  - [ ] DECIDE whether `-march=x86-64-v3` goes into the Release
    flags in `CMakeLists.txt`.  REPEATED CLEAN 2026-08-25 from
    the committed tree (job 16788512): same numbers within 1 %
    -- 1.14x three-centre, 1.17x electrostatic setup, 1.07x
    whole run, exchange-correlation mesh reproducibly 6 %
    slower (1 s).  It is a build-rule change (the binary then
    refuses to run on pre-Haswell hardware), so it is recorded
    in BUILD.md if adopted; the cluster's nodes all carry
    AVX2.  Check the mesh stage on the large deck before
    adopting.
  - RE-TAKE the serial baselines.  Every whole-run parallel
    ratio in campaigns/performance.md is quoted against a `cpg` baseline,
    so the headline 3.5x is really about 3.2x once the
    electrostatic setup's share of the gap is attributed to the
    toolchain.  Stage ratios measured within one build (the
    solve's 11.3x, the term stage's 6.1x, PA5a's 7.5x) are not
    affected and do not need re-taking.
  - Record the pin in `BUILD.md` beside the existing parallel
    toolchain recipe, since "the two environments must carry the
    same compiler build" is now a build rule and not a
    preference.

- [x] PF8. Settle whether the SCF loop's integral-read cost is
  DEFLATE INFLATION or STORAGE.  **CLOSED 2026-08-24: INFLATION**
  (job 16771229, instrument `dev/tools/readprobe.f90`, record in
  campaigns/performance.md "The integral-read cost is inflation, not
  storage"). A 628 MB dataset reads in 1.23 s warm compressed
  against 0.075 s uncompressed, cold adds a few hundredths; the
  dense term costs three times the sparse one. The dealt cache
  divides the cost ideally; storing uncompressed is recorded as
  a third option. The method below worked as written.
  DESIGN 9.7 turns on this and
  cannot be closed without it; the stored volumes are already
  measured (campaigns/performance.md "Integral storage layout and read
  cost") and they do NOT decide it -- about 448 MB/s of
  uncompressed output and 62 MB/s off the device are each
  plausible for their own mechanism.  Why it matters: inflation
  is processor work that divides across ranks perfectly, so a
  whole-dataset deal would parallelize it; storage bandwidth on
  a shared filesystem divides much less predictably.

  Method, and the trap it must avoid:

  - The trap is the PAGE CACHE.  A second read of the same file
    is served from memory, so a naive before/after comparison
    measures caching, not the thing in question.  Turn that into
    the instrument instead of fighting it: we cannot drop caches
    without root, but we CAN read WARM deliberately, which
    removes the device from the picture entirely and leaves only
    inflation plus the copy.
  - Take two datasets from the 1296-atom run whose compression
    differs by more than an order of magnitude and whose
    uncompressed size is identical (627,853,248 bytes both):
    `atomPotOverlap` term 1 (191.6 MB on disk, 3.3x) and term 16
    (11.6 MB on disk, 54x).  Make uncompressed copies with
    `h5repack -f NONE`.
  - Time four reads, all warm: term 1 compressed, term 16
    compressed, and each one's uncompressed copy.  The
    uncompressed reads are the floor -- a pure copy of 628 MB.
    If inflation dominates, both compressed reads cost far more
    than that floor and term 1 costs clearly more than term 16
    (inflating dense data is slower per output byte than
    inflating mostly-zeros).  If the device dominates, the warm
    reads all collapse toward the floor and the difference
    reappears only on a cold read, tracking the ON-DISK sizes
    (a 16x spread) rather than the output sizes.
  - Instrument with a small Fortran probe that opens the file
    and reads one named dataset, timed with `system_clock`, so
    it exercises the same HDF5 library imago links rather than a
    command-line tool's own overhead.  Run it on a compute node.
  - Repeat on the medium cell, since that is where the PA4-A
    assembly timing came from and the two cells compress
    differently (7.3x against 5.7x).

  What the answer changes: if inflation, the aligned unit of
  parallel work is a WHOLE DATASET (each is exactly one chunk),
  reusing PA3's suspend-and-reopen discipline with read-only
  opens.  If storage, that route buys much less and the question
  becomes a storage one.  EITHER WAY the read-once in-memory
  cache of the constant integrals (DESIGN 9.7's last direction)
  is worth doing, so PF8 gates the parallel-read design, not the
  cache.

- [x] PF9. Baseline the DENSITY OF STATES stage (DESIGN 9.10,
  order of work (a)). DONE 2026-08-26 (job 16823638,
  campaigns/performance.md "The density-of-states baseline (PF9)"). The
  `PDOS/TDOS/LI Calculation` stamp at detail code 2, restarting
  each deck from its finished SCF: `sio2_243_med_g` 22.5 s
  (Gaussian, G), `knbo3_333_med_c` 35.2 s (Gaussian, 4k) and
  52.9 s (tetrahedron), `sio2_1296_large_g` 2339 s (39 minutes,
  one thread, 6.9 GB) -- the projection, second only to the
  solve on the large deck, growing 104x for a 5.3x rise in
  valeDim. The tetrahedron path is ~1.5x the Gaussian; the
  multi-k complex deck is dear at small valeDim because the
  projection is per k-point. This is the number the GEMM recast
  (PA6 step 2) must beat and the deal is measured against.

- [ ] PF10. Make the per-rank timing output READABLE. Raised
  2026-11-09 on a 501-atom, 16-rank run: the two-centre stages
  print sixteen full-precision numbers on one line, which nobody
  reads and so nobody acts on -- and which hid that 117 of the
  overlap stage's 119 s was serial work on rank 0 after the
  dealt loop ended. Ruled by the programmer the same day, three
  parts:
  (a) A short SUMMARY per stage in place of the raw lines: rank
      count and stage wall time; min / mean / max and max-over-
      mean for each dealt phase; the rank-0-only time as its own
      line; the serial share of the stage. Needs one new clock,
      around the rank-0-only finish (orthogonalize, pack, write),
      which nothing times today.
  (b) The full PER-RANK table kept, but printed only on request
      through `IMAGO_VERBOSENESS` (ARCHITECTURE 12).
  (c) An END-OF-RUN table gathering every stage's wall time,
      serial share and balance in one place -- the first thing a
      user reads to choose a rank count. Second step, after (a)
      and (b); it overlaps PF3 (accumulating timers) and should
      be designed with it.
  One shared routine should own the format: three formats exist
  today at five call sites (the four two-centre stages through
  `reducePairStage`, the two electrostatic sub-stages, the
  three-centre table). Nothing parses the present lines
  (`dev/tools/timemap.py` reads only the `Date is` stamps).
  SPECIFIED 2026-11-09 and accepted by the programmer the same
  day. The specification is ARCHITECTURE 12.3 (the `timing`
  and `ranktiming` categories), DESIGN 9.11 (what is measured
  and what each number means) and PSEUDOCODE 40 (the routines,
  formats, call sites and checks); 25.6, 28.2 and 32.6 point
  there. It puts the clocks in `O_TimeStamps`, which makes
  that module an accumulating timer -- so it also answers PF3
  "yes", in this minimal form. Coded in two steps:
  - Step one, parts (a) and (b), PSEUDOCODE 40.3-40.6 and
    40.8: CODED 2026-11-09. Checks 2, 5, 8 and 11 of 40.9
    pass on the two small boron nitride benchmark decks at one
    and four ranks (`jobs/pf10check`), and `timemap.py` still
    reads the new log. Still to run: check 1 as a side-by-side
    comparison of the two tables, check 3, check 4 in the
    SERIAL build (one rank of the MPI build passes), check 7
    (a restart that skips a stage), check 9 (more phases than
    slots), a large cell, and a deck that reaches the
    mass-velocity call site.
  - Step two, part (c), PSEUDOCODE 40.7: the end-of-run table.
    CODED 2026-11-10 (`printRunTiming`). Seen on the two small
    benchmark decks at one and two ranks on the login node
    (the compute nodes were in maintenance): the table is
    written before the citations, is absent under `none`, and
    energies are unchanged. Still to run, on compute nodes:
    check 6, check 10 (a 16-rank SCF run), and the step-one
    checks listed above. The entry stays open until those
    pass.

> **Parallel implementation (PA).**  Ruled 2026-08-18: MPI + ELPA
> first, threads inside a rank as a companion.  ARCHITECTURE 6.5,
> 6.6 and 6.8 are the level above these; DESIGN 9 is the level
> that must be brought up to date BEFORE any of them is coded
> (chain discipline: no code without pseudocode, and no pseudocode
> without a design that names the seams).  The toolchain is done
> (`d0ed228`: `cpgp` env, `IMAGO_MPI`/`IMAGO_ELPA`, `gfortran-mpi`
> preset builds the unchanged serial source and reproduces the
> baselines).

- [x] PA1. Revise DESIGN section 9 from ARCHITECTURE 6.5/6.6/6.8:
  9.1's "backend choices remain open" is now decided (ELPA); 9.8's
  eigensolver question closes; the ORDER of targets becomes the
  three-centre integrals first, then the ELPA solve behind the 6.6
  boundary (with the redistribution into and out of the
  block-cyclic layout inside the boundary), then valence density,
  then the 9.2 grid balance LAST.  The integral stage needs a NEW
  subsection that DECIDES its decomposition -- by potential term
  (private per-term datasets, `potDim` wide, terms unequal in
  cost), by atom pair within a term (polcao's packed pair index,
  matrix born distributed, pairs unequal in cost), or their
  two-dimensional product -- and its load balance (cost-weighted
  static deal, dynamic work queue, or the 2-D product), on the
  strength of ONE measurement taken first: the per-term and
  per-pair cost distributions on the medium decks from a
  throwaway build stamping each `gaussOverlapEP` call.  Global
  Arrays is not carried forward (its useful parts were
  re-implemented in the upolcao design).  Every quantity the
  parallel code consumes or produces gets its seam inventory (who
  allocates, who loads, when) -- this is grafting onto a running
  program, so the existing code is the second input.
  **2026-08-18: the measurement is DONE** (campaigns/performance.md "PA1
  cost distributions": both margins mild, cost monotone in the
  alpha exponent, and the pair loop only 16 % of the stage on the
  complex cell -- the per-term ortho+write is the rest), **and it
  decided BY TERM with a static most-diffuse-first deal.  The
  DESIGN 9 revision is DRAFTED** (9.1 updated, 9.2 demoted, new
  9.5 term distribution with seam inventory and the
  `anyElecPotInteraction` mask decoupling, new 9.6 eigensolver
  boundary with seam inventory and the k-point/spin outer deal,
  9.7/9.8 renumbered, eigensolver question closed).  Reviewed by
  the programmer and committed `80dacf1` 2026-08-18; PA1 CLOSED.

- [x] PA2. Introduce the `O_MPI` module (`mpi.F90`: lifecycle,
  rank/size, one-dimensional load balancer, most-square process
  grid; `use mpi_f08`) and the `-DIMAGO_MPI` guards so the SAME
  source builds serial (`h5fc`) and parallel (`h5pfc`); at one
  rank the parallel binary must reproduce the serial baselines to
  every printed digit (the acceptance test that already passed
  for the unchanged source).  imago.py launches through
  `IMAGO_EXE`.  PSEUDOCODE section first.
  **2026-08-18: PSEUDOCODE 24 WRITTEN** (module data with serial
  defaults so no caller needs its own guard; lifecycle +
  `stopMPI` via `MPI_Abort` and the stop-conversion doctrine;
  rank-aware unit-20 log; root-only fort.2 behind a barrier;
  `loadBalMPI`; four acceptance checks incl. the 4-rank
  replicate proof).  One scope change against this entry: the
  most-square process-grid helper MOVED to PA4 -- in PA2 it
  would be code with no caller.  Reviewed by the programmer and
  committed `cb816b6` 2026-08-18.
  **CODED and ACCEPTED 2026-08-20.**  24.4 was revised first
  (programmer's ruling on file proliferation): workers' unit 20
  connects to `/dev/null` by default -- a 10000-rank run sheds
  ONE log file -- with `IMAGO_RANK_LOGS=1` switching them to
  per-rank `fort.20.rNNNN` files for debugging, and errors
  going rank-stamped to stderr, which the launcher aggregates.
  All four 24.7 checks ran (jobs 16670777/16670874, node c084;
  harness `jobs/bench/pa2check.sbatch`, throwaway decks
  `pa2_small_{c,g}`/`pa2_np4_c`): (1) serial release binaries
  digit-identical to both bn_small baselines; (2) MPI binaries
  bare AND under `mpirun -np 1` digit-identical, no rank
  files; (3) 4-rank replicate: all ranks launch and run
  identically to the HDF5 seam, default sheds NO rank logs,
  the rank-log switch sheds exactly r0001-r0003, and the
  accepted scratch-HDF5 collision kills the workers at the
  file lock (errno 11) so no fort.2 appears and imago.py
  reports failure -- the recorded motivation for PA3's
  rank-aware file access; (4) stopMPI ends a 2-rank job
  promptly with the rank-stamped message on stderr (and the
  serial stub path exits 1 with the same message).

- [x] PA3. Distribute the three-centre electronic-potential
  integrals under the decomposition and load balance PA1
  decided (DESIGN 9.5: BY TERM, static most-diffuse-first
  deal), serial HDF5 first.  Acceptance: HDF5 content identical
  to the serial run (h5diff) and the `Electronic Potential
  Integrals` stamp on the medium decks falling with rank count
  -- and, because the imbalance is the known risk, the per-rank
  busy time recorded alongside so the balance is measured, not
  assumed.  Also stamp the dataset writes inside `ortho` per
  rank: the write-only share of the stage is unmeasured (PA1
  bounded only ortho+write combined), and DESIGN 9.5's
  write-in-turn token pass is validated against that number or
  gives way to the collective form of 9.7.  Then in-rank
  threading (OpenMP over pairs) after PF4's hazard sweep of
  `integrals3Terms`/`gaussIntegrals`.
  **2026-08-20: DESIGN 9.5 AMENDED + PSEUDOCODE 25 DRAFTED.**
  Drafting exposed a defect in 9.5's deal sentence
  (`loadBalMPI` over a sorted list is contiguous, the opposite
  of largest-first): corrected to a SNAKE deal over the
  cost-sorted undone terms with iteration in original term
  order so the `anyElecPotInteraction` inheritance survives
  ownership gaps.  The write discipline is decided: HDF5's own
  file lock as the mutex (per-term open-write-close with
  retry; demonstrated working by PA2's check 3), root's file
  closed during the stage and reopened via the existing
  restart access path, done-mask broadcast for restart, and
  the root-serial run shape (workers park at the PA2 barrier
  after the stage).  PSEUDOCODE 25 carries the seam inventory,
  the term table, the lifecycle, the lock-held write, the
  per-rank timing table, and five checks.  Reviewed by the
  programmer 2026-08-20.
  **CODED and ACCEPTED 2026-08-21.**  All five 25.7 checks pass
  (record: campaigns/performance.md "PA3 term-stage scaling"; evidence
  under `jobs/bench/pa3*`).  Serial and one-rank parallel are
  BIT-exact (all four decks h5diff-identical to pre-PA3 serial;
  bare singleton == mpirun -np 1 bit-identical); multi-rank
  clean under the DESIGN 9.5 criterion (same build, same node,
  1e-10, eigenvectors excluded) with energies digit-identical
  everywhere; the stage scales 313->158->82->43 s at np 1/2/4/8
  on the medium glass (7.2x at 8 ranks; one-rank cost over
  serial: nil) and 604->163 s at np 1->4 on the multi-k-point
  KNbO3 cell (3.7x); snake-deal balance max/mean <= 1.05; lock
  waits <= 3.6 s and writes ~4 % of compute, answering 9.5's
  serialized-write question; a mid-stage 4-rank kill restarted
  with exactly the 12 undone terms redealt and finished
  identical to baseline.  Two latent pre-existing defects fixed
  on the way (closeSCFIntegralHDF5 never deallocated
  atomKOverlapPlusG_did; packedVVDims was set only by routines
  root runs -- both found by the acceptance runs, both recorded
  as seams in PSEUDOCODE 25.1).  In-rank OpenMP threading over
  pairs remains deferred behind PF4's hazard sweep, as written
  above.

- [ ] PA4. The eigensolver boundary and the ELPA backend
  (ARCHITECTURE 6.6): one call site behind which serial LAPACK
  (one rank, OpenBLAS threads) and ELPA (block-cyclic, DESIGN
  9.3) both sit; k-point and spin distributed across ranks as the
  outer, communication-free level when there are several.
  Acceptance: eigenvalues against the serial run to the print
  precision on every benchmark deck, and the `Secular Equation`
  stamp falling with rank count on the 135-atom and 1296-atom
  cells.  Redistribution cost measured inside the boundary.
  Includes the valence charge density (the third measured cost,
  5-14 % per iteration; ARCHITECTURE 6.5 third bullet, DESIGN
  9.8 order): it consumes the eigenvectors the solve produces
  and parallelizes over the same distribution, with the
  `Valence Charge Density` stamp falling with rank count as its
  acceptance.
  **2026-08-21: DESIGN 9.6 AMENDED + PSEUDOCODE 26 DRAFTED
  (stage A).** The seam inventory (secularEqnSCF assembles H
  from ROOT's file handles; workers have no file access by
  PA3's design) decided the dispatch mechanism: root assembles
  and ships packed H and S to the k-point's owner, the owner
  solves with the serial backend and ships eigenpairs back,
  root writes -- workers run a solve-server loop between the
  term stage and the certificate barrier, replacing the PA3
  parking. PA4 lands in accepted stages: (A) the boundary and
  the k-point deal (PSEUDOCODE 26 -- the whole win for multi-k
  decks); (B) ELPA behind the same boundary (own pseudocode
  section after A is accepted -- the win for one-k-point large
  cells); the valence density rides the same deal as its own
  step after A. Deferrals recorded in 9.6: spin pairing, and
  Hubbard-U k-points stay on root. Reviewed by the programmer
  2026-08-21.
  **STAGE A CODED and ACCEPTED 2026-08-22** (record:
  campaigns/performance.md "PA4-A solve deal"; evidence
  `jobs/bench/pa4*`). All six 26.6 checks pass: serial
  bit-exact against the PA3 binaries on three deck pairs; bare
  singleton == mpirun -np 1 bit-identical; the deal correct
  and criterion-clean at np 2/4 on the 8-k-point small and the
  4-k-point medium, with the solve component scaling ideally
  (37.6 -> 18.8 -> 9.4 s per call) and the stage bounded by
  root's serial per-k-point ASSEMBLY exactly as the
  measurement predicts (2.25x measured, 2.3x bound); width-one
  solve stamps unchanged; a mid-iteration session-kill
  restarted from checkpoint and converged in one further
  iteration to the SCF tolerance; clean worker lifecycle.
  Two findings feed stage B: the first acceptance run
  DEADLOCKED (dispatch-all-then-collect meets MPI's rendezvous
  path on large matrices; the round discipline of PSEUDOCODE
  26.3 is the fix and carries the lesson), and the OpenBLAS
  thread lever is nearly worthless for ZHEGV (188 -> 180 s at
  16 threads -- the driver is serial/BLAS-2 bound), so ELPA is
  the ONLY path to a faster one-k-point solve. REMAINING in
  PA4: stage B (ELPA -- pseudocode section next) and the
  valence-density step.
  **2026-08-22: PSEUDOCODE 27 DRAFTED (stage B).** The
  collective arm activates for the one-k-point case (built
  ELPA, mpiSize > 1, no Hubbard-U); one new server control
  code; a new `elpaSolve.F90` owns the most-square grid, the
  block-cyclic arithmetic of DESIGN 9.3 (nblk 64, one spelling
  of the layout driving scatter, gather, and setup), and the
  once-per-run handle lifecycle; scatter/gather ride the
  existing 26.5 transport; the installed API is verified
  (elpa_init(20241105); generalized_eigenvectors in double
  real and complex). Deliberate deferrals recorded: Cholesky
  reuse of the constant overlap (is_already_decomposed), and
  the subgrid composition for k-points fewer than ranks. Six
  checks, ending with the headline 1296-atom np8 run against
  the 21022 s serial solve stamp. Reviewed by the programmer
  2026-08-22.
  **STAGE B CODED and ACCEPTED 2026-08-22** (record:
  campaigns/performance.md "PA4-B collective ELPA solve"; evidence
  `jobs/bench/pa4b*`, jobs 16701920/16701921/16702210). The
  27.5 checks pass: the deal and serial paths are unmoved
  (serial bit-identical to the PA3 binaries, the 4-k-point
  medium np4 stamp unchanged at 308.6 s); the collective arm
  is correct on both variants; the one-k-point glass solve
  falls 188.0 -> 74.3 -> 62.5 -> 57.2 s at np 1/2/4/8; and the
  HEADLINE 1296-atom run at np8 finishes in 4h33m against
  15h55m serial (3.5x), with the solve 21022 -> 1863 s (11.3x)
  and the term stage 20316 -> 3342 s (6.1x), energies
  identical. Three protocol facts the coding measured, all
  folded into PSEUDOCODE 27: the ELPA handle setup is
  COLLECTIVE (workers must be woken BEFORE root enters it);
  the GENERALIZED path needs a BLACS context that the standard
  path does not; and a fixed nblk of 64 leaves a process
  column owning nothing on small matrices, so the block edge
  is adaptive and the arm policy requires valeDim >= mpiSize.
  ELPA also consumes the FULL Hermitian matrix, so the
  collective arm unpacks both triangles where the LAPACK arm
  fills only the upper one. REMAINING in PA4: the
  valence-density step (now the third cost at 10.8 % of the
  headline run), which rides the same deal.
  **2026-08-23: DESIGN 9.6 AMENDED + PSEUDOCODE 29 DRAFTED (the
  valence step).** The seam inventory narrowed what the step can
  reach and the amendment records it: `makeValenceRho`'s
  per-k-point body splits into an ACCUMULATE half (rank-1
  updates from the eigenvectors) that can be dealt and a
  CONTRACT half (reads of the overlap, nuclear-potential,
  kinetic-energy and all potDim potential datasets) that cannot,
  because workers hold no HDF5 handles and shipping those
  matrices would cost far more than the work. So root ships the
  eigenvector block and the occupations, the owner returns the
  packed density, and root contracts in k-point ORDER -- which
  makes this the first distributed stage that can be BIT-exact
  above one rank. Two limits are the design's: the deal's width
  is numKPoints, so the dominant one-k-point case gains nothing
  and its state axis is a separate stage B; and the accumulate/
  contract split has never been measured, so stage A stamps both
  halves and stage B's design waits on that reading (PA1's
  precedent). Guards: Hubbard-U and force-computing iterations
  take the serial path whole. Seven checks. Awaits programmer
  review before any code.
  **2026-08-23, LATER: 9.6's one-k-point block REORDERED and
  PSEUDOCODE 30 WRITTEN (`d217fdc` and the commit after it).**
  Reviewing 29 against the accumulation code showed the deal
  excludes the deck it was wanted for, and that the state axis
  9.6 named for stage B was the wrong candidate to try first:
  the accumulate half is numStates separate zher/dsyr calls,
  a BLAS level-2 loop whose traffic on the large cell is near
  four terabytes against under a teraflop of arithmetic, so
  dividing it across ranks that share a node divides what was
  never the constraint while multiplying the square accumulator
  by the rank count. 9.6 now carries three ordered candidates --
  (i) recast the accumulate half as a rank-k update, (ii) deal
  the contract half BY DATASET (every accumulator is fed by
  exactly one dataset, so ranks share none and it is bit-exact
  for free, with a real width at one k-point), (iii) the state
  axis, last -- and an exactness paragraph keeping zero
  tolerance for the deals and relaxing it only for (i)'s own
  before/after. The traffic figures are marked as arithmetic,
  not measurement.
  **NEXT, and it is small: PSEUDOCODE 30**, a SERIAL instrument
  (four wall-clock regions -- eigenvector read, accumulate,
  integral read, contract arithmetic -- plus a rank-1-update
  counter and a k-point counter, logged one line per call). No
  MPI, no deal; buildable and runnable before 29 is coded, and
  29.6 later extends the same accumulators with the per-rank
  gather. It exists because the candidate ordering above is a
  PREDICTION: the thread sweep of 29.7 check 5 is what
  separates a compute-limited accumulate from a
  bandwidth-limited one, the rank-update counter is what turns
  9.6's asserted state count into a measured one, and the
  read/arithmetic split inside the contract half is what prices
  candidate (ii) against the read-once cache. Take the reading
  on the large one-k-point glass, NOT the 243-atom deck, whose
  triangle can sit in last-level cache. Eight checks, one of
  which is that 9.6 gets re-read against the stamps before any
  candidate is specified.
  **2026-08-23/24: PSEUDOCODE 30 CODED (`e353f74`), the SWEEP
  TAKEN (jobs 16731229/16731230), and 9.6/9.7/9.8 AMENDED from
  it** (record: campaigns/performance.md "Valence density split and
  thread sweep"). All eight 30.8 checks pass; the traffic
  arithmetic held exactly (3456 updates, 4.34 TB, 128 s per
  call, an eighth of a flop per byte); eight BLAS threads buy
  2.52x at 31 % efficiency, so the build is bandwidth-bound;
  the integral reads are 30.5 s per call at every thread
  setting and 79 % of the call on the 4-k-point medium cell.
  Two design claims fell: the k-point deal (PSEUDOCODE 29)
  reaches under one percent of the multi-k run and is
  DEFERRED, and the read-once cache is ADOPTED as the first
  form of candidate (ii). The steps below are complementary --
  none excludes another -- and are listed in the order they
  should be taken; the only hard dependencies are named.
  **THE ORDERED PLAN (agreed 2026-08-24):**
  1. PF7, the toolchain pin. Independent; ~15 min of compute;
     do it BEFORE any new baseline is taken, or every ratio
     quoted afterward inherits the 1.7x contamination.
  2. Candidate (i), the rank-k recast of the density-matrix
     build: its own PSEUDOCODE section (seam inventory: the
     occupation-scaled eigenvector block, the positive and
     negative Bloechl columns as two updates, the skip as a
     column gather, the fixed column blocking), then code. It
     must TIME `dsyrk`/`zherk` on the large shape before the
     section claims a number. Serial; no MPI. Moves the serial
     baseline once at a MEASURED tolerance. Must precede any
     coding of PSEUDOCODE 29, which calls the routine it
     rewrites. MEASURED on the shape (`jobs/recast/syrkprobe`,
     job 16771238): 11.66 s at one thread, 1.49 s at eight, so
     128 -> ~12 s per call serial, 51 -> ~1.5 s at eight
     threads. PSEUDOCODE 31 WRITTEN 2026-08-24, reviewed
     2026-08-25, CODED and COMMITTED `658af0e` 2026-08-25 with
     checks 1-4, 7 and 8 passed (jobs 16784817, 16784884;
     floors 9e-11 to 1.6e-7, energies and traces identical,
     negative group exercised on aluminium). Checks 5 and 6
     PASSED from the commit (jobs 16788512 and 16788668,
     PERFORMANCE "The rank-k density build, accepted"): region
     A on the 1296-atom deck 128.0 -> 12.08 s at one thread
     (10.6x) and 50.8 -> 1.79 s at eight (28x), the stage
     161 -> 45.6 s per call; MPI np8 at PA5a's floor
     unchanged. STEP CLOSED 2026-08-25. What remains of the
     stage is the read half (30.8 s per call of inflation),
     which step 4 removes.
  3. PF8, the inflation-vs-storage probe (~1 h; already
     specified). Independent of 2; gates only the DEALT form
     of 4.
  4. Candidate (ii), the read-once integral cache, ROOT-HELD
     first: its own PSEUDOCODE section (seam inventory: who
     fills it at the end of the integral stage or on first
     read, who frees it, the assembly and the valence density
     both consuming it, restart with a populated file), then
     code. Bit-exact by construction. Then the DEALT form
     (each rank holds and contracts its own datasets; gather of
     `potDim + 4` doubles) once PF8 has said what it divides.
     Expected: ~60 s per iteration removed on the large cell,
     79 % of the valence stage on the multi-k medium cell.
  5. Re-take the map: the headline deck at np8 and np32 on the
     PF7-pinned toolchain, serial baseline re-taken alongside.
     This is where the next ceiling is read, not assumed.
  6. The two-centre integral stages (overlap, kinetic, nuclear:
     1746 s once per run at 1296 atoms) dealt by atom pair.
     DESIGN 9.9 WRITTEN 2026-08-25 (one deal for the seven
     pair-loop stages; SCF-path increment first, post-SCF run
     shape as its own later step; full accumulators per rank
     accepted for today's cells only, 9.4's form the
     destination for 10,000-atom cells) and PSEUDOCODE 32
     WRITTEN the same day; awaits review before coding.
     Independent of 2-4.
  7. PSEUDOCODE 29, the k-point deal of the build -- ONLY if
     the accumulate half still shows on a multi-k deck after 2
     and 4. Its ceiling on today's medium deck is under 1 %.
  8. The state axis (column blocking of 2's update) -- now
     REQUIRED under the ranks-only ruling (ARCHITECTURE 6.5,
     2026-08-28; was optional). With threads retired it is the
     only way to accelerate the now-compute-limited accumulate
     half across ranks (DESIGN 9.6 candidate (iii), amended).
     PSEUDOCODE 36 WRITTEN and /refine'd 2026-08-28 (root
     SCATTERS each rank its column block, per-rank rank-k into a
     private accumulator, in-place reduceSumMPI onto root; new
     `valenceTask=4` and a `scattervRealMatrix`/
     `scattervComplexMatrix` pair; a measured floor, not
     bit-exact; the reduce caps the speedup and the full
     per-rank accumulator caps the reach -- a stepping stone);
     awaits coding. Then the 9.4 endgame of building the density
     from the eigenvectors ELPA already holds distributed,
     without the gather to root.

- [ ] PA5a. Distribute the ELECTROSTATIC SETUP under DESIGN 9.2
  -- PULLED FORWARD 2026-08-22 (programmer's ruling on the
  post-PA3/PA4 map; DESIGN 9.8 records the re-ordering): the
  map DID show it worth it -- 12050 s serial at 1296 atoms on
  both variants, the remaining ceiling, larger than the ELPA'd
  solve. Site loops dealt by loadBalMPI, potDim-sized partial
  accumulators reduced onto root, root writes as today; workers
  wake through the solve server's control protocol. Acceptance:
  the `Electrostatic Matrices` stamp falling with rank count on
  the 243-atom glass, energies identical, per-rank loop times
  recorded.
  **2026-08-22: PSEUDOCODE 28 DRAFTED** (seam inventory
  verified against the code -- both sub-stage workers, their
  accumulators and attributes, the alive-on-workers inputs, the
  elecStatTask control code, the reduceSumMPI helper; six
  checks). Reviewed by the programmer 2026-08-22. It runs
  AHEAD of PA4's valence-density tail and of the solve
  refinements (assembly caching, Cholesky reuse), per 9.8.
  **CODED and ACCEPTED 2026-08-22** (record: campaigns/performance.md
  "PA5a electrostatic setup deal"; evidence
  `jobs/bench/pa5a*`, job 16707849). The smallest increment of
  the campaign and the cleanest result: the serial build is
  BIT-IDENTICAL to the pre-PA5a binaries on both decks (the
  range-safety restructure is exactly equivalent), the stage
  falls 58.6 -> 29.4 -> 14.8 -> 7.8 s at np 1/2/4/8 on the
  243-atom glass (ideal halving at every doubling, per-rank
  loop times within 3 %), the files are clean at the measured
  1e-6 ABSOLUTE criterion of 28.3 with energies identical, and
  a run killed mid-SCF restarts with the finished setup
  skipped, no dispatch, and the baseline energy reproduced.
  Two facts for the next stage: the cost is almost entirely
  the RECIPROCAL-space sub-stage (`residualQ`: 99.97 s of the
  glass's 100.1 s), and the same stage runs about 1.7x faster
  in the MPI build than in the serial build -- unattributed,
  recorded rather than reconciled.

- [ ] PA5b. Parallel HDF5 (DESIGN 9.7) and the remaining
  per-iteration grid work in the SCF potential loop (DESIGN
  9.2) -- last, and only if the map after PA5a shows them
  worth it.
  **2026-08-23: NARROWED by reading the stored layout (DESIGN
  9.7 as amended).** Every packed matrix is a single compressed
  chunk at every size we run, so collective reads at the
  granularity of matrix PIECES are foreclosed until the chunking
  changes -- and 9.5's per-term writes are already chunk-aligned,
  which is likely why PA3 measured them benign. What is left of
  this item is therefore not "parallel HDF5" in general but two
  specific things: a whole-dataset read deal (gated on PF8) and
  a read-once in-memory cache of the constant integrals serving
  both the assembly and the valence density (not gated on PF8).
  The cache was ADOPTED 2026-08-23 by the valence split
  measurement (DESIGN 9.6 closing paragraph, 9.8 order) and is
  step 4 of PA4's ordered plan; the dealt form follows PF8.

- [ ] PA6. The POST-SCF ANALYSIS FAMILY, PDOS first -- DESIGN 9.10
  WRITTEN 2026-08-26 (programmer's choice of member and two
  rulings: every rank calls the analysis routines in lockstep,
  no server; scale on both the many-k-point and the large
  one-k-point axes). The family: DOS, bond order, optical,
  dipole, field -- one shape (per spin and k-point, read root's
  eigenvectors and integrals, contract state by state, add into
  sums over k-points and states), root-serial in full today.
  Steps, each its own PSEUDOCODE section and each measured on
  its own so the report can cite the effects separately:
  1. PF9 first (the baseline).
  2. The serial recast of the projection as `T = S C`, one GEMM
     per k-point, written once as a shared routine for the
     family (DESIGN 9.10 step 0). PSEUDOCODE 34 WRITTEN
     2026-08-26 (the arithmetic identity verified against the
     loop, the seam inventory, the shared `projectStatesOntoBasis`
     routine, the two DOS callers, the floor and the five checks).
     **CODED and VERIFIED 2026-08-28** (new `stateProjection.F90`,
     both DOS callers recast; the SCF-path eigenvector slab needed
     an explicit `valeVale(:,1:numStates,1)` slice, beyond 34.3's
     inventory, to avoid the BUG-031 sequence-association trap).
     Measured serial, one thread: `PDOS/TDOS/LI` stamp
     2339 s -> 112.5 s on sio2_1296 (20.8x), 60 s -> 8.9 s on
     knbo3, 22.5 s -> 9.8 s on sio2_243; bit-identical to the
     pre-recast build within a node on the O2 spin and knbo3
     complex decks (PERFORMANCE "The density-of-states recast").
     The largest gain and single-core, as expected.
  3. The deal on the SCF-path entry (`dos(1)`): move the solve
     shutdown to directly after `mainSCF`, every rank calls
     `dos`; k-point deal when `numKPoints * spin >= mpiSize`,
     state-block deal within every k-point otherwise; root
     reads and ships (9.6's dispatch), private accumulators
     summed onto root, root writes. Seam inventory of 9.10
     re-verified at PSEUDOCODE time (in particular whether
     `invAtomPerm` is built on every rank). Acceptance: np1
     bit-identical to serial; electron counts and areas to
     print precision and spectra at a recorded tolerance at
     np 2/4/8 on `sio2_243_med_g` (state deal) and np 4 on
     `knbo3_333_med_c` (k-point deal); the stamp falling.
  4. The post-SCF entry (`dos(0)`), AFTER DESIGN 9.9's run-shape
     step gives the workers the post-SCF input (`parseInput(0)`
     is inside `intgPSCF`, root-only today).
  5. Bond order and optical: the serial recasts are DONE, each
     in the form its own contraction needs, not the shared
     routine (DESIGN 9.10 step 0, amended). Bond order and the
     effective charge recast as the density matrix D_w = C C^H
     (519eebb, PSEUDOCODE 38, floor-verified); optical as
     conjWaveMomSum = P^T conj(C_fin) in its own producer
     (PSEUDOCODE 39, bit-identical on the gamma and complex,
     total and partial paths, 2026-08-30). REMAINING: the MPI
     deal on both, the same axes as step 3.
  Before step 2 touches `dos.F90`: BUG-028 (campaigns/debug.md), the
  spin-two slab defect DESIGN 9.10 found -- CONFIRMED by reading
  2026-08-26 on both paths and both builds (post-SCF: an
  out-of-bounds write; SCF: spin one's vectors projected against
  spin two's eigenvalues; Gamma SCF: no read at all, the solver's
  slab `h` is never consulted). DESIGN 2.8 states the contract
  (the caller names the destination slab), PSEUDOCODE 33 is the
  fix (one optional `slab` argument on the two readers, twelve
  call sites pass 1) and its eight checks on a magnetic O2 deck
  (`IMAGO_CHECKS` abort before / clean after; `fort.80` ==
  `fort.81` before / differ after; spin one and the non-magnetic
  control bit-identical). Code it first, so the recast is
  compared against a correct serial output.
  Expiry, as for PA4 step 6: the state deal holds the full
  overlap on every rank; the destination at 10,000 atoms is the
  PBLAS product on DESIGN 9.3's layout with the eigenvectors
  left where ELPA put them.

- [ ] PA7. The SINGLE-RUN RESOURCE SPECIFICATION -- ARCHITECTURE
  6.5 (ranks-only ruling, 2026-08-28) + DESIGN 14 + PSEUDOCODE
  35, all WRITTEN and /refine'd 2026-08-28; awaits coding.
  `makeinput.py` turns one number (`ranks`, with `nodes` derived
  from a site `cores_per_node`) into a ready-to-submit SLURM
  script: the `cpus` -> `ranks` rename (fallback reads, no
  forced rc migration), the node derivation and over-
  subscription warning, and the submission-file writer emitting
  the MPI launcher (`IMAGO_EXE="mpirun -np $SLURM_NTASKS"`) and
  the one-thread-per-rank exports it does not emit today. No
  engine change, no `imago.dat` field (DESIGN 14.2). Six checks
  in PSEUDOCODE 35.5.
  Companion cleanup (ARCH 6.5 consequence 2): survey and remove
  thread-oriented code the ranks-only policy strands -- the
  OpenMP-over-atom-pairs companion, any thread-count knob, unused
  OpenMP directives -- so a dead option cannot sit in the source
  and confuse a later reader.

