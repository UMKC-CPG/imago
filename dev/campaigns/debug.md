# Debug

## Purpose

This document is the bug-squashing campaign ledger for the `imago`
electronic-structure engine -- the Fortran application under
`src/imago/` together with the shared modules it links (`kinds`,
`constants`, `elementData`, `readDataSerial`, `writeData`). It
holds two things: the *methodology* for hunting bugs and memory
leaks in that code, and the *findings ledger* of what we discover,
ordered by severity so that we can work through fixes later.

The motivating goal is to squash the bugs in the serial code
*before* a parallelized version is developed. Bugs are far harder
to find and reproduce in a parallel environment, so the serial
code should be made as clean as we can manage first.

This is a *tracking artifact*, not a sixth level of the design
chain (VISION -> ARCHITECTURE -> DESIGN -> PSEUDOCODE -> source).
It sits alongside those documents in `dev/` and references them
where a finding touches a design decision, but it does not itself
specify behavior. When a bug here reveals a flaw at the DESIGN or
ARCHITECTURE level, that flaw should be propagated up the chain in
the normal way, with the DEBUG entry left as a pointer.

## Status

- Date opened: 2026-06-25
- **Phase 0 is COMPLETE except 0c (ifort), which stays deferred.**
  Re-verified against the repository 2026-08-09, because the status
  below had gone stale: it still named 0b and 0e as "next" when both
  had in fact been done.
  - *0a* -- the opt-in gfortran instrumentation options are wired
    into the top-level `CMakeLists.txt` and verified: the default
    build is byte-for-byte unchanged and each option injects
    correctly. `IMAGO_CHECKS`, `IMAGO_FPE_TRAP`, `IMAGO_INIT_SNAN`,
    `IMAGO_WARN_EXTRA` and `IMAGO_SANITIZE` are all present.
  - *0b* -- `CMakePresets.json` exists and carries
    `gfortran-serial`, `gfortran-debug`, `gfortran-audit` and
    `gfortran-asan`, each binding its own build tree.
  - *0d* -- an instrumented `imagoG` ran a full all-electron Gamma
    SCF to completion with zero AddressSanitizer errors.
  - *0e* -- `BUILD.md` (140 lines, at the repository root, NOT in
    `dev/`) documents every option and preset well enough to pick a
    build cold.
- **Phase 1 (compiler sweep) is DONE, 2026-08-09.**
  676 warnings in hand-written source at the start; **75** at the
  Phase 1 close, with zero errors in either variant. An 89 percent
  reduction. Counts taken from a FULL recompile of both variants
  into separate logs, not from an incremental build.

  ```
    676  at the start of Phase 1
   -187  array temporaries, MOVED to dev/campaigns/performance.md as HOT-001
          rather than fixed -- they are a cost, not a defect
   -373  unused entities removed (imports, locals, whole dead
          "use" statements) across 26 files
    -41  the hazard classes: compare-reals, conversion and
          realloc-lhs driven to zero, yielding BUG-004 through
          BUG-007
     75  remaining
  ```

  Remaining, recounted 2026-08-10: after the BUG-007 and BUG-008
  resolutions a full clean recompile of both variants into
  separate logs gave **62 unique warning sites**, 73 warning lines
  (a site flagged by both variants counts once as a site, twice as
  a line). The BUG-002 and BUG-003 fixes later the same day
  removed three more sites (both compare-reals, the one
  implicit-interface), leaving **59 sites, 69 lines** -- that last
  step by arithmetic over the incremental per-variant logs, whose
  recompiled files were checked for new warnings and had none. By
  class, on the unique-site basis -- and none of it is mechanical:

  ```
    39  -Wunused-variable        mostly single-variant; each needs
                                   a read against the other build
    19  -Wunused-dummy-argument  an argument passed but never used
                                   can mean the routine FORGOT it
     1  gfortran "Extension" note: unary minus after `*` without
                                   parentheses (mtop.F90:1076)
  ```

  The earlier tally in this section (75 remaining; 37/33/2/2/1 by
  class) was taken from logs that no longer exist, and its counting
  basis was not recorded, so the two breakdowns cannot be compared
  class by class. The basis is now stated so the next recount is
  comparable. Of the deliberate change between the two, exactly
  three warnings were removed: BUG-008's dummy-argument trio, gone
  with the #if 0 guard.

  So what is left is exactly the part that needs a human rather
  than a rule. Every class that could be settled by inspection has
  been.

  Note `-Wimplicit-interface` fell from 22 to 2 not through any
  fix but because the other 20 are in AUXILIARY programs, which
  the `imagoG` and `imago` targets do not build. Those are outside
  this document's stated scope and would need their own pass.

- **Phase 1 correction: build each variant into its OWN log.**
  The first sweep classified each warning's variant by the nearest
  preceding "Building Fortran object" line in a single `-j8` log.
  That is guesswork: under a parallel build the real and complex
  target lines INTERLEAVE. Three entities were removed on the
  strength of it that are genuinely used -- `secularEqn`'s
  `atomKOverlap_did`, `atomKOverlapPlusG_did` and `fullVVDims`
  with their PSCF twins, and `valeCharge`'s `h`, `l` and `skipKP`.
  The compiler caught all three, but that was the build catching
  the method rather than the method working.

  The fix is `make imagoG` and `make imago` into separate logs, so
  a warning's variant is which FILE it is in. Rebuilt that way
  2026-08-09.

- **This also makes the DIVERGE list real** rather than inferred.
  On the 2026-08-10 recount: 41 sites appear only in the real
  build, 10 only in the complex one, and 11 in both. `imago.F90`
  and `field.F90` dominate the real-only list, largely imports of
  complex-path HDF5 handles and k-point machinery that the Gamma
  build never touches -- the expected face of the #ifdef
  divergence, but each one still needs its read against the other
  build before it can be called expected.

- **RESUME HERE (2026-08-16, mid-session).** Where things
  stand and what is next, in order:

  1. **Phase 1 is CLOSED** (commits `8c68021`, `478d1dd`,
     `3e170d6`): audit-build warnings at their recorded end
     state of four accepted-and-documented sites; A/B passed;
     binaries installed.
  2. **Phase 2 was resequenced** (decisions log): tool-seeded
     evidence before open-ended reading. Step 1 -- the
     release-build `-Wuninitialized` tranche -- is DONE
     (section above): 34 groups adjudicated, 30 benign or
     already known, three accepted into the ledger as
     **BUG-015 (ETA), BUG-016 (gamma force dump), BUG-017
     (spin clamp)**.
  3. **BUG-015/016/017 are FIXED and A/B-VERIFIED 2026-08-12.**
     015 became `GZ = 0` with the reference form and the ETA
     declaration retained as commented-out code (programmer's
     choice); 016 became the `(:,l,j,i)` index fix, compile-
     verified only since no recorded run reaches the gamma force
     dump; 017 gained the `spin == 2` guard. The post-fix release
     rebuild is clean of all three warnings. The
     paired `-optc` x2 A/B (`jobs/knbo3/o3/ab_uninit_{old,new}`,
     staged bin `jobs/ab_stage_bin`) was byte-identical on every
     data file with only wall-clock timestamps differing, and the
     HDF5 files content-identical: h5diff clean, structural walks
     matched at 143 and 676 objects, and every "not comparable"
     object is an empty dataset present identically in both
     files. Verified binaries installed to `$IMAGO_DIR/bin`,
     cmp-identical to the A/B builds. The evidence copies
     (`ab_uninit_{old,new}`, `ab_stage_bin`, and their scratch
     dirs) were deleted at the programmer's direction
     2026-08-12; the from-clean rebuild of `build/release`
     (2026-08-13) replaced the post-fix logs with the current
     `uninit_{real,complex}.log` pair.
  4. **The standing release-warning list is machine-guarded
     (2026-08-13).** Decision recorded in the log below: the
     release build's adjudicated-benign `-Wmaybe-uninitialized`
     groups plus the four accepted unused-dummy sites are
     encoded in `dev/tools/release_warning_manifest.tsv` (44
     per-variant rows: 29 distinct uninit groups union'd across
     variants, 4 dummy sites, gamma build only), and
     `dev/tools/check_release_warnings.py` diffs a fresh
     per-variant from-clean build log against it -- any new or
     vanished warning prints loudly and exits nonzero. The
     2026-08-13 logs match the manifest, and both failure
     directions were test-fired with doctored logs.
  5. **Phase 3 runtime instrumentation is IN PROGRESS; the
     2026-08-13 candidates are all adjudicated and FIXED
     2026-08-14 as BUG-018 (PSCF radial-fn leak), BUG-019
     (PACS uninitialized conversion), and BUG-020 (stale
     `check_gamma_kp` offsets)** -- ledger entries carry the
     fixes and verification. Fixing them widened the harvest
     into a second wave (harvest section, 2026-08-14 wave), of
     which the SNaN blocker is now adjudicated and FIXED
     2026-08-16 as **BUG-021** (the integral reader loops read
     `oneAlphaPair` columns above the current alpha's lm
     coverage; fixed by a per-state skip at all six reader
     sites plus block-restricted hand-backs in `nuclearPE` and
     `electronicPE` -- strictly less work than before). **The
     whole SCF is now SNaN-clean on both variants**, and the
     two SNaN runs that showed it double as the batch A/B for
     BUG-018/019/021: line-for-line identical trajectories
     against unfixed release controls on both variants
     (`jobs/knbo3/o3/phase3_b21_ctrl`, `phase3_asan_g`).
     Nothing is committed or installed yet. **The imagoG
     "divergence" candidate is RESOLVED: not a defect in either
     variant.** Its bisection found the first differing quantity
     was the k-point itself and led to **BUG-022 (FIXED
     2026-08-16 through the chain)**: the mesh formula's `-1/2`
     offset inverted the shift semantics for odd counts, so the
     canonical Gamma deck sampled the zone corner in the complex
     binary. Given a true Gamma point the complex binary
     reproduces imagoG line for line -- imagoG's numerics are
     validated for the first time -- and the Gamma-only SCF
     oscillation is real behaviour of that sampling. The last
     candidate of the wave, the stale SYBD gamma demotion, is
     **BUG-023 (FIXED 2026-08-16, verified live: a gamma-deck
     band structure now completes on the general binary)**.
     BUG-018..022 are committed (`6377ba9`) and BUG-023
     (`0ba89ff`); both binaries and `imago.py` were INSTALLED
     and the commits PUSHED by the programmer 2026-08-16 (the
     installed complex binary verified Gamma-centred on a
     3x3x3 mesh). **The coverage sweep then ran 2026-08-16:
     all six runnable families x both decks x both instrumented
     variants (24 cells; matrix and per-cell notes in the
     harvest section). `-dos` and `-bond` are clean everywhere;
     `-loen`, `-sybd`, `-force`, `-mtop` each fail with a
     located, deterministic signature -- FIVE CANDIDATES (A-E)
     await programmer review in the "2026-08-16 wave"
     subsection, no BUG numbers. E is BUG-011's mechanism (the
     MTOP path never sets up the point ops that `buildAtomPerm`
     reads).** No sanitizer report appeared in the sweep. The
     harvest section also records three harness traps
     (`$IMAGO_BIN` must be exported for every overlay run --
     three void "verification" runs happened without it; the
     overlay bins hold COPIES that must be refreshed after each
     rebuild; a re-created deck of the same name silently
     inherits the dead deck's scratch), and the discovery that
     `imago.py` has a built-in valgrind mechanism that may
     settle the still-undecided valgrind approach. **Candidate
     E (with E') was accepted as BUG-024 and FIXED 2026-08-16
     through the chain (DESIGN 2.6/3.6, PSEUDOCODE 4d.5): the
     two `buildAtomPerm` calls skip the MTOP path as they skip
     SYBD, the `RESOLVED_KP_*` records key on the branch that
     built the mesh instead of the file's style code, MTOP jobs
     route to the general executable like SYBD, and a Gamma
     post-SCF deck's empty MTOP mesh is refused by `imago.py`
     and by imago itself. `-mtop` and `-scfmtop` completed on
     the o3 deck for the first time on record (asan and SNaN,
     polarization printed, no report). This CLOSES BUG-011.
     Committed `af64524`. Candidate A was then accepted as
     BUG-025 and FIXED 2026-08-16 (loen is standalone: job-table
     default `no`/`no`, script refusal, `readJobID` guard);
     verifying it surfaced candidate F (loen's `status='new'`
     `fort.21` open vs mtop's stray debug unit files). MTOP
     functionality itself (empty plot, debug traces) is
     DEFERRED by the programmer to a later date. BUG-025
     committed `da30a3d`. Candidate B was then accepted as
     BUG-026 and FIXED 2026-08-16 (one switch: the SYBD branches
     set `kPointIntgCode = 0` with a note; `-sybd` on the LAT
     decks completes on both instrumented builds); verifying it
     surfaced candidate G (`-scfsybd` dies in `initHDF5_SCF`
     building the k-point group name -- job 108 has never run)
     and showed candidate F's predicted fort.31 collision live.
     BUG-026 committed `9187cb1`. **STATE AT SESSION END
     2026-08-16: BUG-024/025/026 are COMMITTED (`af64524`,
     `da30a3d`, `9187cb1`, on top of the sweep record `40f38a1`)
     but not yet installed or pushed. **2026-08-17: INSTALLED
     (both binaries and the scripts) and PUSHED by the
     programmer; `main` = `origin/main` at `a0f6cea`.**
     **2026-08-17: G accepted as BUG-027 and FIXED (shared
     `kPointGroupName` builder in O_KPoints; DESIGN 2.6 states
     it), verified on both instrumented builds. Verifying it
     surfaced candidate H: job 108 (`-scfsybd`), once it runs,
     does an SCF over the 297 path points and never prints
     bands.** **2026-08-18: BUG-027 COMMITTED `9f21e96` (not
     yet installed or pushed). The programmer PUNTED H, C, D, F
     (with BUG-010, 013, 014) until after parallelization
     (decisions log) and asked only for what could block that
     work: the three `-optc` cells ran clean and the bounded
     valgrind pass is done and clean, both variants -- see the
     matrix and the paragraph above it. PHASE 3 IS AT ITS EXIT
     for the parallelization targets. NEXT = install `9f21e96`
     (both binaries and the scripts), push, then move to
     `dev/campaigns/performance.md` PF1 (benchmark decks + baseline). When
     the campaign resumes here, the queue is H, F, C, D in that
     order, plus I (imago.py dangling-link EEXIST, found during
     the PF1 baselines 2026-08-18; one-line `lexists` fix).**
     Working state: overlay bins `jobs/phase3_stage_bin`
     (asan) and `jobs/phase3_snan_bin` (SNaN) carry the BUG-027
     source (rebuilt 2026-08-17 ~07:58); `jobs/phase3_valgrind_bin`
     carries the debug-tree binaries from `9f21e96`; the sweep
     decks hold their run logs (`bug02N_*.log`,
     `bug027_scfsybd_*.log`, `matrix_optc.log`), the valgrind
     decks `jobs/knbo3/cubic/phase3_vg{,_g}` hold theirs. Scratch
     hygiene: after any `-mtop` run, clear its stray `fort.NN`
     files (21-29, 31-33, 41-43, 51-53, 61-63, 71-73) from the
     deck's scratch before running SYBD or loen there.
  6. **Then reassess the shrunken fan-out** (step 3 of the
     resequencing). The preprocessed variant texts prepared for
     it lived in session scratch and are gone; regenerate with
     `gfortran -cpp -E [-DGAMMA] <file>` per variant when
     needed.

  Evidence locations: the current release warning logs
  (post-BUG-015/016/017 state, regenerated from clean
  2026-08-13) in `build/release/uninit_{real,complex}.log` --
  the pre-fix tranche content survives as the grouped table in
  the tranche section below; the Phase 1 class logs in
  `build/gfortran-audit/class*_{real,complex}.log`.

  *The Phase 1 record (kept for reference):* every remaining
  `-Wunused` site was adjudicated in classes, each against its
  callers and against the other build. Both variants compile
  clean with six unique warning sites at the time of closure,
  every one explained in place:

  - **The generated-code pair is CLEARED (2026-08-12).** The
    current generator (`src/scripts/osrecurintgana.py`, its
    KOverlap printer) already emits a single, used `preFactorKO`;
    only the checked-in artifact carried the two dead names,
    inherited from whatever older generator state produced it
    before the initial Imago commit. A statement-level
    comparison (continuations joined, spaces stripped, case
    folded) of the artifact's KOverlap subroutine against a
    fresh `-p -ko` generation shows the two texts identical in
    all 2197 statements EXCEPT that declaration -- so the
    artifact's single declaration line was synced to what the
    generator emits, and nothing else. The regeneration work
    also settled two things worth keeping (ledger below):
    **BUG-013** records that `-a` crashes on a missing
    `nuclearbb` function -- known to the programmer, deferred --
    and that the working invocation is the explicit integral
    list, which reproduced the artifact statement-for-statement
    (58,876 statements) except for one loop bound; that bound is
    **BUG-014**, a Boys-order issue the programmer has deferred
    until g-type orbitals join the method, and it must NOT be
    cleared by syncing the artifact to the generator.
  - **Four accepted and documented at the site**: readDataSCF's
    `h` and `numStates` (its argument list deliberately mirrors
    readDataPSCF, which needs both in both builds), ortho3Terms'
    `did2`, and mtop's `inSCF`. Each is a shared routine whose
    argument only the multi-k build consumes; each declaration
    now carries a comment saying which build uses it, why it
    stays, and that the warning is accepted. The gamma log will
    always show these four; that is the recorded end state.

  *What the reading changed (2026-08-12, coded, ledger below):*
  - The unused-variable classes went first: true dead locals
    deleted, variant-divergent locals (`h`, `skipKP`, `xyzP`, the
    readMatrix staging buffers) moved under the guard of the
    build that uses them, with the eigenvector re-read comments
    corrected to say what the variables are actually for.
  - The four k-point allocators were then variant-split into
    honest-signature pairs (`allocateIntegralsSCF` /
    `allocateIntegralsSCFGamma`, likewise PSCF, reallocatePSCF,
    and allocateIntegrals3Terms), matching the readMatrix pair
    convention: the gamma form no longer accepts a `numKPoints`
    it cannot use. The five call sites in `imago.F90` select
    under the same guard, and the gamma-side `numKPoints`
    imports those calls had justified are guarded too.
  - **BUG-012**: `allocateIntegralsForce` had NO callers at all
    (computeForceIntg allocates the same arrays inline) and is
    removed.
  - True dead arguments removed through their call chains:
    `atom1`/`atom2` from the two Full-saving routines in
    `intgSaving.F90` (the Full forms write both triangle blocks
    explicitly, so the diagonal test that needed atom identity
    vanished with the packing), `weight` from `gaussCalc` (only
    its square is consumed), and the `attribInt*` handles from
    the three HDF5 routines that never create attributes -- the
    two access-side EigVec routines and the unused dims of the
    ElecStat init. Dropping the uniform attribInt argument
    bundle across the hdf5 files was an explicit programmer
    decision (2026-08-12), not an oversight.
  - The lone gfortran Extension note (unary minus directly after
    `*` in computeForceGamma) is rewritten as a plain negation,
    which is algebraically identical.

  **Verification status: the paired A/B PASSED (2026-08-12).**
  Twin copies of the reduced KNbO3 deck
  (`jobs/knbo3/o3/ab_unusedsweep_{old,new}`, since inspected and
  deleted along with their scratch) ran `imago.py -optc` TWICE
  each -- the second pass
  deliberately exercises the restart path this batch touched
  (the "already exists, skipping" branch, the access-side HDF5
  routines, the readDataSCF re-reads). Old side used the
  installed Aug-10 binaries; new side used a fresh release build
  of the working tree via `IMAGO_BIN` pointed at a staging dir
  (`jobs/knbo3/o3/ab_stage_bin`). Every physics output
  (all `.plot` and `.dat` files) is byte-identical; the text
  logs differ only in dates and wall-clock lines. The two HDF5
  intermediates differ at the raw-byte level (embedded object
  metadata), so they were adjudicated at CONTENT level instead:
  `h5diff` reports zero differences, and a structural walk of
  all 695 datasets in the two file pairs confirms identical
  trees, shapes, dtypes, and per-dataset allocated storage --
  including that h5diff's 348 "not comparable" objects are
  datasets empty on BOTH sides (declared, never written).

  Coverage caveat, same as every prior A/B on this deck: the
  4 k-point job runs the COMPLEX binary only, so the gamma
  build's changes (its allocator pair members, the negation
  rewrite in computeForceGamma) are verified by clean
  compilation, not by execution; and no force run exists to
  exercise forces.F90 at runtime. The negation rewrite is
  IEEE-exact regardless (sign-bit change vs multiply by -1.0
  are the same operation).

  *How to VERIFY a change against the KNbO3 reference:* do not
  compare a fresh run against the accumulated outputs in
  `jobs/knbo3/o3/reduced` -- those grew through many restarts, and
  a from-scratch rerun differs from them by up to 8.6 in pointwise
  eps2 (converged-potential drift moving sharp peaks; protocol,
  not defect). Instead make TWO fresh copies of the job, run one
  with the old binary and one with the new, and byte-compare the
  pair. Copies must live inside `jobs/`; imago.py sets the copied
  `intermediate` link aside as `intermediateFIXME` and gives the
  copy its own scratch, which is correct behavior. On 2026-08-10
  this A/B came back byte-identical on every data file for the
  BUG-007 + BUG-008 changes; only timestamps differed.

  *How to regenerate the evidence:*
  ```
    cmake --preset gfortran-audit
    cd build/gfortran-audit
    make -j8 imagoG > real.log 2>&1
    make -j8 imago  > complex.log 2>&1
  ```
  Separate logs, never one combined log. About 20 minutes,
  dominated by compiling the 135k-line generated integral file
  twice.

- **Phase 2 step 1 (release-uninit tranche) is DONE and its
  three findings are FIXED. Findings ledger: 17 entries, seven
  real defects fixed** (BUG-001, BUG-005, BUG-006, BUG-009's
  near miss, and the tranche's three: BUG-015 ETA, BUG-016
  gamma force dump, BUG-017 spin-clamp guard -- fixed and
  A/B-verified 2026-08-12, binaries installed), **two open**
  (BUG-010's physics question, BUG-011's silent mtop death),
  **and two known-deferred by the programmer** (BUG-013's -a
  path, BUG-014's eighth Boys order, waiting on the g-orbital
  work). Next: Phase 3 runtime instrumentation.
  `build/gfortran-asan` was deleted in the 2026-08-12 cleanup;
  reconfigure from the preset when Phase 3 needs it.
- Phase 2 audit mechanism: multi-agent workflow (decided)

### Tool inventory on this machine (measured 2026-08-09)

Checked rather than assumed, because the campaign plan names tools
without recording whether they are actually reachable here.

```
  valgrind             /usr/bin/valgrind   3.22.0
  gprof                /usr/bin/gprof      2.30
  callgrind_annotate   /usr/bin/callgrind_annotate
  perf                 NOT on PATH
  massif-visualizer    NOT on PATH
  hpcrun               NOT on PATH
  nvidia-smi           NOT on PATH  (no GPU visible from the head node)
```

`module` is available, so `perf` and others may be loadable; that
was not chased. The absence of `perf` matters for the performance
campaign rather than for this one -- see `dev/campaigns/performance.md`.

### Phase 0a verification record (2026-06-26)

Confirmed in throwaway build trees (since removed), environment
replicated as `cpg` + venv + `imagorc`, `FC=h5fc`:

- **Default RELEASE**, no options: real/complex both
  `-O3 -fimplicit-none -Wall` (+`-DGAMMA` real) -- matches baseline.
- **Default DEBUG**, no options:
  `-Og -g -fcheck=all -fimplicit-none -Wall -fbacktrace -DDEBUG`
  -- matches baseline.
- **Debug + all options on** (`IMAGO_CHECKS`, `IMAGO_FPE_TRAP`,
  `IMAGO_INIT_SNAN`, `IMAGO_WARN_EXTRA`, `IMAGO_SANITIZE=address`):
  every flag is appended to both variants and `-fsanitize=address`
  reaches the linker. (Two harmless cosmetic effects appear only
  in instrumented builds: a leading space on the flag string, and
  a duplicated `-fcheck=all` / `-fbacktrace` already present in the
  Debug build type. Neither affects the default build or compiler
  behavior.)

### Phase 0d validation record (2026-06-26)

The instrumented binary was exercised end-to-end without touching
the installed `bin/` (which stays the stock build):

- **Build:** `cmake -DCMAKE_BUILD_TYPE=Debug -DIMAGO_CHECKS=ON
  -DIMAGO_SANITIZE=address` in a throwaway tree (`build/_0d_asan`);
  `make imagoG` and `make imago` both linked cleanly. The
  instrumented `imagoG` carries 638 `asan` symbols (vs 0 in the
  stock install) and is ~13 MB (vs 3.5 MB).
- **Run:** a plain Gamma SCF on `jobs/knbo3/cubic/debug` (true
  Gamma, `-kp 0 0 0`). imago.py was pointed at the instrumented
  binary through a scratch *overlay bin* -- symlinks to the real
  `bin/` with only `imagoG` replaced -- so the install was never
  modified. `IMAGO_BIN` set to the overlay for the run only.
- **Result:** ran the full 50-iteration SCF to its natural cap
  (`not_converged`, expected for a single Gamma point on this
  perovskite) with **zero AddressSanitizer errors** and no spurious
  traps. Leak detection was disabled for this pass
  (`ASAN_OPTIONS=detect_leaks=0`); the leak hunt itself is Phase 3.

This confirms the Phase-0 harness produces a usable instrumented
binary, so the runtime phase (Phase 3) is unblocked.

## Phase 0a baseline (ground truth, captured 2026-06-26)

The exact flag strings the working build emits today, read from
the already-configured `build/release` (RELEASE) and `build/debug`
(DEBUG) trees with `FC=h5fc` (gfortran 15.2). These are the
reference that step 0a.4 must reproduce byte-for-byte after the
new options are added. The only per-variant difference is the
`-DGAMMA` define contributed by `src/imago/real/CMakeLists.txt`.

```
RELEASE  real (imagoG):    -O3 -fimplicit-none -Wall      + (-DGAMMA)
RELEASE  complex (imago):  -O3 -fimplicit-none -Wall
DEBUG    real (imagoG):    -Og -g -fcheck=all -fimplicit-none -Wall
                           -fbacktrace -DDEBUG             + (-DGAMMA)
DEBUG    complex (imago):  -Og -g -fcheck=all -fimplicit-none -Wall
                           -fbacktrace -DDEBUG
```

## The two code bases (real vs complex)

The single most important structural fact for this campaign is
that one source tree compiles into two distinct executables, and a
bug can live in one while the other is perfectly fine.

The split is driven by a single preprocessor definition, `-DGAMMA`,
added only in `src/imago/real/CMakeLists.txt`:

- `imagoG` -- the **real** (gamma-point) build. `GAMMA` is
  *defined*, so every `#ifndef GAMMA` block is **excluded**.
- `imago` -- the **complex** (multi-k) build. `GAMMA` is
  *undefined*, so every `#ifndef GAMMA` block is **included**.

The files that diverge most heavily between the two builds (by
count of `GAMMA`-related preprocessor lines) are `integrals.F90`,
`secularEqn.F90`, `field.F90`, `optc.F90`, and
`integrals3Terms.F90`. These are where a fix applied to one branch
but not the other, or a real-vs-complex type mismatch, is most
likely to hide.

**Methodological rule:** the manual audit (Phase 2) reads the
*preprocessed* source for each variant (`gfortran -E -DGAMMA` for
real, `gfortran -E` for complex), never the raw source. This
guarantees we only ever reason about code paths the compiler
actually sees, and that any divergence between the two variants is
made explicit rather than missed.

## Severity scale

Each finding is ranked so the ledger can be worked top-down. The
scale weighs *consequence* (corruption / wrong answer / crash /
nuisance) against *reach* (every run / common path / rare path).

- **S1 -- Critical.** Memory corruption, out-of-bounds writes,
  silently wrong scientific results on a common path, or crashes
  on common input. Fix before anything else.
- **S2 -- High.** Leaks that grow with SCF iteration or k-point
  count (these dominate long production runs), wrong results on an
  uncommon-but-real path, or use of uninitialized memory whose
  effect is data-dependent.
- **S3 -- Medium.** Bounded leaks (a fixed amount once per run),
  latent bugs reachable only on rare paths, missing-`else`
  fallthroughs with currently-benign effect.
- **S4 -- Low.** Robustness and hygiene: missing `stat=` on
  allocation, unchecked I/O status, dead code, fragile interfaces
  -- no present misbehavior but a hazard for future change.

A separate, orthogonal tag flags **parallelization hazards**:
mutable `SAVE`/module state, non-reentrant routines, and
race-prone I/O. These may be perfectly correct in the serial code
yet block or endanger the planned parallel version, so we surface
them now even when their serial severity is low.

## Variant tags

Every finding records which executable(s) it affects:

- **[BOTH]** -- present in code compiled into both builds.
- **[GAMMA]** -- only in the real (`imagoG`) build (`GAMMA`
  defined).
- **[COMPLEX]** -- only in the multi-k (`imago`) build (`GAMMA`
  undefined; inside a `#ifndef GAMMA` block).

## Bug categories (audit taxonomy)

A fixed taxonomy keeps the fan-out subagents consistent and the
ledger searchable:

- **LEAK** -- allocatable or pointer never freed. Must be
  scope-classified (see note below), not counted blindly.
- **ALLOC** -- allocation-status faults: double `allocate`,
  `deallocate` of an unallocated entity, use-after-deallocate,
  missing `stat=` on a failure-prone allocation.
- **UNINIT** -- use of a variable before it is set, including
  partially-initialized arrays and derived-type components.
- **BOUNDS** -- array index out of range, shape/rank mismatch,
  off-by-one in loop bounds.
- **PTR** -- dangling pointer, undefined association status, use
  of a pointer after its target is freed, missing `nullify`.
- **NUM** -- numerical hazards: division by zero, `sqrt`/`log` of
  a non-positive argument, NaN/Inf propagation, `kind`/precision
  mismatches in mixed expressions.
- **HDF5** -- HDF5 handle leaks: a dataset, dataspace, group,
  property list, or file opened and not closed. These leak library
  resources even when Fortran memory is clean; the HDF5-heavy
  `hdf5*.F90` files get a dedicated balance check.
- **IFACE** -- interface and `intent` mismatches: implicit vs
  explicit interface disagreement, wrong `intent`, argument
  shape/type mismatch, especially across the `#ifdef` boundary.
- **LOGIC** -- control-flow errors: missing `else`, wrong branch,
  incorrect loop nesting, fallthrough.
- **DIVERGE** -- real-vs-complex divergence: a fix or guard
  present in one `GAMMA` branch but absent in the other.

**Leak scope note (false-positive guard).** In Fortran 95 and
later, a local `allocatable` array is automatically deallocated
when its procedure returns, so an `allocate` with no matching
`deallocate` is *not* automatically a leak. A leak claim must
identify why the entity persists: it is `SAVE` or module-scope, it
is a `pointer`, it is an allocatable function result or
`intent(out)` dummy handed back to a caller, or it is
re-`allocate`d inside a loop without an intervening `deallocate`.
The raw repo-wide count of 162 `allocate` against 73 `deallocate`
is therefore a starting map, not a leak tally.

## Entry schema

Each finding in the ledger uses this fixed shape so that commits,
`TODO.md`, and future sessions can reference a stable ID:

```
### BUG-NNN -- <short title>
- File:     <path>:<line>  (and the procedure/module name)
- Variant:  [BOTH] | [GAMMA] | [COMPLEX]
- Category: LEAK | ALLOC | UNINIT | BOUNDS | PTR | NUM | HDF5 |
            IFACE | LOGIC | DIVERGE
- Severity: S1 | S2 | S3 | S4   (+ PARALLEL-HAZARD if applicable)
- Status:   open | confirmed | fixed | wontfix | duplicate
- Evidence: how we know -- compiler warning, sanitizer/valgrind
            trace, or the reasoning from the manual read.
- Fix:      the suggested remedy (and any design-chain
            propagation it implies).
```

## Campaign plan

The phases run cheapest-and-broadest first, so mechanical findings
are captured before the labor-intensive reading begins.

### Phase 0 -- Build harness

Rework the CMake build so that debugging features toggle
independently and the compiler choice is clean, *without* changing
the current, working default build. This is the prerequisite for
the runtime phase: it is what produces the instrumented binaries
we will run the test decks under.

The current state of the build (for reference):

- Compiler is selected through the `$FC` environment variable,
  which on this machine is `h5fc` -- an HDF5 wrapper that itself
  wraps gfortran 15.2 (conda-forge). The top-level `CMakeLists.txt`
  detects the underlying compiler ID and sets one bundled flag
  string per build type (`RELEASE`, `DEBUG`) for GNU and Intel.
- A key constraint, already documented in `CMakeLists.txt`: imago
  must be built with the *same* compiler that built the HDF5
  library, because the two compilers cannot read each other's
  `.mod` files. So "use ifort" really means "have an `h5fc` that
  wraps ifort," which is a toolchain precondition, not just a flag.

Proposed shape -- granular, default-OFF cache options that compose
onto the existing flags, plus convenience presets:

- `IMAGO_CHECKS`     -> `-fcheck=all` / `-check all`
- `IMAGO_FPE_TRAP`   -> `-ffpe-trap=invalid,zero,overflow
                         -fbacktrace` / `-fpe0 -traceback`
- `IMAGO_INIT_SNAN`  -> `-finit-real=snan -finit-integer=-99999` /
                         `-init=snan,arrays` (flushes use of
                         uninitialized values into an immediate
                         trap rather than a silent wrong answer)
- `IMAGO_SANITIZE`   -> gfortran `-fsanitize=address|undefined|leak`
- `IMAGO_WARN_EXTRA` -> `-Wextra -Wuninitialized -Wrealloc-lhs-all
                         -Warray-temporaries -Wimplicit-interface`

plus a `CMakePresets.json` (cmake 3.26 supports it) giving named
presets for {gfortran, ifort} x {release, debug, audit, asan},
each building both `imagoG` (real) and `imago` (complex).

**Phase 0 stabilization doctrine (the off-ramp).** The conda /
HDF5 / ifort matching problem can become a swamp. To keep it from
corrupting the working build, Phase 0 obeys these invariants and
is tiered so we can stop early at the safe subset:

- *The default build is sacrosanct.* Running `cmake` with no
  options and `FC=h5fc` must reproduce today's flags exactly. All
  new machinery is additive and defaults to OFF. Doing nothing
  must behave identically to today.
- *Separate build trees.* Instrumented builds live in their own
  directories (the existing `debug/`, `release/` pattern), never
  overwriting the known-good tree.
- *Each increment is its own commit*, so any step can be undone
  with a single `git revert` if it destabilizes the build.

The work is tiered with explicit stop points. The full task
breakdown follows; each item names what it does, why, its risk,
and the condition under which it is "done."

**0a -- Baseline capture + zero-risk gfortran toggles**
*(the stabilization target / lock point).* This is the safe
core; needs no new toolchain at all, since gfortran is already
live. If the rest of Phase 0 turns swampy, we lock the campaign
here and run Phases 1-3 gfortran-only.

- *0a.1 Capture the baseline.* Record the exact flag strings
  today's `RELEASE` and `DEBUG` builds emit for gfortran, for both
  `imagoG` and `imago`, so we can later prove "no change."
- *0a.2 Add granular, default-OFF cache options* that *append*
  onto the existing flags -- the `IMAGO_CHECKS`, `IMAGO_FPE_TRAP`,
  `IMAGO_INIT_SNAN`, `IMAGO_SANITIZE`, and `IMAGO_WARN_EXTRA`
  options listed under "Proposed shape" above.
- *0a.3 Wire both variants* so `imagoG` and `imago` inherit the
  options identically.
- *0a.4 Prove the invariant.* `cmake` with no options and
  `FC=h5fc` reproduces the 0a.1 baseline byte-for-byte.
  Done-when: the default build is unchanged, and each option
  flips its flags on and off as expected.

**0b -- gfortran convenience presets** *(pure ergonomics, no
change to compile semantics).*

- `CMakePresets.json` (cmake 3.26 supports it) with named presets
  `gfortran-serial`, `gfortran-debug`, `gfortran-audit` (checks +
  SNaN + FPE + extra warnings), and `gfortran-asan` (sanitize =
  address + leak).
- Each preset binds a dedicated build directory (the existing
  `debug/` / `release/` pattern) so trees never overwrite the
  known-good build.

**0c -- ifort enablement** *(deferrable -- the swamp).* Explicitly
optional and gated; can be closed off without blocking 0a, 0b, or
Phases 1-3.

- *0c.1 Locate the toolchain.* Find ifort/ifx (likely a module
  load) *and* an ifort-wrapped `h5fc` -- HDF5 `.mod` files are not
  cross-compiler readable, so the HDF5 build must match. This is
  the precondition, not merely a flag.
- *0c.2 Mirror the toggles in Intel syntax* (`-check all`,
  `-fpe0 -traceback`, `-init=snan,arrays`, `-warn all`).
- *0c.3 Add ifort presets* to `CMakePresets.json` (stubbed until
  0c.1 succeeds), completing the {gfortran, ifort} x {release,
  debug, audit, asan} matrix.

**0d -- Harness validation** *(the acceptance test that proves
Phase 3 is unblocked).*

- Build one instrumented binary (the `audit` or `asan` preset) and
  confirm it *links and runs one small test deck to completion*
  without the harness itself erroring -- the sanitizer runtime
  resolves and the traps do not fire spuriously. Full runtime
  hunting stays in Phase 3; this only proves the harness works.

**0e -- Build-harness documentation.**

- A short note (in `dev/` or a build README) listing each option,
  what it does, and the preset names, so a student can select
  "I want a leak-checking build" without reading the CMake. Per
  the project's documentation policy.

**Critical-path subset.** 0a -> 0d yields instrumented gfortran
binaries -- enough to run all of Phases 1-3. So the must-haves are
**0a, 0d, 0e**; **0b** (convenience) and **0c** (the second
compiler) are nice-to-haves we can defer without blocking the
campaign.

### Phase 1 -- Compiler sweep

Build both variants (and, once 0c lands, both compilers) with
`IMAGO_WARN_EXTRA`, and cross-diff the warning logs. Each compiler
catches diagnostics the other misses (uninitialized use, unused
entities, implicit-interface calls, suspect conversions). The
deduplicated warnings become the first tranche of ledger entries,
essentially for free.

### Phase 2 -- Manual audit (multi-agent workflow)

The human-judgment read that compilers and sanitizers cannot do:
scope-classified leaks, logic errors, real-vs-complex divergence,
`intent`/interface mismatches, HDF5 handle balance, and numeric
hazards. Executed as a multi-agent workflow that fans the file
groups out to parallel subagents against the fixed taxonomy and
schema above, with a synthesis pass to dedup and severity-rank.
Each subagent reads the *preprocessed* source for the variant it
is assigned, per the methodological rule above.

Provisional file grouping (independent subsystems, each one
subagent): input/parsing; lattice/k-points; basis/atomic data;
the integrals family (`integrals*.F90`, `intg*.F90`); the secular
solve (`secularEqn`, `matrixSubs`); SCF charge/potential
(`coreCharge`, `valeCharge`, `potential*`, `elecStat`, `exchCorr`,
`populate`); the HDF5 I/O family; post-processing (`dos`, `bond*`,
`optc*`, `field`, `forces`, `mtop`, `dimo`, `loen`); and the
driver (`imago.F90`, `commandLine`, `interfaces`).

### Phase 3 -- Runtime instrumentation

The highest-yield phase, now unblocked because representative
input decks are available. Run the decks through the Phase-0
instrumented binaries:

- valgrind `--leak-check=full` for real heap leaks and invalid
  reads/writes,
- gfortran `-fsanitize=address` (with leak detection) as a faster
  cross-check,
- `IMAGO_INIT_SNAN` + `IMAGO_FPE_TRAP` to catch use of
  uninitialized reals and NaN/Inf propagation at the point of
  origin.

Run both variants. Findings here outrank static suspicions because
they are observed, not inferred.

### Phase 4 -- Synthesize and rank

Merge the findings from all phases into the ledger below, dedup,
assign final severities and IDs, and order by severity. From there
the ledger drives the fix work and can be cross-linked into
`TODO.md`.

## Release-build uninitialized tranche (harvested 2026-08-12)

The resequenced Phase 2's step 1. Fresh from-scratch release
(-O3) builds of both variants, separate logs
(`build/release/uninit_{real,complex}.log`), yield 45 raw
`-Wuninitialized`/`-Wmaybe-uninitialized` sites that collapse to
**34 (file, variable) groups**: 1 definite, 33 maybes. Group
counts by file: field.F90 21, potentialUpdate.F90 5, forces.F90
2, optcSpectra.F90 2, and one each in optc.F90, bond.F90,
dos.F90, gaussIntegrals.f90 (that last is BUG-014's
`preFactorN`, already adjudicated). The full grouped table is
reproducible by re-parsing the two logs.

Adjudication complete (2026-08-12). The programmer reviewed the
three candidates and accepted all three into the ledger:

- `ETA` uninitialized in the PBE correlation copy -> **BUG-015**
- gamma force dump's stale-index OOB read -> **BUG-016**
- SXS/SYS/SZS clamp missing its spin guard -> **BUG-017**
- **28 remaining maybes adjudicated BENIGN, plus one already
  known (gaussIntegrals `preFactorN` = BUG-014).** Every benign
  group is the same flow-analysis blind spot: setup and use
  guarded by the same module-variable condition, which the
  optimizer must assume could change between reads. The
  clusters: all 21 field.F90 groups (allocation, initialization,
  accumulation, and deallocation each under matching
  `doPsiFIELD`/`doWavFIELD`/`doRhoFIELD`/`doPotFIELD` tests, or
  scalars set and used under the OR of those flags);
  potentialUpdate `currentPot` (`rel == 1` on allocate, use, and
  deallocate); optc `momentPairTemp` (allocated for
  `numStoredCompPOPTC > 1`, written in the `else` of `== 1`,
  read under `> 1`, deallocated behind `allocated()`); forces
  `zFactor` (assigned and consumed inside the same
  nuclear-potential branch of the term loop); optcSpectra
  `sigma`/`energyDelta` (assigned for doOPTC 1 and 2; the
  routine's comment documents that Sigma(E) runs never call it);
  dos `pdosAccum` (Gaussian path allocates and uses; the LAT
  path allocates its own inside computeProjections_LAT, as
  commented at the allocation); bond `bondCompleteAtom`
  (`excitedAtomPACS /= 0` guards allocation, zeroing, and
  output).

Post-fix standing list (2026-08-13): with BUG-015/016/017
fixed, the union across variants is **29 (file, variable)
groups** -- the 34 above minus ETA, forces `q`, and
SXS/SYS/SZS. That list, plus the four Phase 1 unused-dummy
sites, is encoded per variant in
`dev/tools/release_warning_manifest.tsv` and checked by
`dev/tools/check_release_warnings.py` (decision below).

## Phase 3 runtime harvest (started 2026-08-13, in progress)

Harness: asan binaries rebuilt from the `gfortran-asan` preset
(both variants link clean, 676/677 asan symbols), run through an
overlay bin (`jobs/phase3_stage_bin` -- symlinks to the install
with only `imagoG`/`imago` replaced, selected via `IMAGO_BIN`) on
fresh deck copies `jobs/knbo3/cubic/phase3_asan` (from
`cubic/debug`) and `jobs/knbo3/o3/phase3_asan` (from
`o3/reduced`). Leak detection ON -- Phase 0d had it explicitly
off. Two operational notes from getting the decks running: an
`imago.dat` generated before the O3/O11 optical-direction fields
(2026-08-08) no longer parses -- old decks need `makeinput.py`
rerun before reuse -- and a copied deck restarts from its
converged `gs_scfV` file, so scratch-coverage runs must set that
file aside or they exercise a single iteration.

AddressSanitizer + LeakSanitizer results (KNbO3 decks). NOTE:
all four runs exercised the COMPLEX binary -- including the two
on the cubic deck that were briefly recorded here as gamma runs
-- because `imago.py` never selects `imagoG` anymore (the
executable-selection candidate below). `imagoG` therefore has
had NO runtime coverage yet in this phase.

- cubic deck SCF, fresh 13-iteration run to convergence: CLEAN.
- o3 deck SCF, fresh 15-iteration run to convergence: CLEAN.
- o3 deck `-optc` (pscf+optc, 4m02s): **one leak** (below).
- cubic deck `-optc`: the SAME leak, byte-for-byte (6480 bytes
  in 6 allocations), so the defect is path-dependent (SCF clean,
  PSCF leaks). Whether it is also variant-independent is
  UNVERIFIED until `imagoG` can actually be run, though the
  implicated code (`atomicTypes.f90`, `cleanUpPSCF`) is shared
  between the variants.

**ACCEPTED as BUG-018 and FIXED 2026-08-14 (see the ledger entry
for the fix): every PSCF-family run leaked the atomic-type
radial-function arrays.**
`readAtomicTypes` allocates the pointer components
`coreRadialFns` and `valeRadialFns` per atomic type
(`atomicTypes.f90:240` and `:265`; 3 types x 2 arrays = the 6
leaked allocations). On the SCF path they are freed mid-setup by
`cleanUpRadialFns`, called only from `setupSCF`
(`imago.F90:414`). The PSCF path never calls it, and
`cleanUpPSCF` then calls `cleanUpAtomTypes`, which deallocates
`atomTypes` itself (`atomicTypes.f90:530`) without touching the
two radial-fn components -- the pointers are orphaned and
LeakSanitizer reported a direct leak. Exit-time and small on
this deck, but structural: it scales with atom-type count and
would bite any future path that tears down and re-reads types
inside one process. Fixed by making `cleanUpAtomTypes` a
complete guarded teardown (the SCF's early shed stays); the
post-fix asan rerun on this deck is sanitizer-silent.

SNaN+FPE results (`build/gfortran-snan`, configured Debug +
`IMAGO_CHECKS` + `IMAGO_FPE_TRAP` + `IMAGO_INIT_SNAN`; decks
copied to `phase3_snan` with converged potentials set aside):
every run on both decks trapped at PARSE TIME, at the same
site, so the pass could not see past input reading until that
candidate was adjudicated and fixed (it since was, as BUG-019;
the pass now reaches integral setup and traps at the
`gaussOverlapNP` candidate in the 2026-08-14 wave below). The
trap was the finding:

**ACCEPTED as BUG-019 and FIXED 2026-08-14 (see the ledger
entry): `readPACSControl` converted an uninitialized real when
PACS was off.** The unit
conversion `totalEnergyDiffPACS = totalEnergyDiffPACS / hartree`
(`input.f90:785`) runs unconditionally, but the variable is only
assigned inside the core-state loop above it, and only for the
entry matching the excited QN pair. With PACS off (these decks:
`excitedAtomPACS = 0`, `numCorePACS = 0`) the loop never runs,
so the conversion reads an uninitialized real -- a SIGFPE under
SNaN init, silently-stored garbage in production builds. Benign
today only if nothing reads the value when PACS is off; the same
shape as BUG-015's silently-right-by-luck ETA. Fix shape:
initialize `totalEnergyDiffPACS` (and review its three sibling
`*PACS` state variables) before the loop, or guard the
conversions on a matched entry.

**ACCEPTED as BUG-020 and FIXED 2026-08-14 (see the ledger
entry): `imago.py` could no longer select `imagoG` -- every run
since the July k-point format change silently used the complex
binary.** The k-point
file grammar gained `NUM_TETRA_DIAGONALS` and
`SYMMETRIZE_LAT_PARTIALS` for ALL style codes (`readKPoints`,
`kpoints.f90:274-276`, read before the style branch), shifting
every later field down four lines. `check_gamma_kp` in
`imago.py` still reads the mesh counts and shift at their old
fixed offsets (`lines[5]`, `lines[7]`), so a style-1 gamma file
(`1 1 1`, zero shift) is misread as `[4]` vs `[1,1,1]` and the
function returns False; style-0 files misread the same way. The
docstring says the layouts are mirrored from `readKPoints` --
they no longer are. Consequences: gamma decks silently run the
slower complex binary (results correct, speed lost), and the
gamma executable has had zero live coverage since the change.
Worse, with `-scftetradiag 1` a style-0 file would make
`check_gamma_kp` read the SYMMETRIZE value line as a k-point
line and crash on a missing token. Fix shape: parse the file by
LABEL rather than fixed line offsets, so the next grammar change
cannot silently break the mirror again. Found because the
SNaN crash line printed the invoked command
(`.../imago 2 0 0 0 0 0`) for a deck regenerated with
`-kp 0 0 0`.

Operational corollary, recorded for honesty: Phase 0d's June
validation ran `imagoG` only because the old grammar predated
the drift; and this phase's cubic-deck runs are complex-binary
runs (labels corrected above).

### 2026-08-14 wave: adjudication, and what the fixes uncovered

All three 2026-08-13 candidates were reviewed and accepted as
BUG-018, BUG-019, and BUG-020 (mechanisms, fixes, and
verification in their ledger entries). Restoring `imagoG`
selection and unblocking the SNaN pass immediately produced a
second harvest wave: the three NEW candidates below.

Two harness traps burned during verification, recorded so they
are never re-learned:

- **`bin_dir` comes from `$IMAGO_BIN`, never from which copy of
  `imago.py` was invoked.** Every overlay run must export
  `IMAGO_BIN` to the overlay directory. Invoking the overlay's
  `imago.py` without it silently runs the INSTALLED release
  binaries, which trap nothing and leak-report nothing, so a
  "verification" run passes vacuously. Three such void runs
  happened before the trap was caught -- by a stale trap line
  number and by a 36-second "asan" run that should have taken
  four minutes. Judge an instrumented run only by markers an
  instrumented binary alone can produce: sanitizer reports,
  backtraces, characteristic run time, or a `pgrep` of the
  running process.
- **The overlay bins hold COPIES of the two binaries, not
  symlinks.** A rebuild does not reach them; refresh the copies
  after every rebuild. (The overlay `imago.py` IS a symlink,
  and now points at the repo source copy, so script fixes take
  effect without an install.)
- **`rm -rf <deck>` does not remove the deck's scratch, and a
  new deck of the same name silently inherits it.** The
  `intermediate` symlink points under `$IMAGO_TEMP`; deleting the
  deck leaves that directory and its `gs_scf-fb.hdf5` in place,
  and a fresh deck created under the same name finds the old
  integral sets marked complete and REUSES them. Caught
  2026-08-16 when a re-created deck reproduced a different
  k-point's run to eight digits in one second. Before re-creating
  a deck name, `rm -f $(readlink -f <deck>/intermediate)/*`
  first (or use a new name); judge freshness by run time and by
  the integral timestamps in the log.

**Valgrind pass DONE 2026-08-18 (bounded, per the decisions
log): plain SCF, both variants, memcheck clean.** Approach
settled: no wrapper script -- `imago.py -valgrind` (its
`settings.valgrind` wraps the executable in `time valgrind
--leak-check=yes`; the report lands in the deck's `runtime`)
over an overlay `jobs/phase3_valgrind_bin` holding COPIES of the
`build/gfortran-debug` binaries (plain Debug: no sanitizer, no
`IMAGO_CHECKS`, no SNaN -- the right build for memcheck, since
asan cannot coexist with valgrind and bounds checks would mask
what it looks for), rebuilt from `9f21e96`. Decks are FRESH
copies of the cubic KNbO3 inputs under never-used names (so no
inherited scratch): `jobs/knbo3/cubic/phase3_vg` (complex,
`kp-scf.dat`/`kp-pscf.dat` set to a 4 4 4 mesh with 0.5 shift
= 4 reduced k-points, the O2 "reduced" set) and `phase3_vg_g`
(gamma, 1 1 1). Both start from the initial potential (no
`gs_scfV` copied). Results, `valgrind_scf.log` + `runtime` in
each deck:

    deck        variant  iters  wall    ERROR SUMMARY   lost
    phase3_vg   imago    15     7m12s   0 errors        0/0/0
    phase3_vg_g imagoG   50*    7m08s   0 errors        0/0/0

(* the known Gamma-only oscillation; `not_converged` from the
script, not a defect.) "still reachable" is 22 blocks / ~22 KB
in both, library-internal (HDF5/libc), not a leak. So the SCF
core is memcheck-clean on both variants -- no invalid
read/write, no conditional jump on uninitialized data (the one
class neither asan nor SNaN covers: uninitialized INTEGER and
LOGICAL reads), no leak. Wall cost was small (7 min per
variant on the small deck), so a valgrind column is affordable
as a standing check whenever it is wanted; the matrix keeps it
as a one-off pass, not a column, since only the SCF row was
run. The `-optc` and other rows were NOT run under valgrind.

**Coverage matrix -- the plan of record for this phase.** The
job menu is twelve post-SCF families, each in `-X` (pscf) and
`-scfX` forms, plus the plain SCF; instrumented coverage so far
touches two families. Legend: ok = run clean; B18 = ran and
found BUG-018, clean after the fix; B21 = trapped on BUG-021,
clean after the fix (2026-08-16: the whole SCF is SNaN-clean on
both variants); A..E = failed on the 2026-08-16 sweep with the
signature of that letter in the wave below (candidates awaiting
review); gen = a gamma deck routes this family to the general
binary (BUG-023), so the cell IS the general binary; deck =
needs deck work first. Valgrind was run as ONE bounded pass on
the SCF row only (2026-08-18, clean both variants; see the
paragraph above the matrix), not as a column. The `-scfX`
forms run their analysis from
different call sites than the `-X` forms; whether they need
their own rows is an open scope question.

    family    imago-asan  imago-snan  imagoG-asan  imagoG-snan
    SCF       ok          B21         ok           B21
    -optc     B18         ok          ok           ok
    -dos      ok          ok          ok           ok
    -bond     ok          ok          ok           ok
    -loen     A           A           A            A
    -sybd     B           B           C (gen)      C (gen)
    -force    D           D           D            D
    -mtop     E           E           E            E'
    -pacs     deck        deck        deck         deck
    -nlop     deck        deck        deck         deck
    -sige     deck        deck        deck         deck
    -dimo     deck        deck        deck         deck
    -field    deck        deck        deck         deck

Sweep mechanics (2026-08-16, all 24 cells): decks
`jobs/knbo3/o3/phase3_{asan,snan}` and
`jobs/knbo3/cubic/phase3_{asan,snan}_g`, overlays refreshed from
the committed source, one log per run (`matrix_<family>.log`
in each deck) plus `matrix_summary.txt`; driver script kept in
session scratch only (trivial: loop the six families with
`$IMAGO_BIN` exported). Each `-X` job first re-runs the SCF from
the stored potential, so every gamma cell also re-ran the full
50-iteration Gamma SCF under asan and SNaN -- clean. The gamma
`-dos`/`-bond` cells report `not_converged` from the script;
that is the inherited Gamma-SCF verdict, not a failure (outputs
written, no marker). No AddressSanitizer or LeakSanitizer
report appeared anywhere in the sweep; every failure is a
deterministic logic defect with a located site.

The three `-optc` cells that the sweep left as todo ran
2026-08-18 on the same decks and overlays (BUG-027 source in;
`matrix_optc.log` in each deck): imago-snan on o3 (2m41s,
`Program Sequence Complete`, no SIGFPE, all ten `gs_optc-eb.t.*`
plots written), imagoG-asan (42 s) and imagoG-snan (30 s) on
cubic, both complete with no sanitizer report and no trap. That
the gamma cells ran `imagoG` is proven by their runtime
warnings, which name `applyPhaseFactorsGamma`, a routine that
exists only under `#ifdef GAMMA` (integrals3Terms.F90:917).
The gamma cells' `not_converged` rc=1 is the inherited Gamma-SCF
verdict noted above. With these the whole `-optc` row is clean
and the paths A3-A6 will restructure (SCF core plus the PSCF
integral re-entry) have instrumented coverage on both variants.

Notes tying rows to the ledger: `-mtop` is BUG-011's
silent-death path -- candidate E below is its mechanism;
`-force` reaches BUG-016's gamma force dump, which was fixed by
inspection only (and candidate D shows the PSCF force job never
gets there); `-pacs` is where BUG-019's variable becomes live,
and needs an excited-atom deck the KNbO3 skeletons do not
provide.

### 2026-08-16 wave: five candidates from the coverage sweep

C, D, F and H await programmer review; NO BUG numbers for them.
E (with E') was accepted as BUG-024, A as BUG-025 and B as
BUG-026, all fixed 2026-08-16, and G as BUG-027, fixed
2026-08-17 (ledger entries). H (what job 108 does once it runs)
surfaced while verifying BUG-027. Suggested order for the rest:
H (it decides whether job 108 exists), F, C, D.

**CANDIDATE A -- ACCEPTED as BUG-025 and FIXED 2026-08-16 (ledger
entry) -- `-loen` bare invocation builds a job the Fortran cannot
run (all four cells).**
- `imago.py` `JOB_DEFS["loen"]` gives no default bases, so bare
  `-loen` means `scf=fb, pscf=no`. The Fortran then runs an SCF
  pass and calls `loen(0)`, whose `parseInput(0)` indexes
  `tempIntArray(basisCode_PSCF)` with basisCode 0
  (`atomicTypes.f90:238`; bounds error under -fcheck, garbage
  otherwise).
- The pipeline's form `-loen -scf no` WORKS (both codes zero, so
  `commandLine.f90:178` forces PSCF to 1); confirmed live on the
  o3 asan deck: bispectrum computed, exit 0.
- `-loen -pscf fb` (any SCF basis) dies differently: "Attempting
  to allocate already allocated variable angsamplevectors" --
  `parseInput` runs twice (SCF, then loen) and the loen reader
  does not guard its allocation.
- Fix shape: default `JOB_DEFS["loen"]` to `("no", ...)`
  script-side (mirroring `build_initial_potentials.py:1069`),
  and either refuse SCF+loen or guard the re-parse Fortran-side.

**CANDIDATE B -- ACCEPTED as BUG-026 and FIXED 2026-08-16 (ledger
entry) -- `-sybd` with LAT integration segfaults in
`latElectronCount` (o3, both variants).**
- The o3 decks were made with `-pscfkpint 1`. `printSYBD ->
  populateStates` takes the LAT branch (`populate.F90:198`) on
  the PATH k-points, where no mesh, tetrahedra or IBZ maps
  exist; `latElectronCount` (`populate.F90:946`) walks
  unallocated tetrahedra -> SIGSEGV.
- A band structure has no zone integral to perform; SYBD must
  not enter LAT populate (Fortran guard on the SYBD path), or
  makeinput must not write intg code 1 into the pscf file for a
  sybd job -- probably both.

**CANDIDATE C -- `-sybd` on a gamma deck whose scratch holds an
imagoG SCF file: `STOP Failed to create atom overlapCV did
SCF` (both gamma cells, general binary).**
- BUG-023 routes the job to the general binary; its SCF pass
  opens the existing `gs_scf-fb.hdf5` that imagoG wrote (real
  layout, `atomOverlapCV/real` only) and tries to create the
  complex layout's datasets -> the create fails -> STOP.
- The BUG-023 verification probe deck had NO SCF HDF5 (only the
  potential was copied in), so it created a fresh file and
  passed; the ledger's "gamma-SCF-then-general-SYBD works"
  holds only in that case. Real usage (imagoG SCF, then -sybd)
  fails until the scratch is cleared. Cross-variant HDF5
  incompatibility is the underlying issue; options: the SYBD
  job's SCF pass should not need the SCF HDF5 at all (`-scf no`
  semantics), or the file must be detected and re-created.

**CANDIDATE D -- `-force` (PSCF, job 209) is a stub: the run
"succeeds" and computes no forces (all four cells).**
- The Fortran completes (`Program Sequence Complete`, fort.2
  written) but never computes forces: `makeValenceRho`, the only
  caller of `computeForce`, is called only from `mainSCF`
  (`imago.F90:572`); the PSCF call at `imago.F90:1187` is
  commented out. `-scfforce` (109) would reach `computeForce` on
  the converged SCF iteration; 209 cannot.
- What the script harvests as force output (`fort.98`) is unit
  `97+spin` -- the debug dump in `forces.F90:821-838`, BUG-016's
  neighbourhood -- so the script's contract is with a debug
  file.
- Needs the programmer's classification: feature-incomplete
  (forces are work in progress) or dead job to remove from the
  menu until finished. Not a crash; misleading success.
- CLASSIFIED 2026-12-29 by the programmer: feature-incomplete,
  and refused until finished. `imago.py` now refuses both force
  jobs (109 and 209) with a plain message before anything is
  staged (PSEUDOCODE 12.4; `_run_core`; two tests in
  `test_imago_api.py`), so the misleading success can no longer
  be produced through the script. The engine is unchanged:
  `forces.F90` is to be replaced under VISION Goal 10, and the
  refusal is removed then (TODO F12 in
  `todo/forces-and-stress.md`). Note that the second bullet
  above also holds for 109: `computeForceIntg`, which allocates
  the matrices that `computeForce` multiplies, is called from
  nowhere, so `-scfforce` never produced a force either.

**CANDIDATE E -- ACCEPTED as BUG-024 and FIXED 2026-08-16 (ledger
entry) -- `-mtop` = BUG-011, no longer silent: SIGSEGV in
`buildAtomPerm` (`atomicSites.f90:378`) from `intgPSCF`
(`imago.F90:724`), o3 both variants and gamma asan.**
- The MTOP branch of `initializeKPoints` (`kpoints.f90:1221-
  1232`) builds its mesh from `numAxialMTOP_KP` and never calls
  `computeRealPointOps`, so `abcRealPointOps`/`abcRealFracTrans`
  are unallocated when `buildAtomPerm` reads them. The comment at
  `imago.F90:712-723` documents exactly this hazard for SYBD and
  guards it (`if (doSYBD_PSCF /= 1)`); MTOP needs the same
  treatment or the point-op setup on its path. This also explains
  BUG-011's "RESOLVED_KP_CLASSES varies between runs":
  `axisClass` is never computed on that path either.
- **E' (gamma, SNaN):** the trap fires earlier, `1/
  numAxialKPoints` at `kpoints.f90:965` -- the gamma deck's
  `MTOP_INPUT_DATA` carries mesh counts of 0, a division by zero
  the release build sails through into E. Whether the counts
  should ever be 0 (makeinput's default for a gamma deck) is a
  second question.

**CANDIDATE F -- `loen` opens `fort.21` with `status='new'`, so
any stale `fort.21` in the deck's scratch kills a loen run; and
`mtop` litters that scratch with debug unit files (found
2026-08-16 while verifying BUG-025).**
- `loen.f90:882`: `open (unit=21, file='fort.21', status='new')`.
  A bare `-loen` on the o3 asan deck computed every bispectrum
  and then died with `Cannot open file 'fort.21': File exists`
  -- the file was left by the `-scfmtop` run made an hour
  earlier in the same scratch. `imago.py` moves loen's own
  `fort.21` out after a run, so only a FOREIGN writer can leave
  one, but when it does the loen run fails after doing all its
  work, and the message names a file, not a cause.
- The foreign writer: `mtop.F90:617/742` debug writes
  `write(code+axis,*)` and `write(code+10+axis,*)` with `code`
  = 20/40/60, i.e. units 21-23, 31-33, 41-43, 51-53, 61-63,
  71-73, plus `write(23+axis)`/`write(26+axis)` at `:388/:392`
  (24-29) -- 26 `fort.NN` files in scratch after one MTOP run,
  several on unit numbers other paths own (31 is SYBD's band
  file; 30-32 are field's profile files). The MTOP module is
  acknowledged work in progress (its result print and the
  `fort.180` write are commented out; "Got here" traces
  remain), and the programmer has deferred MTOP functionality,
  so this half is RECORDED, not proposed for fixing now.
- Fix shape for the loen half, for ruling: open the OUTPUT with
  `status='replace'` (the O14 precedent for `imagoKKc`: outputs
  replace, inputs stay `old`), so a stale file from another
  path cannot fail a run that has already done its work.
  Alternative: keep `new` and have imago.py clear `fort.21`
  before a loen run. Both are small; the first also covers a
  hand-run.
- **The predicted collision happened the same evening:** the
  SNaN deck's `-sybd` verification for BUG-026 found mtop's
  debug `fort.31/32/33` in scratch (left by that deck's `-mtop`
  run an hour earlier); `printSYBD`'s `status='new'` open of
  `fort.31` failed, and `makeSYBD.py` then parsed the debug
  numbers as the band file. So this is not only loen: every
  path that opens a fixed `fort.NN` with `status='new'` is
  exposed to a stray file from another path, and mtop today
  scatters 26 of them.

**CANDIDATE H -- `-scfsybd` (job 108), once it runs, is an SCF
over the band path with no band output (found 2026-08-17
verifying BUG-027; both o3 decks, both instrumented builds).**
- With BUG-027 fixed the job completes: `initializeKPoints(1)`
  takes its SYBD branch and REPLACES the SCF mesh with the 297
  equal-weight path points, the SCF converges on them (7
  iterations, E = -103.44517 Ha; the mesh SCF on the same deck
  gives -103.50073 Ha -- a different, physically meaningless
  ground state, since a 1-D path is not a zone integral, DESIGN
  1.6f), and the SCF file gains a `0297_GXMGRXMR` group holding
  matrices for those 297 points. Nothing prints bands:
  `printSYBD` is called only from `bandPSCF` (`imago.F90:896`);
  `mainSCF` has never referenced `doSYBD_SCF` except in the
  BUG-024 atomPerm guard. `imago.py` then runs `makeSYBD.py`,
  which dies on the missing `fort.31`, and the script still
  exits 0 because its only success gate is fort.2, which the
  Fortran did write.
- So job 108 has never produced a band structure on this code
  base, and now that it runs it silently converges an SCF on the
  wrong k-point set. Same family as candidate D (a job on the
  menu that does not do what its name says). What `-scfsybd`
  should MEAN needs the programmer: the natural reading is "run
  the SCF on the deck's mesh, then walk the path in the same
  invocation" (a converged potential feeding a `bandPSCF`-style
  pass without a second executable start), which the code does
  not have; the alternative is to retire job 108 and let
  `-sybd` after `-scf` be the way. Either way the SYBD branch of
  `initializeKPoints(1)` (SCF pass) should not silently
  replace the SCF mesh. Also worth ruling with it: whether a
  failed secondary job (`makeSYBD.py`, `imagoKKc`, ...) should
  fail the script -- today it cannot.

**CANDIDATE I -- `imago.py` dies with EEXIST when the deck's
`intermediate` link is DANGLING (found 2026-08-18 running the
PF1 baselines; PUNTED with H, C, D, F -- recorded only).**
- `imago.py` (project-setup block, ~line 1066) tests
  `os.path.exists(intermediate)`; for a symlink whose target
  directory does not exist that returns False, so the code takes
  the "no link yet" branch and calls `os.symlink`, which fails
  with `[Errno 17] File exists`. The intended "link exists but
  points elsewhere -> set aside as intermediateFIXME" branch is
  never reached, because it sits behind the wrong test.
- How it arose live: a first baseline job sourced `imagorc` with
  a positional argument in scope (the nanoHUB install-root
  hook), which set `IMAGO_TEMP` to node-local `/tmp`; the run
  created the link, then failed for another reason; on a
  different node the link was dangling and every later run of
  that deck died at once. Any deck whose scratch has been
  removed (e.g. by `tidy_scratch`, or a lost `/tmp`) hits the
  same path.
- Fix shape for ruling: `os.path.lexists()` for the "is there a
  link at all" test, then the existing points-elsewhere branch
  handles a dead link exactly like a wrong one. One line.

**CANDIDATE G -- ACCEPTED as BUG-027 and FIXED 2026-08-17 (ledger
entry) -- `-scfsybd` (job 108) dies in `initHDF5_SCF`
before its SCF starts: the k-point group name overflows its
own variable (found 2026-08-16 verifying BUG-026 on the SCF
side).**
- `hdf5SCF.F90:127`: `write (kPointName, fmt="(a,1a)")
  kPointName, highSymKPChar(j,i)` inside the SYBD naming loop.
  `kPointName` is `character*17`; the item list is that same
  17-character variable plus one more character, so the FIRST
  append is 18 characters into a 17-character internal file:
  `Fortran runtime error: End of record`. The variable is also
  both the internal unit and an item of the same write, which
  the standard forbids. The PSCF twin (`hdf5PSCF.F90:119-124`)
  does the same job correctly -- `numPathKP` then `"_"` by
  formatted write, then one character per position by substring
  assignment `kPointName(charCount:charCount) = ...`.
- Consequence: `-scfsybd` has never reached its SCF on this
  code base (job 108 was not among the six sweep families, which
  ran the PSCF forms). Both variants; the group name is built
  the same way in each.
- Fix shape: mirror the PSCF twin (substring assignment,
  `numPathKP` + `"_"` prefix), and let both routines share one
  name-builder so the two files cannot drift again.

**ACCEPTED as BUG-023 and FIXED 2026-08-16 (ledger entry; the
decision moved into `init_exes`): the SYBD gamma demotion tests
the legacy executable name.**
`imago.py:1533`: before a band-structure job (job_id 108/208)
the script demotes the gamma executable to the general one via
`if exe.startswith('g'): exe = exe[1:]` -- the old OLCAO
convention of a `g`-PREFIXED gamma binary. The current name is
`imagoG`, suffix-marked, so the test never fires, and a
gamma-deck `-sybd` run would keep `imagoG` for a k-path walk
the gamma binary cannot perform. Unreachable while BUG-020
stood (nothing selected imagoG); live again now that it is
fixed. Fix shape: test the current naming (the `G` suffix) and
strip it, or better, derive both names from one place so the
next rename cannot split them again.

**RESOLVED 2026-08-16 -- NOT A DEFECT IN EITHER VARIANT; it
exposed a k-point sentinel inversion (next candidate) and a
harness trap.** The bisection ran both binaries fresh on
byte-identical inputs and compared the HDF5 intermediates
dataset by dataset. The first differing quantity was not an
integral but the k-point itself: the canonical Gamma file
(`1 1 1`, shift `0 0 0`) is resolved by `kpoints.f90`'s mesh
formula `k = (i - 1 + s)/n - 1/2` to k = (-1/2, -1/2, -1/2) --
the zone corner R -- and the complex binary sampled R with
phases of -1 on the odd cells while `imagoG` computes at Gamma
by construction. Given an explicit style-0 k-point at (0,0,0),
the complex binary reproduces `imagoG` EXACTLY: raw pair
accumulations, core-valence and core-core matrices, the
orthogonalized overlap (diagonal 1.64434995 in both), and the
entire 50-iteration SCF trajectory line for line (fresh decks
`jobs/knbo3/cubic/bisect2_g` and `bisect2_c`, current-source
release binaries; the installed binary agrees byte for byte).
So `imagoG`'s numerics are validated against the complex
arithmetic at Gamma -- the first such comparison ever -- and
the oscillation to the 50-cap is what this 5-atom cubic cell
does under Gamma-only sampling in BOTH variants (June's Phase
0d record was that behaviour, correctly computed). A stray
mid-bisection result that made the complex binary look
k-blind (Gamma == R to eight digits) was a deck-name reuse
trap, recorded in the harness list above. The original record
follows for reference. Fresh decks, byte-identical inputs
(`diff -r` verified): the complex binary's first iteration
gives total energy -102.06884276 and it converges in 13
iterations to -103.79932729 with a 0.198 au gap -- a proper
insulator. `imagoG`'s first iteration gives -100.73536664 --
already different where the variants should be numerically
equivalent -- and it then oscillates to the 50-iteration cap,
never below convergence 0.2, with the gap bouncing near zero
and the run intermittently classifying the system as metallic.
Both trajectories are deterministic: today's `imagoG` run
reproduces June's Phase 0d trajectory to every printed digit
(that June record read as a threshold artifact at the time; it
was this), which also proves the compile-verified-only gamma
changes since June did not alter imagoG's SCF numerics -- a
free A/B of that work. No prior A/B ever compared imagoG
numerics; every one ran complex-only. Evidence decks:
`jobs/knbo3/cubic/phase3_asan_g` (fresh imagoG, release
binary) and `jobs/knbo3/cubic/phase3_fresh_complex_ctrl`
(fresh complex control, run via the installed pre-fix
`imago.py` whose stale checker still selects the complex
binary on a gamma deck). NOT connected to BUG-021 (the
`gaussOverlapNP` read below): with that fix in, the SNaN
`imagoG` run reproduces the same divergent trajectory digit for
digit and completes all 50 iterations without a trap, so no
uninitialized-real read anywhere in the SCF path is the cause.

**ACCEPTED as BUG-022 and FIXED 2026-08-16 by option (a) below,
through the chain (DESIGN 3.6/3.8/3.9 -> PSEUDOCODE 4c.4 ->
`kpoints.f90`; ledger entry has the verification): the Gamma
sentinel and the mesh formula are inverted with respect to each
other.** Found by the bisection above. The record as written for
review:

*What the chain says (three statements that cannot all hold):*

- DESIGN 3.8 and the code (`kpoints.f90:980-983`): mesh points
  are `k = (i - 1 + s)/n - 1/2`, i = 1..n.
- DESIGN 3.9: "`s = 0` places a sample on the origin (Gamma-
  centred); `s = 1/2` centres the samples between nodes, so
  Gamma is absent."
- DESIGN 3.6: "on an axis with a single point the shift becomes
  that lone point's absolute coordinate", and the canonical
  Gamma file is therefore `1 1 1` with shift `0 0 0`.

3.6 and 3.9 both assume the un-offset formula `(i - 1 + s)/n`.
Under the coded formula the truth per case is:

- `n` even, `s = 0`: Gamma present (the point `(i-1)/n = 1/2`).
- `n` even, `s = 1/2`: Gamma absent.
- `n` odd, `s = 0`: Gamma ABSENT (`(i-1)/n` never equals 1/2).
- `n` odd, `s = 1/2`: Gamma PRESENT (standard Monkhorst-Pack).
- `n = 1`, `s = 0`: the lone point is at -1/2 (zone corner).
- `n = 1`, `s = 1/2`: the lone point is at 0 (Gamma).

*The single-point rule compounds it:* `resolveShift`
(`kpoints.f90:1699-1701`, implementing 3.6) zeroes the shift on
any single-point axis, so under the coded formula a style-1
request can NEVER put a lone point at the origin.

*Measured on the cubic deck (complex binary):*

- Canonical Gamma file (`1 1 1`, shift `0 0 0`) resolves to
  (-1/2, -1/2, -1/2) = R; the log prints
  `Kpoints ... -0.41313600` on all three axes (= -1/2 x 2pi/a).
- Explicit `-kpshift 0.5 0.5 0.5` on `1 1 1`: the shift is
  dropped by the single-point rule; also resolves to R.
- Hand-written style-0 list with one point at (0,0,0): the only
  way to reach Gamma; reproduces `imagoG` exactly.

*Consequences:*

- Since the July mesh rework, every complex-binary run of a
  "Gamma" deck has sampled R -- and thanks to BUG-020 that was
  EVERY Gamma deck.
- Every odd-count `s = 0` mesh has been a Gamma-free mesh while
  labelled Gamma-centred.

*Fix options (a DESIGN decision, not a code one):*

- (a) Drop the `- 1/2` from the formula (standard Gamma-centred
  convention). 3.6, 3.9, the sentinel and `check_gamma_kp` all
  become true as written. Cost: every odd-count mesh moves,
  which touches stored convergence baselines and the guidance
  database keyed on meshes.
- (b) Keep the formula; rewrite 3.6/3.9 and the sentinel around
  it (Gamma = `1 1 1` with shift 1/2), and change the single-
  point rule to FORCE the half shift instead of zeroing it.

The programmer chose (a) (baselines and the guidance database
are recomputable). Why the `-1/2` was there, so nobody restores
it: it is the classic Monkhorst-Pack prescription
`(2m - n + 1)/(2n)` = `(m + 1/2)/n - 1/2` with the built-in half
offset promoted to a parameter -- inherited from the initial
commit, and still built literally by the legacy `makeKPoints`
program (which then SUBTRACTS its shift, a third convention, and
whose single-point case places a non-Gamma point at
(0.125, 0.25, 1/3) -- the ancestor of DESIGN 3.6's old "shifted
mean-value sample" wording). No live consumer needed the offset:
tetrahedra and the MTOP map are index-based and the fold
compares modulo 1.

**ACCEPTED as BUG-021 and FIXED 2026-08-16 (see the ledger
entry; the mechanism turned out to be the reader loops, not the
kernels): `gaussOverlapNP` reads an uninitialized real in its
overlap accumulation (`integrals.F90:1909`), BOTH variants;
BLOCKED the SNaN pass.** As first recorded:
with BUG-019 fixed, fresh SNaN runs of both binaries trapped
at the same statement during `setupSCF` integral setup
(`imago.F90:337`): the accumulation `pairXBasisFn2(...) =
pairXBasisFn2(...) + oneAlphaPair(:currentlmAlphaIndex(...),
currentlmIndex(m,2)) * currentBasisFns(...)`. The accumulator
`pairXBasisFn2` is zeroed over its used range at line 1804
(every sibling routine carries the same zeroing), so the
suspect operand is `oneAlphaPair`: a fixed 16x16 local filled
per alpha pair by the integral kernels, read here at row range
`:currentlmAlphaIndex(alphaIndex(1),1)` and a column the
kernel may never have written for low-angular-momentum pairs
-- the same generated-kernel-coverage family as BUG-014's
`preFactor` gaps. Adjudication needs the kernel read: which
elements does the generated code actually write, per l1/l2
switch? Until fixed this blocks SNaN for the plain SCF and for
any fresh-deck pipeline that passes through SCF setup, on both
variants.

## Decisions log

- **Phase 2 mechanism:** multi-agent workflow (parallel subagent
  fan-out), chosen 2026-06-25.
- **Phase 2 resequenced (2026-08-12):** the open-ended nine-group
  fan-out is deferred behind cheaper evidence. Rationale: every
  ledger finding to date was SEEDED by a tool (a warning, a live
  run, a generator comparison) and settled by targeted reading
  around the seed; none came from open-ended reading. New order:
  (1) harvest the RELEASE-build `-Wuninitialized` and
  `-Wmaybe-uninitialized` tranche -- the optimizer's flow
  analysis fires only at -O2 and above, so the audit-build logs
  Phase 1 was scored on never contained this family -- and
  adjudicate those sites seed-first, definite hits before
  maybes; (2) run Phase 3 runtime instrumentation (asan,
  valgrind, SNaN+FPE) ahead of any fan-out, since it hunts the
  leak/uninit classes better than static reading and its
  findings are observed rather than inferred; (3) only then
  reassess a SHRUNKEN Phase 2: a mechanical diff of the
  preprocessed real-vs-complex texts feeding a small
  verification pass, an HDF5 handle-balance check, and the
  parallel-hazard inventory. Candidate findings are reviewed by
  the programmer BEFORE receiving BUG numbers.
- **Standing release-build warnings: manifest, not source
  separation (2026-08-13).** The `-Wmaybe-uninitialized` family
  fires only at -O2 and above, so the release build permanently
  shows the adjudicated-benign tranche groups that the audit
  build -- the tree the zero-warning doctrine was scored on --
  can never show. Leaving that standing list unguarded is
  exactly what the doctrine forbids, so route 3 (move the class
  out of the audit) is made checkable:
  `dev/tools/release_warning_manifest.tsv` records the expected
  (variant, file, class, variable) groups, and
  `dev/tools/check_release_warnings.py` diffs fresh per-variant
  from-clean build logs against it, printing loudly and exiting
  nonzero on any NEW or VANISHED warning. The manifest is
  refreshed only via `--write-manifest`, after the change to the
  expected set has been reviewed and recorded here. The tool
  lives under `dev/tools/` as campaign harness, beside the
  document that governs it, not under `src/`. A full
  gamma/non-gamma source separation was considered for the same
  problem and REJECTED: measurement showed the benign groups
  are guard-condition optimizer blind spots orthogonal to the
  variant split (a potentialUpdate.F90 home to several of them
  never branches on GAMMA, and both separated trees would keep
  the whole list), while the split would duplicate roughly 22k
  lines of shared physics across 22 GAMMA-branching files to
  dissolve only the four unused-dummy sites.
- **Generated integral files:** `gaussIntegrals.f90` (135K lines)
  and `gaussIntegrals.vec.f90` (39K lines) are machine-generated
  and treated as *trusted*. They receive only a structural
  spot-check (allocate/deallocate balance, interface sanity), not
  a full read. Their *generator* programs are a separate, later
  effort; a hand-bug in the output is really a generator bug.
- **Phase 0 sequencing:** proceed slowly and carefully through the
  build-system work, with the stabilization doctrine above as the
  guaranteed off-ramp so the working compile process is never put
  at risk.
- **BUG-007 physics answer (2026-08-10):** a fitted neutral-atom
  charge coefficient can never be negative (programmer verified),
  so the complex-sqrt detour in `field.F90` was unnecessary and is
  now a plain real square root.
- **BUG-008 disposition (2026-08-10):** the four unreachable
  SCF-blending routines are RETAINED behind an `#if 0` guard, not
  deleted -- they are an Anderson-mixing convergence effort the
  programmer intends to return to. Guard chosen over per-line
  commenting so the bodies stay byte-for-byte intact.
- **Phase 3 exit criterion narrowed to the parallelization
  targets (2026-08-18).** The programmer ruled candidates H, C,
  D and F very low priority and PUNTED them, together with the
  open BUG-010 and the deferred BUG-013/014, until after the
  parallelization work; only what could block that work is
  cleared now. The reasoning: TODO A3-A6 restructure the SCF
  core (`integrals.F90` alpha-pair loops, the precision kind,
  the `elecStat`/`exchCorr` grid loops, the secular solve) and
  the `-optc` re-entry into the same integral routines, and
  those paths are clean under asan and SNaN on both variants;
  the punted candidates all live on PSCF-only job menus (SYBD,
  force, MTOP, loen) that A3-A6 do not touch. What was cleared
  as the exit set: BUG-027 committed (`9f21e96`), the three
  outstanding `-optc` cells run clean, and one bounded valgrind
  memcheck pass of the plain SCF on both variants (below). The
  Phase 2 "shrunken fan-out" is likewise not a gate: PF4's
  parallelization-hazard sweep in `dev/campaigns/performance.md` is the
  reading pass that matters next and supersedes it.
- **Verification protocol (2026-08-10):** byte-identity is judged
  between two fresh copies of the KNbO3 job run with the old and
  new binaries -- never between a fresh run and the accumulated
  reference outputs, which drift with every restart.

## Doctrine: drive the warning count to ZERO

Adopted 2026-08-09, during Phase 1, and it changes what the sweep
is for.

A warning that has been investigated once and found harmless does
not stay investigated. It sits in the log, and the next person to
read that log -- or the same person six weeks later -- has to
re-derive the same conclusion from the same code. There are far
too many to hold in a human head, so in practice nobody
re-derives anything: they learn to skim past warnings, and the
one that matters goes past with the rest.

So the target is not "understand the warnings." It is **no
warnings**, by one of three routes, in this order of preference:

1. **Fix the code**, when the warning names something real.
2. **Make the warning structurally impossible**, when the code is
   correct but only by a convention a future edit could break.
   BUG-001 below is the model: the pointers were nullified by
   hand at four sites and it worked; default initialization makes
   it a property of the type instead of a habit, and the warning
   disappears because the situation it warns about can no longer
   arise.
3. **Move the class out of the bug audit**, when it is a real
   diagnostic about something other than correctness.
   `-Warray-temporaries` is the case in point: 187 of them, none
   a bug, every one a hidden array copy that the PERFORMANCE
   campaign wants and this one does not.

What is NOT acceptable is a standing list of known-benign
warnings, because that list is indistinguishable from a standing
list of unread ones.

**A caution that Phase 1 produced immediately.** Silencing a
warning can introduce a defect. The naive fix for BUG-001 -- add
`=> null()` everywhere a pointer is declared -- would have given
two LOCAL pointers the implicit SAVE attribute, making the
routine non-reentrant: a PARALLEL-HAZARD, manufactured by a
campaign that exists partly to find them. Type components take
default initialization; local pointers take an executable
`nullify`. Check what a silencing edit actually means before
making it.

## Findings ledger

Ordered by severity (S1 first).

### BUG-001 -- list-node pointers had undefined association status
- File:     `src/imago/bond3C.F90:16-52` (module O_Bond3C types),
            uses at `:309`, `:371`
- Variant:  [BOTH]
- Category: PTR
- Severity: S4  (+ the silencing edit had a PARALLEL-HAZARD trap)
- Status:   fixed 2026-08-09
- Evidence: `-Wmaybe-uninitialized` on `currentNode2` and
            `currentNode3` in the audit build, twice each (once
            per variant).
- Analysis: **The warning was a false positive as a bug report,
            and a true positive as a fragility report.** The three
            linked-list types declared five pointer components
            with no default initialization, so a freshly allocated
            node had UNDEFINED association status -- and
            `associated()` on an undefined pointer is undefined
            behaviour, not a question with an answer. The code
            compensated by nullifying every one by hand: all list
            heads at `:259-261` before the main loop, and each new
            node's components at `:331`, `:334`, `:412`. Verified
            by reading that this covers every path, so the `else`
            branches at `:309` and `:371` can never be reached
            with an unset cursor. No defect in behaviour.
- Fix:      `=> null()` on the four type COMPONENTS, making the
            invariant structural. An executable
            `nullify (currentNode2, currentNode3)` for the two
            LOCAL pointers -- deliberately not `=> null()`, which
            would confer implicit SAVE and break reentrancy.
            Verified: both variants recompile with the warning
            gone and no new diagnostic.

### BUG-002 -- an unsound test recovers a boolean the caller knew
- File:     `src/imago/integrals3Terms.F90:1057` and `:1377`
            (both inside gaussKOverlap)
- Variant:  [COMPLEX]
- Category: NUM  (+ LOGIC)
- Severity: S4 -- latent only; see the consequence note
- Status:   fixed 2026-08-10
- Evidence: `-Wcompare-reals` on `sum(PlusG(:,:)) == 0.0_double`.
- Analysis: `plusG` is a 3x3 matrix and the two callers pass
            either `zeroVectors` or `recipVectors`. The routine
            recovers WHICH call it is by summing all nine
            components and testing against exactly zero. That is
            unsound in principle: a reciprocal lattice whose
            components cancel would sum to zero while being
            nothing like the zero matrix, and the routine would
            take the wrong branch.

            CORRECTED 2026-08-10: the original entry claimed both
            branch pairs were behaviourally identical. That is true
            only at the first site (log strings). At the second the
            branches call `ortho3Terms(8,...)` versus
            `ortho3Terms(9,...)`, and that code selects WHICH HDF5
            dataset family the results are written under -- plain
            KOverlap or KOverlapPlusG. The unsound test was already
            load-bearing: a misfire would silently file results
            under the wrong name.
- Fix:      Pass the distinction instead of deducing it. Done: a
            `plusGVariant` logical argument, set `.false.`/`.true.`
            at the four call sites in `imago.F90`, replaces both
            tests -- correct by construction, no floating-point
            comparison. In the same change the `plusG` matrix
            argument itself was commented out rather than deleted,
            at the programmer's direction: the flag was its last
            live use, but it belongs to the disabled +G pathway
            whose physics is an open question (BUG-010), so the
            full infrastructure -- argument, declarations, callers'
            zeroVectors/recipVectors -- stays in the source,
            commented and documented, ready to re-instate. Verified
            by paired A/B: byte-identical data outputs.

### BUG-003 -- zgetrf is called without an explicit interface
- File:     `src/imago/mtop.F90:847`
- Variant:  [BOTH]
- Category: IFACE
- Severity: S3  (+ PARALLEL-HAZARD: none)
- Status:   fixed 2026-08-10
- Evidence: `-Wimplicit-interface`. It is one of only two such
            warnings left in the engine.
- Analysis: Without an explicit interface the compiler cannot
            check argument types, kinds, or shapes at the call
            site, so a mismatch is silent and corrupts memory
            rather than failing to compile. The call looks correct
            as written; the hazard is that nothing enforces it.

            **The codebase already has the convention this
            violates.** `interfaces.F90` wraps seven LAPACK and
            BLAS routines in explicit-interface modules --
            `O_LAPACKZHEGV`, `O_LAPACKDSYGV`, `O_LAPACKDPOSVX`,
            `O_BLASZHER`, `O_BLASDSYR`, `O_BLASZGERC` -- and
            callers `use` them. `zgetrf` is the one that skips it.
- Fix:      Add an `O_LAPACKZGETRF` module to `interfaces.F90`
            following the existing pattern, and `use` it in
            `mtop.F90`. Mechanical, and it brings the last
            unwrapped call into line.

            Done: interface-only module (no solver wrapper --
            zgetrf takes no work arrays, so unlike the seven
            solver modules there is no ceremony worth hiding), the
            `external :: zgetrf` declaration removed from
            matrixDet, and the call now compiler-checked. The
            engine's `-Wimplicit-interface` count is zero.

### BUG-004 -- an explicit allocate defeated by auto-reallocation
- File:     `src/imago/intgSaving.F90:793`; same class at
            `src/imago/mtop.F90:370` and `:853`
- Variant:  [BOTH]
- Category: ALLOC
- Severity: S4
- Status:   fixed 2026-08-09
- Evidence: `-Wrealloc-lhs`.
- Analysis: `currentPairGammaTranspose` is allocated to
            `(maxNumStates,maxNumStates)` and then assigned
            `transpose(currentPairGamma)`. In Fortran 2003 and
            later, assigning to an allocatable whose shape differs
            SILENTLY reallocates it to match the right-hand side.
            So the explicit allocate does not constrain anything:
            if the two shapes ever disagree the array quietly
            becomes whatever the expression produced, and the
            allocate reads as an intent the language then ignores.
- Fix:      A section assignment, `x(:,:) = ...`, at all three
            sites. A section cannot resize, so the allocated shape
            is enforced and any future mismatch becomes an error
            rather than a silent resize -- which is what each
            explicit `allocate` was trying to express in the first
            place.

            Choosing this over "drop the allocate" was possible
            because all three shapes are provably equal today, and
            that was checked rather than assumed:
            `currentPairGamma` is DECLARED
            `(maxNumStates,maxNumStates)` so its transpose is too;
            `stateStateMat` is allocated
            `(maxOccupiedState,maxOccupiedState,spin)` against a
            `unitary` of `(maxOccupiedState,maxOccupiedState)`; and
            `Ac = A` sits behind a guard that returns unless
            `size(A,1) == size(A,2)`, with `n` taken from A. So the
            edit preserves behaviour today and tightens what
            happens tomorrow.

            Verified: zero `-Wrealloc-lhs` in both variants, and a
            full SCF through optical output byte identical.

### BUG-005 -- a unitarity check summed the wrong quantity
- File:     `src/imago/mtop.F90:374` (computeMTOP)
- Variant:  [BOTH]
- Category: NUM
- Severity: S3 -- a diagnostic reports wrong, not the science
- Status:   fixed 2026-08-09
- Evidence: `-Wconversion`, COMPLEX(8) to REAL(8).
- Analysis: The line read
            `idenDiff = idenDiff + sqrt((1.0_double - unitary(m,m))**2)`
            with `unitary` complex, under a comment saying "compute
            the deviation from the identity matrix".

            For a COMPLEX z, `sqrt(z**2)` is not `abs(z)`. It
            returns plus or minus z on the principal branch, and
            assigning that to the real `idenDiff` then discarded
            the imaginary part. So the check accumulated
            `Re(1-u)` -- a SIGNED quantity that can cancel across
            the loop -- where it meant to accumulate a magnitude.
            A badly non-unitary matrix could therefore report a
            small deviation, which is the one thing a check like
            this must never do.
- Fix:      `abs(1.0_double - unitary(m,m))`, the magnitude the
            check was always after.

### BUG-006 -- cmplx() without a kind truncated to single precision
- File:     `src/imago/field.F90:2237` (the neutral-atom
            coefficients); the same idiom at `field.F90` x9 and
            `intgSaving.F90` x2
- Variant:  [COMPLEX]
- Category: NUM
- Severity: S2 at the one live site, S4 at the others
- Status:   fixed 2026-08-09
- Evidence: `-Wconversion`, "REAL(8) to default-kind COMPLEX(4)".
- Analysis: `cmplx(a,b)` returns DEFAULT kind -- single precision
            -- regardless of the kind of its arguments. The third
            argument is not decoration.

            At `field.F90:2237` the arguments were the
            double-precision `neutralCoeffs`, so every digit past
            the seventh was discarded before the square root and
            only then widened back to double. That is a real loss
            in a computed quantity.

            The other eleven uses pass 0 and -1, which are exact
            in single precision, so their VALUE never suffered.
            They were fixed anyway: the habit is what produced the
            live defect, and leaving eleven examples of it in the
            tree invites the twelfth.
- Fix:      `cmplx(..., double)` throughout.

### BUG-007 -- a complex square root whose result is thrown away
- File:     `src/imago/field.F90:2243`
- Variant:  [COMPLEX]
- Category: NUM (+ LOGIC)
- Severity: S4 -- the silent-zero hole was unreachable
- Status:   closed 2026-08-10; physics question answered
- Evidence: `-Wconversion`, COMPLEX(8) to REAL(8), surviving the
            BUG-006 fix.
- Analysis: `accumWaveFnCoeffsNeut` is REAL, and it is assigned
            `sqrt(cmplx(neutralCoeffs(:),0,double)/2 * weight/spin)`
            -- a complex square root whose imaginary part is then
            silently dropped.

            The `cmplx()` detour only earns its place if
            `neutralCoeffs` can be NEGATIVE, since that is the case
            a real `sqrt` cannot take. But if it ever IS negative,
            the complex square root is purely imaginary and this
            line stores ZERO, losing the value rather than
            reporting anything.

            So the code is either doing something unnecessary or
            hiding a hole, and which one depends on whether a
            fitted neutral-atom charge coefficient can go below
            zero. That is a physics question and was deliberately
            left to the programmer.

            ANSWERED 2026-08-10: the programmer verified the
            coefficient can never be negative -- which the site's
            own construction agrees with, since each entry is an
            electron count spread evenly over the QN_m orbitals of
            one QN_l. The complex detour was unnecessary, not a
            hole.
- Fix:      The assignment is now a plain real `sqrt` with the
            non-negativity invariant recorded in a comment at the
            site. Verified numerically inert by the paired A/B
            protocol (RESUME HERE above): byte-identical data
            outputs against the pre-change binary.

### BUG-008 -- two potential-blending routines are unreachable
- File:     `src/imago/potentialUpdate.F90:2033-2313`
            (blendPotentialsSCF) and `:2318-2557`
            (blendPotentialsTE)
- Variant:  [BOTH]
- Category: LOGIC (dead code)
- Severity: S4 -- nothing misbehaves; roughly 520 lines mislead
- Status:   resolved 2026-08-10; guarded out, kept for a return
- Evidence: three `-Wunused-dummy-argument` warnings that made no
            sense -- `firstTerm` unused while `numTerms` is used,
            and `totalEnergyRecord` unused by a routine whose whole
            purpose is blending by total energy.
- Analysis: The explanation is that neither routine is ever
            called. Every call site is commented out
            (`potentialUpdate.F90:1540, 1544, 1550, 1559, 1573`)
            and a search of the whole tree finds nothing but the
            definitions and their `end subroutine` lines.

            That also explains `firstTerm` specifically: the dead
            call sites all pass a literal 1, so a body that ignores
            it and starts from 1 was never wrong.

            The hazard is not misbehaviour, it is 520 lines of
            plausible physics that a reader will assume runs.
- Fix:      A decision rather than an edit, and the programmer's to
            make: delete them, or mark them clearly as retained on
            purpose. Deleting 520 lines of potential-blending logic
            is not something to do on the strength of a warning
            sweep.

            DECIDED 2026-08-10: the routines are part of an effort
            to improve SCF convergence (Anderson mixing) that never
            reached working form and WILL be returned to, so they
            are retained. The resolution also swept in
            `shiftPotentials` and `blendJointPotentials`, whose
            only call sites are commented out too -- the same
            effort, found unreachable by the same search. All four
            now sit inside a single `#if 0` / `#endif` guard with a
            banner comment naming the effort, the reactivation
            steps (delete the two guard lines, restore the call
            sites) and this entry. The guard was chosen over
            per-line commenting so the bodies stay byte-for-byte
            intact; gfortran was verified to emit nothing for the
            skipped block. The three nonsensical dummy-argument
            warnings are gone, and the paired A/B run (RESUME HERE
            above) confirmed the build is numerically unchanged.

### BUG-009 -- an unused argument that must NOT be "fixed"
- File:     `src/imago/bond3C.F90:717` (compute3CBO)
- Variant:  [BOTH]
- Category: IFACE
- Severity: S4 as found; S2 if someone had corrected it wrongly
- Status:   fixed 2026-08-09
- Evidence: `-Wunused-dummy-argument` on `kPointWeight` and `spin`
            in a bond-order routine -- which reads like the routine
            forgot to weight its result.
- Analysis: **It did not.** The weighting is already inside
            `chargeScaleFactor`, which the caller sets from
            `electronPopulation`, and that array carries the factor
            `kPointWeight/spin` within it. The optical code shows
            the same fact from the other side: `computePairs`
            DIVIDES by `kPointWeight/spin` to recover a plain
            zero-to-one occupancy from the same array.

            This is the reason the bucket was read rather than
            cleared mechanically. The obvious "fix" -- multiply the
            accumulation by `kPointWeight` since it is right there
            unused -- would count the weight TWICE and silently
            corrupt every bond order on a multi-k run. An unused
            argument can be an invitation to a bug rather than
            evidence of one.
- Fix:      Both arguments removed from the signature and from the
            three call sites, with the reasoning recorded at the
            routine so the question cannot be re-asked from a
            signature that still offers them.

### BUG-010 -- the KOverlapPlusG datasets duplicate plain KOverlap
- File:     `src/imago/integrals3Terms.F90` (gaussKOverlap, the
            disabled KOverlap2CIntg form); consumer at
            `src/imago/mtop.F90:286-294` via matrix codes 6-8 in
            `secularEqn.F90`
- Variant:  [COMPLEX]
- Category: LOGIC (possibly NUM if the answer is "wrong")
- Severity: S2 if the wrap step needs the shift; S4 if redundant
            -- UNRESOLVED, a physics question for the programmer
- Status:   CLOSED 2026-11-28 -- the answer is (2), redundant;
            the apparatus is deleted. Found 2026-08-10 while
            fixing BUG-002.
- Evidence: Reading, not a warning: the only line that ever used
            the `plusG` argument physically -- adding it to the
            k-displacement passed to KOverlap2CIntg -- is commented
            out, and has been since before the OLCAO import (the
            initial Imago commit already carries it disabled).
- Analysis: With the shift disabled, both gaussKOverlap
            invocations compute identical integrals, so the
            KOverlapPlusG datasets are byte-duplicates of plain
            KOverlap under a different name. Yet mtop reads the
            PlusG datasets deliberately, at exactly one place: the
            final link of each k-point string, where the walk
            wraps across the Brillouin zone boundary and the true
            displacement differs from an interior step by a full
            reciprocal lattice vector. So either (1) the wrap step
            uses an unshifted overlap where a G-shifted one
            belongs -- a per-string error of just the sort the
            BUG-005 unitarity check monitors -- or (2) the LCAO
            phase convention makes the two matrices genuinely
            equal, and the whole PlusG apparatus (second dataset
            family, matrix codes 6-8, the duplicate invocation) is
            redundant scaffolding.
- Fix:      Blocked on the physics answer. The revival recipe is
            preserved IN THE SOURCE, commented and documented, at
            the programmer's direction: the alternative signature
            and plusG declaration in gaussKOverlap, the plusG form
            of the four calls in imago.F90 with their zeroVectors
            and recipVectors support, and the shifted
            KOverlap2CIntg call itself, each annotated with a
            pointer here. A physics note above the KOverlap2CIntg
            call carries the full explanation. If the answer is
            (2), delete the apparatus instead. Note the question
            cannot be settled by running mtop until BUG-011 is
            fixed.
- Update:   2026-11-28. DESIGN 15.5 derives the answer on paper:
            it is (2). With the engine's Bloch sums the last link
            of a string carries the same operator and the same
            matrix as every other link, so the PlusG family is
            redundant, and the disabled +G form would be wrong.
            That is a derivation and not yet a measurement. The
            entry STAYS OPEN until DESIGN 15.15 check 6 has
            confirmed it on a run; the apparatus is then deleted
            in one step (PSEUDOCODE 41.14, TODO M7). Nothing in
            the source has changed.
- Closed:   2026-11-28. Measured: on a mesh with ONE k-point
            along a direction every string is its closing link
            alone. Zincblende SiC (4 occupied states) was run on
            a 1x4x4 mesh before and after a rigid translation by
            0.03 of the first lattice vector, and each of the 16
            strings changed its phase by 0.75398224 = 2 pi * 4 *
            0.03 to every printed digit, with the total
            polarization unchanged to nine digits. A closing link
            carrying b + G would have failed that. So the wrap
            step needs no shifted matrix. Deleted in one step
            (TODO M7): the KOverlapPlusG groups, datasets and
            attributes in both HDF5 integral modules; the second
            gaussKOverlap call on both paths and its plusGVariant
            argument; matrix codes 6-8 in readDataSCF and
            readDataPSCF; the disabled plusG forms in
            integrals3Terms.F90 and imago.F90. The polarization
            stage reads matrix codes 3-5 for every link. Six
            polarization decks reproduce their earlier results to
            all printed digits after the deletion. An HDF5 file
            written before the deletion still carries the PlusG
            groups; they are ignored.

### BUG-011 -- mtop dies silently after tetrahedron construction
- File:     unknown; last output from `src/imago/kpoints.f90`
            (the RESOLVED_KP_CLASSES emitter near `:1312`)
- Variant:  [COMPLEX] (mtop is #ifndef GAMMA)
- Category: LOGIC (+ a fail-loudly violation)
- Severity: S2 -- the mtop feature is unusable on this deck
- Status:   CLOSED 2026-08-16 by BUG-024, which names both
            defects recorded here: the death is `buildAtomPerm`
            reading point-op arrays the MTOP branch never
            allocates, and the changing RESOLVED_KP_CLASSES
            values are the emitter printing an `axisClass` that
            branch never computes. Found 2026-08-10 by the first
            live `-mtop` run ever recorded (no `command` file in
            the tree had one).
- Evidence: `imago.py -mtop` on the KNbO3 reduced deck: the
            Fortran run dies with no error message ("Fortran
            success file missing" is all the user sees), and its
            fort.20 ends immediately after the tetrahedron
            construction check. The RESOLVED_KP_CLASSES line
            prints `20 -1927434624 22014` on one run and
            `20 -1615442304 22047` on the next -- values that
            change between runs on the same binary are
            uninitialized memory being printed.
- Analysis: Not yet performed; recording the reproduction. The
            failure is bit-identical in shape on the pre- and
            post-BUG-002/003 binaries, so it is pre-existing and
            unrelated to those fixes. Two independent defects are
            visible already: whatever kills the run, and the
            uninitialized values reaching a structured output line
            that downstream tooling parses.
- Fix:      Pending investigation. Start at the
            RESOLVED_KP_CLASSES emitter in kpoints.f90 and at
            whatever runs next after the construction check; an
            IMAGO_CHECKS or asan build of the mtop path would
            likely name the death site directly.

### BUG-012 -- a public allocator no caller has ever used
- File:     `src/imago/forces.F90:39` (allocateIntegralsForce)
- Variant:  [BOTH]
- Category: IFACE
- Severity: S4
- Status:   fixed 2026-08-12 (removed)
- Evidence: `-Wunused-dummy-argument` on `numKPoints` led to the
            caller read the dummy-argument class requires, and
            the read found NO callers anywhere in the tree,
            case-insensitive.
- Analysis: computeForceIntg performs the identical three force
            matrix allocations inline (`forces.F90:212`-`218` at
            the time of removal), so the routine was superseded
            plumbing that survived because nothing referenced it.
            Read as a warning site alone it would have passed for
            one more variant-divergence dummy -- `numKPoints` IS
            used by its multi-k arm -- and the accepted-warning
            comment it would have received would have documented
            a routine that does not exist in any execution path.
            Only the caller search showed the truth.
- Fix:      Routine deleted. The inline allocations in
            computeForceIntg are unchanged and remain the single
            allocation site for the force matrices.

### BUG-013 -- the generator's -a path is broken (known, deferred)
- File:     `src/scripts/osrecurintg.py:1385` (main) against
            `src/scripts/osrecurintgana.py`; artifact is
            `src/imago/gaussIntegrals.f90`
- Variant:  [BOTH] (build tooling, not the engine)
- Category: IFACE
- Severity: S4 -- the working invocation is the explicit list
- Status:   recorded 2026-08-12; the programmer confirmed the
            breakage is known and will be resolved later. Not an
            open engine defect.
- Evidence: `osrecurintg.py -p -a` (production output, all
            integral types) dies with AttributeError: module
            'osrecurintgana' has no attribute 'nuclearbb'.
            Per the programmer, `-a` is not how the artifact is
            produced: the program is called with an explicit
            list of the required integrals. The invocation that
            matches the artifact's twelve subroutines, verified
            2026-08-12 to run to completion and reproduce them
            in the same order, is:
            `osrecurintg.py -p -o -k -e -n -m -mv -d -dk -dncb
            -decb -ko`
            THE COMMAND NOW HAS ONE MORE OPTION (2026-12-30). The
            artifact gained a thirteenth subroutine,
            `doverlap2CIntg`, the derivative of the overlap for
            the force (PSEUDOCODE 73.9), which the option `-do`
            writes. The invocation that reproduces the artifact
            is from that date:
            `osrecurintg.py -p -o -k -e -n -m -mv -d -dk -dncb
            -decb -ko -do`
            Without `-do` the generator still writes the twelve
            earlier subroutines unchanged, byte for byte, and
            the force code then fails to compile for want of the
            thirteenth.
- Analysis: with that explicit regeneration in hand, the whole
            135k-line artifact was compared against it at
            normalized statement level (continuations joined,
            spaces stripped, case folded): all 58,876 statements
            are IDENTICAL except two. One was the KOverlap
            prefactor declaration -- the Class 4 warning pair,
            synced to the generator's form. The other is a loop
            bound in dnuclear3CIntgCB where the artifact and the
            generator are BOTH defective in different ways; that
            is BUG-014, and it must NOT be "fixed" by syncing
            the artifact to the generator. The case and
            line-wrap style of the KOverlap section also differs
            from the current generator's output (the artifact
            predates the initial commit), which any future
            regeneration diff will show as bulk churn.
- Fix:      Deferred by the programmer. Until then, regenerate
            with the explicit list above, never `-a`.

### BUG-014 -- dnuclear3CIntgCB's eighth Boys order (deferred to g)
- File:     `src/imago/gaussIntegrals.f90:88127` (the m loop in
            dnuclear3CIntgCB) and the `boys` routine above it;
            generator side in `src/scripts/osrecurintgana.py`
- Variant:  [BOTH]
- Category: UNINIT (artifact) / BOUNDS (generator output)
- Severity: S4 today by the programmer's determination; S2 the
            day g-type orbitals join the basis
- Status:   recorded 2026-08-12; known to the programmer,
            deferred until g-type orbitals are added to the
            Imago method (not for a while). 2026-12-06: the
            programmer wishes it repaired with BUG-034; DESIGN
            24 / PSEUDOCODE 50 return eight orders from `boys`
            and let the generator's `do m = 1, 8` stand. Not
            yet reviewed; no code written. 2026-12-29: with
            the regenerated file in place, `dnuclear3CIntgCB`
            was compared with finite differences of
            `nuclear3CIntg` for every pair of angular momenta
            up to f-f, the branch of switch 136 included, and
            agrees to about 1e-10 of the largest derivative
            (`jobs/claude/force_derivative_integrals/`;
            `dev/notes/forces-integral-terms-2026-12-29.md`,
            section 2).
- Evidence: the single semantic difference the BUG-013
            statement-level comparison found in 58,876
            statements: the artifact initializes the Boys-order
            prefactors with `do m = 1, 7` where the current
            generator emits `do m = 1, 8`. In the artifact,
            `preFactorN` is dimensioned (8), filled to 7, and
            READ at index 8 in three statements of the final
            l1l2switch branch (switch 136), so those three
            products draw an uninitialized value. The
            generator's form is no fix: its loop reads `F(8)`
            while `F` is dimensioned (7) and `boys` exports only
            seven orders -- an out-of-bounds read in place of an
            uninitialized one. Inside `boys`, the small-T series
            path computes an eighth order internally (local `S`
            is dimension (8)) but discards it, and the analytic
            large-T path has closed-form expressions only
            through `F(7)`, so exporting order 8 requires
            deriving that expression, not just widening arrays.
            Corroboration: the optimized release build's
            `-Wmaybe-uninitialized` independently flags the
            artifact's read (`gaussIntegrals.f90:104198`) in
            both variants' compiles.
- Analysis: the programmer knows this issue: the top-order terms
            exist to support the derivative recursion's raised
            angular momentum, and the defect only becomes live
            once g-type orbitals are included in the method,
            which is future work. Until then the affected
            entries do not reach the returned integrals. Note
            the force path that calls dnuclear3CIntgCB is also
            currently unexercised by any recorded run.
- Fix:      Deferred with the g-orbital work, as one coordinated
            change: derive the analytic F(8), export eight
            orders from `boys` with `F` dimensioned (8), keep
            the generator's `do m = 1, 8`, and regenerate. Do
            NOT sync the artifact's loop bound to the generator
            before `boys` is extended -- that converts the
            uninitialized read into an out-of-bounds read.

### BUG-015 -- ETA is never set in the PBE correlation potential
- File:     `src/imago/potentialUpdate.F90:3913` (the PBE
            correlation section; declared at `:3781`)
- Variant:  [BOTH]
- Category: UNINIT
- Severity: S2 -- silently right by luck, NaN-poisons the SCF on
            the wrong stack bits
- Status:   FIXED and A/B-VERIFIED 2026-08-12 (paired `-optc` x2
            runs byte-identical, timestamps aside); found
            2026-08-12 by the release-build `-Wuninitialized`
            harvest (the tranche above), accepted by the
            programmer 2026-08-12
- Evidence: gfortran's definite (not "maybe") flow verdict: ETA
            is read at :3913 and assigned nowhere. Both
            variants' compiles agree.
- Analysis: the section is a copy of the Burke reference CORPBE
            routine, where `ETA=1.D-12` is a regularization
            constant inside `((1+/-ZET)**2+ETA)**(-1/6)` guarding
            the spin-polarization derivative at |ZET| = 1. This
            copy is the spin-restricted (ZET = 0) specialization:
            both terms collapsed to `(1D0+ETA)`, and the ETA
            assignment was dropped. So
            `GZ = ((1+ETA)**(-1/6) - (1+ETA)**(-1/6))/3`
            subtracts two identical terms (the source spells the
            exponents `-1D0/6D0` and `-1/6D0`, but both evaluate
            to -1/6): for any garbage with 1+ETA > 0 they cancel
            EXACTLY, GZ = 0,
            which is the correct spin-restricted value -- results
            are right, by luck, almost always. If the stack frame
            ever holds bits with 1+ETA < 0 (or a NaN pattern),
            the fractional power is NaN, GZ = NaN, and it
            propagates through HZ into the correlation potential
            and the whole SCF cycle.
- Fix:      APPLIED 2026-08-12, shape chosen by the programmer:
            `GZ = 0D0` stated directly, with a comment giving the
            symmetry argument (phi(zeta) is even in zeta, so its
            derivative vanishes at zeta = 0). At the programmer's
            direction the reference form is RETAINED as
            commented-out code, and ETA's declaration is likewise
            retained commented-out beside the other correlation
            locals with a pointer to that block, so restoring the
            general formula restores both together.

### BUG-016 -- gamma force dump reads stale loop indices
- File:     `src/imago/forces.F90:850` (end-of-routine force
            matrix print, gamma branch)
- Variant:  [GAMMA]
- Category: BOUNDS
- Severity: S2 -- memory-unsafe reads and garbage output
            whenever the gamma force path runs (currently
            unexercised by any recorded run)
- Status:   FIXED 2026-08-12, compile-verified only -- no
            recorded run reaches the gamma force dump, though the
            fixed binary passed the SCF-path A/B; found
            2026-08-12 adjudicating the `-Wmaybe-uninitialized`
            tranche ('q' may be used uninitialized), accepted by
            the programmer 2026-08-12
- Evidence: the complex branch of the same print block writes
            `valeValeF(m,l,k,j,i)` using its own loop indices.
            The gamma branch loops over i (xyz), j (spin), and l
            but prints `valeValeFGamma(:,l,q,r)` -- and q, r are
            not loop variables there. They hold whatever the
            save loops above left behind: a completed
            `do q = 1, spin` / `do r = 1, 3` exits with
            q = spin+1, r = 4.
- Analysis: every print statement therefore reads
            `valeValeFGamma(:,l,spin+1,4)` -- out of bounds on
            BOTH trailing dimensions of the
            (valeDim,valeDim,spin,3) array -- and emits the same
            wrong slice for every (i,j) combination instead of
            walking the spin and direction axes. A `-fcheck=all`
            build aborts here the first time the gamma force
            dump executes. The compiler surfaced it as
            "maybe-uninitialized" only because the zero-trip
            possibility of the atom loops is the one path where
            q is never assigned at all.
- Fix:      APPLIED 2026-08-12: the print now reads
            `valeValeFGamma(:,l,j,i)`, mirroring the complex
            branch's index use.

### BUG-017 -- the GGA spin-gradient clamp misses its spin guard
- File:     `src/imago/potentialUpdate.F90:958-966` (GGA
            ray-point loop)
- Variant:  [BOTH]
- Category: UNINIT
- Severity: S4 -- a real uninitialized read, consequence-free
            today
- Status:   FIXED and A/B-VERIFIED 2026-08-12 (paired `-optc` x2
            runs byte-identical, timestamps aside); found
            2026-08-12 adjudicating the `-Wmaybe-uninitialized`
            tranche, accepted by the programmer 2026-08-12
- Evidence: the spin-difference gradient sums SXS/SYS/SZS are
            assigned under `if (spin == 2)` and consumed
            (written into exchCorrRhoSpin) under
            `if (spin == 2)`, but the smallThresh clamp between
            those sits under `if (GGA == 1)` alone. Every
            spin-restricted GGA ray point therefore compares
            three garbage values against smallThresh.
- Analysis: consequence-free as written: the clamp writes back
            only to the locals, and nothing reads them when
            spin == 1 (a NaN bit pattern simply skips the
            clamp). But it is undefined behavior standing one
            refactor away from mattering, and it is exactly the
            read the compiler flagged.
- Fix:      APPLIED 2026-08-12: the three clamps now sit under
            the same `spin == 2` guard their assignments and
            their consumers carry, with a comment saying why.

### BUG-018 -- PSCF teardown orphans the radial-function arrays
- File:     `src/imago/atomicTypes.f90` (type declaration,
            `cleanUpRadialFns`, `cleanUpAtomTypes`)
- Variant:  [BOTH] -- shared module, though observed only on the
            complex binary (the only variant with Phase 3
            runtime coverage so far)
- Category: LEAK
- Severity: S4 -- exit-time leak today, structural tomorrow
- Status:   FIXED 2026-08-14, leak-verified by an asan rerun;
            found 2026-08-13 by the Phase 3 LeakSanitizer pass,
            accepted by the programmer 2026-08-14; paired A/B
            still to run with this batch's other fixes
- Evidence: every PSCF-family run leaked 6480 bytes in 6
            allocations (3 atom types x 2 arrays on KNbO3);
            plain SCF runs were clean. `readAtomicTypes`
            allocates the pointer components `coreRadialFns` and
            `valeRadialFns` per type; the only routine freeing
            them, `cleanUpRadialFns`, is called solely from
            `setupSCF`, so the SCF path sheds them mid-setup.
            The PSCF path instead reached `cleanUpAtomTypes`,
            which deallocated the parent `atomTypes` array
            without touching the two components -- orphaning
            them.
- Analysis: exit-time and small on this deck, but it scales with
            atom-type count and becomes a live in-process leak
            for any future path that tears down and re-reads
            atom types inside one process (driver loops, library
            embedding, the parallelization work). The components
            also had UNDEFINED association status before first
            allocation -- the BUG-001 class -- which the fix
            settles as a prerequisite.
- Fix:      APPLIED 2026-08-14, shape 1 by the programmer's
            choice: `cleanUpAtomTypes` is now a complete
            teardown. Three parts: the two components are
            default-initialized to `null()` in the type
            declaration (defined association status from the
            moment `atomTypes` exists); `cleanUpRadialFns` now
            nullifies after each deallocation so the early SCF
            shed leaves a defined "gone" state; and
            `cleanUpAtomTypes` frees both components behind
            `associated()` guards before deallocating the
            parent. The rejected alternative (calling
            `cleanUpRadialFns` from `cleanUpPSCF`) would have
            left the invariant "free the components before the
            parent" enforced nowhere, for each future caller to
            rediscover. Verified: both asan variants rebuilt
            clean (`bug018_asan_{real,complex}.log`), the
            overlay copies refreshed, and the o3 `-optc` rerun
            that previously reported the leak -- run with
            `IMAGO_BIN` pointing at the asan overlay, 4m11s, so
            demonstrably the instrumented binary -- now runs
            sanitizer-silent to Program Sequence Complete.  (A
            first verification attempt silently ran the
            installed release binary and proved nothing; the
            harness trap is recorded in the Phase 3 harvest
            section.)

### BUG-019 -- readPACSControl converts an uninitialized real
- File:     `src/imago/input.f90` (`readPACSControl`)
- Variant:  [BOTH]
- Category: UNINIT
- Severity: S4 -- consequence-free when PACS is off, but a PACS
            run whose core-state list has no entry matching the
            excited QN pair would carry garbage into live state
- Status:   FIXED 2026-08-14; found 2026-08-13 by the Phase 3
            SNaN+FPE pass (which it BLOCKED at parse time on
            every deck), accepted by the programmer 2026-08-14
- Evidence: the PACS block is parsed for every run.  The trio
            `firstInitStatePACS`/`lastInitStatePACS`/
            `totalEnergyDiffPACS` is filled by the core-state
            loop only for the entry matching the excited QN pair
            from the command line; the two integers were
            zero-initialized before the loop, the real was not
            -- an asymmetry that reads as an oversight.  The
            unit conversion `totalEnergyDiffPACS =
            totalEnergyDiffPACS / hartree` then runs
            unconditionally, so with PACS off (or no matching
            entry) it divides an undefined real: SIGFPE under
            SNaN init at parse, silently-stored garbage in
            production.  The four sibling PACS reals are read
            unconditionally from the file and are always
            defined; this was the only conditionally-assigned
            one.  Same silently-right-by-luck shape as BUG-015.
- Fix:      APPLIED 2026-08-14, the programmer's choice: one
            line, `totalEnergyDiffPACS = 0.0_double` beside the
            existing zero-inits, with the comment extended to
            cover the trio and say why zero must be defined
            before the unconditional conversion.  Verified: both
            SNaN variants rebuilt clean
            (`bug019_snan_{real,complex}.log`), and the fresh o3
            run under the rebuilt binaries passes the former
            trap site -- the SNaN pass now reaches integral
            setup, where it trapped at the NEXT candidate
            (`gaussOverlapNP`, see the Phase 3 harvest section).

### BUG-020 -- check_gamma_kp parsed stale offsets; imagoG was
### never selected after the July k-point grammar change
- File:     `src/scripts/imago.py` (`check_gamma_kp`; the new
            label helper `_kp_value_tokens`)
- Variant:  selection layer (script) -- gates which variant runs
- Category: STALE-MIRROR
- Severity: S3 -- no wrong numbers, but every gamma deck since
            July silently ran the slower complex binary, the
            gamma executable lost all live coverage, and a
            style-0 file with `-scftetradiag 1` would crash the
            script on a missing token
- Status:   FIXED 2026-08-14; found 2026-08-13 (the Phase 3 SNaN
            crash line printed the invoked command for a deck
            regenerated `-kp 0 0 0`), accepted by the programmer
            2026-08-14
- Evidence: July's LAT work made `readKPoints` read
            `NUM_TETRA_DIAGONALS` and `SYMMETRIZE_LAT_PARTIALS`
            for ALL style codes before the style branch
            (`kpoints.f90:274-276`), shifting every later field
            down four lines.  `check_gamma_kp` still read
            `lines[5]`/`lines[7]`, so a style-1 gamma file was
            misread as `[4]` vs `[1,1,1]` and every style
            returned False.  Its docstring claimed the layouts
            were mirrored from `readKPoints`; they no longer
            were.
- Fix:      APPLIED 2026-08-14: values are located by LABEL via
            `_kp_value_tokens`, mirroring how the Fortran side
            reads the file (`readAndCheckLabel` then the value
            line), so an inserted or reordered field cannot
            silently shift what the script reads, and a missing
            label exits loudly naming the file and field --
            never a silent False, which is the failure mode that
            hid this defect.  Verified three ways: the new
            regression suite `src/tests/test_imago_gamma_kp.py`
            (9 tests: all three styles, the tetra-settings axis
            that broke, and the loud-failure contract; the
            companion makeinput gamma tests stay green);
            unit-level checks on the real deck files (cubic
            gamma True, o3 4x4x4 False); and direct observation
            of a live run invoking `imagoG 2 0 0 0 0 0` on the
            cubic deck (the first imagoG selection since July)
            while o3 runs still select `imago`.
- Note:     the coverage this restored immediately exposed the
            imagoG SCF divergence candidate recorded in the
            Phase 3 harvest section, and reading around the fix
            surfaced the stale SYBD gamma-demotion candidate
            (`exe.startswith('g')`) -- both awaiting review.

### BUG-021 -- the integral accumulation loops read oneAlphaPair
### columns the current alpha never defined
- File:     `src/imago/integrals.F90` (reader loops in
            `gaussOverlapOL`, `KE`, `MV`, `NP`, `EP` and
            `gaussOverlapHamPSCF`; hand-back copies in `nuclearPE`
            and `electronicPE`)
- Variant:  both
- Category: UNINIT (hot loop; the BUG-015/019 class of a
            garbage-times-zero read, but executed per alpha pair
            per lattice cell rather than once)
- Severity: S4 -- numerically inert with finite garbage (the
            multiplier is exactly zero by construction), and the
            paired A/B confirms no printed digit changes; but an
            Inf/NaN in the undefined slot would poison the sum,
            SNaN traps it, and the loops spent a row of multiplies
            per skipped state adding nothing
- Status:   FIXED 2026-08-16; found 2026-08-14 (first SNaN run to
            reach integral setup once BUG-019 was fixed), accepted
            by the programmer 2026-08-16
- Evidence: Each reader loop runs over EVERY state m of atom 2
            and reads column `currentlmIndex(m,2)` of the 16x16
            `oneAlphaPair` for the current atom 2 alpha.  But an
            alpha serves only the states up to its lm coverage
            (`currentlmAlphaIndex`, 1/4/9/16, non-increasing
            along the alpha list because the alphas that also
            serve higher l come first), and the kernels write only
            that block.  A state whose lm slot exceeds the coverage
            therefore reads a column nothing wrote for this alpha.
            The two-centre routines survive this by accident:
            `oneAlphaPair` persists across pairs and the first
            pair processed has the widest coverage, so later
            narrower pairs read STALE values from earlier pairs --
            wrong pair's numbers, but defined.  `nuclearPE` and
            `electronicPE` break even that: they accumulate into a
            FRESH 16x16 local zeroed only over the coverage block,
            then hand it back with a full-width copy
            (`oneAlphaPair(:,:) = nucPotAlphaOverlap(:,:)`), which
            transplants never-written elements over the caller's
            defined leftovers.  A temporary print of the loop
            indices at the trap caught it exactly: the SIGFPE fired
            at atom 2 alpha 17 (coverage 4, sp-only) meeting state
            9 (lm slot 5, a d state), coefficient
            `currentBasisFns` = 0.0000E+00; the 896 loop passes
            before it all had slot <= coverage.  The zero
            multiplier is guaranteed, not lucky: `renormalizeBasis`
            zeroes the whole basis array and fills each state only
            through its own orbital's alpha count.  Whether the
            states an alpha serves form a contiguous range was
            checked (they do NOT -- states run valence then core,
            each in radial-function order, so core s/p states
            follow valence d states), which is why the fix is a
            per-state test rather than a loop bound.
- Fix:      APPLIED 2026-08-16, the programmer's choice after
            weighing a loop-bound form (impossible without state
            reordering) and precomputed per-tier state lists (an
            indirect load in place of a compare, plus new arrays
            threaded through every routine -- no gain).  Two parts:
            (1) every reader loop skips a state whose lm slot lies
            above the current atom 2 alpha's coverage (`if
            (currentlmIndex(m,2) > currentlmAlphaIndex(alphaIndex
            (2),2)) cycle`) -- one well-predicted integer compare
            replacing a row of multiply-adds whose result was zero
            by construction, so the fixed loops do strictly LESS
            work; (2) `nuclearPE` and `electronicPE` hand back only
            the coverage block, so a half-defined accumulator can
            no longer leak into the caller's array.  Verified: all
            four instrumented binaries rebuilt warning-free; the
            SNaN imagoG run on the cubic gamma deck now clears the
            integrals and runs the entire 50-iteration SCF with no
            trap, matching the release imagoG trajectory
            (`phase3_asan_g`) digit-for-digit; the SNaN complex
            run on the o3 deck converges in 15 iterations, no trap,
            with the iteration record and the energy decomposition
            file line-for-line identical to a fresh release control
            (`jobs/knbo3/o3/phase3_b21_ctrl`, byte-identical
            inputs, installed unfixed binary).  Because the SNaN
            binaries carry BUG-018/019/021 together and the
            controls carry none, those two runs are the batch A/B
            for all three: numerically inert on both variants.
- Note:     the whole SCF is now SNaN-clean on both variants, so
            the SNaN column of the coverage matrix is unblocked.
            The imagoG divergence candidate is NOT this defect:
            with the fix in, imagoG reproduces its divergent
            trajectory unchanged, and a full SNaN-clean SCF rules
            out any uninitialized-real read in that path.  A
            reader loop bound over states cannot replace the test
            unless the basis states are ever regrouped by l; if
            these loops become a profiling target, per-radial-
            function iteration is the sharper lever, and belongs to
            the performance campaign, not this ledger.

### BUG-022 -- the mesh formula's -1/2 offset inverted the shift
### semantics for odd counts; the Gamma sentinel sampled R
- File:     `src/imago/kpoints.f90` (`initializeKPointMesh`, one
            statement); `dev/DESIGN.md` 3.6, 3.8, 3.9;
            `dev/PSEUDOCODE.md` 4c.4
- Variant:  complex (the gamma binary computes at Gamma by
            construction and never read the mesh); the defect is
            in the shared k-point layer
- Category: DESIGN-INCONSISTENCY (spec statements that could not
            all hold, with the code on the losing side)
- Severity: S2 -- wrong k-point sampling with no warning: every
            complex-binary run of the canonical Gamma deck since
            the July mesh rework sampled the zone corner
            (-1/2,-1/2,-1/2), and every odd-count zero-shift mesh
            was Gamma-free while documented as Gamma-centred.
            Even-count meshes were unaffected.
- Status:   FIXED 2026-08-16 (found the same day by the imagoG
            "divergence" bisection; the programmer chose the fix
            after a pros/cons review)
- Evidence: The bisection compared imagoG and the complex binary
            on byte-identical Gamma decks: the FIRST differing
            quantity was the resolved k-point the log printed
            (`-0.41313600` x3 = -1/2 x 2pi/a). DESIGN 3.8 and the
            code placed mesh points at `(m + s)/n - 1/2`; DESIGN
            3.6 and 3.9 reasoned as if they were at `(m + s)/n`
            (`s = 0` on the origin; a lone point's shift is its
            coordinate). Under the offset form the two shift
            values swap roles for odd `n`, and `resolveShift`'s
            zeroing of a single-point axis then pins that axis at
            -1/2, so no style-1 request could reach Gamma at all
            (an explicit half shift on `1 1 1` was dropped too).
            Given a hand-written style-0 point at (0,0,0) the
            complex binary reproduced imagoG exactly, integral by
            integral and over the full 50-iteration SCF -- which
            both validated imagoG's numerics and pinned the
            defect on the mesh layer. Heritage: the offset form is
            the classic Monkhorst-Pack `(2m-n+1)/(2n)` with its
            built-in half shift made a parameter, from the initial
            commit; the legacy `makeKPoints` program still builds
            that grid.
- Fix:      APPLIED 2026-08-16 through the chain. DESIGN 3.9 now
            states the convention explicitly (`k = (m + s)/n`,
            parity-independent meaning of the shift, why there is
            no offset, and the makeKPoints heritage so it is not
            read back in); 3.8's expression corrected; 3.6's
            "shifted mean-value sample" wording for `1 1 1`
            replaced by what the single-point rule actually does.
            PSEUDOCODE 4c.4 carries the same statement and the
            formula without the offset. `kpoints.f90` drops the
            `-0.5_double` (one statement) with the convention in
            its comment. Verified: (1) the canonical Gamma deck on
            the complex binary now resolves to (0,0,0) and its
            50-iteration trajectory is line-for-line identical to
            imagoG's fresh run (`jobs/knbo3/cubic/meshfix_c_gamma`
            vs `bisect2_g`); (2) the even 4x4x4 half-shift o3 deck
            folds to the same 4 IBZ points and reproduces its
            pre-change control to the 8th-9th digit, energy file
            identical at print precision -- the representatives
            moved by a reciprocal lattice vector, the physics did
            not (`jobs/knbo3/o3/meshfix_444` vs `phase3_b21_ctrl`);
            (3) an odd 3x3x3 auto-shift cubic mesh is now
            Gamma-centred (Gamma is IBZ point 1 of 4) and converges
            (`meshfix_333`). The 91 k-point/gamma tests pass
            unchanged (their expectations were already the
            un-offset semantics).
- Note:     stored convergence baselines and guidance-database
            entries keyed on ODD-count meshes describe a
            different point set than the same key now produces;
            the programmer has ruled they are recomputable (TODO
            entry). The Gamma-only SCF oscillation on the cubic
            KNbO3 cell is real behaviour of that sampling in both
            variants, not a defect.

### BUG-023 -- the SYBD gamma demotion tested the legacy binary
### name; a gamma-deck band structure ran on imagoG and died
- File:     `src/scripts/imago.py` (`init_exes`,
            `execute_program`)
- Variant:  selection layer (script) -- gates which variant runs
- Category: STALE-MIRROR (a rule written against the old
            `g`-prefixed OLCAO binary name)
- Severity: S3 -- a `-sybd`/`-scfsybd` job on any gamma deck
            failed outright (`DSYGV error code = 80` in the
            secular equation, then `makeSYBD.py` crashing on the
            missing `fort.31`); no wrong numbers, no silent
            path. Unreachable while BUG-020 stood, live once
            imagoG was selectable again.
- Status:   FIXED 2026-08-16; found 2026-08-14 reading around
            the BUG-020 fix, accepted 2026-08-16
- Evidence: `execute_program` demoted the gamma executable for
            job 108/208 with `if exe.startswith('g'): exe =
            exe[1:]`; the current name is `imagoG`, so the test
            never fired. Live probe
            (`jobs/knbo3/cubic/sybd_gamma_probe`): `-sybd` on the
            canonical Gamma deck invoked the gamma binary (the
            log shows the real-symmetric solver `DSYGV`; the
            general binary calls `ZHEGV`), which announced 297
            path k-points and died in the first diagonalization.
- Fix:      APPLIED 2026-08-16, the programmer's choice of two
            shapes: the executable is now decided ONCE, in
            `init_exes`, where the rule is stated in words -- a
            band-structure job (108/208) always runs on the
            general executable, whatever the k-point files say,
            because the path k-points are generated inside imago
            and only the complex arithmetic can evaluate them;
            the k-point files decide every other job as before.
            The name-prefix demotion in `execute_program` is
            deleted, so no second place re-decides and no
            spelling of the binary name is tested anywhere.
            Verified live: the same probe deck rerun through the
            fixed script completes on the general binary -- exit
            0, `gs_sybd-fb.plot` with all 297 path points, no
            solver error -- with the SCF potential from a Gamma
            SCF (the potential file is the same text file either
            executable writes). The nine gamma-detector tests
            stay green.
- Note:     the probe deck held NO SCF HDF5, so the general
            binary's SCF pass created a fresh one. The coverage
            sweep the same day showed the real sequence -- imagoG
            SCF leaving its real-layout `gs_scf-fb.hdf5` in
            scratch, then `-sybd` -- STOPs on
            `Failed to create atom overlapCV` (harvest candidate
            C). So this fix makes the routing right; the
            cross-variant HDF5 collision on the SYBD job's SCF
            pass is a separate, still-open defect.

### BUG-024 -- the MTOP path never sets up the point ops that
### buildAtomPerm reads, and a Gamma deck's MTOP mesh is empty
- File:     `src/imago/imago.F90` (`setupSCF`, `intgPSCF`),
            `src/imago/kpoints.f90` (`initializeKPoints`),
            `src/scripts/imago.py` (`init_exes`),
            `src/scripts/makeinput.py` (the `MTOP_INPUT_DATA`
            writer, unchanged; see Fix)
- Variant:  [COMPLEX] for the crash (mtop is #ifndef GAMMA);
            selection layer (script) for the Gamma-deck half
- Category: LOGIC (a path added without its seam inventory)
            + a fail-loudly violation
- Severity: S2 -- `-mtop` and `-scfmtop` were unusable on every
            deck: SIGSEGV on a mesh deck, SIGFPE (release build:
            garbage) on a Gamma deck; and the `RESOLVED_KP_*`
            record printed an unset `axisClass` on the SYBD and
            MTOP paths (uninitialized values into a structured
            output line the harvester parses).
- Status:   FIXED 2026-08-16; found by the 2026-08-16 coverage
            sweep (candidate E/E'), accepted the same day.
            CLOSES BUG-011.
- Evidence: asan backtrace, o3 deck: `buildAtomPerm`
            (`atomicSites.f90:378`) <- `intgPSCF`
            (`imago.F90:724`). Reading: the two MTOP branches of
            `initializeKPoints` build a full unreduced mesh from
            `numAxialMTOP_KP` and, like the SYBD branches, never
            reach `computeRealPointOps` or `computeAxisClasses`;
            `cleanUpKPoints` releases the SCF pass's point-op
            arrays before the PSCF pass, so `abcRealPointOps` and
            `abcRealFracTrans` are unallocated when the unguarded
            `buildAtomPerm` call reads them (the SYBD guard at the
            same call documents exactly this hazard). The
            `RESOLVED_KP_*` emitter tested `kPointStyleCode`,
            which is the FILE's style, so on the SYBD and MTOP
            branches it printed an `axisClass` nobody filled --
            BUG-011's changing values. E': the gamma deck's
            `MTOP_INPUT_DATA` holds `0 0 0` because makeinput
            copies the post-SCF mesh request there and a Gamma
            group's request is the `0 0 0` sentinel; the SNaN
            build trapped `1/numAxialKPoints` at
            `kpoints.f90:965`, and BUG-023's `init_exes` sent the
            job to imagoG, which does not contain the polarization
            routine at all.
- Fix:      APPLIED 2026-08-16 through the chain -- DESIGN 2.6
            (the atomPerm bypass now covers SYBD and MTOP: neither
            has an IBZ star to unfold, and neither initializes the
            point ops), DESIGN 3.6 (MTOP jobs 111/211 always run
            on the general executable, like SYBD; a Gamma post-SCF
            deck is refused), PSEUDOCODE 4d.5 (the records key on
            the branch that built the mesh). Code: both
            `buildAtomPerm`/`buildInvAtomPerm` calls guarded on
            `doMTOP_*` as well as `doSYBD_*`; a local
            `builtAxialMesh` set only in the style-1/2 branches
            gates the `RESOLVED_KP_*` records; a new
            `checkMTOPMeshCounts` stops with cause and remedy on
            any non-positive MTOP count; `init_exes` routes
            111/211 to `imago` and refuses a Gamma post-SCF deck
            with the remedy (`-pscfkp`/`-pscfkpd`). Eight
            `init_exes` routing tests added (25 in the file, all
            green). Verified live: `-mtop` and `-scfmtop` on the
            o3 deck complete on the asan build (exit 0,
            polarization printed, one `RESOLVED_KP` block -- the
            SCF pass's -- in the PSCF job's output, none in the
            SCF+MTOP job's, no sanitizer report) and `-mtop` on
            the SNaN build (no trap); the gamma deck's `-mtop`
            and `-scfmtop` are refused by the script; a
            hand-edited `0 0 0` on a mesh deck stops in
            `checkMTOPMeshCounts` with the message in fort.20.
            Along the way the last three pre-BUG-022 "single
            shifted point" comments in makeinput.py (and one
            argparse help string, one test docstring) were
            brought to the current single-point rule, and the
            "Polarizatino" typo in `commandLine.f90` fixed.
- Note:     `gs_mtop-fb.t.plot` comes out EMPTY on a successful
            run: the `write(179+i,...)` of the polarization to
            `fort.180` in imago.F90's `mtop` routine is commented
            out along with its stdout echo, so the result reaches
            fort.20 only. Same shape as candidate D (a job the
            script harvests from a file the Fortran no longer
            writes); classification left for the programmer with
            D. Also: makeinput still writes the post-SCF mesh
            into `MTOP_INPUT_DATA` verbatim, so an MTOP mesh
            independent of the post-SCF mesh is not yet
            requestable; that is a feature question, not a
            defect, and was left alone.

### BUG-025 -- bare `-loen` ran a full SCF and then read the
### type arrays with a zero basis code
- File:     `src/scripts/imago.py` (`JOB_DEFS`, `reconcile`),
            `src/imago/commandLine.f90` (`readJobID`)
- Variant:  selection layer (script) + [BOTH] for the guard
- Category: LOGIC (a job-table default that contradicted the
            job's nature) + a fail-loudly violation
- Severity: S2 -- bare `-loen` was unusable on every deck: a
            whole SCF ran for nothing, then `loen(0)`'s
            `parseInput(0)` indexed the 3-slot per-type arrays
            with `basisCode_PSCF = 0` (`atomicTypes.f90:238`;
            bounds error under checks, a garbage read in
            release). `-loen -pscf <b>` died on a double
            `parseInput` ("already allocated angsamplevectors").
            Only the producer's `-loen -scf no` form worked.
- Status:   FIXED 2026-08-16; found by the 2026-08-16 coverage
            sweep (candidate A), accepted the same day.
- Evidence: `JOB_DEFS["loen"] = (311, "loen", None, None)`, and
            `None` means "keep the generic default", which is
            `scf=fb, pscf=no`; so bare `-loen` sent `imago 2 0
            0 0 311 0`. `readBasisCodes` decides `doSCF`/
            `doPSCF` from the raw codes (`:151`, `:168`) BEFORE
            the both-zero substitution at `:178` (which gives
            the input readers a valid slot and nothing more), so
            `-scf no` alone yields no pass at all -- the working
            form. `loen` needs geometry and `LOEN_INPUT_DATA`
            only.
- Fix:      APPLIED 2026-08-16 through the chain -- DESIGN 5.10.2
            step 2 now states the rule (loen is a standalone,
            geometry-only job; both bases default to `no`; the
            script and imago's command-line parser refuse a
            combination with any basis, and why). Code:
            `JOB_DEFS["loen"]` defaults `("no", "no")`;
            `reconcile` refuses job 311 with either basis not
            `"no"`, naming the remedy; `readJobID`'s 311 branch
            stops on `doSCF == 1 .or. doPSCF == 1` -- on the
            decisions, not the basis codes, so the substitution
            is not mistaken for a pass -- and it sits there
            rather than in `loen`, which is reached only after
            the SCF/PSCF blocks would already have run. Five
            `reconcile` tests added (`test_imago_api.py`; 231
            pass across the three touched files). Verified live
            (asan overlay, o3 deck): bare `-loen` runs only loen
            (`basisCode_SCF = 0`, `basisCode_PSCF = 0` then the
            substitution note, `Doing Local Environment`,
            `gs_loen-fb.plot` harvested with the same
            fingerprints as the `-scf no` probe, no sanitizer
            output); `-loen -scf fb` and `-loen -pscf fb` are
            refused by the script; the hand-issued `imago 2 0 0
            0 311 0` stops in `readJobID` in 0.13 s with the
            message in fort.20. `build_initial_potentials.py`'s
            explicit `-scf no` is left as is: redundant, harmless,
            and its tests still pass.
- Note:     the first bare-`-loen` verification died on a stale
            `fort.21` in the deck's scratch, left by an earlier
            `-scfmtop` run -- candidate F in the harvest section
            (loen's `status='new'` output open; mtop's debug unit
            files).

### BUG-026 -- a band-structure run acted on the k-point file's
### LAT request: tetrahedra of a mesh nobody computed, then a
### populate through an IBZ map the path never built
- File:     `src/imago/kpoints.f90` (`initializeKPoints`, new
            `ignoreLATOnPath`)
- Variant:  [BOTH] (the general binary is what runs SYBD)
- Category: LOGIC (a job-level property left to a per-deck
            file; two consumers with no seam to the SYBD branch)
- Severity: S2 -- `-sybd` was unusable on any deck made with
            `-pscfkpint 1` (SIGSEGV in `latElectronCount`,
            `populate.F90:946`); on a Gaussian deck it was
            unaffected.
- Status:   FIXED 2026-08-16; found by the 2026-08-16 coverage
            sweep (candidate B), accepted the same day.
- Evidence: asan backtrace `latElectronCount` <- `populateLAT`
            <- `populateStates` <- `printSYBD` (`imago.F90:925`).
            Reading: `kPointIntgCode` arrives with the k-point
            FILE (`readKPoints`), which is written per deck and
            cannot know which job reads it. The SYBD branches of
            `initializeKPoints` replace the loaded set with the
            path (`makePathKPoints`, equal weights `2/N`), but
            two consumers downstream still keyed on the file's
            code: the tetrahedra block at the routine's end
            (`generateTetrahedra` on the FILE's mesh counts) and
            `populateStates`' LAT branch, whose
            `latElectronCount` indexes eigenvalues through
            `fullKPToIBZKPMap`, allocated only by
            `initializeKPointMesh` -- never on the path. MTOP is
            unaffected: `initializeKPointMesh(0)` gives its full
            mesh identity IBZ maps and genuine tetrahedra.
- Fix:      APPLIED 2026-08-16 through the chain -- DESIGN 1.6
            gains (f) "a band-structure path is not a zone
            integral": the SYBD Fermi estimate is the
            equal-weight fill of the path's own eigenvalues,
            LAT has nothing to act on, and the request is
            ignored at ONE switch so no consumer needs a guard
            of its own; PSEUDOCODE 3a's `populateStates` block
            notes that the code is already 0 on the path. Code:
            `ignoreLATOnPath`, called first thing in both SYBD
            branches, sets `kPointIntgCode = 0` and writes a
            four-line note (only when the file asked for LAT).
            Verified live on the o3 LAT decks (`KPOINT_INTG_CODE
            1` in `kp-pscf.dat`): `-sybd` completes on the asan
            build (297 path points in `gs_sybd-fb.plot`, the note
            once in the PSCF pass, no `Tetrahedra:` line in that
            pass, no sanitizer report) and on the SNaN build (no
            trap); the two decks' bands agree to ~1e-4 eV, the
            offset of their separately converged potentials.
- Note:     two harness traps bit during verification, both
            recorded: the sweep's crashed SYBD run had left a
            corrupt `gs_pscf-fb.hdf5` in scratch ("bad heap free
            list" -- a run killed with the PSCF file open), and
            mtop's stray debug `fort.31` collided with SYBD's band
            file (candidate F). `-scfsybd` (job 108) still fails,
            for an unrelated reason recorded as candidate G.

### BUG-027 -- `-scfsybd` overflowed the HDF5 k-point group name
### on the first appended letter, so job 108 never reached its SCF
- File:     `src/imago/hdf5SCF.F90` (`initHDF5_SCF`);
            `src/imago/hdf5PSCF.F90` (`initHDF5_PSCF`);
            `src/imago/kpoints.f90` (new `kPointGroupName`)
- Variant:  [BOTH] (the general binary is what runs SYBD; the
            name is built identically in each)
- Category: LOGIC / STANDARD (an internal write whose unit is
            also one of its own items; the twin routine had the
            correct form)
- Severity: S2 -- `-scfsybd` (job 108) had never run on this
            code base: it died in `initHDF5_SCF`, before the SCF
            started, on every deck. `-sybd` (208) was unaffected.
- Status:   FIXED 2026-08-17; found 2026-08-16 verifying BUG-026
            (candidate G), accepted 2026-08-17.
- Evidence: `Fortran runtime error: End of record` at
            `hdf5SCF.F90:127`. Reading: the SYBD naming loop
            appended each high-symmetry letter with `write
            (kPointName,"(a,1a)") kPointName, highSymKPChar(j,i)`
            -- `kPointName` is `character*17`, so the item list
            (the whole 17-character variable plus one letter) is
            18 characters into a 17-character record, and the
            first append fails; the variable is also both the
            internal unit and an item of the same write, which
            the standard forbids. The PSCF twin
            (`hdf5PSCF.F90:119-124`) placed the letters by
            substring assignment after an `nnnn_` prefix, which
            is why `-sybd` worked. Seam: every input to the name
            (`numPathKP`, `numPaths`, `numHighSymKP`,
            `highSymKPChar`, `numAxialKPoints`) is loaded by
            `parseInput` (SYBD/MTOP control read unconditionally,
            `input.f90:203/206`) and `initializeKPoints`, both
            of which precede either HDF5 initializer on their
            pass; no script or other Fortran reads a group name
            back by format.
- Fix:      APPLIED 2026-08-17 through the chain -- DESIGN 2.6
            gains "the HDF5 k-point group name is built in ONE
            place": the three forms (mesh `nnnnn_nnnnn_nnnnn`,
            MTOP `nnnn_nnnn_nnnn_MP`, path `nnnn_` + letters cut
            at 17), the substring-assignment rule and its
            reason, and the shared-builder requirement. Code:
            new `kPointGroupName(onPath, onMTOP, groupName)` in
            O_KPoints; both `initHDF5_SCF` and `initHDF5_PSCF`
            call it with their own `doSYBD_*`/`doMTOP_*` flags
            and drop their private copies (and the now-unused
            `i`, `j`, `charCount` locals and O_KPoints imports).
            The SCF path name thereby takes the PSCF form
            (`nnnn_LETTERS`); no existing file carries the old
            SCF form, since it was never written. Verified live
            2026-08-17 on the o3 decks: `-scfsybd` gets past
            `initHDF5_SCF` on both instrumented builds (asan: no
            sanitizer report; SNaN: no trap), the SCF file gains
            the group `0297_GXMGRXMR` (297 path points, the
            vertices G X M G R X M R in path order) beside the
            mesh group `00004_00004_00004`, the SCF converges
            (7 iterations) and the Fortran completes (fort.2
            written, script exit 0).
- Note:     Getting job 108 past its first line exposed what it
            then does -- recorded as candidate H: the SCF pass
            runs the SCF ON THE PATH POINTS (297 equal-weight
            k-points, total energy -103.44517 Ha against the mesh
            SCF's -103.50073) and never prints a band structure
            (`printSYBD` is called only from `bandPSCF`), so
            `makeSYBD.py` then fails on a missing `fort.31` while
            `imago.py` still exits 0.

### BUG-028 -- spin-polarized analysis reads the eigenvectors into
### slab `h` but the consumers allocate and read slab 1
- File:     `src/imago/secularEqn.F90:1590` (`readDataSCF`) and
            `:1735` (`readDataPSCF`), the writers; the one-slab
            consumers `src/imago/dos.F90:319,702,723,1683,1732`
            (`computeDOS`, `computeProjections_LAT`),
            `bond.F90:154,446,539`, `bond3C.F90:157,771`,
            `optc.F90:931,1436,1683,1966,2135,2307`
- Variant:  [BOTH]
- Category: BOUNDS (post-SCF path) / LOGIC (SCF path)
- Severity: S2 -- every spin-polarized PDOS, bond order and
            optical result for spin two is wrong or reads past an
            array, on both entry points; masked on non-magnetic
            decks because both spins' eigenvectors coincide.
- Status:   confirmed 2026-08-26 by reading (DESIGN 9.10 found it;
            DESIGN 2.8 states the contract; PSEUDOCODE 33 is the
            fix and its checks). Not yet run.
- Evidence: The two readers write the eigenvectors of spin `h`
            into `valeVale(:, :numStates, h)` because the array
            they were written for -- `secularEqnSCF`'s
            `valeVale(valeDim, valeDim, spin)` -- has one slab per
            spin. Four analysis consumers allocate ONE slab on the
            post-SCF path (`secularEqnPSCF` frees the solver's
            array at `:1032` first) and read slab 1 for every
            spin. Post-SCF path, spin two: the read is an
            out-of-bounds write into slab 2 of a one-slab array.
            SCF path: the solver's `spin`-slab array is still
            allocated when `dos(1)` runs (freed by
            `cleanUpSecularEqn` from `cleanUpSCF`), so the spin-two
            read lands in slab 2 and the consumer then projects
            slab 1 -- the spin-UP vectors left by the first pass --
            against the spin-DOWN eigenvalues. `dimo.F90:85`,
            `field.F90:441`, `mtop.F90:172` and `valeCharge.F90:311`
            allocate `spin` slabs and read slab `h`; they are
            correct and are the reason the readers write slab `h`.
- Fix:      The readers take an explicit destination slab
            (PSEUDOCODE 33): an optional `slab` argument defaulting
            to `h`, which the one-slab consumers pass as 1. No
            memory change, no change to the correct consumers, the
            contract visible at every call. Proof of the defect
            and of the fix on a magnetic deck: `IMAGO_CHECKS` run
            of `-dos` aborts today at `secularEqn.F90:1735` and
            runs clean after; the localization index files
            `fort.80` and `fort.81` are identical today (spin two
            computed from spin-one vectors) and differ after; the
            spin-one outputs are bit-identical before and after;
            a non-magnetic spin-polarized deck is unchanged.

### BUG-029 -- spin-polarized post-SCF Hamiltonian datasets are
### created under one name for both spins, so spin two collides
- File:     `src/imago/hdf5PSCFIntg.F90:343` (create,
            `initPSCFIntegralHDF5`) and `:581` (open,
            `accessPSCFIntegralHDF5`), the `do j = 1, spin` loops
            over `atomHamOverlapPSCF_did(i,j)`
- Variant:  [BOTH]
- Category: HDF5 / LOGIC
- Severity: S2 -- no spin-polarized post-SCF calculation
            (`-dos`, `-bond`, `-optc`, `-sybd` with spin two) has
            ever run: the run aborts in the post-SCF HDF5
            initializer before any property is computed.
- Status:   confirmed 2026-08-26 (surfaced while running the
            BUG-028 checks on a magnetic O2 deck); fixed the same
            day. DESIGN 2.6 (the HDF5 naming paragraph) states the
            rule; not committed until the fix builds.
- Evidence: The Hamiltonian dataset name is `currentName`, which
            is set to the k-point index alone (`fmt="(i7.7)"`)
            once per `do i = 1, numKPoints` iteration. Inside it
            the `do j = 1, spin` loop calls `h5dcreate_f` with
            that same name for every spin, so spin two aborts with
            "name already exists" (`STOP Failed to create
            hamiltonian overlap did PSCF`). The handle array
            `atomHamOverlapPSCF_did(numKPoints, spin)` is sized for
            per-spin datasets; only the NAME failed to encode the
            spin. The eigenvector modules already name their
            per-spin datasets by k-point AND spin
            (`fmt="(i7.7,i7.7)"`, `hdf5PSCFEigVec.F90:138`), and
            that is the model.
- Fix:      Name the Hamiltonian dataset by k-point and spin,
            `fmt="(i7.7,i7.7)"` with `(i, j)`, in both the create
            and the open loop, so the two agree. The reader reaches
            the dataset through the handle array, not by name, so
            no reader changes. Independent of BUG-028 (that one is
            the eigenvector SLAB the consumer reads; this one is
            the Hamiltonian dataset NAME on disk); both had to be
            fixed before a spin-polarized post-SCF run could
            complete. Proof: `-dos` on a magnetic O2 deck, which
            aborted here, runs through the post-SCF Hamiltonian
            stage after the fix.

### BUG-030 -- secularEqnPSCF allocates the eigenvector array on
### spin one but frees it on every call, so spin two dereferences
### an unallocated array
- File:     `src/imago/secularEqn.F90:824` (the
            `spinDirection == 1` allocate guard) and `:1032`
            (the every-call deallocate), in `secularEqnPSCF`,
            called per spin from `bandPSCF` (`imago.F90:1023`)
- Variant:  [BOTH]
- Category: ALLOC
- Severity: S2 -- every spin-polarized POST-SCF calculation
            (`-dos`, `-bond`, `-optc`, `-sybd`) segfaults in the
            band solve; surfaced only now, because BUG-029 was
            what let a spin-polarized post-SCF run reach the band
            solve for the first time.
- Status:   confirmed 2026-08-26 (SIGSEGV at
            `secularEqn.F90:871` on the second spin of a magnetic
            O2 `-dos`, backtrace through `bandPSCF`); fixed the
            same day.
- Evidence: `valeVale` / `valeValeGamma` (and
            `energyEigenValues`) are allocated only under
            `if (spinDirection == 1)`, but `valeVale` /
            `valeValeGamma` are deallocated at the END of every
            call. `bandPSCF` calls the routine in a
            `do i = 1, spin` loop, so the spin-one call allocates
            and then frees the array, and the spin-two call skips
            the allocation and segfaults zeroing
            `valeValeGamma(:,:,2)` at `:871`. The guard and its
            comment were copied from `secularEqnSCF`, whose arrays
            are deliberately NOT freed there -- they live until
            `makeValenceRho` -- but the post-SCF path has no
            `makeValenceRho` and frees them itself, so the copied
            allocate-once guard and the added every-call free
            disagree. `valeValeOL` is allocated and freed every
            call and is correct; `energyEigenValues` is not freed
            here (the DOS needs it) and is correct.
- Fix:      Free `valeVale` / `valeValeGamma` only on the LAST
            spin (`spinDirection == spin`), matching the
            first-spin allocation, so allocate and free are
            symmetric across the spin loop. The non-polarized
            case (`spin == 1`) is unchanged: the one call both
            allocates and frees, as before. Independent of
            BUG-028 and BUG-029; the three had to be fixed in
            order before a spin-polarized post-SCF run could
            complete.

### BUG-031 -- the post-SCF Hamiltonian phase-factor call passes
### the whole spin-resolved pair array to a one-slab dummy, so
### every spin lands in slab one and spin two stays zero
- File:     `src/imago/integrals.F90:4167` (complex) and `:4174`
            (gamma), the `applyPhaseFactors` / `...Gamma` calls in
            `gaussOverlapHamPSCF`; dummies at
            `intgSaving.F90:725` (gamma) and the complex twin
- Variant:  [BOTH]
- Category: ALLOC / IFACE (sequence-association slab aliasing)
- Severity: S2 -- every spin-polarized post-SCF calculation gets
            a ZERO spin-two Hamiltonian (so spin-two eigenvalues
            are all zero and its DOS/bond/optical are empty) and a
            CORRUPTED spin-one Hamiltonian (spin two's contribution
            added into it). The last of the spin-polarized
            post-SCF chain; the three before it (BUG-028/029/030)
            let a run reach this stage for the first time.
- Status:   confirmed 2026-08-26 by reading the on-disk
            Hamiltonian (spin one max 1.89, spin two exactly 0.0
            on the O2 gamma deck) and the code; fixed the same day.
- Evidence: `gaussOverlapHamPSCF` builds the pair Hamiltonian per
            spin in `currentPairHam(...,spin)` /
            `currentPairHamGamma(...,spin)` and, in a
            `do q = 1, spin` loop, calls `applyPhaseFactorsGamma
            (currentPairHamGamma, pairXBasisFn12Ham(...,q), ...)`
            -- the WHOLE (maxNumStates,maxNumStates,spin) array
            with no slab index. The dummy `currentPairGamma` is
            declared (maxNumStates,maxNumStates) -- a SINGLE slab
            -- so sequence association makes it alias slab one for
            every q. Spin one accumulates both spins' pieces; spin
            two's slab is never touched. `saveCurrentPairGamma`
            then reads slab two (zero), so the spin-two Hamiltonian
            written to disk is zero and the generalized solve
            H x = lambda S x returns all-zero eigenvalues. The
            complex `applyPhaseFactors` (3D dummy, 4D actual) has
            the same aliasing. Non-spin-polarized runs (spin == 1)
            are correct: one slab, one q. The overlap, kinetic,
            mass-velocity and nuclear stages call the same routines
            with a genuinely 2D pair array and are unaffected.
- Fix:      Pass the explicit spin slab at the two call sites --
            `currentPairHamGamma(:,:,q)` and
            `currentPairHam(:,:,:,q)` -- so each q writes its own
            slab. The dummies are unchanged; every other caller
            already passes a 2D / 3D actual and is unaffected.

### BUG-032 -- the fingerprint step of `makeinput.py` fails with
### no message on silicon at a lattice constant of 3.6 Angstrom
- File:     not located. The step is the `imago.py -loen` run that
            `makeinput.py` makes in `loen_pick_work/` to pick the
            fingerprint; it stopped in the bispectrum stage.
- Variant:  seen with the serial flavor; the other not tried
- Category: not classified until the cause is known
- Severity: not assessed. The cell is unphysical (diamond silicon
            squeezed from 5.43 to 3.6 Angstrom), so this may be a
            limit of the method on such a cell and not a defect.
            What is a defect either way is that nothing said why:
            `makeinput.py` wrote no `imago.dat` and the only
            message came later, from `imago.py`: "run directory
            holds no imago.dat".
- Status:   OPEN, recorded 2026-12-05 on the programmer's ruling
            (DESIGN 22.9 item 10). Not investigated. Found while
            checking AB13; avoided there with `-nofingerprint`.
- Evidence: `jobs/claude/overlap_cond/si_squeeze_3.6/` holds the
            skeleton, `run.log` and the `loen_pick_work/` the
            step left behind; `si_squeeze_2.8/` is the same at
            2.8 Angstrom. The same skeletons set up and ran with
            `-nofingerprint` (`si_warn_3.6/`, `si_warn_2.8/`).
            First question for whoever takes it: which program
            of the `-loen` sequence stopped, and what its own
            output in `loen_pick_work/` says.

### The rest of -Wconversion: implicit, justified, now explicit
The remaining `-Wconversion` sites were all implicit narrowing
that is correct but undocumented, and each now says so:

  - `secularEqn.F90` x3 and `forces.F90` take the real part of a
    DIAGONAL element of a Hermitian matrix, or of a force. Both
    are real by construction, so the discard is exact. Written
    with an explicit `real(..., double)`.
  - `potentialUpdate.F90:801` narrows an 8-byte HDF5 integer to a
    4-byte one; now an explicit `int()`.
  - `mathSubs.f90:353` routed an integer through a real and back
    (`halfk = real(twok)/2.0_double`) purely to truncate. Now
    plain integer division, which truncates identically. Note it
    still truncates when `twok` is odd; whether that can happen
    depends on whether the m values are half-integral, and that
    question was left where it was rather than settled by an edit
    made for a warning.

One incidental find: the `#ifndef GAMMA` around the `plusUJ`
assignment in `secularEqn.F90` had two arms that were
character-for-character IDENTICAL. The branch said nothing and is
gone.

### The rest of -Wcompare-reals: no defects, and now no warnings
All eighteen of the remaining `-Wcompare-reals` sites were read.
None was a defect. They share one pattern: a test against exactly
zero where zero is a SENTINEL some earlier line assigned
literally, not a computed value. `bondLength(i,j) /= 0` means "a
bond was recorded here" in an array zeroed at allocation;
`thermalSigma /= 0` tests an input field the user either set or
left at zero; `multFactor == 0` tests a coefficient the caller
passes as a literal. Comparing a float to a literal it was
literally assigned is exact and safe.

**They were corrected anyway, under the drive-to-zero doctrine.**
A warning that has to be re-adjudicated by hand every sweep is
the thing that doctrine exists to prevent, and "we checked, it is
fine" does not survive into the next reader's head.

The correction changes no behaviour, because gfortran draws this
warning on `==` and `/=` but NOT on the ordered comparisons, and
for these quantities an ordered form asks exactly the same
question:

```
  non-negative quantity   x /= 0   ->  x > 0
    (bond lengths, a smearing width, a Fermi occupation in
     [0,1], a strictly positive nuclear alpha)
  possibly-signed         x == 0   ->  abs(x) <= 0
    (a bond projection, a matrix coefficient, a complex LU
     pivot).  abs is never negative, so it is at most zero only
     when it IS zero -- the same test, exactly.
```

Eight sites in five files: `bond.F90` (four), `matrixSubs.F90`
(two), `gaussRelations.f90`, `populate.F90` (two). Each carries a
comment saying which form was used and why, so the next reader
does not undo it. Verified: both variants report zero
`-Wcompare-reals`, and a full SCF through optical output is byte
identical.

The only two left are BUG-002's, which need the signature fix
described there rather than a rewritten comparison.

Two sites are still worth a look by someone interested in
conditioning rather than correctness, and both are commented in
place. `matrixSubs.F90:49` returns a zero determinant on an
exactly-zero LU pivot, which is an early exit rather than a
singularity test -- a pivot of 1e-300 multiplies through to the
same answer anyway. `populate.F90:620` exits a loop when the
Fermi function reaches exactly zero, which works because IEEE
underflow really does reach exactly zero.

### BUG-033 -- the exchange-correlation mesh loses a neighbouring
### atom when two atoms lie either side of half a cell edge
- File:     `src/imago/exchCorr.f90`, `getECMeshParameters`; the
            list it relies on is built in `src/imago/lattice.f90`
            (`initializeLattice`, `cellBorderCheck`)
- Variant:  [BOTH]
- Category: LOGIC
- Severity: a wrong total energy with no message (15.6 mHa for
            ammonia in a 15 Angstrom box). Needs a cell that is
            large beside the range of the basis -- a molecule in
            a box, a slab with vacuum -- and two neighbouring
            atoms that differ by one cell in all three directions
            once each is moved to its nearest lattice point.
- Status:   FIXED 2026-12-06 (commit `b1a20cd`), installed by the
            programmer the same day. Found by the Stage 1 basis
            rounds (AB3); repaired as DESIGN 23 / PSEUDOCODE 49,
            task AB20.
- Verified: all five checks of PSEUDOCODE 49.5, in
            `jobs/claude/xc_ray/`. Ammonia at 0.16 in the middle
            of its box gives -11.56006 Hartree; fourteen other
            runs (five molecules, five crystals) keep energy and
            iteration count (`results_new.txt`). Ray by ray
            against the engine of `a91e94e`
            (`compare_mesh.py`): 3C-SiC and ammonia at 0.12 agree
            to 1e-15 Bohr; ammonia at 0.16 differs only in 28
            rays of the one hydrogen, all shorter, by up to 2.4
            Bohr. Covalent radii of 0.2 and 3.0 end the run with
            the message and no result. The real build and runs
            on four ranks give the same energies
            (`results_new_engine.txt`, `results_ranks.txt`).
- Evidence: `jobs/claude/stage1/direct/results_moved.txt`: with
            the basis of smallest exponent 0.16 ammonia gives
            -11.54457 Hartree in the middle of its box and
            -11.56006 moved by 2 Angstrom; the kinetic and
            electrostatic energies agree and the
            exchange-correlation energy does not. An emulation of
            the list gives the engine's own lengths (56 at 0.20
            and 0.16, 64 at 0.12) and shows the lattice point
            (1,1,1) absent from the first two.
- Cause:    the routine moves each site singly to its nearest
            lattice point and looks for neighbours through the
            list of lattice points. The list keeps the points
            inside a sphere and, of the cells outside it, those
            with another corner inside; `cellBorderCheck` tries
            only the corners in the positive directions, so the
            corner cell (1,1,1) is left out when the sphere is
            smaller than the body diagonal of the cell.
- Fix:      DESIGN 23.4: search by pairs of sites, each pair's
            separation reduced with `findLatticeVector`, as the
            integral and electrostatic routines do. The list is
            left as it is.

### BUG-034 -- the Boys function is accurate to eight digits at
### small argument and to six at high order
- File:     `src/imago/gaussIntegrals.f90`, `boys`; written by
            `print_boys` of `src/scripts/osrecurintgana.py`,
            whose text is identical to the committed routine
- Variant:  [BOTH]
- Category: NUM
- Severity: wrong nuclear potential integrals with no message.
            Harmless in the eighth digit for a basis whose terms
            are of one sign; ruinous for a fitted orbital whose
            terms nearly cancel (total energies of -88 Hartree
            for H2 and -3776 Hartree for methane, reported as
            converged). The loss at high order touches d and f
            integrals in every calculation, by an amount not yet
            measured in a total energy.
- Status:   FIXED 2026-12-08: committed as `a1b2cbc`, and both
            engine flavors rebuilt and installed by the
            programmer the same day. With the installed engines
            the Boys and mass-velocity tests pass (19 of 19 in
            each flavor) and four systems rerun
            (`jobs/claude/boys_fix/checks/reinstalled/`) give
            the energies of the test build. DESIGN 24 / PSEUDOCODE 50
            (task AB21) were agreed by the programmer that day;
            the generator was changed and `gaussIntegrals.f90`
            regenerated with the default table. Results of the
            checks: DESIGN 24.12. In short: the routine is good
            to 1.3e-15 for every order; the absurd energies are
            gone (H2 -1.07431, methane -7.99513 at 0.10); with
            the shipped basis no total energy moves in any digit
            the engine prints and no nuclear matrix element
            moves by more than 1e-7.
- Evidence: `jobs/claude/absurd_energy/`: the two absurd
            energies of Stage 1 round 3 repeat to every digit
            with the engine installed after BUG-033
            (`results.txt`). For the hydrogen 2s orbital fitted
            down to 0.10 without compression, whose terms cancel
            to one part in 7e14, the nuclear element in H2 is
            -0.00762 exactly, -0.00751 in double precision with
            an accurate Boys function, -0.40940 with the Boys
            function as coded, and -0.40899 as the engine stored
            it (`nuclear_check.py`). Order by order against
            sixty-digit values (`jobs/claude/boys_fix/
            boys_accuracy.txt`, `bench/results.txt`): relative
            error 4e-9 to 7e-8 for T of 0.1 or less; 1e-6 at
            order 6, 2e-8 at order 5 and 3e-10 at order 4 for T
            between 0.1 and 1.
- Cause:    two faults. (a) The constants of the small-argument
            series are written without the mark of double
            precision and hold seven digits; the series is also
            cut off at seven terms, which alone leaves 6e-12 at
            T = 0.1. (b) Above 0.1 each order is a closed
            expression that subtracts two nearly equal numbers
            when T is small and the order high.
- Fix:      DESIGN 24.4: a table of the function written into
            the routine by the generator, and an expansion in
            six powers about the nearest tabulated argument;
            the error function and the upward relation beyond
            T = 36. The whole file is regenerated. The same
            change returns eight orders and closes BUG-014.
- Also:     the routine was slow as well as inexact above 0.1
            (310 ns a call against 16 for the table,
            `bench/results.txt`). The conditioning report of
            DESIGN 21 does not see this fault: the overlap
            matrix is nearly undisturbed. That the engine
            reports such a run as converged, and that the fitter
            accepts an orbital that cancels so far, are separate
            matters (AB22).

### BUG-035 -- the vectorized Boys routine carries the same
### constants and two faults of its own (not built; deferred)
- File:     `src/imago/gaussIntegrals.vec.f90`, `boys_vec`;
            written by `print_boys_vec` of
            `src/scripts/osrecurintgana.py`
- Variant:  none: no build file names the vectorized module and
            nothing in `src/` uses it
- Category: NUM / BOUNDS / ALLOC
- Severity: S4 while the file is not built
- Status:   recorded 2026-12-06; left alone on the programmer's
            ruling of that day, until the vectorized integrals
            are taken up.
- Evidence: by reading. (a) The constants of the series are the
            single-precision ones of BUG-034, and the closed
            expressions above 0.1 are the same. (b) `pow_T` is
            allocated with a second extent of 1 and then written
            at indices 2 to 6, each from itself and not from the
            index below. (c) `half_pow_T` is allocated twice
            when any argument exceeds 0.1.
- Fix:      when the vectorized file is taken up: the method of
            DESIGN 24, not a repair of this text.

### BUG-036 -- the generator's test program for the nuclear
### integral cannot run (two faults; not the engine)
- File:     `src/scripts/osrecurintgnum.py`
            (`print_test_nuclear_num1dFast`) and
            `src/scripts/osrecurintg.py` (`main`); the program
            they write is `gaussIntgTest.f90`
- Variant:  none: the test program is not part of the engine
- Category: BOUNDS / LOGIC
- Severity: S4 (a test tool; no result of the engine depends
            on it)
- Status:   open. Found 2026-12-08 by check 8 of PSEUDOCODE
            50.9; neither fault was made by the Boys repair, and
            neither is repaired by it.
- Evidence: `jobs/claude/boys_fix/generated_check/`.
            (a) `test_program_n/`: the program written by
            `osrecurintg.py -n` compiles, and with run-time
            checks stops in `nuclear3CIntgNum` with "Index 482
            of dimension 1 of array xyz above upper bound of
            481": the routine sets `num_steps` to the number of
            grid points and then loops to `num_steps+1`. Without
            the checks the program aborts. (b) `test_program/`:
            with `-n -dncb` together the routine `boys` is
            written twice into the one program, which does not
            compile; in test output `main` writes it after each
            of the two integrals without asking whether it is
            there already. (c) No example of the input file
            `intgcontrol` that the program reads exists in the
            repository.
- Fix:      not designed. Belongs with BUG-013 (the generator's
            other disused paths).

### BUG-037 -- the real-space sum of the residual-charge
### potential leaves its loop too early and drops images that
### are inside the cut-off
- File:     `src/imago/elecStat.f90` (`residualQ`, the loop
            headed "Real part of Ewald Summation")
- Variant:  [BOTH]
- Category: LOGIC
- Severity: S2 -- a silently wrong electrostatic energy and
            potential in some structures; none in others
- Status:   FIXED 2026-12-30 (commit `15d1dfa`), on the
            programmer's ruling of the same day; not yet
            installed. Found 2026-12-30 while reading the
            routine for the force (DESIGN 42.10). Repaired as
            DESIGN 43 / PSEUDOCODE 68, task F23. The four tests
            of DESIGN 43.5 pass (see "Fix" below).
- Evidence: `jobs/claude/force_plain_case/`
            (`residual_exit_check.py`,
            `residual_exit_validate.py`,
            `residual_exit_energy.py` and their `.txt` outputs).
            The scripts rebuild the operator `nonLocalResidualQ`
            from a deck two ways: leaving the loop where the
            engine does, and including every image inside the
            cut-off. For water and silicon the rebuilt operator
            equals the one the run stored to 1e-9 and 1e-12 of
            elements as large as 2e3, which validates the
            rebuilding. For quartz (`15d_quartz_300`, nine
            sites, hexagonal) the stored operator agrees with
            the engine's way to 1.7e-3 and differs from the
            complete sum by 0.147 in one element. With the run's
            own final charge held fixed, putting the dropped
            images back changes the fitted electrostatic energy
            by +3.3e-4 Hartree and the integrals of the
            potential by up to 4.4e-3. For KNbO3
            (`07_knbo3_100`) the same estimate is -2.6e-6
            Hartree. Water, silicon, gold and iron drop nothing
            that matters. The figures are estimates at fixed
            charge, not converged energies, and the rebuilding
            matches the quartz operator only to 1.7e-3.
- Analysis: for each pair of sites the loop walks the list of
            lattice vectors, which `makeLattice` sorts by the
            LENGTH of the vector, and tests the DISTANCE between
            the first site and the image of the second. At the
            first image beyond the cut-off distance it executes
            `exit`. The distance is not in the order of the
            list: with the two sites separated by s, the image
            at lattice vector -R is at distance |s + R| and the
            one at +R at |s - R|, and equal lengths are listed
            in the order the nested loops made them, negative
            repetitions first. So the far image of a pair can
            come first, end the loop, and take the near image
            and everything after it with it. It needs a
            separation between two sites that is a good fraction
            of the cell and a cell short enough that the far
            image is beyond the cut-off (about 22 Bohr for a
            broadest exponent of 0.15 and a cut-off of 1e-16)
            while the near one is not. The other lattice loops
            read for the force do not have the fault: the
            integral stages leave on the sorted quantity itself
            (`cellSizesReal(k) > maxLatticeRadius`) and skip
            single images with `cycle`, and
            `neutralAndNuclearQPot` leaves only loops over
            exponents, which are in order.
            Two further consequences of the fault: which images
            are dropped changes as atoms move, so the energy has
            small jumps that a force cannot follow; and the
            dropped images are not the same for
            symmetry-equivalent pairs, so the potential of
            equivalent sites can differ.
- Fix:      a single image beyond the cut-off distance is
            skipped (`cycle`), and the loop is left only when
            the lattice vector itself is longer than the cut-off
            distance plus the separation of the two sites, after
            which no later image can be near (DESIGN 43.3,
            PSEUDOCODE 68).
            Tested with two engines built from commit `0341bd1`,
            one without and one with the repair, on four decks
            copied from `jobs/claude/makescfpot_step6/runs_6f`
            and run under
            `jobs/claude/residual_exit_fix/tests/{before,after}/`:
            (1) Stored operator against the complete sum rebuilt
            by `residual_exit_validate.py`: quartz
            (`15d_quartz_300`) 0.147 before, 1.7e-8 after; KNbO3
            (`07_knbo3_100`) 9.6e-4 before, 1.7e-8 after.
            (2) Water (`16_water_100`) and silicon
            (`01_silicon_100`): the energy and potential files
            are byte-for-byte the same before and after.
            (3) Converged total energy, Hartree: quartz
            -108.59637674 before, -108.59597980 after, a change
            of +3.97e-4 against the estimate of +3.3e-4 at fixed
            charge; KNbO3 -103.51851635 before, -103.51851971
            after, a change of -3.4e-6 against the estimate of
            -2.6e-6. Iteration counts are unchanged (10 and 14).
            (4) Time of the electrostatic stage: 0.012 s before
            and after for quartz, 0.009 s and 0.010 s for KNbO3;
            whole runs within 0.02 s of each other. These decks
            are small, so the cost on a large cell is not yet
            measured.
            Reference runs: all 24 (22 reference runs and the
            two helium runs; three of them on two MPI processes)
            were repeated with the repaired engine on 2026-12-30
            under `jobs/claude/residual_exit_fix/runs_repaired/`
            and compared with the engine before the repair
            (`jobs/claude/one_call/runs_check3`); the table is
            `rerun_repaired.log` there. Sixteen runs are
            byte-for-byte the same in their iteration, energy
            and potential files: every silicon, gold, iron,
            water and helium run. Eight change, each with its
            iteration count unchanged: the six KNbO3 runs by
            -3.4e-6 to -3.6e-6 Hartree (the serial and the MPI
            run of `08_knbo3_300` agree with each other), and
            the two quartz runs by +4.42e-4 (`15c_quartz_400`)
            and +3.97e-4 (`15d_quartz_300`). `runs_repaired` is
            the baseline for comparisons from here on.

### BUG-038 -- two arrays of the exchange-correlation mesh are
### left allocated on worker processes and on a restart, and
### worker processes do the ray search for nothing
- File:     `src/imago/exchCorr.f90` (`getECMeshParameters`,
            `makeECMeshAndOverlap`); `src/imago/imago.F90`
            (`setupSCF`, the two calls)
- Variant:  [BOTH]
- Category: LEAK
- Severity: S4 today -- no wrong number, about a megabyte on a
            large cell. It becomes a crash the first time the
            setup runs twice in one process.
- Status:   FIXED 2026-12-30 in the source, on the programmer's
            instruction of the same day; not yet committed and
            not installed. Found 2026-12-30 by reading, while
            writing DESIGN 44.12; never reproduced by a run.
            Repaired as DESIGN 45 / PSEUDOCODE 69, task F25.
- Evidence: reading only. `getECMeshParameters` allocates the
            module arrays `potLatticeSep` (3 by the number of
            potential sites) and `siteSampleMaxRadius` (number
            of directions by number of sites) and fills them.
            `makeECMeshAndOverlap` reads them and releases them
            in its last lines. Two paths miss that release.
            (1) `setupSCF` calls `getECMeshParameters` on every
            process and `makeECMeshAndOverlap` under
            `mpiRank == 0` only, so a worker process allocates
            and fills both arrays and never releases them.
            (2) When the setup file already holds the mesh,
            `makeECMeshAndOverlap` returns at its test of the
            group's status, before the release, so the root
            process keeps them too.
- Analysis: the only thing `getECMeshParameters` leaves for
            another routine, besides those two arrays, is
            `maxNumRayPoints`, and its only reader in the setup
            is `initHDF5_SCF`, which the root alone calls. So a
            worker's whole search for the planes and lengths of
            every ray is unused work, and on a restart so is
            the root's, apart from the one number. Nothing is
            wrong in any result. Three consequences are worth
            the repair. A second setup in the same process
            would stop at the `allocate` of an array that is
            already allocated; ARCHITECTURE 20.14 (item 3) asks
            that new force code be able to run again in one
            process, and a later engine that stays running
            across ionic steps would meet this at its second
            step. The routine also writes to unit 200 when the
            deck asks for the mesh to be printed
            (`PRINT_XC_MESH`), and it would do so on every
            process at once; that has not been tried. And the
            force (DESIGN 44) needs the ray lengths again after
            they have been released, which is the other face of
            the same thing: the two arrays have no stated owner
            and no stated lifetime.
- Fix:      the two arrays no longer exist. The rule for the
            length of a site's rays and the rule for the points
            of a ray are each one routine of the module
            (`findRayLengths`, `layOutRay`), and each of the two
            setup routines asks them for one site at a time, so
            nothing is carried from one to the other and nothing
            is left to release. `setupSCF` calls
            `getECMeshParameters` on the root process only.
            Tested under `jobs/claude/xc_mesh_one_rule/` (DESIGN
            45.5): all 24 reference runs the same byte for byte
            as the baselines of commit `825c3a2`; the stored
            mesh of five runs identical by `h5diff`; the printed
            mesh of one run identical; a run repeated in place
            takes the restart path and writes the same files as
            with the engine before the change. The tests show
            that no number changed. That a worker process no
            longer searches or allocates follows from the moved
            call and was not measured.

### BUG-039 -- a space group together with a supercell stops the
### engine in the full cell, and in any cell keeps operations
### that the supercell does not have
- File:     `src/imago/kpoints.f90` (`computeRealPointOps`, the
            `full` branch); `src/scripts/mesh_climb.py`
            (`axis_classes_for_cell`, the same branch);
            `src/scripts/makeinput.py` (`_make_kp`, for a
            mirrored supercell)
- Variant:  [BOTH]
- Category: LOGIC
- Severity: S3 for the stop (no number is produced). S2 for the
            kept operations: a k-point mesh may be reduced by an
            operation that is not a symmetry of the loaded cell.
            No wrong number has been observed from it.
- Status:   coded and accepted 2026-12-30 in a serial build of
            its own (`jobs/claude/supercell_symmetry/bin`); not
            committed, not installed. Found the same day while
            building silicon supercells for the charged-cell
            test (`jobs/claude/charged_cell/`). Specified as the
            amended DESIGN 2.7 and PSEUDOCODE 4b.3, 4b.5, 4c.7.
            The table below is the engine before the repair;
            the Fix entry has the engine after it.
- Evidence: runs under `jobs/claude/supercell_symmetry/`, silicon
            in space group 227, a 2 x 2 x 2 mesh with no shift,
            each made twice: with the 48 operations, and with
            only the identity left in the k-point files
            (`trim_ops.py`), which is the reference.

            | cell | supercell | with operations | identity only |
            | --- | --- | --- | --- |
            | prim | 1 1 1 | -7.66359840 | -7.66359840 |
            | prim | 2 2 2 | -62.14368702 | -62.14368703 |
            | prim | 2 1 1 | -15.43325684 | -15.43325684 |
            | full | 1 1 1 | -31.06680262 | -31.06680261 |
            | full | 2 2 2 | stops in `buildAtomPerm` | not run |
            | full | 2 1 1 | stops in `computeXyzPointOps` | not run |

            The two stops are `buildAtomPerm: no atom match
            found` and `computeXyzPointOps: rotations are not
            orthogonal`.
- Analysis: `makeinput.py` writes the operations in the
            fractional coordinates of the one conventional cell
            and writes that cell beside them (`CONV_LATTICE`),
            taken before the supercell is applied. The engine
            must carry them into the cell it loaded. For
            `CELL_MODE` `prim` it does, by the change of basis
            of DESIGN 2.7, and that change of basis is as right
            for a supercell as for a primitive cell. For `full`
            it copies them unchanged, on the assumption that the
            loaded cell is the conventional cell. A supercell
            breaks the assumption: the loaded cell is 20.5 bohr
            where the recorded one is 10.26, so a translation of
            0.25 is applied where 0.125 is meant, and with
            unequal counts the copied rotations are not rigid
            motions of the loaded cell at all.

            The second defect is in both branches. A supercell
            with unequal counts has fewer symmetries than the
            crystal: an operation that turns the doubled axis
            into an undoubled one does not map the lattice of
            the supercell onto itself. Nothing removes such an
            operation. `prim 2 1 1` built all 48, and
            `initializeKPointMesh` folds a mesh point onto
            another whenever any operation happens to land on
            it. The energies of that run agree with the
            reference, so no error was seen, but nothing in the
            code makes that so.

            A mirrored supercell (`supercell 2 1 1  1 0 0`) is a
            different crystal from the one the space group
            describes, and its k-point files carry the space
            group's operations all the same. Not run.
- Fix:      one change of basis for every cell mode; an
            operation is kept only if its rotation in the loaded
            basis is a matrix of whole numbers, and the engine
            says how many were kept; `makeinput.py` writes the
            identity alone for a mirrored supercell; the Python
            twin in `mesh_climb.py` follows the engine.

            Acceptance (PSEUDOCODE 4b.6), all seven items met.
            Runs are `jobs/claude/supercell_symmetry/runs_new/`
            (`accept_one.sh`), same mesh, each against its
            identity-only reference:

            | case | kept | with operations | identity only |
            | --- | --- | --- | --- |
            | Si prim 1 1 1 | 48 of 48 | -7.66359840 | -7.66359840 |
            | Si full 1 1 1 | 48 of 48 | -31.06680262 | -31.06680261 |
            | Si prim 2 2 2 | 48 of 48 | -62.14368702 | -62.14368703 |
            | Si prim 2 1 1 | 12 of 48 | -15.43325684 | -15.43325684 |
            | Si full 2 1 1 | 16 of 48 | -62.18612867 | -62.18612867 |
            | Si full 2 2 2 | 48 of 48 | -248.86805699 | -248.86805698 |
            | quartz 1 1 1 | 6 of 6 | -108.52652203 | -108.52652202 |
            | quartz 2 2 1 | 6 of 6 | -434.11421282 | -434.11421282 |
            | quartz 2 1 1 | 2 of 6 | -217.05575278 | -217.05575278 |
            | Si full 2 1 1, mirrored | 1 of 1 | -59.64494574 | -59.64494574 |

            The 12 of `prim 2 1 1` are the operations that send
            one body diagonal of the cube to plus or minus
            itself (the doubled primitive axis singles that
            diagonal out); the number was reasoned after the run
            was seen, not before as item 4 asks. The mirrored
            case uses origin choice 2: with an atom at the
            origin the mirror lands it on its own image and the
            overlap matrix is not positive definite, which is a
            fault of that structure and not of the repair.

            The 21 serial reference runs repeated with the new
            engine (`rerun_reference.sh`, `runs_reference/`)
            write the same three data files and the same main
            output as the engine before it
            (`jobs/claude/xc_mesh_one_rule/runs_onerule`), with
            every operation kept in each. `twin_check.py` finds
            the classes of `axis_classes_for_cell` equal to the
            engine's `RESOLVED_KP_CLASSES` in all ten cases.
            Not tested: the engine built for several processes
            (`kpoints.f90` holds no message passing).

### BUG-040 -- the electrostatic energy of a cell with net charge
### is half way between two consistent definitions
- File:     `src/imago/scfEnergy.F90` (`sumElecStatEnergy`)
- Variant:  [BOTH]
- Category: LOGIC
- Severity: S2 for a cell whose `NUM_ELECTRONS` does not balance
            the nuclei: the reported energy is off by half the
            net electrons times the average potential of the
            neutral sites (0.22 for each electron in silicon).
            No effect on a neutral cell.
- Status:   coded 2026-12-30 as DESIGN 46 and PSEUDOCODE 74,
            and its acceptance met (see Fix). Found the same day
            in the charged-cell test
            (`jobs/claude/charged_cell/`). Not installed; awaits
            the programmer's acceptance.
- Evidence: silicon, 8 and 64 atoms, one electron added or
            removed by editing `NUM_ELECTRONS`. The energy to
            add or remove the electron, less the mean of the
            level in the two charge states, is 0.242 (removed)
            and 0.194 to 0.196 (added) in both cells. The
            derivation predicts 0.24219, 0.24217, 0.19765 and
            0.19606 (`dev/notes/charged-cell-energy-2026-12-30.md`,
            section 6; `offset_terms.py` in the run directory).
- Analysis: the interaction of the residual charges with the
            neutral sites is counted as one half from each side.
            One half uses the real-space potential of the
            neutral sites; the other uses the Ewald potential of
            the residuals, which carries the uniform background
            that the omitted term of zero wave vector stands
            for. With net charge the halves differ by the net
            electrons times the average potential of the neutral
            sites, and the sum is consistent with neither the
            energy that includes the background nor the one
            that leaves it out.
- Fix:      `sumElecStatEnergy` adds half the net electrons
            times that average potential, so that the reported
            energy pairs with the levels as printed, and prints
            the net electrons, the average potential and the
            term in every run. DESIGN 46.6 says what this leaves
            unrepaired: the correction of the electron count,
            worth 0.02 to 0.03 for a difference between charge
            states in silicon.
            ACCEPTANCE (PSEUDOCODE 74.4), serial engine
            `jobs/claude/charged_cell/bin_net_charge`, script
            and log `accept_net_charge.sh` / `.log` beside it,
            runs in `runs_net_charge/`.
            (1) 21 neutral reference runs: the three data files
            byte for byte the same; net electrons at most
            4.3e-14; main output the same apart from the new
            lines and the last two of 17 printed digits of some
            energies.
            (2), (3) eight charged runs (silicon of 8 atoms with
            an electron removed and added, He+ in four boxes,
            the water cation in two): potential file the same,
            iteration file the same in every column but the
            energy, and new energy less old equal to the printed
            term to all eight digits (+0.22495113 and
            -0.22561922 in silicon).
            (4) energy to remove or add an electron in silicon,
            less the mean level: 0.01720 and -0.03154, where
            they were 0.24215 and 0.19408.
            (5) He+ after the 1/L term of a point charge is
            taken out: coefficient of 1/V between +4.8 and +5.1,
            where it was -1.2 to -1.5.
            (6) Python suite: 2142 passed, 3 failed. The three
            are in `test_atom_rscf.py` and fail because the
            overlay holds an atomic solver built before the
            von Barth-Hedin functional was added; they do not
            exercise this change.
            Not tested: the engine built for several processes.

### BUG-041 -- the result of `gaussFit` depends on the last digit
### of its starting exponents
- File:     `src/gaussFit/gaussFit.f90` (the main program: the
            line that sets the starting exponents `alphas(i)`,
            and the search that follows it, headed "Begin to
            find optimal coefficients")
- Variant:  not the engine; the stand-alone program `gaussFit`
- Category: NUM
- Severity: S3 -- no crash and no wrong number in any one fit,
            but the fitted potential of an element is not a
            settled quantity: it changes with anything that
            changes rounding (a compiler, a flag, the form of
            one line)
- Status:   open. Found 2027-01-01 by PSEUDOCODE 79.9, check 6.
            Nothing is repaired; the line carries a warning.
- Evidence: the potential of the silicon atom was fitted with
            thirty Gaussians twice, from the same input, by two
            builds that differ in one line. The starting
            exponents are a geometric series, `minTerm *
            expFactor**(i-1)`. Written with a real exponent the
            power is one call to the math library; written with
            an integer exponent the compiler multiplies. The two
            give the same thirty numbers but for the last digit
            of some. From there the search, which steps one
            coefficient at a time and keeps a step that lowers
            the RMS, ended on two different sets of Gaussians:
            RMS 5.1466e-3 after about 780 passes with the real
            exponent, and 6.0509e-3 after about 340 passes with
            the integer one. The leading coefficients differ in
            their first digit. Each build repeats its own
            result exactly, so the program is deterministic;
            it is the path of the search that is sensitive.
            Neither result is the more correct: which form ends
            lower is an accident of the element, and only
            silicon was measured. The fit shipped in
            `share/atomicBDB/si/` (2013) ends at 6.0514e-3 with
            a third set of coefficients, though from that
            year's atomic potential. Runs:
            `jobs/claude/lattice_sum_factorization/atoms79/`
            (`base79/fit`, `test79/fit`, and the trials that
            put one line back at a time).
- Consequence: since commit `6190da1` the line has the integer
            exponent, by the programmer's ruling, so a fit made
            after that commit differs from one made before it.
            ARCHITECTURE 17.2 says what follows for a database
            of fitted potentials: it is made whole with one
            build. What is not known is how much a calculation
            in the engine moves between two such fits of the
            same element.
- Fix:      not designed. Two questions come first. How far
            apart are the fits of other elements, and do the
            differences matter downstream (total energy, band
            gap) or only in the coefficients? And should the
            search end in the same place from nearby starts,
            which would take a different search (several
            starts with the best kept, or a least-squares solve
            for the coefficients at each set of exponents)? It
            belongs with the work on the potential functions
            (`dev/notes/basis-strategy-2026-12-30.md`).

### BUG-042 -- a near-edge directory carries point operations
### that its own typing does not have, and the engine stops
- File:     `src/scripts/makeinput.py` (`assign_xanes_types`,
            which gives the target atom and each atom within
            the near-edge radius a type of its own, and
            `_make_kp`, which writes the operations of the
            space group into every k-point file);
            `src/imago/atomicSites.f90` (`buildAtomPerm`, where
            the run stops)
- Variant:  [COMPLEX]; the Gamma engine reduces nothing
- Category: LOGIC
- Severity: S2 -- every near-edge directory of a crystal with
            any symmetry stops before its first iteration. The
            stop is deliberate and its message is correct;
            nothing wrong is computed.
- Status:   open. Found 2027-01-01. The form of the repair is
            the programmer's decision and is not made.
- Evidence: the eight-atom silicon cell, `makeinput.py -xccode
            100 -kpd 200 -nofingerprint -xanes -atom 1`, then
            `imago.py -pacs 1s` in `si1_1`: "ERROR in
            buildAtomPerm: No matching atom for site 5 under
            operation 2". Operation 2 carries site 5 onto the
            place of atom 6, which the near-edge typing has
            made a different type. The typing of that directory
            is closed under 1 of the 48 operations written into
            its k-point files (the ground-state typing of the
            same cell: 48 of 48); the 72-atom quartz cell,
            1 of 6. The same holds for a directory made with
            `-target ... -operand types -relate diff`, by
            count; the engine was not run on one. The failed
            run is `jobs/claude/basis_reach/trial/xanes/
            x_si8_current/si1_1`; the counts are from
            `jobs/claude/xanes/`.
- Consequence: DESIGN 2.3 rejects a typing finer than the
            orbits of the operations on purpose, so the engine
            is doing what it was designed to do. What is wrong
            is that the writer of the k-point file takes the
            operations from the space group of the structure
            and not from the structure as typed.
- Measured: what the other route would cost, with the
            unoccupied p-projected density of states of the
            target atom as a stand-in for the spectrum (it is
            not the spectrum). Reducing the mesh by the perfect
            crystal's operations against the full mesh: 2 to 3
            per cent in silicon (4 against 64 k-points), 18 per
            cent in nine-atom quartz (18 against 100), 22 per
            cent in 72-atom quartz (2 against 8). The error did
            not shrink with the size of the cell. To be
            repeated on the spectrum itself once BUG-043 is
            repaired.
- Fix:      not designed. Proposed: the engine keeps only the
            operations that the typed cell has, and gains the
            reduction by time reversal that it lacks; the
            reduction by the perfect crystal's operations
            remains as a switch that is labelled as an
            approximation. Until it is decided, a near-edge run
            uses k-point files cut to the identity (DESIGN
            49.7).

### BUG-043 -- the near-edge transition stage reads a matrix
### that is not allocated, and the ground state never enters
- File:     `src/imago/optc.F90` (`computeTransitions`: the
            two calls of `readDataSCF` and `readDataPSCF` with
            matrix code 3 under the comment "3 = PACS MME", and
            the commented-out block below them);
            `src/scripts/imago.py` (`update_pacs`, defined and
            called from nowhere; `_run_core`, which makes one
            engine call for the job `pacs`)
- Variant:  [BOTH]
- Category: BOUNDS (the crash); LOGIC (the method)
- Severity: S1 -- no near-edge spectrum can be computed at all.
            Present in the first commit of Imago (`7b2aba8`).
- Status:   repaired in the working tree 2027-01-01 (PSEUDOCODE
            80), not yet committed. Nine of the ten acceptance
            items of PSEUDOCODE 80.7 pass; item 9 passes on a
            substitute cell only (see Verified). Task O17.
- Evidence: with BUG-042 set aside by k-point files cut to the
            identity, `imago.py -pacs 1s` on the eight-atom
            silicon cell converges the core-hole state in 14
            iterations, writes its post-SCF wave functions, and
            ends in a segmentation fault at the first k-point
            of the transition stage: `computeTransitions` ->
            `readDataPSCF` -> `readMatrix`
            (`jobs/claude/xanes/si8_identity/si1_1`). Matrix
            codes 3 to 5 are the k-point overlap matrices of
            the polarization calculation, read into an array
            that only `mtop.F90` allocates. The momentum matrix
            that the near-edge transition routines use is the
            ordinary one, code 2.
- Consequence: three further things are wrong behind the crash,
            and changing the code to 2 would uncover them, not
            repair them. The driver computes the core-hole
            state only, so the ground state in the near-edge
            directory does not exist. The engine reads one set
            of wave functions, so the initial state would be
            the core orbital of the core-hole state. And the
            edge energy in `PACS_INPUT_DATA` stays at -1,
            because `update_pacs` is never called.
- Fix:      DESIGN 49: one request runs four engine calls
            (both cycles, then both post-SCF passes);
            `update_pacs` is called between them and corrected;
            the transition stage reads matrix code 2 and
            overwrites the columns and the energies of the
            initial states from the ground state's post-SCF
            file, through a second set of handles in the
            post-SCF HDF5 modules. The near-edge job inside the
            SCF call (`-scfpacs`, job 105) is refused.
- Verified: in `jobs/claude/xanes/`, with the engine built from
            the committed source plus the files of this repair
            (`build.sh` there), on inputs cut to the identity.
            `nx_si8/si1_1` (eight-atom silicon, 1s): four engine
            calls, return code 0, edge energy 1853.417579 eV equal
            to the difference of the two totals, spectrum from
            1850 eV. The request repeated: two engine calls, the
            spectrum byte for byte. `nx_qo/o1_4` (nine-atom
            quartz, oxygen 1s): 540.804294 eV. `nx_si8G/si1_1`:
            the same through the Gamma engine. `nx_si8_hand`: a
            value of 1839.0 given by hand is kept. `nx_si8_nogs`
            and `nx_si8_mesh`: the engine stops with its message
            when the ground state's file is absent or holds
            another mesh. `cmp_base` against `cmp_new`: `-dos` and
            `-optc` on the ordinary cell and `-dos 1s` in the
            near-edge directory give the same plot files before
            and after, byte for byte. The ground state's file is
            really read: with it replaced by a copy of the
            core-hole state's file the spectrum changes
            (`nx_si8_swap`, `nx_si8_swap2p`). The size of that
            change, which is the effect of the choice of initial
            state, is 0.9 per cent of the intensity and 0.3 per
            cent of the shape at the silicon 1s edge, and 6 per
            cent and 1.7 per cent at the 2p edge.
            Item 9 (an edge with several initial states, after
            another edge) was specified on quartz with a silicon
            target and could not be run there: the cycle of the
            core-hole state, 1s or 2p, settles into an
            oscillation of the convergence measure between
            0.00045 and 0.00028 against a threshold of 0.0001,
            with the total energy steady to 1e-6 hartree, and 100
            iterations do not end it (`nx_qsi/si1_2`). The driver
            stops the request there, as it should. The item was
            run instead on the silicon crystal (`-pacs 2p` after
            `-pacs 1s` in `nx_si8/si1_1`): three engine calls,
            edge energy 101.881260 eV, the 1s line and the 1s
            spectrum untouched. Its three 2p states are
            degenerate, so the spacing of the initial energies is
            not tested by it.

### BUG-044 -- the energy window of a near-edge spectrum is
### tested on energies that have not yet been moved to the edge
- File:     `src/imago/optc.F90` (`getEnergyStatistics`, the
            test `currentEnergyDiff > maxTransEnergy` in the
            count of transitions, and the same test in
            `computePairs`; the move to the edge is made later,
            in `computeTransitions`)
- Variant:  [BOTH]
- Category: LOGIC
- Severity: S3 -- no effect on a spectrum computed by the method
            of DESIGN 49 in the cases run so far; transitions
            inside the requested window would be dropped in a
            case where the move is downward.
- Status:   repaired in the working tree 2027-01-01 (DESIGN
            49.10, PSEUDOCODE 80.8), not yet committed. Found
            the same day while explaining a control run of
            BUG-043; older than that repair.
- Evidence: `maxTransEnergy` is the onset (the edge energy
            rounded down to the slack) plus the window, on the
            scale of the finished spectrum. The transitions are
            accepted or dropped by comparing it with the plain
            difference of the two orbital energies, and only
            afterwards is every accepted transition moved by
            (edge energy - smallest orbital difference). At the
            silicon 1s edge the orbital difference is 1766 eV
            and the edge energy 1853 eV, so the move is +87 eV
            and the test lets through everything up to 87 eV
            past the window: harmless. In the control where the
            initial state was the core-hole state's own 1s
            orbital (1945 eV below zero, against 1772 eV for the
            ground state's) the smallest orbital difference was
            1939 eV, above the 1900 eV limit, and every
            transition was dropped: the spectrum was zero
            throughout (`jobs/claude/xanes/nx_si8_swap`, the file
            `1s_pacs-eb.plot.swap_window50`). With the window
            set to 250 eV the same control gave a full spectrum.
- Related:  the smallest orbital difference was found anew for
            each spin and kept in one variable, so in a
            spin-polarized run both spins were moved by the
            second spin's value. Seen by reading; no
            spin-polarized near-edge run exists.
- Fix:      `getEnergyStatistics` makes two passes: the first
            finds the states of every k-point and the smallest
            orbital difference over all k-points and both
            spins, the second counts. One function,
            `pastEnergyWindow`, tests a transition after adding
            the move, and the count and the two routines that
            store the transitions all call it. There is one
            move for both spins.
- Verified: in `jobs/claude/xanes/`, against the files of the
            same runs made before the change (`before_win/`).
            Ordinary optics and density of states on the
            silicon cell: the same plot files byte for byte
            (`cmp_win2/ord` against `cmp_new/ord`; a first
            attempt, `cmp_win`, issued a different sequence of
            requests and is not a comparison). Silicon 1s and
            2p, and silicon 1s through the Gamma engine, where
            the states end inside the window: the same files
            byte for byte. Oxygen 1s in quartz, which has
            transitions above the window: 81 of 5000 points
            differ, all in the last 0.8 eV below the top of the
            range (from 589.18 eV), none higher than before,
            the largest by 2 per cent of the peak; these are
            the missing tails of the lines that are no longer
            computed (DESIGN 49.10). The control that gave
            nothing gives, with the 50 eV window, the spectrum
            that the 250 eV window gave, with no point
            different. Not verified: the one move for both
            spins, and the fall in the number of transitions,
            which the engine does not print.

### BUG-045 -- a run whose processes are on two nodes stops or
### gives a wrong energy with exit status zero; and a density of
### states job under `mpirun` does not pass its overlap stage
- File:     not located. Nothing in the engine was read for this
            entry; it records two observations.
- Variant:  [GAMMA] observed; [COMPLEX] not tried
- Category: PARALLEL
- Severity: S1 for the first observation -- a finished run with a
            wrong total energy and nothing to say so. S2 for the
            second.
- Status:   open. Found 2027-01-01 while checking PSEUDOCODE 82;
            it is not caused by that work, since engines built
            before it behave the same.
- Evidence: all in `jobs/claude/lattice_sum_factorization/`, on the
            72-atom quartz cell, one k-point, "mpirun -np 4"
            given through `IMAGO_EXE`, batch jobs on the general
            partition asking for four tasks (`-n 4`) and no node
            count.

            (1) Where the scheduler put the four tasks on ONE node
            the total energy is -868.212176299 Hartree every time:
            seven jobs on nodes c034, c042, c025 and c015, among
            them eight runs in turn in one job (`race82/oldpy_*`,
            `race82/newpy_*`). Where it spread them over TWO nodes
            (jobs 20411413, 20411470, 20411488, 20411567, 20411568;
            node lists beginning c041 or c002) the runs either
            stopped at the first secular equation with "Failed to
            read packed matrix into a temp matrix" (HDF5: a stored
            chunk could not be decompressed) or ran to the end
            with exit status zero and a wrong energy, a different
            one each time: -2703.8, -926.3 and -925.9 Hartree in
            `race82/oldloops_2` to `_4`, -25347.9 in
            `race82/list_4`. Of twelve such runs in
            `race82/list_*` and `race82/oldloops_*`, nine stopped
            and three finished wrong. The engine of
            `race82/oldloops_*` was built from the sources as they
            stood before the site lists (the base engine of
            PSEUDOCODE 81.10); the
            inputs of a failing and a passing run are equal file
            for file. That the two nodes are the cause is inferred
            from this agreement of outcome with node list in
            every job; no run was made that forces one node or
            two (`-N 1`, `-N 2`), and that is the first thing to
            try.

            (2) `imago.py -dos` under "mpirun -np 2" and "-np 4"
            (jobs 20411102, 20411101, each on the one node c002):
            the engine's output ends at the heading of the
            overlap integrals and nothing more was written in
            twenty minutes, when the jobs were cancelled. The
            same jobs on one process take 100 s. The
            self-consistent cycle alone runs under `mpirun`.
            Whether a post-SCF job is meant to run on several
            processes at all was not looked up.
- Fix:      none yet.

<!-- Template -- copy for each new finding:

### BUG-001 -- <short title>
- File:     <path>:<line>  (procedure/module)
- Variant:  [BOTH] | [GAMMA] | [COMPLEX]
- Category: LEAK | ALLOC | UNINIT | BOUNDS | PTR | NUM | HDF5 |
            IFACE | LOGIC | DIVERGE
- Severity: S1 | S2 | S3 | S4   (+ PARALLEL-HAZARD if applicable)
- Status:   open
- Evidence: ...
- Fix:      ...

-->
