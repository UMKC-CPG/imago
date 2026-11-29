### Phase L -- resource & cost dataspace (VISION 6, ARCH 11, DESIGN 8)

Sibling of Phase K.  Near-term consumer is provisioning (C81);
config-optimization / build-comparison / scaling studies ride
on the same data later with no schema change.  Built on P10.

- [ ] C77. Implement src/scripts/resource_db.py: the library +
  predictor.  load/validate (12 rules, file/block/field error
  messages), the hardware_registry.toml loader + fingerprint
  recipe (8.5), the three registry validators, the
  deterministic hand-formatted emitter with the two-layer build
  record, round-trip load/save, and the physics-informed
  power-law predictor with k-NN fallback (8.6).  Modeled on
  guidance_db.py (C70) and initial_potential_db.py.  Tests cover
  the rules, emitter determinism, the regressor on curated
  points, registry rejection of unknown keys, and censored-bound
  handling.  Register in src/scripts/CMakeLists.txt.  CODE;
  DESIGN 8.5/8.6; PSEUDOCODE 16; ARCH 11.
  PSEUDOCODE 16 now exists, and splits this item in two.  The
  library half -- constants and registries (16.1), fingerprint
  and registry loader (16.2), the twelve-rule reader (16.3), the
  deterministic emitter and its round-trip (16.4) -- is fully
  specified and can be built now.  The predictor half (16.5) is
  BLOCKED on C115: `fit_group` cannot be written faithfully
  until DESIGN settles how censored observations enter the fit,
  and `feature_row`'s correction terms are a seed-calibrated
  form.  Build the library first; do not guess the predictor.
- [ ] C78. CMake build-system hook emitting build_info.toml at
  configure/install time -- compiler + full flag string +
  detected HDF5 / ScaLAPACK / BLAS / MPI versions and variants
  -- so the build block (both layers) is captured without
  hand-entry (ARCH 11.4, 11.6; DESIGN 8.7).
- [ ] C79. Capture hooks in the wingbeat / imago.py: record the
  dispatch-time size signature + execution config into the run
  directory, and scrape SLURM sacct (MaxRSS / disk / Elapsed)
  after the run; optional imago self-report of per-phase timings
  into result.toml (ARCH 11.4, DESIGN 8.7).
- [ ] C80. Implement src/scripts/resource_harvest.py: walk a
  finished flight, join the four capture sources into one
  Observation per run dir, stage censored failed runs as bounds,
  write to staging/<fingerprint>/ (DESIGN 8.7).  Sibling of
  guidance_harvest.py (C72).
- [x] C100. Wire the producer (and other clients) onto SLURM
  dispatch.  Today `curation_executor` returns a `LocalExecutor`,
  so flights run locally and one-at-a-time even on a cluster login
  node (ARCH 9.7).  Build the dispatch-config story: a per-site
  resource-control file (queues, account, per-node cores and
  accelerators, worker bring-up), a few per-run choices (topology,
  partition, nodes, walltime), and a generator that assembles a
  Parsl `Config` for either topology -- one shared pooled
  allocation, or one scheduler job per unit -- with local kept as
  the default.  Change every client (not just the producer): set
  `flight.parsl_config` from the generator and let `dispatch`
  auto-select Local vs Parsl -- no client builds its own
  executor.  The re-run/cache-bypass switch moves to a
  `dispatch` argument (DESIGN 6.2.5) -- DONE in `dispatch.py`.
  The command-line default is `slurm-per-job` (a missing
  settings file is a config error, not a quiet local
  fall-back); `local` is the explicit opt-out the tests and
  laptops request, and the library entry point defaults to
  `local`.  Ship `cluster_probe.py` (a separate tool; the
  `clusterrc.py` settings file stays pure data) that reads the
  discoverable tiers off the scheduler/node (`sinfo`,
  `scontrol`, `lscpu`) and writes a starter `clusterrc.py`
  with the required core left blank.  The design points
  (site-config home, per-run UX, deferral of per-unit
  right-sizing, generator home, per-job default, discovery
  tool) are settled in DESIGN 6.2.11; ARCH 9.8 RESOLVED.  C81
  layers predictive sizing on top of this.
  CODE; VISION Goals 4/6/7, ARCH 9.4/9.7/9.8, DESIGN 6.2.11.
- [x] C128. Retire condense.py's hardcoded SLURM template in
  favour of the md job class.  The template in
  `create_lammps_files` asks for 125 tasks on a partition
  whose nodes hold 48, hardcodes the account, and predates
  the site-config machinery entirely.  Five edits: (a) add
  the `md` block to `clusterrc.py` -- ranks/walltime/memory
  plus `init`, the latter shipped blank and flagged REQUIRED;
  (b) add the same block to `cluster_probe.py`'s own copy of
  the schema and `md.init` to its blanked keys -- the drift
  test compares whole dictionaries, so a block added to one
  file and not the other fails it; (c) add `build_md_sbatch`
  to `kaleidoscope/cluster_config.py`, beside the
  orchestrator generator; (d) call it from
  `create_lammps_files`; (e) tests.
  Three behaviours to get right, each settled in DESIGN
  6.2.11.  An unfilled required core makes `load_site_config`
  raise and condense.py inherits that refusal rather than
  writing a file built from guesses.  An empty `md.init` is
  refused by the generator and NOT by `_require_core`, so a
  site that flies calculations and never condenses is not
  refused a flight over a setting no flight reads.  And the
  generator writes `OMP_NUM_THREADS=1` after the bring-up,
  because ranks sized to fill a node must each hold one core.
  Note (c) also changes `build_orchestrator_sbatch` to open
  with `#!/bin/bash -l`: the login-shell rule belongs to the
  act of generating a submission file, not to either class.
  Validated by C37/C42, which already call for an end-to-end
  condense.py run.
  CODE; ARCH 9.4, DESIGN 6.2.11, PSEUDOCODE 10c/13.7.
  DONE.  All five edits landed, and the refine pass that
  followed them changed two things it found.  The site file is
  now read at *settings time*, in `ScriptSettings.__init__`
  beside the `condenserc.py` read, and handed down to
  `condense_write_submission(site)`: refusing an unconfigured
  site at the moment the file is written would have discarded a
  whole run's bonds, angles and LAMMPS input first, and the
  loader searches the current directory, which
  `create_lammps_files` has by then left for `lammps/`.  And
  the queue-override typo guard now descends one level, into a
  block, matching the merge -- a pre-existing gap that let
  `{"md": {"rank": 999}}` merge to a stray key while the job
  ran at the site's width.  Still to be validated live by
  C37/C42.
- [x] C129. Move the producer's structure cache out of the
  basis database.  It sat at `share/atomicBDB/cache/structures/`
  because an earlier draft put it beside a per-solid SCF cache
  at `.../cache/scf/`; DESIGN 5.7 later dropped that cache in
  favour of kaleidoscope's run-reuse cache, and the survivor
  left downloaded CIFs inside the atomic *basis* database,
  where they are neither per-element nor basis data.  The
  layout level had never named the location at all -- ARCH 8.1
  described only the atomicPDB tree -- which is how it drifted
  there unnoticed.  New home `share/curation/structures/`,
  beside the flight workspace and run log, so
  `structure_cache_dir` and `curation_workspace_root` now
  derive from one root and a campaign's whole footprint clears
  in one gesture.  The split is along reconstructibility: a
  deleted structure is re-fetched by the next run, a harvested
  potential entry cost cluster time and cannot be.
  ARCHITECTURE 8.1 (new layout block + the rationale),
  DESIGN 5.7 (names the location; the dropped-SCF-cache
  paragraph no longer cites the dead path), PSEUDOCODE 11.4
  (`structure_cache_dir` now specified, not just referenced).
  CODE.  DONE.  Old cache cleared on disk first -- 74 files,
  including two stray `makeinput -cif` run directories left
  inside it and skeletons under the pre-`<cell>` naming rule.
  Nothing migrated: the cache is rebuilt by the next run.
- [x] C130. Dedup re-runs at promotion.  The guidance dataspace
  had no dedup at any stage, and nothing else could supply one:
  the harvest writes one entry per converged solid with no view
  of the promoted corpus, and a re-run mints a fresh `entry_id`
  by construction (the slug hashes flight id, structure, and
  timestamp), so no collision check ever fired.  Found while
  clearing staging before the seed re-run -- 67 staged files
  describing 8 solids, one of them (`si_cmce`) recorded at two
  wildly different densities either side of the C125 metal fix.
  With `neighbor_count = 5` the copies would have filled the
  whole neighbour set, collapsed the variance to zero, and
  reported a single measurement as near-certainty, which drives
  the climb into its narrowest search and past the crystalline
  opening floor.
  Claim key is `(system_type, basis, functional,
  kpoint_integration, basename(source_structure))` -- settings
  in, because they are the sub-model partition; basename not
  path, because the cache moved in C129; `imago_commit` out,
  because it is what the comparison examines.  Agreement is the
  `converged_mesh`, an exact integer test with no tolerance
  knob.  Three outcomes: redundant retires the staged copy to a
  new `superseded/` area (promotion only ever ADDS to
  `entries/`); a differing or uncomparable mesh is a CONFLICT
  that is reported and left in staging, never resolved
  automatically; anything else takes the ordinary per-mode path.
  Every mode applies it, `--all` included -- it waives the
  quality rule, not the correctness guard.  Batch duplicates
  resolve among themselves first, which retires the standing
  claim that staging is not a uniqueness namespace.
  ARCHITECTURE 10.1 (`superseded/`) + 10.5, DESIGN 7.8,
  PSEUDOCODE 15.7.  CODE.  DONE.  +9 tests, 1123 pass.
  Not yet exercised on a live corpus: the seed re-run is the
  first campaign whose staging this will judge.
  **Superseded in design by C134 (2026-07-29), before ever running
  live.**  The mesh-agreement test, the three outcomes, and the
  batch pre-pass described above are all gone: the check is now a
  plain existence test with two outcomes, the mesh is printed
  rather than compared, and a live in-memory index makes the
  within-batch case fall out of the ordinary rule.  Read C134 for
  what is actually being built; this entry is kept as the record of
  what was tried and why it was cut.
- [x] C131. Report outcomes and problems, not progress.  The
  producer narrated every reference solid it fetched and every
  scratch tree it pruned, so a clean eight-solid pre-flight
  filled the screen with lines saying that nothing was wrong,
  and a 79-unit campaign added one prune line per unit.  That is
  where a real failure goes to hide, which is VISION 10 read at
  the level of one run: a failure surfaced among two hundred
  lines of success has not been surfaced.
  The rule: a run says what it achieved and what went wrong, and
  does not narrate what it is doing.  Silent on a clean
  pre-flight; every fetch failure named with its reason whether
  or not anyone asked; the pre-flight tally printed only when
  something failed (it then says how much of the set survived)
  or on request.  Prune *failures* stay loud, prune *refusals*
  are the mechanism working and became narration.  `--verbose`
  restores the old behaviour verbatim, which is what makes it
  safe to have taken away.
  Verbosity is one module-level setting established by `main`
  before any work, NOT an argument: it describes how the process
  talks to its user, not how a flight converges, and threading
  it would have put a reporting concern inside four functions
  about physics and dispatch.
  DESIGN 5.7 (Reporting + the `--verbose` flag), PSEUDOCODE
  (`set_verbosity` / `narrate` / `print_materialize_report`, and
  the prune callback's narration branches).  CODE.  DONE.
  +6 tests, 1128 pass.
- [x] C132. The run-reuse cache could not survive a second run.
  Found live: the seed was auto-promoted and re-run, and the
  campaign died eight seconds in, before dispatching a unit,
  with `FileNotFoundError` out of `filecmp` inside the
  loen pre-flight's hit-test.  Two defects, and NEITHER was code
  drifting from a spec -- both were holes in the spec itself,
  which is why the chain had not caught them.
  (a) `prepare_units` pointed the `structure.dat` KeyFile source
  at `<staging>/structure.dat`, but makeinput writes
  `<staging>/inputs/structure.dat`.  The two sides of the
  byte-compare are NOT symmetric: a run directory carries the
  file both at its root and under `inputs/`, because imago reads
  it flattened at the root when the unit runs, while a prepare
  directory is never run and so is never flattened.  PSEUDOCODE
  referenced `prepare_units` twice and never specified it -- the
  function had no governing section at all -- so the spec was
  WRITTEN, then the code fixed to match.
  (b) `cache_key_matches` guarded the staged side but not the
  source, and the code implemented that faithfully, so the SPEC
  was wrong.  `filecmp.cmp` stats its arguments and raises rather
  than returning False, so one absent file aborted a whole
  campaign -- Principle 10 inverted, a per-unit doubt failing the
  flight.  The rule is now stated: a key file unreadable on
  EITHER side is a miss, never an error.
  Latent since the cache was written, because the compare is
  reached only once a prior `cache_key.toml` exists and its
  scalars match.  Every seed run until now began from a wiped
  workspace, so no run had ever executed it.
  DESIGN 6.2.5, PSEUDOCODE 13.4 (`cache_key_matches`) + 11.4
  (new `prepare_units`).  CODE.  DONE.  +4 tests, 1132 pass;
  each verified to FAIL against the restored defects.
- [x] C133. Code the output control facility and the citation
  banner (PSEUDOCODE 17).  DONE 2026-07-28.  Three new Fortran
  modules -- verboseness.f90, banner.f90, methodCitations.f90 --
  in both engine source lists; initVerboseness then
  printIdentityBlock in parseCommandLine; printMethodsBlock at
  the end of Imago; dead `banner` variable removed from
  timeStamps.f90.  Verified on a live silicon SCF: the art
  lands byte for byte identical to banner.txt, so it is flush
  with the len=51 timestamp rules; all seven IMAGO_VERBOSENESS
  cases behave (unset, none, banner, BANNER, banner+typo,
  none,banner, and ",,banner,"), with the typo warning and the
  run completing; and both registry entries print when their
  predicates hold.
  THE FIRST RUN DESTROYED ITS OWN LOG, and the spec was what
  was wrong.  cleanUpSCF, cleanUpPSCF, and loen each closed
  unit 20 before the end of Imago, so printMethodsBlock wrote
  to a closed unit -- which does not fail.  Fortran reconnects
  it to fort.20 and truncates, leaving an 8-line file holding
  only the citation that had just erased 900 lines of results.
  Nothing in the chain could have caught it: every level agreed
  with the level above it and the error was in all of them.
  Only running it found it.
  The same three routines also raised the fort.2 success
  signal, which DESIGN 6.1.2 says certifies the binary ran
  without an abortive error and which imago.py:1598 treats as
  its sole success gate.  Since every 200-series job runs both
  stages in one invocation, cleanUpSCF certified success before
  the post-SCF stage had begun -- and gfortran exits 0 on both
  STOP and STOP 'message', so the return code did not catch it
  either.  A post-SCF abort was reported as success.  Both are
  one defect: a whole-run event raised from a routine that
  knows about a single stage.  The tail of the run is now
  ordered once at the outermost level -- citations, close (20),
  fort.2 -- and printMethodsBlock inquires whether the log is
  open, complaining to stdout rather than writing if it is not,
  so a future early close costs the citations instead of
  everything.  DESIGN 10.6 and PSEUDOCODE 17.7/17.8 corrected.
- [ ] C81. Provisioning consumer in the flight layer (the
  kaleidoscope flight-builder helper or a thin sibling): query
  the predictor with a proposed config + size, apply a safety
  margin, annotate the Parsl provider's SLURM resource request;
  cold-start fallback for empty fingerprints (DESIGN 8.6, 8.8).
  The near-term consumer (VISION Goal 6).  Builds on C100.
- [ ] C82. Seed the resource dataspace on the local cluster: a
  small manual + flight-harvested set of observations spanning
  the size range on each available hardware fingerprint, so the
  predictor becomes non-trivial.  Needs cluster time.  Sibling
  of the C75 convergence seed.  A seeding run of shipped tools,
  not new machinery.  CODE; DESIGN 8.
- [ ] C83. (future) src/scripts/resource_migrate.py: schema
  migration tool mirroring guidance_migrate.py.  Not day-1
  scope (ARCH 11.6).
- [ ] C84. Have Imago stamp its own build commit into its
  output so the guidance/resource harvests record a real
  build identity instead of the `"unknown"` fallback.
  Background: the build identity is *recorded, never compared*
  (DESIGN 6.2.5).  The producer hangs it on each unit's `record`
  mapping, the driver stamps it into `status.toml` for the reuse
  plan, and the wingbeat echoes it into `result.toml` where a
  guidance entry's provenance reads it (C134).  It reached
  `result.toml` through neither path before C134, which is why
  every entry on disk today records `"unknown"`.  Even once it
  does, it records what the *producer* believed it ran, which can
  drift from the binary actually executed.  The robust upgrade is
  for the running binary to report its own build commit (e.g.
  from the C78 `build_info.toml`, or a compiled-in version
  string), which the wingbeat then prefers over the recorded
  value -- PSEUDOCODE 13.2 already writes the echo as a
  fallback, so this lands as a substitution in one field of one
  file rather than new plumbing.  Pairs with C78 (build
  identity) and C79 (wingbeat/imago.py capture hooks).
  CODE (Fortran + wingbeat); DESIGN 6.2.2, 7.2; ARCH 11.
  Its priority rises with C134: the cache no longer compares the
  build at all, so a *recorded* identity is the only thing telling
  a curator what produced a reused result.

- [ ] C115. Settle the DESIGN 8.9 open questions, plus two gaps
  the PSEUDOCODE 16 pass surfaced.  Writing section 8's
  pseudocode (2026-07-09) showed that the library half of the
  dataspace is fully specifiable today and the predictor half is
  not.  Blocks C77's predictor and C81's provisioning consumer;
  does NOT block C77's library half.  Work:
  (a) **How censored observations enter the fit.**  DESIGN 8.7
  says an OOM memory figure is a lower bound and a timeout
  walltime an upper bound, never a point; 8.9 leaves open how
  such bounds reach the least squares.  PSEUDOCODE 16.5's
  `fit_group` currently EXCLUDES them and says so -- a
  placeholder, since discarding an OOM wastes real evidence
  while feeding it in as a point biases every exponent.  Decide:
  a censored (Tobit-style) regression, or a bound-weighting
  scheme.
  (b) **The correction-term form.**  16.5's `feature_row` gives
  the v1 terms DESIGN 8.6 names by quantity, single-sourced for
  re-derivation from the seed (C82).
  (c) **Aggregate vs per-rank memory** (8.9), which decides what
  the parallel correction even means.
  (d) **Build effects on numerics** (8.9): whether the build
  block is ever referenced from the section-7 convergence side,
  against the no-cross-reference boundary.
  (e) **NEW: no objective auto-promote rule for a cost
  observation.**  DESIGN 8.7 borrows 7.8's curation discipline,
  but 7.8's `auto_promote_ok` rests on a flatness test with no
  cost analogue.  Either design a criterion or drop
  `auto-promote` from the promoter's modes and have the curator
  review every observation.
  (f) **NEW: `SAFETY_MARGIN` is a safety parameter with no
  value.**  DESIGN 8.6 rightly defers it to calibration, but the
  provisioning consumer must not ship with it unset -- so the
  seed (C82) is a hard prerequisite for C81, not merely a source
  of accuracy.  Say so in DESIGN 8.8.
  DESIGN 8.6/8.7/8.8/8.9; PSEUDOCODE 16.9.

- [x] C134. Code the cache-key and guidance-uniqueness
  simplification.  Both mechanisms had grown to ask a question
  neither could answer: the cache asked whether a stored result was
  still *good*, and promotion asked whether two entries *agreed*.
  Both hold starting guesses that downstream machinery
  re-converges, so the honest question in each place is the same
  and much smaller -- does a result for this already exist? -- with
  two outcomes and no quality judgment.  Anything expensive or
  irreversible becomes a verb a person types.  Design landed
  2026-07-29 across VISION 16, ARCH 9.6 / 10.1 / 10.5, DESIGN 6.2.2
  / 6.2.4 / 6.2.5 / 6.2.10 / 7.8, PSEUDOCODE 4e.2 / 4e.7 / 11.4 /
  13.1 / 13.2 / 13.3 / 13.5 / 15.6 / 15.7.  Three code steps, in
  this order:
  (a) **The key, and the record that replaces the guard.**
  `_KEY_SCALAR_NAMES` becomes `("converg",)`; the producer stops
  putting `imago_commit` in `options` and hangs `{imago_commit:
  <sha>}` on each unit's new `record` instead; `dispatch_unit`
  stamps it into `status.toml` at launch and `write_status`
  preserves the `[record]` table across every later rewrite; the
  wingbeat echoes it into `result.toml`; `CACHE_ONLY_KEYS` and its
  partition branch are deleted.  **The two halves of that last
  point must land together** -- with the bucket gone a key reaching
  neither tool raises, so a `make_producer_options` still emitting
  `imago_commit` aborts every unit with `unknown makeinput option`,
  the very C74 failure the seam was written to fix.
  (b) **The reuse plan and preview.**  `reuse_plan` /
  `print_reuse_plan` / `dispatch(preview=True)`; counts always, the
  per-unit lines under the driver's own module-level verbosity
  switch or in a preview.  DESIGN 5.7's rule holds here: the climb
  calls `send_off` once per round, so unconditional per-unit lines
  would refill the screen C131 cleared.
  (c) **Promotion, the metal skip, and the prediction record.**
  `promote` loses the batch pre-pass and `_by_generated_at`
  entirely and keeps ONE live index shaped `key -> (path, entry)`;
  the occupied branch reports both entries and retires the
  newcomer, with REPLACE offered in interactive mode only.
  `build_entry` returns None for a gapless run via a new scalar
  `is_gapless_value` that the rung-shaped `is_gapless` also calls,
  and both harvest paths skip on None.  `PredictionRecord` gains
  the two resolved knobs the standalone harvest cannot look up,
  `kpoint_convergence_threshold` (today stamped onto the dict after
  the fact) and `metal_gap_threshold`.
  Also: the two staged metal entries `crystalline-fbd1b7` and
  `crystalline-214bb2` are si_cmce runs the new rule would never
  have produced, and want deleting by hand.
  CODE.
  **Status 2026-07-30: complete.  (a), (b), and (c) are written and
  the suite is green at 1252 passed / 23 skipped**, +23 tests over the
  1229 the code alone reached.  Seventeen existing tests had been
  written against the retired behaviour and were moved onto the new
  spec; three changed meaning rather than shape and were renamed to
  say so -- `test_a_disagreeing_mesh_takes_the_same_branch` and
  `test_a_mesh_that_cannot_be_compared_is_not_special`, plus
  `test_a_duplicate_within_one_batch_takes_the_ordinary_branch`, which
  had claimed a `generated_at` tie-break that no longer exists.
  The new behaviour itself is now pinned: the `[record]` table
  surviving every lifecycle rewrite, and a HIT leaving it describing
  the run that produced the result; a differing recorded build still
  HITTING, which is the whole point of the change; the reuse plan's
  counts-always / lines-when-asked, and a preview that spends nothing
  and reports nothing; the wingbeat's echo and its preference for an
  engine-reported build (the C84 seam); `is_gapless_value` on both
  sides of the cut and on a missing gap; `build_entry` returning None
  for a metal, both harvest paths skipping, and the producer still
  writing the potential; and in promotion the within-batch duplicate
  through the ordinary branch, REPLACE with a SECOND replace against
  one claim still working, the unattended modes never prompting, and
  `dry-run` modelling the index.
  Two gaps the tests surfaced, both fixed.  `set_verbose` had NO
  caller, so `--verbose` never reached the driver and the per-unit
  reuse lines could not print at all -- PSEUDOCODE 13.5 already
  specified the call, so `main` now makes it and the four driver
  reporting names are exported from the package.  And
  `wingbeats._stage_inputs` still documented dropping "the cache-only
  build identity", which `CACHE_ONLY_KEYS`' deletion had retired.
  **Validated live 2026-07-30.**  A seed run from scratch, a re-run at
  the same commit (87/87 hits), then an empty commit `82e178b` and a
  third run that still hit all 87 -- its only misses seven genuinely
  new meshes the now-guided climb chose.  `cache_key.toml` is written
  on a MISS only, so its mtimes are the evidence.  `imago_commit`
  reached entry provenance as a real sha for the first time, and
  `[record]` survived the full lifecycle.  Promotion then met its
  motivating case unaided: two runs had staged 14 files, one claim
  each twice, and it promoted 7 and superseded 7.  The output also
  showed the `generated_at` tie-break really is gone -- sorted
  filename picked the LATER entry for one solid and the EARLIER for
  another.

- [x] C135. The run-reuse cache cannot tell two k-point integration
  schemes apart.  The producer's key is `_KEY_SCALAR_NAMES =
  ("converg",)` plus one key file, `structure.dat`.  The integration
  scheme travels as makeinput's `scfkpint` -> `kp_intg_code` and is
  written into `kp-scf.dat` as `KPOINT_INTG_CODE`, a file the key
  never reads, and it does NOT appear in `structure.dat`.  So one
  solid at one mesh under two different schemes resolves to the same
  run directory with a matching key and a `done` status -- a HIT that
  returns the other scheme's energy.
  **This is a different class of fault from the one C134 weighed.**
  That argument rested on a false hit being recoverable: an older
  engine computing the same physics, with `--force` as the escape
  valve.  Here a false hit returns *different physics* under the name
  of the physics that was asked for, and nothing in the output says
  so.  DESIGN 6.2.5 currently justifies keying on `structure.dat`
  because it "bakes in every input that changes the result"; that
  claim is false for the integration scheme, so it must be CORRECTED
  rather than merely supplemented.
  Found live 2026-07-30 setting up the si_cmce tetrahedral trial: the
  trial reused ten cached `gaussian` rungs and computed only two.  It
  has stayed harmless until now only because `kpoint_integration` has
  had one value in every run to date; the metals work is what turns it
  into a real axis.
  **Latent today, and the reason says when it goes live.**  LAT is
  implemented for the post-SCF properties only -- DOS/PDOS and bond
  consume the tetrahedron weights, while `valeCharge` accumulates the
  SCF valence charge from the gaussian/histogram `electronPopulation`
  with no branch on `kPointIntgCode`.  So a ground-state SCF returns
  bit-identical total energies under either code today, and a wrong
  cache hit currently costs nothing.  It starts costing correctness
  the moment LAT reaches the SCF occupation path, which is exactly
  what the metals work needs -- so this must land WITH that change,
  not after it.
  **Fix it with a second key FILE, not a key scalar.**  Adding
  `scfkpint` to `_KEY_SCALAR_NAMES` invalidates every existing
  `cache_key.toml` at once, since `cache_key_matches` compares the
  saved `scalars` table verbatim and no stored file carries the new
  name.  Adding `kp-scf.dat` to `key_fields` costs nothing: that
  function does NOT compare the saved `files` list -- it byte-compares
  each DECLARED file against its staged copy, and every existing run
  directory already stages one -- so a same-scheme re-run still hits
  and only a scheme change misses.  It also keeps 6.2.5's stated
  preference for byte-compared files over hashing: two `kp-scf.dat`
  files diff to the one `KPOINT_INTG_CODE` line that differs.
  Wiring: the driver's prepare step re-points the new KeyFile's
  `source` at `<prepare_dir>/inputs/kp-scf.dat`, the same move it
  already makes for `structure.dat`.
  A sibling gap, deliberately NOT folded in here because it wants its
  own decision: the initial-potential database has no notion of the
  sub-model at all.  `insert_or_skip` matches on LABEL
  (`<reference_id>-<element><species>-t<type>-a<site>`, no scheme in
  it), so a second-scheme run REPLACES the stored potential rather
  than sitting beside it, and `make_imago_provenance` records no
  basis, functional, or kpoint_integration -- so nothing on disk says
  which scheme produced what is stored.  The guidance dataspace treats
  the sub-model as identity; the potential database does not know the
  concept exists.
  DESIGN 6.2.5 (the corrected claim) and PSEUDOCODE 15.6
  (`KEY_FILE_NAMES`); PSEUDOCODE 11.4 needed NO change -- it already
  re-pointed every key file, and only the code had narrowed that to
  `structure.dat`, so the code was what disagreed with the spec.
  CODE.  DONE 2026-07-30.  +6 tests, 1257 pass.  Not yet exercised
  live: the si_cmce workspace is being cleared, so the LAT trial is
  the first run whose scheme change this will distinguish.

- [x] C147. Record how settled a guidance entry's gap was
  (`verification.gap_spread`).  DONE 2026-08-04.  DESIGN 7.2 led,
  then PSEUDOCODE 15.2 / 15.4 / 15.7, then the code.  D22 option
  (1), with the flatness measurement of option (2) recorded but NOT
  acted on.
  **What was actually missing.**  Option (1) said "record which
  mesh the gap came from"; the entry has carried
  `verification.converged_mesh` all along, and `gap_ev` is read off
  that same rung, so that half was already done.  The gap in the
  record was any statement of how far the gap could be TRUSTED.
  **The measurement.**  `measure_gap_spread` returns the largest
  relative change between the converged rung's gap and the rungs
  two ladder positions either side, as a fraction of that gap.
  Two design choices, both forced by measurement rather than taste:
  *Two positions, not one.*  A ladder carries a strong parity
  sawtooth in the gap.  Diamond silicon's adjacent rungs disagree
  by 19% -- [11,11,11] reads 0.9572 eV against [12,12,12]'s
  0.8046 -- even where the gap has settled to ~1% within one parity
  family.  Comparing immediate neighbours calls every ladder
  unsettled and discriminates nothing.
  *Relative, not absolute.*  Near the top of its ladder si_ia-3's
  gap moves 0.010-0.014 eV per two rungs, SMALLER in absolute terms
  than settled silicon's mid-ladder movement -- yet si_ia-3's gap
  is collapsing to zero.  As fractions: ~20% against ~1%.
  **A number, not a verdict.**  A stored boolean would freeze a
  tolerance nobody has chosen, and entries written under different
  tolerances would disagree silently -- the failure
  `metric_threshold` exists to prevent for the energy.  The raw
  fraction lets a consumer pick its own bar and keeps entries
  comparable.  Nothing acts on it today, by decision.
  **None means NOT MEASURED, never "settled".**  Absent when the
  ladder reaches two positions on neither side, when a gap was
  never read, or when the gap is zero (a metal, whose relative
  change is undefined and which stages no entry anyway).  The field
  is omitted from the file rather than written as 0.0, because a
  stored zero would claim a perfectly settled gap -- the one thing
  an unmeasured gap must never assert.
  Optional in the schema and therefore last and defaulted in
  `Verification`, so a hand-written entry need not carry one.
  Both harvest paths feed it: the producer from
  `record_converged`'s new `grid_gaps`, the standalone sweep from
  its own collapsed ladder.  The chosen rung's position is found by
  matching the converged density in `grid_values` -- exact, since
  both callers derive the two from the same numbers -- and a miss
  measures nothing rather than the wrong rung.
  +7 tests, suite green at 1278.
  Does NOT close D22.  It makes the defect visible in the stored
  entries instead of requiring a re-measure to find; whether an
  unsettled gap should suppress an entry, or the metal test should
  read this, are both still open.
  CODE; DESIGN 7.2, PSEUDOCODE 15.2 / 15.4 / 15.7.

- [x] C146. Lower `DEFAULT_KPOINT_CONVERGENCE_THRESHOLD` from 2e-3
  to 1e-3.  DONE 2026-08-04.  DESIGN 3.12.3 led, then PSEUDOCODE
  11.4, then the code -- the order C140 and C141 took.
  **Not a reversal of C140; the population changed.**  The floor
  principle is untouched: a threshold must sit above the scatter of
  the ladders it judges.  What changed is WHICH ladders those are.
  Every scatter figure that argued for 2e-3 -- Al 0.0047 under
  Gaussian, Fe ~0.0015, the transition metals ~0.001 -- was measured
  on a METAL, and that is not incidental: a metal's energy
  oscillates as the mesh crosses the Fermi surface, which is both
  why its ladder is noisy and why it cannot converge in k-points at
  all.  Those ladders no longer reach the flatness test.  C142 and
  C143 stop a metal on the gap, on every search shape, before any
  convergence work.  So 2e-3 was a floor set by ladders the test
  never sees, and "all thirteen converge" counted five solids that
  now stop for an entirely different reason.
  **What it costs the insulators: nothing measurable.**  For the six
  ordinary si_fd-3m seeds, 1e-3 and 2e-3 pick the IDENTICAL mesh,
  [10,10,10].
  **What it buys: gap quality.**  `gap_ev` is read off whichever
  rung the climb stopped on, is a predictor key, and is the one
  recorded quantity nothing downstream re-converges -- unlike the
  potential, which the consuming SCF re-converges by construction.
  A looser bar stops earlier and records a coarser-mesh gap.  This
  does not fix D22, but it stops widening it.
  Swept the stale 5e-4 text with it: five DESIGN sites plus the
  "0.5 meV/atom is looser than the textbook 1 meV/atom" paragraph,
  which now reads the other way round -- 1 meV/atom IS the textbook
  bar, reached from below by measurement rather than adopted for
  being familiar.  One `mesh_climb` comment cited 5e-4 as "the
  default" while explaining how `stride_flatness_multiple` was
  tuned; it now names 5e-4 as the condition that experiment ran
  under, and flags the multiple for re-checking if the bar moves far.
  Suite green at 1271, no test changed -- the one test that asserts
  the default reads the CONSTANT, which is what C140 fixed it to do.
  **The one case that needed watching is CLEAR, 2026-08-04.**
  `si_ia-3` was the worry: the seed closest to metallic behaviour,
  and the two tables contradicted each other about it.  Re-measured
  from scratch on a clean 17-rung ladder
  (`jobs/si_ia3_remeasure/`), it converges at EVERY bar, 1e-3
  included, at [9,9,9] against [7,7,7] at 2e-3.  So the tightening
  costs it two rungs and loses nothing.  D22's numbers were the
  correct ones; D21's row was shifted a column and is now fixed.
  Nothing else in the seed set is at risk from the change: the six
  si_fd-3m insulators pick the same mesh at 1e-3 and 2e-3, and the
  metals no longer reach this test at all.
  The re-measure turned up something larger, carried in D22:
  si_ia-3 is not an insulator.  Its gap goes to zero as 1/n^2, so
  every gap value recorded for it is a finite-mesh artifact.  That
  does not affect this item -- the ENERGY on that ladder is
  genuinely settled, to 9.8e-5 eV/atom at the top.
  CODE; DESIGN 3.12.3, PSEUDOCODE 11.4.

- [x] C145. Reject a rung whose SCF did not converge (D21(c)).
  DONE 2026-08-04.  DESIGN 5.7 + 7.8 step 3b led, then PSEUDOCODE
  4e.7 and 15.7, then the code.
  **Two different questions, answered in two different places.**
  The flight entry's status says whether the JOB completed;
  `converged` in the run's own result.toml says whether the SCF
  reached its fixed point.  A run that hits its iteration ceiling
  does both -- exits cleanly AND writes a total energy -- so it
  passed the only check either path made, and from that point its
  energy was indistinguishable from a real one.  DESIGN 6.2 already
  said such a run's outputs "must not be harvested as a reference
  potential"; neither path enforced it.
  **Why an unconverged energy is worse than useless on a ladder.**
  It is wherever the iteration happened to stop, which inverts what
  the flatness test asks -- the test wants an energy that has
  stopped moving with the MESH, and this one stopped moving for a
  reason that has nothing to do with the mesh.  It can read flat by
  coincidence and it can break a plateau that was real.
  **The two paths need opposite treatments, and get them.**  The
  climb treats it as a rung that did not run, which stops the
  material: the climb picks its next mesh FROM the ladder, so a
  ladder that does not grow would re-request the same mesh forever.
  The standalone density harvest DROPS the point and carries on --
  its grid is a fixed set of points, not a sequence that chooses
  its next member, so removing one cannot stall anything.
  **Missing data never discards.**  Only an EXPLICIT `converged =
  false` rejects.  A result.toml with no such field cannot be
  judged and is kept -- the same side taken on a missing `gap_ev`,
  and for the same reason.  An older workspace behaves exactly as
  before rather than stopping every material in the campaign.
  Neither drop is silent: the climb prints the material and mesh,
  the harvest adds a summary line naming the dropped densities.
  Also fixed while there: the harvest's single-point guard counted
  the REQUESTED points, so after filtering it could hand an empty
  grid downstream.  It now counts survivors and catches zero.
  +4 tests, suite green at 1271.  The sharpest is the harvest one:
  four converged points hold a real plateau and one unconverged
  point sits in the middle of it, so nothing converges at all while
  it is on the ladder.
  CODE; DESIGN 5.7 / 7.8, PSEUDOCODE 4e.7 / 15.7.

- [x] C144. Carry the climb's verdict forward instead of discarding
  it.  DONE 2026-08-04.  DESIGN 5.7 + 7.8 led, then PSEUDOCODE 4e.5 /
  11.4 / 15.7, then the code.
  **The defect.** `converge_by_climb` computed WHY a material stopped
  and threw it away one line later: CONVERGED and METAL both wrote
  `outcomes[m] = action.rung` and nothing else.  Two different stops,
  one indistinguishable record -- a settled rung carries no trace of
  which produced it.  So every later stage had to work the
  classification out again from whatever evidence it held, and the
  harvest holds ONE rung.
  **Three things now carry it.**  (a) `converge_by_climb` returns a
  third dict, `verdicts[m]`, written by `retire()` alongside the
  outcome so an outcome can never be recorded without its reason.
  (b) The run log records `verdict` verbatim and DERIVES `converged`
  from it -- so `converged` finally means k-point converged and reads
  false for a metal.  Both fields are kept because they answer
  different questions: `converged` gates the 5.8 harness, `verdict`
  separates the two false cases (a metal row names a mesh and yielded
  a potential; a not_converged row yielded nothing).  (c)
  `build_entry` takes `ladder_is_metal`.
  **Either reading says metal (decision, 2026-08-04).**
  `ladder_is_metal` is the CALLER's multi-rung reading and the chosen
  rung's own gap is the second; either suffices, neither can overrule
  the other.  Default false = "no evidence offered", never "known not
  to be a metal", so nothing previously caught stops being caught.
  **The standalone harvest re-derives nothing either.**  It has no
  climb to read a verdict from, so it makes the multi-rung reading
  itself over its own grid's gaps -- same rule, on the evidence that
  path holds.  Those gaps were always parsed there; only the chosen
  one had ever been consulted.  This closes the same hole on the
  second path.
  +4 tests, suite green at 1267.  The sharpest is
  `test_a_sweep_is_metallic_if_any_point_is`: chosen point 0.124 eV
  against a 0.05 cut, a coarser point at zero -- fcc Al's ladder, and
  the shape that recorded Al and Cu as gapped insulators.
  **Fixed a defect C142 introduced.**
  `climb_policy_from_manifest` rejected `metal_gap_threshold <= 0`, so
  the negative-disables escape hatch C142 documented could not be set
  from a manifest at all -- only by building a ClimbConfig directly,
  which is what its test did.  The range check is gone: every real
  value is meaningful, and a `> 0` check rejected exactly the setting
  DESIGN 3.12.6 tells a curator to use.  Zero is meaningful too (a
  true metal's gap collapses to exactly zero).
  Deferred, by decision: marking the harvested POTENTIAL itself as a
  metal's.  Nothing in the potential database distinguishes a
  deliberately rough metal potential from a converged one, but fixing
  it means a schema change, and not now.
  CODE; DESIGN 5.7 / 7.8, PSEUDOCODE 4e.4 / 4e.5 / 11.4 / 15.7.

- [x] C143. Settle a metal on the rung that READ gapless, not on the
  densest rung computed.  DONE 2026-08-04.
  **This was a drift, not a design change.**  DESIGN 3.12.3 has said
  since it was written that the trigger is "the first rung that
  actually reads zero, wherever on the climb that falls" and that the
  material "settles there".  PSEUDOCODE 4e.3 said `METAL(rungs[-1])`,
  glossed as "the densest rung reached so far", and the code followed
  the pseudocode.  So the two lower levels had drifted from DESIGN and
  agreed with each other, which is the shape of drift that survives
  review.  Corrected downward, per the chain: DESIGN was the level in
  the right, so PSEUDOCODE and the code moved to it.
  **The two readings coincide on a plain upward walk**, which is how
  the distinction was lost.  They part wherever more than one rung is
  in hand when the test fires: a confident opening GRID resolves
  several rungs at once, and the bracket-refine REFINE phase fills
  from the bottom, landing rungs BELOW ones already computed.  There
  `rungs[-1]` can be a rung that read a GAP while a lower rung read
  zero.
  **What that cost.**  The harvest re-reads the ONE settled rung to
  decide whether to stage a guidance entry.  Handed a gapped rung it
  sees an insulator where the climb saw a metal, and stages a k-point
  convergence claim for a material that has none -- with the
  finite-mesh artifact recorded as a real gap, which is a predictor
  key (DESIGN 7.6).  This is the Al/Cu failure of 3.12.3 reached by a
  second route.  Settling on the gapless rung makes the climb and the
  harvest agree BY CONSTRUCTION rather than by coincidence, which is
  why it was worth doing before the larger verdict-carrying work.
  Also the cheaper rung, and roughness is the intent.
  DESIGN 3.12.3 gained a short paragraph naming which rung is taken
  when several are in hand, so the same drift cannot recur silently.
  +1 test (`test_metal_settles_on_the_gapless_rung_not_the_densest`),
  covering both search shapes since the rule sits in `climb_next`
  above the dispatch.  Suite green at 1263.
  Does NOT close D22, and does not remove the need to carry the
  climb's verdict forward: the run log's `"converged": True` at
  `make_run_log_entry` is a hardcoded literal that no amount of
  climb/harvest agreement can fix.  Settled follow-on decisions,
  2026-08-04: a material counts as a metal if EITHER the climb or the
  harvest says so; the standalone harvest READS the verdict off the
  prediction record rather than re-deriving it; and marking the
  harvested potential itself as a metal's is deferred -- no potential
  database schema change for now.
  CODE; DESIGN 3.12.3, PSEUDOCODE 4e.3.

- [x] C142. Apply the metal test to every climb shape, not just the
  automatic one.  DONE 2026-08-04.  DESIGN 3.12.3 led, then
  PSEUDOCODE 4e.3, then the code.
  **The old scoping confused two different things.**  DESIGN 3.12.3
  put the gap test in the bracket-refine climb alone, reasoning that
  the fine unit-step walk is the conservative shape a curator pins on
  purpose and should compute every rung.  But a STOPPING RULE is
  properly a matter of search shape -- the shapes exist to disagree
  about which rungs are worth computing -- while a CLASSIFICATION is
  not.  Recognising a metal is the second kind.
  **And the omission cost a result, not just time.**  Without the
  test the unit-step climb walks a metal to the ceiling hunting a
  flatness a metal does not have, stops non-converged, and harvests
  NO potential at all -- strictly worse than the rough floor-level
  potential the metal path exists to produce, and paid for in full.
  It also left the harvest's single-rung gap reading as the only
  metal judgment anywhere in the system, which is the reading that
  recorded Al and Cu as insulators (3.12.3, and D22).
  **One test, one place.**  It moved OUT of `bracket_refine_next` and
  UP into `climb_next`, above the shape dispatch, so all three shapes
  -- grid, bracket-refine, unit-step -- share one copy of the rule
  and none can grow a variant.  The recursive resume at the foot of
  `bracket_refine_next` may skip it safely: the rungs it re-judges
  are the ones `climb_next` already read.
  **The diagnostic ladder survives, by an existing dial.**  A band
  gap cannot be negative, so `metal_gap_threshold = -1.0` is a test
  no rung can trigger -- how a curator asks for every rung of a KNOWN
  metal to be computed, as the seed-run gap ladders did.  No special
  case was needed; it falls out of the comparison.  DESIGN 3.12.6
  now states it, and a test pins it.
  +2 tests (`test_unit_step_settles_a_metal_on_its_gap`,
  `test_negative_gap_threshold_disables_the_metal_test`); suite green
  at 1262.  The pair is the demonstration: same energy model, same
  zero gap, and the only difference is the threshold's sign.
  Does NOT close D22.  This fixes which climbs ASK the question; D22
  is that the climb and the harvest ask it of different evidence (any
  rung versus the one settled rung), which item 3 addresses.
  CODE; DESIGN 3.12.3 / 3.12.6, PSEUDOCODE 4e.3.

- [x] C141. Make linear tetrahedral integration the authored
  default for the initial-potential producer.  DONE 2026-08-04.
  DESIGN 5.7 led, then PSEUDOCODE 11.6, then the code constant --
  the same order C140 took.
  **The reason is that the choice has to be made before the answer
  is known.**  The producer cannot tell a metal from an insulator
  until the ladder has climbed several rungs, so the integration
  scheme is fixed while the question is still open.  That rules out
  "pick the one that suits the commoner case" and leaves "pick the
  one that is safe under both".  Unsmeared Gaussian integration
  moves whole states across the Fermi level as the mesh refines and
  rattles the energy by amounts that do not shrink with the mesh
  spacing -- the noise floor C140's threshold had to be raised
  above.  Tetrahedral integration varies the occupied volume
  continuously instead.
  **It costs the insulators nothing**, which is what makes it a
  free choice rather than a trade: in a gapped system every
  tetrahedron is wholly occupied or wholly empty, the Bloechl
  weights reduce to a quarter per corner, and the scheme returns
  the Gaussian answer exactly.  Measured on `si_fd-3m_227_2001` at
  mesh 6-6-6, where the total energy is unchanged between schemes
  (C138's insulator check).
  **Scoped to the ground state.**  DESIGN 5.7 now says so
  explicitly: a XANES/ELNES run names `"gaussian"` and gets it,
  because `populateLAT` refuses the core-hole path deliberately
  (C138(b)).  The default is the producer's and the ground-state
  SCF's, not a global one.
  Three touches only: DESIGN 5.7's `kpoint_integration` bullet
  gains the decision and its reasons; PSEUDOCODE 11.6 gains the
  four `[defaults]` run-setting constants and `default_run_settings`,
  which it had referenced but never specified; and
  `curation_manifest.py` changes the one token.  These constants are
  what a NEWLY AUTHORED manifest says, not resolve-time fallbacks --
  rule 2 makes every run setting resolvable from the solid or
  `[defaults]`, so a manifest naming `gaussian` is still honoured as
  written, and the existing seed manifests are unaffected.
  One test changed, `test_default_helpers_match_authoring_values`.
  Suite green at 1260.
  CODE; DESIGN 5.7, PSEUDOCODE 11.6.

- [x] C140. Raise `DEFAULT_KPOINT_CONVERGENCE_THRESHOLD` from
  5.0e-4 to 2e-3 (`curation_manifest.py`), per DESIGN 3.12.3.
  DONE 2026-07-31.  PSEUDOCODE led the code, as the chain requires:
  it pinned 5e-4 in three places (the constant, the
  resolvability-exemption comment, and the ClimbConfig field note)
  and all three were amended first.  One test failed on the
  change, `test_build_initial_potentials_resolves_defaults`,
  asserting the literal 5.0e-4; it now asserts against the
  CONSTANT, since what it cares about is that the resolved value
  reaches the predictor and the default itself is a floor DESIGN
  may move again.  Suite green at 1260.
  The design now states the bar as a FLOOR set by the ladder's own
  rung-to-rung scatter rather than as a preference: measured
  scatter is 0.0008 to 0.0047 eV/atom depending on solid and
  scheme, so 5.0e-4 sat beneath the noise and could be cleared
  only by coincidence.  Evidence and the confirmation run are in
  D21; the design change is committed, this is the code catching
  up.
  Small change, three things to get right.  The docstrings at
  lines 173 and 381 quote the value's role and should say WHY the
  number is what it is, so the next reader does not tune it back
  down as a taste.  Manifests that pin
  `kpoint_convergence_threshold` explicitly are unaffected, which
  includes the two seed manifests already pinned at 2e-3 -- so
  this changes behaviour only for manifests that say nothing.
  And nothing needs regenerating: entries already staged at 5e-4
  carry their own `metric_threshold` (DESIGN 7.2), so the
  dataspace stays self-describing across the change rather than
  silently mixing bars.
  Does NOT close D21.  Raising the threshold makes the ladder's
  non-monotonicity stop mattering; D21(a) (order rungs by
  irreducible count), D21(b) (extend by one rung at the ceiling)
  and D21(c) (exclude failed-SCF rungs) all survive it, and (c)
  is a plain defect at any threshold.
  CODE; DESIGN 3.12.3.

- [x] C139. Make a commit clear the run-directory root copies it
  supersedes.  **VERIFIED LIVE 2026-08-04 -- the acceptance below was
  run and it PASSES.**  A cache MISS over a surviving run directory
  had been re-running the unit against the PREVIOUS calculation's
  inputs.
  `commit_prepared_inputs` refreshes the staged `inputs/`, but the
  flattened copies at the run-directory root are what `imago.py`
  actually reads, and it only ever populates those when they are
  absent -- so they keep the old contents and the engine runs the old
  physics while the key file, the run's own `summary`, and the flight
  report all describe the new one.  Nothing prints.
  **Why this is not a stale hit.**  The hit-test byte-compares the
  ROOT copy, the same file the engine reads, so the directory misses
  CORRECTLY and forever: full price paid on every re-run, old answer
  returned every time.  `--force` cannot help -- it only turns hits
  into misses, and this is already a miss.  Deleting the run directory
  is the only recovery, which is exactly the local-file reuse the
  cache exists to provide.
  **How it surfaced.**  2026-07-31, si_cmce_64_1999 re-run with
  `kpoint_integration` changed from `linear-tetrahedral` to
  `gaussian` for C138(a)'s baseline.  All 27 rungs missed on
  `kp-scf.dat` exactly as C135 intends, re-ran, and every root
  `kp-scf.dat` still read `KPOINT_INTG_CODE 1`.  All 27 energies
  reproduced the tetrahedral ladder to the eighth decimal, the SCF
  output still printed its tetrahedron population line, and the
  `summary` beside it said `SCF KP Integration = Gaussian`.  Eight
  minutes of compute returned a verbatim copy of the ladder it was
  meant to be compared against.
  **Note what C135 did and did not buy.**  The cache key was right --
  it distinguished the schemes and refused the hit.  It bought a
  correct DECISION and no correct result, because nothing between
  that decision and the engine acted on it.  A key that misses into
  the wrong inputs is not a smaller version of a key that hits
  wrongly; it is the same wrong answer with the compute paid for.
  **Scope.**  Only the staged input names are cleared.  A prior run's
  outputs stay -- including the converged potential, which is a
  starting point every later SCF re-converges (DESIGN 6.2.5), and
  which is absent from `inputs/` so it survives without a carve-out.
  This is not "wipe the run directory": 6.1's within-directory
  checkpointing depends on it surviving.  Nor is it makeinput's job;
  makeinput never owns the root, and on the producer path it builds a
  prepare directory and never sees the run directory at all.
  A `--reset` for makeinput that guarantees a clean build directory
  is a fair convenience for hand-run rebuilds and for the wingbeat's
  build-in-place branch, but it does not reach these files and must
  not be logged as this fix.
  CODE (`src/scripts/kaleidoscope/wingbeats.py`);
  DESIGN 6.2.5 ("What a commit owes a surviving run directory");
  PSEUDOCODE 13.2 (`clear_superseded_root_copies`).
  **Acceptance:** run one solid at one mesh, change only
  `kpoint_integration`, re-run over the surviving workspace, and
  confirm the root `kp-scf.dat` carries the new `KPOINT_INTG_CODE`
  and the energy moves.
  **RESULT, 2026-08-04.  All three observables PASS.**  The check is
  kept at `jobs/c139_check/` -- manifest, README, and a
  `before_state.txt` recording the directory as it stood at launch, so
  the comparison rests on a reading rather than on memory.  It reused
  the si_cmce_64_1999 run at [4,4,3] left by the corrected-LAT ladder
  and asked for `gaussian` over the top of it, which IS the
  re-run-over-a-surviving-directory this item asks for.
  Both candidate energies were already measured on this binary at
  this mesh, so the numbers were PREDICTED, not read after the fact:
        observable            before      predicted   actual
        root KPOINT_INTG_CODE    1            0          0
        total_energy         -30.8009762  -30.798312  -30.79831196
        summary SCF KP Intg     LAT       Gaussian    Gaussian
  The energy is the Gaussian value to every predicted digit -- the
  other scheme's answer exactly, not a generously-read near miss.
  Two corroborations point the same way: `scf_iterations` 12 -> 5,
  and `gap_ev` 0.05881958 -> 0.05880924, the small shift two
  integration schemes should give at one mesh.  `inputs/kp-scf.dat`
  and the root copy now BOTH read 0, so the commit refreshed the
  staged inputs and cleared the superseded root copy.
  The cache behaved as predicted too -- the driver logged `0 to
  reuse, 1 to run`.  The miss was correct, which is why `--force`
  could never have rescued this.
  **The three unit tests had been passing against a mocked
  filesystem the whole time.**  Every re-run since the fix landed was
  handed an EMPTIED run directory, which is precisely the workaround
  that hides the defect, so none of them had touched the real path.
  That is the general lesson worth keeping: a fix whose only
  exercise is a test that mocks the thing it fixes is unverified.

- [ ] C138. Finish and validate LAT in the SCF occupation path.
  The path itself is CODED and building (DESIGN 1.6, PSEUDOCODE 3a,
  commit `9da3000`): `populateStates` dispatches to `populateLAT`
  when the integration code selects it, `populateLAT` finds the
  Fermi level from the tetrahedron integral by safeguarded Newton,
  `latElectronCount` returns the count and its derivative from one
  corner sort, and `valeCharge` branches at the unpack applying the
  same `2/spin` conversion `computeBond` uses.  The Bloechl corner
  routines moved from `O_DOS` to `O_MathSubs` unchanged, because
  `O_DOS` already uses `O_Populate` and the reverse import would
  have been a module cycle.
  **Verified so far (insulator only).**  `si_fd-3m_227_2001` at
  mesh 6-6-6 under `scfkpint = 1`: the LAT electron count comes out
  at exactly `NUM_ELECTRONS` (8.0 -- the calibration DESIGN 1.6d
  asks for, and the one a wrong `spinFactor` would have failed),
  the run converges in 5 iterations, and the total energy is
  UNCHANGED from the Gaussian run at the same mesh.  That last is
  the correct result, not a null one: in a gapped system every
  tetrahedron is wholly occupied or wholly empty, so LAT must be
  neutral there.  It is evidence the substitution is sound where it
  should change nothing.
  **What remains:**
  (a) **The metal comparison -- DONE 2026-07-31, and it answers
  the question.**  Three ladders for `si_cmce_64_1999` are kept
  under `jobs/si_fingerprint/seed/ladders/` -- `gaussian`,
  `linear-tetrahedral`, `linear-tetrahedral-corrected` -- with
  the analysis in the README beside them.  Same manifest, one
  variable at a time.

        scheme                 verdict      mesh          nk
        gaussian (unsmeared)   converged    [15,15,13]   448
        LAT uncorrected        NOT conv.    [18,18,15]*  720
        LAT corrected (C4a)    converged    [14,14,13]   392
        * the per-axis ceiling, not convergence

  **The schemes return different verdicts on the same solid**,
  which is what this item was waiting for: LAT changes an answer
  it ought to be able to change, at the level of the verdict
  rather than the sixth decimal.  Gaussian's convergence is
  declared on scatter -- from [10,10,8] up it moves +0.0005
  eV/atom in total across thirteen strides while individual
  strides reach +/-0.0028, having hit its noise floor near 120
  k-points.  The [12,12,11] false positive reproduces EXACTLY
  (-0.00042 down, -0.00012 up, flat both sides at 252 k-points,
  which `flat_needed = 1` would have taken); neither LAT ladder
  is catchable by it.  The electron count reads 16.000000 at
  every mesh and iteration in both LAT runs.
  **Read the agreement, not the verdict.**  All three verdicts
  rest on a flatness test over a plateau whose scatter is near
  the threshold, so none is strong evidence by itself.  What is
  strong: from ~48 k-points up, corrected LAT tracks Gaussian to
  within +/-0.0006 eV/atom, while uncorrected LAT sat +0.0084
  away at 504 and was still moving.  Two approximations to one BZ
  integral must converge to each other; with the correction they
  do.  That test does not use the flatness rule at all.
  Caveat on the baseline: the Gaussian ladder is unsmeared, and
  smearing is a Gaussian-path setting only (DESIGN 1.6e --
  `populate` takes the LAT branch before it tests
  `thermalSigma`), so a smeared-versus-LAT run is a DIFFERENT
  comparison and not a refinement of this one.
  A first attempt at the Gaussian baseline returned the
  tetrahedral ladder verbatim while reporting Gaussian; that
  defect is C139.
  (b) **XANES/ELNES under LAT is refused, deliberately.**
  `populateLAT` stops with a message naming Gaussian integration as
  the supported path.  The Gaussian core-hole correction addresses
  the flat sorted occupation array through
  `indexEnergyEigenValues`, and its band arithmetic does not
  transfer to the `(band, kpoint, spin)` array unexamined --
  `numOrbitalStates` is scaled by `spin` at initialization, so the
  mapping is not the obvious one.  A wrong correction misplaces
  exactly one electron, which reads as a convergence problem and
  never gets questioned.  PSEUDOCODE 3a keeps the shape as the
  spec and marks the band range as the unsettled part.
  (c) DESIGN 1.6's two remaining open questions: whether SCF and
  post-SCF integration schemes may legitimately differ, and tying
  the Fermi root-find tolerance to the SCF convergence criterion
  rather than leaving it fixed at `smallThresh`.
  (d) No automated coverage exists for any of this -- the test
  suite is Python and this is Fortran.  The insulator electron-count
  check is currently a thing a person reads out of `gs_scf-fb.out`.
  (e) **The gapped-mesh discrepancy -- RESOLVED 2026-07-31, the
  premise was false.**  As posed: at `si_cmce_64_1999` mesh
  [4,4,3] both schemes report the SAME gap (0.0588 eV) and yet
  differed by 0.031 eV/atom, already in the FIRST SCF iteration
  (-30.581 vs -30.448 hartree) from the same starting potential,
  with Fermi levels 0.099 eV apart -- more than the reported gap
  is wide.  The argument for why that should be impossible: with
  a true gap at E_F every tetrahedron is wholly occupied or
  wholly empty, the Blochl weights reduce to 1/4 per corner
  (Case 0b), summing over the tetrahedra sharing each k-point
  gives back the uniform mesh weight, and LAT must return the
  Gaussian answer -- as the si_fd-3m insulator at 6-6-6 showed.
  **C4a settled it, by a route this entry got backwards.**  This
  item originally ruled the correction out as an explanation,
  reasoning that it vanishes wherever the neutrality argument
  applies.  True, and that is exactly what makes it decisive: the
  correction moved [4,4,3] by 0.040 eV/atom, and since it is
  proportional to a tetrahedron's DOS at the Fermi level, a
  nonzero shift PROVES tetrahedra straddle E_F at that mesh.  So
  there is no true gap at the Fermi level there, the neutrality
  argument never applied, and the premise of the puzzle was
  false.  A term that vanishes under a hypothesis is a test OF
  that hypothesis, not merely something the hypothesis excludes.
  With the correction the same-mesh disagreement falls from
  +0.031 to -0.009 eV/atom, ordinary for two approximations at 12
  k-points, and the `fullKPToIBZKPMap` misweighting branch is
  correspondingly weakened.
  **`gap_ev` is not implicated, and this entry briefly said it
  was.**  It reports exactly what it documents:
  `populate.F90:482` takes the spacing between the highest
  occupied and lowest unoccupied entries of the GLOBALLY sorted
  eigenvalue list, and collapses it to zero below
  `metalGapThresh = 1.0e-3` a.u.  The comment at
  `populate.F90:253-265` describes this case in advance -- a true
  metal on a discrete mesh shows a small artificial "gap" of
  order the level spacing at the Fermi energy, ~1e-4 to 1e-2
  a.u. depending on mesh density, and one exceeding the cutoff is
  "a k-point convergence problem to be cured with a denser mesh".
  0.0588 eV is 0.00216 a.u.: twice the cutoff, inside the
  predicted band, far below the >= 0.5 eV named for a real
  semiconductor gap.  The prescribed cure works -- the reported
  gap is 0.0000 from [5,5,5] up in all three ladders.
  So the coarse-mesh "gap" is a documented finite-mesh artifact,
  not a gap at E_F, which is precisely why the neutrality
  argument did not apply.  Two independent lines agree on that:
  the correction being nonzero, and `metalGapThresh`'s own
  account of what a sub-0.03 eV gap means at 12 k-points.
  Also retracted: "both schemes cannot sit inside the same gap"
  confused a SPACING with a position -- two runs converging to
  different potentials can report the same spacing at different
  absolute energies, which is all the 0.099 eV Fermi-level
  difference says.  And C125's metal classification is not at
  risk, since it reads the settled mesh, by which point the
  artifact is long gone.
  CODE (Fortran); DESIGN 1.6; PSEUDOCODE 3a.

- [ ] C136. Let a run suppress the k-mesh reduction while keeping
  its atomic symmetry.  **The invariant both this and C137 serve:**
  the point group used to reduce the k-point mesh must be a symmetry
  of the Hamiltonian ACTUALLY being solved -- the geometry, the type
  assignment, AND the electronic configuration.  Today the reduction
  group is a pure function of the declared space group:
  `makeinput._extract_point_ops` reads it via
  `symmetry.read_conv_abc_point_ops(space_db, space_group_name)` and
  writes it into `kp-scf.dat`, and `kpoints.f90` reads it back
  (line ~290) without ever consulting atom types, potential types, or
  the electronic state.  So a Hamiltonian that has LESS symmetry than
  its geometry is reduced by operations it does not possess.
  The motivating case is XANES/ELNES.  A core hole on one atom leaves
  the geometry's full space group intact while the true electronic
  symmetry is only the subgroup fixing the excited site, so
  eigenvalues at `k` and `R.k` genuinely differ.  The reduction is
  then invalid at the EIGENVALUE level -- even a TDOS is wrong -- and
  no permutation bookkeeping repairs it.  A full mesh is the fix.
  **What the option does.**  The `.skl` still declares a crystal with
  its space group, and the structure is produced exactly as now,
  INCLUDING symmetry-based assignment of types to equivalent atoms.
  Only the k-mesh side is changed: the writer emits the identity
  alone into the `NUM_POINT_OPS` / `POINT_OPS` block, so the run
  integrates a P1-effective full mesh.  This separates two uses of
  the space group that are currently one act, and lets a calculation
  say "this structure HAS symmetry that this calculation must not
  use" -- a statement declaring `P1` cannot make, because that also
  changes the structure and the types.
  Note the cost is real (the full mesh is |G| times the IBZ) and
  should be reported, not silent.  Note also that the option changes
  `kp-scf.dat` and NOTHING else, so without C135 a symmetry-off run
  is a cache HIT against a symmetry-on one -- the same fault, and a
  second reason C135 must land first.
  DESIGN 2 (the invariant) and 3.2 (mesh reduction); PSEUDOCODE 4b.1
  (writer additions); then CODE (makeinput only -- imago simply reads
  fewer operations).

- [ ] C137. Refuse to run when the type assignment splits a symmetry
  orbit the k-mesh reduction relies on.  The second way to violate
  C136's invariant, and the silent one.  Giving two symmetry-
  equivalent atoms different types gives them different potentials,
  which IS a symmetry breaking of the Hamiltonian -- so a mesh
  reduced by the operation exchanging them is invalid for exactly the
  reason the core hole is.  Types COARSER than symmetry stay
  perfectly safe: a type spanning a union of whole orbits leaves the
  orbit sums invariant, which is what makes the SCF's `potRho`
  accumulation (indexed by potential TYPE, not by atom) exact under
  the IBZ reduction in the first place.  Only splitting an orbit
  hurts.
  **The check.**  `makeinput` holds both halves already -- the
  operations and the type assignment -- so it belongs there, at build
  time, before anything dispatches (the fail-fast shape of DESIGN
  5.10.6).  For each operation `R` in the reduction set and each atom
  `A`, if `type(A) != type(R.A)` the orbit is split: refuse, naming
  the two atoms, the operation, and the two types.  The atom
  permutation under each operation is already built (DESIGN 2.4 /
  2.7).
  **With an override**, because the size of the error is worth
  measuring rather than assuming: a flag that downgrades the refusal
  to a loud warning and runs anyway, so the same system can be run
  split-and-reduced against split-and-full (C136) and the difference
  read off.  The refusal message should name C136's option as the
  correct fix, since suppressing the reduction is what actually makes
  a split-orbit run sound.
  **Not a complete implementation of the invariant.**  This catches
  the type-assignment route only; the electronic route (a core hole
  with types intact) is invisible to it and is C136's to handle by
  hand.  Say so where the guard is documented, so a later reader does
  not mistake a passing check for a guarantee.
  DESIGN 2; PSEUDOCODE 4b.1 plus the section-4 permutation table;
  then CODE.

- [x] C148. The Gaussian per-atom PDOS does not apply the atom
  permutation, so it is wrong on any symmetry-reduced mesh.  **This
  was a live defect in output the code produced**, found
  2026-08-06 while investigating something else, and it is
  independent of the LAT work.

  **DONE 2026-08-09.**  PSEUDOCODE 23 written first, then the code.
  The fix is one group average of the finished accumulation rather
  than a permutation inside the k-point loop, and 23.1 derives why
  that is EXACT: the projection at an irreducible k-point is
  invariant under that point's little group, so a star sum equals
  the whole-group average times the multiplicity, and the group
  average commutes with the sum over k-points because averaging is
  linear.  So no loop moved and nothing inside the accumulation
  changed.

  Measured on the control below, all five checks of PSEUDOCODE 23.5:

  ```
  three oxygens, spread     3.072458 -> 0.000000 exactly
  reduced+fixed vs unreduced   7e-10 relative, EVERY channel
  total DOS                    1.4e-9 relative (print precision)
  mode 0                       unfolding correctly skipped
  ```

  The second line is the one that matters: a 4 k-point run now
  reproduces a 64 k-point run across all five channels, so the
  sixteen-fold saving is finally free rather than paid for in
  wrong per-atom output.

  `symmetrizeChannels` in `O_MathSubs` was reused unchanged; it was
  written for the LAT path in C149.  The engine now reports the
  disagreement it removed, and that report agreed with an
  independent measurement to all printed digits.

  **Unlike `symmetrizePDOS_LAT`, this is NOT optional.**  There the
  per-corner permutation already gives the right answer and the
  averaging only makes equal things exactly equal, so a user may
  switch it off.  Here the average IS the correctness mechanism, so
  it is deliberately not wired to `symmetrizeLATPartials`; that
  switch would turn off a fix rather than a polish.

  Also renamed `channelPermTbl` to `channelPermTable` throughout, and
  moved both its build and its release onto guards that ask the array
  rather than repeat a condition -- widening one and not the other is
  what made O9's fix silently do nothing for weeks.

  **Mode 3 is NOT covered and is still wrong on a reduced mesh**, on
  BOTH pathways, for the same reason: the m components of an orbital
  mix under rotation, so a channel permutation cannot express what
  happens to them, and the `D^l(R)` matrices are needed.  DESIGN 1.4
  refuses mode 3 on the tetrahedron path; the Gaussian path does not
  refuse it and so produces it silently.  Making that consistent is a
  decision with user-visible consequences and is deliberately left
  open -- see PSEUDOCODE 23.4.

  **The evidence is unusually clean because a control sits beside
  it.**  In `jobs/knbo3/cubic` (gitignored), one run on the cubic
  KNbO3 cell with `kPointIntgCode = 0` produced both quantities from
  the same eigenvectors at the same reduced k-points:

  ```
  effective charge, 3 equivalent oxygens   6.70852906
                                           6.70852906
                                           6.70852906
  per-atom PDOS, same 3 oxygens            spread 7.11e-01
  ```

  The charges agree to all eight printed digits because `computeBond`
  applies the permutation, which Phase F added.  The PDOS disagrees by
  seventy percent because `computeDOS` does not.  Nothing else differs
  between them, so no argument about meshes or convergence can explain
  the gap.  A fresh run reproduces it at 7.16e-01
  (`jobs/knbo3/o9_pdos/gauss`).

  **Cause, confirmed in the source rather than inferred.**
  `buildChannelPermTable` is called only inside
  `if (kPointIntgCode == 1)` (`dos.F90:535`), so the table exists only
  for the tetrahedron path.  The Gaussian accumulation deposits
  straight into `pdosAccum(pdosIndex(valeDimIndex))` weighted by
  `kPointWeight(i)` and permutes nothing, which credits every member
  of a star with the representative's projection.  DESIGN 2.5 lists
  modes 1 and 2 as requiring the atom permutation; only the LAT path
  ever got it.

  The fix should reuse `buildChannelPermTable` rather than write a
  second one -- it already handles modes 0, 1 and 2 and needs no
  change -- and apply it in the Gaussian accumulation the way
  `computeBond` applies `atomPerm`.  Mode 0 needs nothing, since a
  type-level sum is already invariant.

  **Test with the control that found it**: require the three oxygens
  of cubic KNbO3 to agree, on a reduced mesh, to the precision the
  effective charge already reaches.  Note that the partials-sum-to-
  total identity cannot see this defect, for the same reason it
  cannot see the POPTC unfolding (PSEUDOCODE 7a).

  **Scope check, 2026-08-08: the other two quantities accumulated in
  the same loop do NOT need fixing, for two different reasons.**  The
  governing fact is that a symmetry operation does not change WHICH
  VALUES exist across the atoms, only which atom holds which value.
  So any quantity that treats the atoms symmetrically is immune, and
  only a quantity reported atom by atom can be damaged.

  - `localizationIndex` is indexed by BAND, not by atom.  Inside the
    atom loops it accumulates the square of each per-atom projection,
    making it a sum of squares OVER atoms.  Symmetric in the atoms,
    therefore already correct.  There is nothing here to fix: it
    carries no atom index to permute.

  - `electronNumber(l,k)` IS per-atom -- `k` is the site, `l` the
    state within it -- and it is accumulated with no permutation, so
    it does hold the wrong per-atom breakdown.  It is correct today
    only by the accident that nobody reads that breakdown.  Every use
    traced: it feeds exactly one expression, `sum(electronNumber(:,:))`
    at `dos.F90:811`, a total over all atoms and states used to build
    a normalization ratio.  It is written to no output file and never
    leaves `dos.F90`.  A total is invariant under the permutation, so
    the one number taken from it is right.

    **The correct decomposition already exists: run `-bond`.**  This
    is not an analogy.  The projection in `dos.F90:680` and the one in
    `bond.F90:544` are the same construction character for character
    -- the same overlap-weighted sum over the same wave functions,
    down to the shared local name `oneValeRealAccum`.  One quantity is
    accumulated in two places.  `electronNumber` keeps it resolved by
    state within atom; `computeBond` sums over that index into
    `ibzAtomProj(k)` and then distributes it across the star through
    `atomPerm`.  So `sum over l of electronNumber(l,k)` and the
    effective charge `-bond` prints are the same number up to a
    normalization convention, and the `-bond` one is already right.

    That is why this is NOT fixed alongside the pdos.  There is no
    user-facing gap to close: anyone wanting a symmetry-correct
    per-atom charge has `-bond` today.  Fixing `electronNumber` would
    duplicate a correct result that already exists, in an array whose
    per-atom detail nothing reads.

    **The trap remains, one feature request away.**  The array holds
    per-atom charges, so printing them is an obvious thing for someone
    to add, and they would silently inherit this bug.  Whoever does
    should either take the number from `-bond` instead, or apply
    `atomPerm` directly -- `electronNumber(l, atomPerm(op,k))`, valid
    because equivalent atoms carry the same state ordering and
    `buildAtomPerm` guarantees an operation maps an atom onto one of
    the same type (DESIGN 2.3).  `channelPermTbl` is the WRONG table
    here; it is built over the pdos channel layout, not over
    (state, site).

    Note for whoever does fix it: it is testable, contrary to a first
    reading.  Expose `sum over l of electronNumber(l,k)` and compare
    per atom against `-bond` on cubic KNbO3 -- the three oxygens
    collapse from a spread to agreement, and the absolute values track
    `computeBond` once the normalization is reconciled.  A later,
    independent check is Bader analysis of the integrated charge
    density field: the magnitudes will NOT match, since Bader
    partitions real space by density topology rather than basis
    functions, but three symmetry-equivalent oxygens must come out
    equal under any partitioning that respects the crystal, so the
    symmetry consistency is confirmed without depending on the scheme.

  **Do not read the effective charge as evidence about
  `electronNumber`.**  The 6.70852906 agreement above comes from
  `computeBond` in `bond.F90`, which applies `atomPerm` at line 721.
  It is a different quantity in a different file and says nothing
  about this array.

- [ ] C149. Atom-resolved LAT quantities do not reproduce the
  equivalence of symmetry-equivalent atoms, and it is not the
  unfolding.  Opened 2026-08-06; cause confirmed and remedy settled
  the same day, both by measurement.  Nothing coded yet.

  Two measurements, both on cubic KNbO3 at a 4x4x4 shifted mesh,
  where the three oxygens are one orbit and must agree:

  ```
  LAT per-atom PDOS, reduced mesh          6.90e-02
    (permutation applied via channelPermTbl)
  LAT atom-resolved optical, UNREDUCED     1.06e-01
    (identity operation only, so no
     permutation is involved at all)
  ```

  The second is the informative one.  With `NUM_POINT_OPS` trimmed to
  the identity there is no symmetry reduction and nothing to unfold,
  yet equivalent atoms still differ by ten percent.  So this is not a
  missing or wrong permutation, which is what it first looked like.

  **Cause, CONFIRMED 2026-08-06 and not merely consistent.**  The
  tetrahedron decomposition is not carried onto itself by the crystal
  point group.  `generateTetrahedra` cuts every grid box into six
  tetrahedra that all share one long diagonal of the box, and it picks
  the SAME diagonal in every box.  A box has four such diagonals, so
  an operation that carries the chosen one onto a different one
  produces a decomposition with nothing in common with the original.

  Tested directly, on the combinatorics alone -- no eigenvalues, no
  spectra, no Bloechl weight expressions, so there is no parallel
  re-derivation to be wrong.  `jobs/knbo3/o9_pdos/tetra_symmetry.py`
  rebuilds the decomposition exactly as `generateTetrahedra` does,
  applies each of the 48 cubic operations, and asks whether the same
  set of tetrahedra comes back.  On the 4x4x4 mesh these runs use:

  ```
  operations leaving the decomposition unchanged   12 of 48
  worst case, fraction of tetrahedra landing on a
    tetrahedron that is in the decomposition       0.000
  ```

  The worst case is the striking number.  It is not a near miss: for
  those operations NOT ONE of the 384 tetrahedra lands on a
  tetrahedron that exists in the original set.  The 12 survivors are
  the operations that leave the chosen diagonal alone.  The script
  self-checks its own transcription first -- 384 tetrahedra, four
  distinct corners each, every mesh point in exactly 24 of them -- so
  a mis-built model cannot be mistaken for a physics result.

  What follows is that k-points related by 36 of the 48 operations do
  not receive related integration weights.  A quantity resolved onto
  individual atoms therefore cannot come out equal for
  symmetry-equivalent atoms.  A total is unaffected because it sums
  over exactly the set the asymmetry permutes, which is why the TDOS
  and the total spectra have always looked correct and why this went
  unnoticed.

  **What is NOT established** is the size.  This proves the mechanism
  exists; it does not prove that the 6.9e-02 and 1.06e-01 above are
  wholly attributable to it.  They are consistent with it and no
  competing explanation is in hand, which is where the evidence stops.

  **REMEDY SETTLED 2026-08-06, by measurement rather than by
  argument.**  Adopt BOTH of the following.  The three candidates
  originally listed here are kept below with what testing did to them,
  because one of them turned out to make the defect worse and that is
  worth not rediscovering.

  *Adopted 1 -- cut every box all four ways.*  Instead of six
  tetrahedra sharing one chosen diagonal, cut the box once per
  diagonal and give each of the resulting 24 tetrahedra a quarter of
  the weight.  Each cut tiles the box on its own, so their average is
  a valid quadrature, and an operation carrying one diagonal onto
  another now finds that cut already present.  Measured on the
  4x4x4 cubic mesh: **48 of 48 operations leave it fixed**, worst-case
  survival 1.000, against 12 of 48 and 0.000 today.  The change is
  confined to `generateTetrahedra`: `tetraVol = 1/numTetrahedra`
  delivers the quarter weight by itself, and every consumer loops
  `do t = 1, numTetrahedra` and scales by `tetraVol`, so none of them
  notices.  Costs 4x the tetrahedron loop, and shifts LAT totals
  slightly because it is a different quadrature, so stored baselines
  move.

  *Adopted 2 -- average the finished atom-resolved result over the
  point group,* ON BY DEFAULT with an opt-out.  This is remedy 2
  below, and testing showed it is not optional: the geometric fix
  alone still leaves hexagonal and rhombohedral cells asymmetric.

  **Fate of the original three.**

  1. *Choose the diagonal per box rather than globally.*  STRUCK.  It
     makes the defect worse.  On a cubic mesh all four diagonals are
     the same length, so "shortest" gives no guidance and any per-box
     rule is arbitrary; the most even-handed arbitrary rule available
     was measured at **2 of 48**, down from 12, and left mesh points
     sitting in unequal numbers of tetrahedra (16, 24 and 40).
  2. *Symmetrize the finished result over the point group.*  ADOPTED,
     and it is not the concession this entry first called it.
     Averaging an atom-resolved quantity over its orbit is EXACTLY
     equal to replacing each integration weight by its average over
     the star of its k-point -- the group projection of the quadrature
     -- and it preserves totals exactly.  It is also cheap to
     implement with tables that already exist, because summing over
     every operation IS the orbit average:

     ```
     pdos_sym(alpha) = (1/numPointOps)
                       sum_R pdos(channelPermTbl(R, alpha))
     poptc_sym(a,b)  = (1/numPointOps)
                       sum_R poptc(partialPerm(R,a), partialPerm(R,b))
     ```

     No orbit enumeration is needed, and the direction of the
     permutation does not matter because R runs over the whole group.
  3. *Document the limitation and scope around it.*  Not needed on its
     own now, but the documentation obligation survives: the imposed
     equality must be stated plainly, and the within-orbit spread
     should be logged BEFORE averaging so the size of what is being
     imposed stays visible rather than hidden.

  **What the geometric fix does not reach, measured.**  On a
  hexagonal mesh the four-diagonal cut improves matters and does not
  cure them: **8 of 24** operations leave it fixed, against 4 of 24
  today, worst-case survival 0.167 against 0.000.  The reason is that
  the argument needs an operation to carry a grid box onto a grid box,
  which holds when the operations permute the mesh axes up to sign
  (cubic, tetragonal, orthorhombic) and fails for hexagonal and
  rhombohedral, where a six-fold rotation sends one axis onto the SUM
  of two.  No choice of diagonal inside a box can repair a
  decomposition whose boxes are not preserved.  That is why the second
  remedy is required rather than optional, and why it is on by
  default.

  Both measurements are from `jobs/knbo3/o9_pdos/`
  `tetra_symmetry_remedies.py` (gitignored), which imports the tiling
  construction from `tetra_symmetry.py` rather than re-transcribing
  it, and first proves its generic diagonal walk reproduces
  `generateTetrahedra` exactly before measuring anything.

  **Scope is narrower than this entry assumed, and the reason is
  structural.**  Effective charge and bond order under LAT are ALREADY
  immune.  `electronPopulation_LAT` pools every corner's weight onto
  the IBZ representative (`populate.F90:1507`), and `computeBond` then
  spreads it back across the star divided by star size
  (`bond.F90:716`).  Pooling and even redistribution IS the star
  average, so equivalent atoms come out equal whatever the
  decomposition does.  This is also why the C148 control was so clean:
  the charges agreeing to eight digits was structural, not a lucky
  run.  The remedy therefore has to reach only the energy-resolved
  quantities, which attach a weight to an INDIVIDUAL corner:
  `integratePDOS_LAT` and the two optical accumulators.  Say this
  where a later reader will otherwise "fix" the integrated path too.

  **Chain state: DESIGN and PSEUDOCODE WRITTEN 2026-08-07.**  The
  decisions above now live where they will be checked, and this entry
  should not be treated as the specification.

  - DESIGN 1.2 -- the decomposition, the general diagonal-walk rule,
    the measured invariance for cubic and hexagonal, why the
    shortest-diagonal remedy was struck, the cost, and the
    `NUM_TETRA_DIAGONALS` control.
  - DESIGN 1.7 -- the symmetrization: what is already immune and must
    not be "repaired", the equivalence to star-averaging the weights,
    the per-mode rules, the default and the opt-out, the obligation to
    report the spread, and the seam inventory.
  - ARCHITECTURE -- `generateTetrahedra`'s description and the new
    control.
  - PSEUDOCODE 1 -- generation, taking the diagonal count as data.
  - PSEUDOCODE 20 -- the two symmetrization routines, their call
    sites and the window each must sit in.

  **Three settings were decided along the way, all recorded in DESIGN
  1.2 and 1.7 rather than here.**  The number of diagonals is an input
  (`NUM_TETRA_DIAGONALS`, default 4) because four times a
  per-iteration cost is worth avoiding where it provably buys nothing:
  a totals-only run, and the SCF occupation path, which is immune
  through the same pooling argument that protects effective charge.
  It lives in the K-POINT FILE, not the shared control section, so the
  SCF and post-SCF phases choose independently.  And
  `SYMMETRIZE_LAT_PARTIALS` sits beside it for the same reason,
  because averaging the result over the group IS averaging the weights
  over the star -- it is an integration setting wearing an output
  setting's clothes.

  **CODED and VERIFIED 2026-08-07.**  Evidence in
  `jobs/knbo3/c149` (gitignored).  Four checks, in the order they
  were run, because each one had to pass before the next meant
  anything.

  ```
  1 diagonal reproduces the historical decomposition   0.00e+00
  construction check, mesh points per tetrahedron      96 = 24 x 4
  symmetrization drives the oxygen orbit spread to     0.00e+00
    with the total spectrum preserved exactly          0.00e+00
  ```

  **The measurement that shows the decomposition change working.**
  It is NOT the oxygen spread, and understanding why matters more
  than the number.  Cutting four ways instead of one leaves the
  per-atom values on this cell byte-identical, and that is correct:
  the four body diagonals of a cube are carried onto each other by
  the three two-fold axes, and every atom in cubic KNbO3 sits on a
  site those axes map to itself.  An oxygen at (0, 1/2, 1/2) under a
  180 degree turn about x goes to (0, -1/2, -1/2), the same site one
  lattice vector away.  So the average is over four copies of one
  number and the cell is BLIND to this remedy in its atom-resolved
  output.  Do not conclude from that the remedy does nothing.

  The quantity that does see it is the equality of the three
  Cartesian columns of the TOTAL spectrum, which the axes are
  precisely what the diagonals distinguish.  Measured on the
  unreduced mesh, so that no unfolding is involved:

  ```
                              x/y/z spread, total eps2
  Gaussian, unreduced           0.00000    exact, the reference
  tetrahedron, 1 diagonal       0.07913    1.70e-03
  tetrahedron, 4 diagonals      0.01006    2.16e-04
  ```

  Seven eighths of the anisotropy removed.  The reduced mesh cannot
  show this because O3's missing Cartesian rotation throws the same
  three columns to 52 / 64 / 65, an error that swamps this one and
  is independent of it.

  **Momentum matrix elements verified symmetric**, which had been
  assumed rather than checked and is what makes the table above
  trustworthy: on the unreduced Gaussian run the x, y and z columns
  are equal to every printed digit (4.846996e+01 at 3.09 eV).  The
  per-axis breakage seen on reduced meshes is therefore a defect of
  the unfolding, not of the matrix elements.

  **Two residuals survive and are NOT this entry's**, recorded as
  C150: 2.16e-04 of anisotropy with four diagonals, and 6.5e-02 of
  oxygen orbit spread.  Their sizes differ by 300x so they probably
  do not share a cause.  Neither is the decomposition, which is now
  measured rather than assumed.

  **Still open in the plumbing.**  The `skl/` examples were not
  touched, and `makeKPoints` declares `numTetrahedra` and
  `tetrahedralKPointMap` but never uses them -- confirm it does not
  write this file format before assuming it is clear.

  **Literature CHECKED 2026-08-06.**  Searched rather than assumed.
  What the three earlier beliefs came to:

  - *Confirmed.*  The shortest-diagonal recommendation is real and
    traces to Bloechl, Jepsen and Andersen (1994), the paper this
    implementation follows, and it is offered as an interpolation
    accuracy measure.  Nothing connects it to point-group symmetry.
  - *Partly confirmed, and misleading if taken at face value.*  The
    SYMPTOM is documented: VASP's manual carries almost exactly this
    case -- cubic SrTiO3, three oxygens that must be equivalent, whose
    partial charges and partial DOS come out unequal.  But the cause
    diagnosed there is the symmetry handling of PROJECTED quantities,
    and the prescribed remedy is to turn symmetry off entirely.  That
    is C148 and the O9 unfolding, not the decomposition.  Our
    unreduced control is the equivalent of turning symmetry off and
    still disagrees by 0.106, so the published instance of this
    symptom is a different mechanism wearing the same face.  Do not
    read it as covering this entry.
  - *Confirmed.*  Nothing found addresses the decomposition's own
    contribution, and nothing found discusses averaging over the four
    diagonals.  The inference stands: the classic treatments report
    total densities of states, Fermi surface integrals and total
    energies, which are exactly the quantities in which this cancels.

  One neighbouring result worth not confusing with this one: phonopy
  documents that a uniform mesh laid along the basis vectors may not
  carry the crystal's point group, and lets the user disable mesh
  symmetry.  That is a separate defect and it is NOT ours -- the mesh
  points here do map onto each other correctly, as
  `tetra_symmetry.py` shows.  It is the decomposition built on top of
  them that does not.

  **Scope, and why this matters beyond the entry.**  It affects the
  LAT PDOS of DESIGN 1.4, which is implemented and was validated
  against Gaussian TOTALS rather than per-atom equivalence -- so this
  would have been invisible to that check.  It also sets a floor that
  any atom-resolved LAT validation has to be measured against,
  including O9's.  Do not treat a residual of this size in new LAT
  work as a defect of that work until this is settled.

---

- [ ] C150. Find what is left of the atom-resolved tetrahedron
  asymmetry once the decomposition is point-group invariant.
  Opened 2026-08-07 out of C149, whose remedy works and does not
  account for these.

  Two residuals, both on cubic KNbO3 at a 4x4x4 shifted mesh, both
  measured with the four-diagonal decomposition in place:

  ```
  x/y/z spread of the TOTAL spectrum, unreduced mesh    2.16e-04
  oxygen orbit spread, per-atom partials                6.50e-02
  ```

  **What is already ruled out**, each by measurement rather than
  argument, which is what makes this entry worth opening rather than
  guessing at:

  - The calculation itself.  Gaussian integration on an unreduced
    mesh gives an oxygen orbit spread of 5.79e-10 and Cartesian
    columns equal to every printed digit.  The potential, the
    eigenvectors and the momentum matrix elements are symmetric.
  - The IBZ unfolding.  The unreduced mesh carries the same spread
    as the reduced one, and unfolding plays no part there.
  - The decomposition geometry.  Making it invariant removed seven
    eighths of the anisotropy and left both figures above.

  So it is something else in the tetrahedron pathway.

  **Hunt it with the anisotropy, not the oxygens.**  The 2.16e-04
  figure is a property of the TOTAL spectrum on an unreduced mesh:
  no atom decomposition, no permutation tables, no unfolding, no
  star.  Just the integration and matrix elements already proven
  symmetric.  The oxygen spread has all of that machinery standing
  between the cause and the number, which is how three sessions were
  spent attributing it to two different wrong causes.

  **One hypothesis, untested.**  The tetrahedron method links four
  k-points through a band INDEX, and inside a degenerate subspace
  the basis the diagonalizer returns is arbitrary and chosen
  independently at each k-point, so band n need not mean the same
  state at all four corners.  Gaussian broadening never links bands
  across k-points, which would explain why it is clean.  Cubic
  KNbO3 is heavily degenerate.  This also sits next to the
  degenerate-corner item already open under O9.  Treat it as a lead,
  not a finding: it predicts the effect should shrink on a system
  with the degeneracies lifted, and that is the test.

  **Why this matters even though it is hidden.**  The symmetrization
  of DESIGN 1.7 drives the oxygen spread to zero, so shipped output
  looks right.  But it IMPOSES the equality, and whatever produces
  these residuals is presumably also moving quantities that no
  symmetry constrains -- spectrum shape, and per-atom values in
  low-symmetry cells where each atom is alone in its orbit and there
  is nothing to average over.  Hiding it on KNbO3 does not make it
  absent elsewhere.

