#### Seed-run refinement -- producer code tasks (design settled)

The four code tasks that follow implement the DESIGN decisions
taken in the 2026-07 seed-run refinement pass (companions to the
C108 cleanup and C109 cell-choice design items above).  Each
DESIGN rung is already written; these are the code that follows
it.  Reminder: `src/scripts` edits sync to `bin/` (the producer
imports its neighbours from `$IMAGO_BIN`).

- [x] C110. Make the default wingbeat re-apply the unit's
  imago-side settings on every launch.  Motivation: the Si seed
  run showed a re-dispatched `-loen -scf no` unit run a full
  ground-state SCF ("SCF after loen").  Root cause: `ImagoWingbeat`
  (`kaleidoscope/wingbeats.py`) reaches `imago.run_prepared(dir)`
  with NO settings, so `job` / `edge` / `scf_basis` -- imago
  *runtime* options that do not live in the staged `imago.dat`
  (DESIGN 6.2.10) -- are lost.  Fix, per the now-written PSEUDOCODE
  13.2 (Model A): the wingbeat always rebuilds the imago-side
  settings from the unit's options (`{k: v for ... if k in
  imago.OPTION_KEYS}` -> `ScriptSettings.from_options`) and passes
  them to `run_prepared(dir, settings=...)`.  The plan here
  assumed Model A would leave the wingbeat a SINGLE path (commit
  the staged inputs, then run), since the driver prepares every
  unit.  C111 found otherwise and did not build it: `ImagoWingbeat`
  is generic, and a client that never prepares arrives with no
  staging area, so the shipped `_stage_inputs` keeps three cases
  (commit a staged copy / nothing to do / build with makeinput).
  Settings are re-applied on every path regardless, which is what
  this item is actually about.  Merges with C111 at the wingbeat
  (C111 moves the build out to the driver's prepare pass; this
  makes the surviving run always carry its settings).  DESIGN
  6.2.2 / 6.1; PSEUDOCODE 13.2.  CODE.
  DONE (settings fix): shipped the always-pass-settings half --
  settings are built once and passed to `run_prepared` on both the
  prepared and build paths, keeping the current two-path structure.
  The single-path Model-A consolidation (drop the `_is_prepared`
  branch, add `commit_prepared_inputs`) lands with C111.  Test:
  `test_imago_runner_prepared_reapplies_imago_settings`.

- [x] C111. Key the run-reuse cache on `structure.dat` and run
  the prepare step in the driver (Model A).  Motivation: the seed
  run's "cache" never hit -- every re-run re-executed the SCF for
  one warm-restart iteration.  Root cause: the k-point convergence
  builder names its key file `"structure"`
  (`kaleidoscope/builders/kpoint_convergence.py`,
  `standard_key_fields` `KeyFile(name="structure", ...)`) but the
  wingbeat stages it on disk as `imago.skl`, so `cache_key_matches`
  never finds the file and reports a MISS.  Fix, per the now-written
  PSEUDOCODE (F2, Model A -- 15.6 / 13.4 / 13.2 and
  buildInitialPotentials Phase 1b; ARCH 8.5): (a) the key file
  becomes `structure.dat`, makeinput's *resolved* output, which
  bakes in the type/species assignment, basis, functional, and
  potential so an unlisted option cannot silently reuse a stale
  result; (b) `CalcUnit` gains a `prepared_dir` field; (c) the
  producer runs a driver-side PREPARE PASS before dispatch
  (partition the makeinput-side options, `build_run_dir` into a
  per-unit `prepare/<id>/*calc` staging area SEPARATE from the run
  dir -- the "must not clobber" rule -- plus a fast `imago -loen`
  when a solid's species/type assignment needs one), setting
  `prepared_dir`; (d) define `key_file_source` = the staged copy
  (`prepared_dir/<name>`) and `key_file_staged` = the run dir's
  copy, so the domain-agnostic cache core is UNCHANGED (it only
  byte-compares the two); (e) on a miss the wingbeat commits the
  staged inputs into the run dir (`commit_prepared_inputs`) and
  runs `run_prepared` -- no rebuild (merges with C110).  DESIGN
  6.2.5 / 5.7; ARCH 8.5; PSEUDOCODE 15.6 / 13.2 / 13.4.  CODE.
  DONE: standard_key_fields key file -> `structure.dat`;
  `CalcUnit.prepared_dir`; a driver-side `prepare_units` pass
  (Phase 1b) wired via a new `prepare_fn` injectable seam; the
  wingbeat's `_stage_inputs` (commit prepared / skip if staged /
  build) + `_commit_prepared_inputs` -- which also lands C110's
  deferred single-path consolidation.  First reconciled the
  PSEUDOCODE cache model to the code's `KeyFile(name, source)` and
  the 13.2 wingbeat to `stage_inputs`.  Tests: producer end-to-end
  stubs `prepare_fn`; new `test_imago_runner_commits_prepared_inputs`.

- [x] C112. Source the k-point grid-flatness threshold from the
  manifest `[harvest]` block, per atom, in eV.  Motivation: the
  seed run reported ia-3 and cmce non-converged though every SCF
  converged cleanly -- "not all converged."  Root cause:
  `guidance_harvest.py` reuses `scf_threshold` (1e-6 hartree, ~
  1e-8 relative) as the grid-flatness `metric_threshold`, far
  below real k-point sampling noise.  Fix, per DESIGN 7.8: divide
  each consecutive-pair total-energy delta by `cell_atom_count`
  (deltas in eV) and compare against `metric_threshold`, now
  resolved from the solid's `kpoint_convergence_threshold` (its
  own value, else the manifest `[harvest]` block, else the
  built-in 5e-4 eV/atom default; DESIGN 5.7).  Retire the
  `metric_threshold = scf_threshold` v1 convention (its docstring
  note in `guidance_harvest.py`) and thread the resolved harvest
  threshold through `pick_converged_unit`
  (`build_initial_potentials.py`), which today passes
  `scf_threshold`.  Also: teach the manifest loader to parse and
  per-solid-resolve `[harvest].kpoint_convergence_threshold`.
  Storage (Option B, decided 2026-07-08): keep the raw total-cell
  energies (hartree) in each guidance entry exactly as the run
  produced them, and do the per-atom eV conversion at every site
  that compares them against the threshold -- both `pick_converged`
  and `guidance_promote.py`'s `auto_promote_ok` -- reading
  `cell_atom_count` from the entry to normalize.  Single-source
  that conversion so the two comparison sites cannot drift.  While
  there, fix a pre-existing dimensional mismatch in
  `auto_promote_ok`: its flatness bar tests a statistical variance
  (an energy squared) against the plain threshold (an energy), so
  the two sides do not share dimensions regardless of units --
  make it a like-for-like comparison (a per-atom eV spread against
  the per-atom eV threshold).  Resolve target (PSEUDOCODE 11.4,
  now written): extend the shipped 2-arg `resolve_run_settings`
  into the 3-arg `resolve_settings(solid, defaults, harvest)`; add
  a `harvest` field on `CurationManifest` and a
  `kpoint_convergence_threshold` field on `ReferenceSolid`; and
  have `apply_manifest_defaults` pass `manifest.harvest` so the
  harvest arm resolves the solid's own value, else `[harvest]`,
  else built-in `DEFAULT_KPOINT_CONVERGENCE_THRESHOLD`.
  DESIGN 7.8 / 5.7.  CODE (+ PSEUDOCODE).
  DONE: `curation_manifest` (DEFAULT_KPOINT_CONVERGENCE_THRESHOLD,
  HARVEST_SETTING_KEYS, `[harvest]` parse, `ReferenceSolid`.
  `kpoint_convergence_threshold`, `CurationManifest.harvest`,
  `resolve_run_settings` -> 3-arg `resolve_settings`);
  `build_initial_potentials` (`apply_manifest_defaults` 3-arg,
  prediction-record stamp, `pick_converged_unit` per-atom via a
  `load_structure` cell-atom-count read); `guidance_harvest`
  (`per_atom_ev` helper on `HARTREE`, `pick_converged` 3-arg,
  `_load_structure` -> public `load_structure`, `build_entry` takes
  the loaded structure + `kpoint_threshold`, scf_threshold guarded
  as a required context fact); `guidance_promote.auto_promote_ok`
  (per-atom eV SPREAD, not variance).  333 tests pass across the
  affected suites.

- [x] C113. Let the producer/orchestrator run as its own batch
  job, with a separate orchestrator resource block.  Motivation:
  the driver now does real per-unit prepare work (a makeinput
  build, plus a fast `imago -loen` when assignment needs it, once
  per unit including cache hits, C111), which at scale would tie
  up a login node's terminal for a whole flight.  Fix, per DESIGN
  6.2.11 ("Driver location"): (a) support wrapping the run in its
  own `sbatch` job; (b) add a separate orchestrator resource
  block -- sized to the dispatch shape (tiny when it only fans
  out to worker jobs, compute-sized under `--dispatch local`) --
  as a new `clusterrc.py` / per-run setting distinct from
  `memory_per_worker`; (c) materialize-then-submit: run
  `--materialize-only` on the login node first (the only
  network-touching step; compute nodes may lack internet), THEN
  submit the batch job whose prepare + dispatch touch no network;
  (d) keep `--dispatch` a per-run flag (`local` for seed scale
  now, `slurm-per-job` / `slurm-pooled` later).  Deferred
  sub-item, turned on only when the serial prepare cost bites:
  move prepare-and-hit-test onto dispatched worker units (a hit
  then costs a cheap worker slot instead of being decided
  driver-local).  DESIGN 6.2.11.  CODE.
  DONE: clusterrc gains a grouped `orchestrator` block (cores /
  memory / walltime) -- the driver job class, distinct from the
  per-worker sizing (ARCH 9.4 note added; two job classes, not one
  per builder); `cluster_config.build_orchestrator_sbatch` renders
  the sbatch script (one node, the orchestrator shape, account +
  partition, worker_init, then the command);
  `build_initial_potentials --submit` materializes on the login node
  then submits a batch job that re-runs the producer minus --submit
  (structures already cached).  Tests cover the generator, the
  clusterrc block, and the submit path (sbatch mocked).  The
  deferred prepare-on-workers sub-item stays deferred.  Actual
  sbatch submission + running-as-batch-job is validated by a live
  cluster run (rides with C75).
  AMENDED 2026-07-09: C113 originally shipped code with NO
  PSEUDOCODE above it -- its TODO entry was detailed enough to
  implement from, so the level was skipped (the trap now named in
  CLAUDE.md, "Chain Discipline").  A `/refine` caught it.  The
  back-fill wrote PSEUDOCODE 13.7 (the `orchestrator` block, the
  derived memory request, `build_orchestrator_sbatch`) and 11.4
  (`main_submit_mode`), and verifying the code against DESIGN
  6.2.11 first turned up two defects the original pass had missed:
  `build_orchestrator_sbatch` prefixed a second `#SBATCH` onto each
  already-complete `extra_scheduler_options` line, and
  `cluster_probe._starter_schema` never learned the `orchestrator`
  key, leaving `test_cluster_probe` RED on `main` since 10c1741
  (the C113 test run covered only the suites it assumed affected).
  Both fixed, each with a test; full non-integration suite green
  (844 passed).  The `memory_per_node` / `memory_per_worker` split
  (shipped in 6e8db47, DESIGN + code only) was back-filled into
  13.7 in the same pass.

- [x] C114. Sync the PSEUDOCODE writer to the shipped `[defaults]`
  manifest.  Surfaced 2026-07-08 during the seed-run refinement
  `/refine`: the `[defaults]` block shipped in code (C104 --
  `curation_manifest.py` resolution and the `expand_manifest` /
  `cod_fish` writers), and PSEUDOCODE 11.4 (the reader) is now
  updated to model both `[defaults]` and `[harvest]` resolution,
  but PSEUDOCODE 11.6 `format_manifest` (the *writer*) still emits
  every run setting per solid with no `[defaults]` block -- so the
  writer pseudocode lags its own shipped code.  Work: update
  `format_manifest` to emit the `[defaults]` block plus the compact
  per-solid overrides the shipped writer produces, so the read and
  write sides of the schema library agree in pseudocode as they
  already do in code.  Open sub-question, decide when C112 lands:
  whether the authoring tools also emit an explicit `[harvest]`
  block (making the tolerance visible and editable) or omit it and
  lean on the built-in default -- the harvest setting is exempt
  from the write-it-down rule (it has a default and the resolved
  value is recorded on each guidance entry), so either is valid.
  PSEUDOCODE 11.6; DESIGN 5.7.
  DONE: PSEUDOCODE 11.6 rewritten against DESIGN 5.7 -- the four
  top-level blocks each gain a writing counterpart, solids carry
  only the run settings they override, `preferred` is never
  serialized (it is structural, recovered from the block a
  declaration lands in), and `expand_manifest` is re-specified as
  the `shared_defaults()` + `sparse_solid()` hoist the code
  actually uses.  The open sub-question is SETTLED: the authoring
  tools populate no harvest dict and emit no `[harvest]` block
  (leaning on the built-in default), but a curator-authored block
  must survive -- and did not.  Writing the pseudocode exposed a
  live bug: `format_manifest` never emitted `[harvest]` at all, so
  an authored `kpoint_convergence_threshold` was silently dropped
  on rewrite and the next load fell back to the built-in, doubling
  the convergence tolerance with nothing on screen.  Fixed with
  three tests (one fails as `assert 0.0005 == 0.00025`).

- [x] C116. The k-density ladder is not a refinement sequence, and
  `pick_converged` assumes it is.  A requested k-point density does
  not map monotonically onto the mesh imago actually integrates
  over: raising the density can leave the mesh unchanged, and can
  even coarsen it.  The two-sided flatness test in DESIGN 7.8 step
  3c reads an unchanged mesh as a converged energy, because two
  runs of the same calculation differ by exactly zero.  This is a
  DESIGN defect in the acceptance rule, not a bug in any script.

  Measured 2026-07-09/10 from the first successful end-to-end seed
  run (orchestrator job 14882026).  `gs_scf-fb.out` prints the
  resolved irreducible k-point list under the heading `Kpoints in
  x,y,z cartesian form in recip space cell are:`, so the mesh each
  rung actually used can simply be counted.  Across the eight
  ladder rungs (densities 25, 50, 100, 150, 200, 250, 300, 400)
  the irreducible k-point counts are:

      si_fd-3m_227_*      3    6   12   24   20   30   60   45
      si_ia-3_206_2016    2    4    7   18   18   24   32   48
      si_cmce_64_1999     1    4    2    4    8   12   12    9

  Read the diamond row across: density 150 gives 24 points and
  density 200 gives 20.  Asking for a finer sampling returned a
  coarser one.  The same reversal appears from 300 to 400 (60 down
  to 45), and in the Cmce row from 300 to 400 (12 down to 9).  The
  duplicated rungs -- `si_ia-3` at 150 and 200, `si_cmce` at 250
  and 300 -- are the degenerate case of this, not a separate
  phenomenon: in each pair the printed k-point lists are identical
  point for point, so the two runs are one calculation performed
  twice.  Every energy delta up such a ladder therefore mixes real
  convergence with mesh-shape noise, which is why the deltas
  alternate in sign instead of decaying.

  This has already corrupted a shipped potential.  `pick_converged`
  accepts the smallest interior rung whose energy is within the
  threshold of BOTH neighbours.  `si_ia-3_206_2016` was accepted at
  density 200 on a left-hand delta of exactly 0.000 meV/atom -- the
  duplicate mesh compared against itself.  Its right-hand deltas
  then GROW (0.131, 0.110, 0.732 meV/atom) and its gap is still
  falling hard, 0.507 -> 0.287 eV between densities 200 and 400.
  The solid is not converged; the rule declared it converged on an
  arithmetic tie, and its potential is in
  `share/atomicPDB/si/s_gaussian_pot.toml` today.  DESIGN 7.8
  reasons carefully about false plateaus from a single numerical
  dip, and the two-sided test defeats exactly that -- but it
  assumes each grid point is a distinct calculation, and a repeated
  rung manufactures a perfect zero on one side for free.

  Ruled out by the measurement, and recorded so they are not
  re-litigated: `MIN_KP_LINE_DENSITY` is neither ignored, clamped,
  nor saturated (the collapse happens at DIFFERENT density pairs
  for different lattices -- 150/200 for Ia-3, 250/300 for Cmce --
  whereas a clamp would bite at the same density for every solid);
  and no run directory was reused or stale (same reason, plus the
  fd-3m rows show eight distinct meshes).  What remains, and does
  NOT need settling before the DESIGN work, is whether the collapse
  happens in the density-to-mesh map or in the IBZ reduction that
  follows it.  Point-op counts differ widely across these solids
  (Fd-3m 48, Ia-3 24, Cmce 8), so both remain live.

  The DESIGN question, which is where this item lives.  A ladder
  indexed by requested density asks a question the code cannot
  answer, because density is not what the calculation consumes.
  The candidate fix is to index the ladder by the resolved mesh
  instead: generate the rungs, resolve each to its k-point set,
  drop or merge rungs that resolve alike, and only then apply the
  flatness test -- so that consecutive rungs are guaranteed to be
  genuinely different calculations and a zero delta means a
  converged energy rather than a repeated one.  Whether the ladder
  should additionally require monotonically increasing k-point
  counts, and what to do with a rung that coarsens, are open.  Do
  not write code before DESIGN 7.8 answers this.

  Adjacent, and now cheap: DESIGN 8.2's size signature already
  wants `kpoint_count`, "number of k-points actually computed."
  That number is the same one this item needs, and it is already
  printed -- harvesting it into `result.toml` would let the
  acceptance rule see the mesh directly instead of inferring it
  from the requested density.  DESIGN 7.8 (defect) and 8.2
  (consumer); then PSEUDOCODE 11.4 and code.  Cf. C117, whose
  near-metal oscillation rides on top of this same noise.

  **CLOSED 2026-07-20 -- superseded, not patched.**  The candidate
  fix above (index the ladder by resolved mesh) was overtaken by
  the answer C118 gave: retire the requested-density ladder
  altogether and climb through symmetry-compatible MESHES, which
  removes the defect at its root because every rung is a mesh by
  construction and no two consecutive rungs can resolve alike.
  The adjacent ask landed too -- `result.toml` now carries the
  mesh and the gap the calculation actually used, so the
  acceptance rule reads them directly rather than inferring
  anything from a requested density.  Two live seed runs confirm
  it end to end (jobs 15026798 and 15032332).

- [x] C117. Decide the k-point integration scheme for near-metallic
  reference solids.  Observed 2026-07-09 in the same seed run:
  `si_cmce_64_1999` (16-atom Cmce cell) is the one solid of eight
  that did not converge, and its gap oscillates between metal and
  small-gap semiconductor along the k-density ladder -- 0.328,
  0.000, 0.294, 0.093, 0.000, 0.093, 0.093, 0.086 eV at densities
  25 through 400.  The manifest's `[defaults]` set
  `kpoint_integration = "gaussian"`, and a bare `gaussian` token
  carries no width, so makeinput applies NO smearing (DESIGN 5.7).
  With no smearing and a near-zero gap, occupations jump each time
  a band crosses the Fermi level, which is a plausible source of
  the 100+ meV/atom energy swings at low density.  Not the only
  source, though: C116 shows this solid's mesh does not refine
  monotonically with the requested density (1, 4, 2, 4, 8, 12, 12,
  9 irreducible points up the ladder), so part of the swing is the
  mesh changing shape rather than the occupations jumping.  The two
  effects compound, and C116 must be understood first, or a smearing
  width will be chosen to damp noise that smearing did not cause.

  This is a curation question, not a bug: the schema already
  supports a per-solid override, so `linear-tetrahedral`
  (parameter-free) or `gaussian-0.1` can be named on this solid
  alone.  Open: whether the seed manifest should instead default
  to `linear-tetrahedral`, which DESIGN 5.7 calls the producer's
  default, and why the Si defaults were settled on `gaussian`.
  Settle before re-running the seed, since the choice selects the
  guidance predictor's sub-model and a database must not mix
  sub-models silently.  DESIGN 5.7 / 7.6; CURATION.

  **DECIDED 2026-07-20: the default stays bare `gaussian` -- no
  smearing -- and near-metals are handled by classification, not
  by broadening.**  C116's half of the compounding was removed
  first, exactly as this entry demanded, so what remained could be
  attributed cleanly.  Smearing was then tested directly on
  si_cmce rather than argued about: three live runs at widths
  `0.0`, `0.026` (room-temperature kT) and `0.1` eV.  The wobble
  barely moved -- quadrupling the width from `0.026` to `0.1`
  reproduced nearly the same per-step energy changes, including
  the same `+7.4x` reversal at mesh `[4,6,7]` -- so a wider
  Gaussian is not the lever, and the occupation-jump hypothesis
  above is not the dominant term.  Smearing also costs accuracy
  where it is not needed: against the clean run, wide-gap diamond
  Si shifted by `-0.02` meV/atom (noise) but small-gap si_ia-3
  carried a real `+1.40` meV/atom bias at `0.1` eV.  Leaving the
  default off therefore keeps every insulator exact, and C125's
  gap test disposes of the metals the smearing was meant to tame.
  The per-solid `gaussian-<width>` override remains available for
  a curator who wants it; the seed manifest uses none.

- [x] C118. Implement the adaptive mesh climb (DESIGN 3.12 /
  PSEUDOCODE 4e).  The convergence search moves from a fixed
  density grid to a climb through symmetry-compatible meshes,
  seeded by the guidance prediction and stopped when the energy
  is flat.  This is the fix for the 0/8 seed regression: a fixed
  density ladder collapses onto too few distinct meshes for
  high-symmetry cells (cubic Si tops out at [5,5,5] still moving
  ~1.7 meV/atom), while the climb keeps going until flat.  Scope:
    - Producer (`build_initial_potentials.py`): the round-based
      climb loop (`converge_by_climb`, 4e.5) -- serial within a
      material, parallel across -- replacing the one-shot verify
      grid.  Rung mechanics (`climbOneRung` / `descendOneRung`,
      4e.1) reuse `selectAxialCounts` / `spacingSpread` (4c.2);
      the stop test with confidence-scaled persistence (4e.2) and
      the ceiling; the two dispatch modes gated by confidence
      (4e.4).
    - Iterative dispatch: the producer drives kaleidoscope round
      by round, reading energies between rounds (ARCH 9.7).  The
      dispatch core stays dumb (Principle 12) -- each round is a
      flat CalcUnit list; no dispatch-side change.
    - Guidance schema: `Verification` gains `converged_mesh` (the
      resolved axial counts); the reader (15.3), emitter (15.4),
      and `build_entry` (15.7) carry it; the recorded density is
      the converged mesh's full-mesh volume density (4e.6).
    - Config, not constants (Principle 11): the ceiling, the
      confidence thresholds, the grid width, the start offset,
      and `flat_needed` live in the manifest characterization
      block (like `metric_threshold`) or the site rc for the cost
      budget -- never hardcoded (DESIGN 3.12.6).
  The numeric values of those knobs are to be fixed by experiment
  on the seed set (3.12.6), so a first pass can carry documented
  provisional defaults in the config.  Presupposes the Stage 1-4
  mesh rework (done).  After it lands, re-run the seed to close
  C116 and unblock C117.  CODE; DESIGN 3.12; PSEUDOCODE 4e;
  ARCH 9.7 / 10.

  Increments (implementation ordering; each governed by the named
  PSEUDOCODE section, which is where the specification lives):
    - [x] Inc 0. Chain gate: PSEUDOCODE 4c.7 (producer-side
      axis-class sourcing) and the 4d.5 amendment (imago emits
      `RESOLVED_KP_CLASSES` as the port's validation hook).
    - [x] Inc 1. `src/scripts/mesh_climb.py` primitives (axis
      classes 4c.1 / 4c.7, count selection 4c.2, rung mechanics
      4e.1) plus their unit tests (`test_mesh_climb.py`, 27 tests).
    - [x] Inc 2. The pure decision helpers.  Stop test with
      confidence-scaled persistence (`pick_converged_climb`, 4e.2)
      beside `per_atom_ev`/`pick_converged` in `guidance_harvest`
      (single-sourced); the per-axis ceiling (`at_ceiling`, 4e.2),
      first-round seeding (`initial_meshes`, 4e.4), and the
      confidence-to-mode policy (`resolve_climb_policy`, 4e.4) in
      `mesh_climb`, with provisional threshold defaults.  Tests:
      +9 in `test_mesh_climb.py`, +4 in `test_guidance_harvest.py`.
      `climbAction` moved to Inc 3: ARCH 9.7 places the energy-
      reading / next-mesh decision in the producer, with the loop.
    - [x] Inc 3a. The producer's climb control loop, in
      `build_initial_potentials.py` (ARCH 9.7): `climb_action`
      (4e.3) and the `converge_by_climb` round-based loop (4e.5),
      with the `dispatch_round` runner INJECTED, plus the `Rung` /
      `ClimbConfig` / `ClimbAction` types and `_sort_by_mesh` /
      `_merge_distinct` helpers.  The ceiling-tag call (7.8 step
      3d) is an injected `on_non_converged` hook.  Tested with a
      synthetic `dispatch_round` (+9 in
      `test_build_initial_potentials.py`).
    - [x] Inc 3b-design. Mesh-dispatch design + pseudocode (the
      chain gate for 3b-code).  DESIGN 7.7 gains the mesh->run
      mechanics (explicit `scfkp` mesh, `kpt-mesh` calc tag,
      `total_energy`/`kpoint_mesh` read-back, the round adapter,
      the builder split, and the fail-fast rule); PSEUDOCODE 4e.7
      adds `encodeMeshValue`/`decodeMeshValue`, `build_mesh_unit`,
      `predict_kpoint_density`, and `make_dispatch_round`; 4e.5 is
      amended for fail-fast (round-0 empty + a requested rung that
      does not return) and reconciled to `seed_densities` /
      `on_non_converged`; 4e.4 reconciled to seed from a density.
    - [x] Inc 3b-code. Mesh-dispatch adapter per 4e.7 / DESIGN 7.7.
      Builder split in `kpoint_convergence.py`: `encode_mesh_value`
      / `decode_mesh_value`, `build_mesh_unit` (`scfkp` option +
      `kpt-mesh` tag), `predict_kpoint_density` (predict-only).
      `make_dispatch_round` in the producer (injected prepare /
      dispatch / completed / read; omits non-completed units;
      asserts the mesh is honoured exactly).  `converge_by_climb`
      gained the fail-fast guard (round-0 empty + missing-rung ->
      NON_CONVERGED).  +7 builder tests, +5 producer tests; 221
      affected-suite tests green.
    - [x] Inc 4. `converged_mesh` through the guidance schema.
      Propagated the field from DESIGN 7.2 into PSEUDOCODE (the
      `Verification` dataclass, the reader 15.3, the emitter 15.4,
      `build_entry` 15.7) and simplified `record_converged` (4e.6)
      to `(rung, rungs, config)`.  Code: `Verification.converged_mesh`
      + reader (optional, three-count check) + emitter (inline int
      array) in `guidance_db.py`; `build_entry` reads it from the
      chosen rung's `result.toml` in `guidance_harvest.py`;
      `record_converged` in the producer.  +7 tests.
    - [x] Inc 5. The climb-policy knobs sourced from the manifest
      (Principle 11).  DESIGN 5.7 gains the optional
      `[harvest.kpoint_climb]` sub-table (7 knobs, database-wide,
      each with a provisional default); PSEUDOCODE carries the
      `KPOINT_CLIMB_KEYS` validation and the confidence-policy
      prose.  Code: `curation_manifest` parses / validates / emits
      the sub-table (`HARVEST_SETTING_KEYS` + `KPOINT_CLIMB_KEYS`);
      `mesh_climb.climb_policy_from_manifest` merges it over the
      provisional defaults into `(PolicyThresholds, max_count)`.
      A test pins `KPOINT_CLIMB_KEYS` to mesh_climb so they cannot
      drift.  Wiring into the producer main is Inc 6.
    - [ ] Inc 6. Wire the producer main to the climb.  The 6a-6c code
      is DONE; only the live seed re-run remains.  **6a** (DONE):
      DESIGN 5.7 + PSEUDOCODE 11.4 rewritten for the climb; the
      chosen-facts `build_entry` (Q1/Q2 resolved); an A'' diversion
      added `symmetry.py` -- the shared `share/spaceDB` point-ops
      reader both the kp writer and the producer read through (ARCH
      2/3/7 started the Section-7 symmetry split in the small).
      **6b** (DONE): rewired `build_initial_potentials` main to the
      three-phase climb (build / converge / harvest) with `build_-
      climb_config`; FULL-SWEEP retirement of `build_kpoint_-
      convergence` + its helper tail + `pick_converged_unit` across
      code / tests / PSEUDOCODE 15.6 / DESIGN; orchestration tests
      rewired; the make_run_log_entry mesh-vs-density fix.  **6c**
      (DONE): imago emits `RESOLVED_KP_CLASSES` (4d.5) from its own
      `computeAxisClasses` call in *both* mesh style codes -- every
      climb run is an explicit mesh (style 1, `-scfkp`), and imago
      must compute the classes independently of the producer or the
      cross-check against `axis_classes_for_cell` is circular.  The
      separate axis-class self-test (4c.7) is descoped: the live seed
      re-run exercises the port on real cells.  **6d** (DONE): two
      blockers the first live run surfaced.  The script install list
      omitted `mesh_climb.py` and `symmetry.py`, so the installed
      `structure_control` raised `ModuleNotFoundError`.  And the
      producer reloaded one Parsl `Config` per climb round, which a
      single-use executor forbids: PSEUDOCODE 13.5 gained
      `make_executor`, and 11.4 / 4e now build one executor per run,
      pin it to every dispatch, and close it once in a `finally`
      (DESIGN 6.2.11's pooled shape; 6.2.3 <-> 3.12.5 now cross-
      referenced, since the climb is a producer-side control loop by
      Principle 12 rather than a wingbeat inner loop).  NEXT: the
      live seed re-run against the rebuilt binary closes C116 and
      unblocks C117.

  **DONE.**  The live seed re-runs that this entry was waiting on
  have all been made, and the climb has since been tuned (C123),
  floored (C124), and taught to recognise metals (C125) against
  what they showed.  The final clean production run (job 15032332)
  converged or settled all eight reference solids and harvested
  every one, which is the outcome the climb was built to reach
  after the fixed density grid returned 0/8.  C116 is closed above
  and C117 is decided above, as this entry predicted they would
  be.

- [x] C119. A block asks for its slice, not for the node
  (DESIGN 6.2.11 / PSEUDOCODE 13.7 / code).  Surfaced by the
  C118 seed re-run, which held a 128-core node for 41 minutes
  and used one core of it (0.8%), and left seven of its eight
  blocks queued behind whole-node requests they never needed.
  Two causes, both ours: the provider never named `exclusive`,
  so Parsl's whole-node default stood; and `scheduler_options`
  requested memory but never cores, which only "worked"
  because exclusivity handed us the node anyway.  The two are
  one request -- declining the node without naming the cores
  takes SLURM's one-core default and would starve a packed
  pool -- so DESIGN 6.2.11 now states both, deriving the cores
  as `cores_per_worker x workers_on_the_node` exactly as the
  memory is derived, and pointing a site that truly needs
  whole nodes at `extra_scheduler_options` rather than adding
  a knob.  Verified against the real `clusterrc`: per-job asks
  `--mem=10G --cpus-per-task=1`, pooled asks `--mem=400G
  --cpus-per-task=40`, both non-exclusive.  The partition
  permits sharing (`OverSubscribe=NO`, `ExclusiveUser=NO`
  bound cores, not nodes), so the seven blocks that queued had
  nothing to wait for.  Note this is throughput and courtesy,
  not correctness: the seed run's answers were right, and its
  41 minutes were 40 minutes of real compute -- the waste was
  the 127 idle cores no one else could use.

- [x] C120. Retire the climb's round barrier -- CODE the
  wait-for-any climb (option a).  The design is SETTLED and
  written top-down; code against these sections, NOT against
  this entry: DESIGN 3.12.5 (concurrent, no chain waits on
  another), 6.2.3 (two-phase public surface -- send-off /
  collect, `done()` on futures), 7.7 (the climb dispatcher);
  PSEUDOCODE 13.5 (`send_off` / `collect` / `collect_next`,
  `dispatch` the wrapper), 4e.5 (`converge_by_climb` rewritten),
  4e.7 (`make_climb_dispatcher`), 11.4 (producer main);
  ARCHITECTURE 9.7.  Work to do (a tracking checklist, not a
  spec):
  - `dispatch.py`: expose `send_off` and `collect`, add
    `collect_next` (poll `done()`, take whichever lands first),
    make `dispatch` the send-off-then-collect-all wrapper; add
    `done()` to `_LocalFuture` (always True) and `_ParslFuture`
    (delegate to the AppFuture); a cache hit becomes an
    already-done future so hits and misses sit uniformly.
  - `build_initial_potentials.py`: rewrite `converge_by_climb`
    to the concurrent shape (per-material `in_air` + `opening`
    sets; judge a chain the moment its own rung lands); replace
    `make_dispatch_round` with `make_climb_dispatcher` (send /
    next_rung over ONE flight whose unit list accretes, so
    `flight.toml` records every rung and the per-send race is
    gone).
  - tests: the 4 orchestration tests + the dispatch-layer tests.
  Decisions locked: one accreting flight; a dispatcher object
  owning the in-flight set; hits as done futures; `on_outcome`
  now fires in LANDING order.

  Reclamation -- freeing a retired chain's workers for the
  chains still climbing -- is DESIGNED but NOT built here; it
  waits on a parallel imago (DESIGN 6.2.11 forward note;
  ARCHITECTURE 9.8).  Option (a) only keeps the door open: the
  producer tracks chains not slots (the `in_air` map does this),
  a unit MAY carry a resource field later (not added now), and
  the rung width must never enter the cache key.

  Measured payoff, so nobody re-derives it: the barrier cost
  ~2 min of ~34 in the C118 seed re-run -- small only because
  `si_cmce` was 82% of compute (1949 s of 2385 s, 28 serial
  rungs against 8-9 for the others).  It will bite when
  materials are heterogeneous rather than seven-of-eight
  identical.  **The step-size rule is the larger prize** (C118
  inc 6, C116).

  **DONE, committed 5cb6e0d.**  Every item on the checklist above
  shipped as written, and the concurrent shape has since carried
  five live seed runs without a barrier stall.  Reclamation is
  still designed-but-not-built, as this entry scoped it; the door
  stayed open, since the producer tracks chains rather than slots
  and the rung width never entered the cache key.

- [x] C121. A loen-descriptor build must skip the fingerprint
  match (makeinput recursion fix).  DESIGN 5.6.5 + 5.10.2 first,
  then PSEUDOCODE (the potential-resolution function), then the
  code in `makeinput.py` (`_obtain_pot_info`).  Chain-compliant:
  DESIGN + PSEUDOCODE before the guard is coded.

  **The failure mode.**  makeinput builds the loen input -- the
  provisional `imago.dat` a loen run reads to compute a
  bispectrum descriptor -- by running `makeinput -loeninput`.
  That build runs the 5.6.5 fingerprint match like any other, and
  in the file-dictated regime the match asks the database for its
  preferred fingerprint; when that is bispectrum, computing the
  query runs a loen descriptor computation
  (`loen_site_descriptors` in makegroups), whose first step is
  another `makeinput -loeninput`.  So the build invokes itself,
  each level nesting a `loen_pick_work/` inside the last until the
  path overflows (`OSError Errno 36, File name too long`).  The
  per-process descriptor cache never helps because every level is
  a fresh subprocess.

  **Why it is a second-run failure.**  An empty database has no
  preferred bispectrum record, so the match returns early and no
  loen run is triggered -- the first seed run into a fresh
  database succeeds and harvests potentials WITH `preferred =
  true` bispectrum fingerprints.  Every later run reads that
  populated database and takes the recursive path.  (Confirmed:
  the first success stamped `share/atomicPDB/si/s_gaussian_pot`
  with preferred bispectrum records; the next run recursed at the
  loen pre-flight.)

  **The fix.**  A loen-descriptor build -- a makeinput run given
  `-loeninput` -- always skips the fingerprint match and takes the
  default-tagged entry (5.6.5 step 3).  This is correct, not a
  compromise: the bispectrum is geometric, so the potential the
  loen run sees is irrelevant to the descriptor it produces
  (5.10.2).  The guard belongs in `_obtain_pot_info`, keyed on
  `-loeninput`, alongside the existing `-nofingerprint` and `-pot`
  skips.  `-loeninput` has exactly two callers and both are
  loen-descriptor builds -- the producer's loen pre-flight unit
  (`build_initial_potentials.py`) and the makegroups descriptor
  sub-run (`makegroups._run_makeinput`) -- so one guard on that
  flag closes both entry points at the single place the recursion
  is born.

  **DONE, committed f3ec42a**, chain-compliant (DESIGN then
  PSEUDOCODE then the guard).  The second-run failure it describes
  is gone: the Si database now holds preferred bispectrum records
  from the first seed run, and every run since has read that
  populated database and built its loen inputs without recursing.

- [x] C123. Code the bracket-then-refine mesh climb (the
  step-size rule, option 3).  DONE against DESIGN 3.12.2/3/5/6 and
  PSEUDOCODE 4e.1-4e.6, /refine-clean.  Shipped in three
  increments:
  - `mesh_climb.py`: the stride/fill/ceiling/trace primitives
    (`climb_n_rungs`, `next_fill_mesh`, `ceiling_mesh`,
    `consecutive_block`, `rung_at`); the three modes
    (PARALLEL_GRID / BRACKET_REFINE default / UNIT_STEP option);
    `max_stride` + `climb_shape` policy knobs.  The energy tests
    (`stride_is_flat`) live in `guidance_harvest` beside
    `pick_converged_climb`, single-sourced on `per_atom_ev`.
  - `build_initial_potentials.py`: the bracket-refine state
    machine (`bracket_refine_next` + `_stride_up` + `_enter_refine`
    + `new_bracket_refine_state` / `new_search_state`),
    `climb_next` dispatch, `climb_action` returns CONVERGED(rung),
    `converge_by_climb` threads the per-material search state, and
    `record_converged` records the consecutive block.  Lives in the
    producer (not `mesh_climb`) because it reads energies
    (ARCHITECTURE 9.7).
  - `curation_manifest.py`: `max_stride` + `climb_shape` join
    `KPOINT_CLIMB_KEYS`; `climb_shape` value validated against the
    known shapes.

  DESIGN fix found while coding: the refine must fill `flat_needed
  + 1` rungs above the flat stride's bottom, not one -- the bottom
  rung need not itself be settled (its lower neighbour may still be
  moving), so the first confirmable rung is often one higher.
  Without it a `flat_needed = 2` climb never converged (endless
  three-rung brackets).  Corrected across DESIGN 3.12.3 +
  PSEUDOCODE 4e.3 + code, with a regression test.

  Remaining (not code): provisional knob defaults (`max_stride`,
  the confidence thresholds) are still to be fixed by the seed
  experiment (3.12.6); the live seed re-run validates the climb
  end-to-end.  The payoff is the cold/seeding case -- si_cmce's
  ~28 rungs should fall to ~8-10; a warm seed barely brackets.

- [x] C124. Code the crystalline opening floor and retire the
  coarse-mesh gate on the near-metal bail, per DESIGN 3.12.4 /
  PSEUDOCODE 4c.2 + 4e.3 + 4e.4.  Found from the seed re-run:
  si_ia-3 (BC8 insulator) false-bailed NON_CONVERGED because its
  cold climb opened at `[1,1,1]` and the `[1,1,1] -> [2,2,2]`
  Gamma-sampling rise tripped the near-metal bail; the point-count
  gate meant to suppress it did not.  The fix floors a crystalline
  climb's opening at a per-axis cap (`crystalline_floor_axis_count`,
  default 4: densest axis gets the cap, others scale down), so the
  climb never visits the unreliable coarse regime and the bail
  needs no gate.  Surface (all bounded, inline):
  - `mesh_climb.py`: factor `counts_at_spacing` out of
    `select_axial_counts`; add `crystalline_floor_mesh`; swap the
    `metallic_min_points` PolicyThresholds field / default /
    validation for `crystalline_floor_axis_count`; `initial_meshes`
    gains an `opening_floor` arg and applies the max in the climb
    branch.
  - `build_initial_potentials.py`: `ClimbConfig` field
    `metallic_min_points` -> `opening_floor`; `build_climb_config`
    computes it (crystalline -> `crystalline_floor_mesh`, else
    None); drop the coarse-mesh guard in `bracket_refine_next`; the
    seeding call passes `config.opening_floor`.
  - `curation_manifest.py`: `KPOINT_CLIMB_KEYS` swaps the knob.
  - tests: replace the coarse-gate test with a floor test (keep
    `_gamma_noise_energy`); `_cubic_config` + monkeypatched
    `ClimbConfig` builders take `opening_floor`; assert
    `build_climb_config` floors a cubic cell at `[4,4,4]`, an
    anisotropic one lower per axis, and a non-crystalline one to
    None.  Committed e896eac.  The live seed re-run (2026-07-20,
    job 15019795) confirmed the floor's primary purpose: every
    insulator opened at its floor and converged -- si_ia-3 back
    to ~`[6,6,6]` with the false bail gone, and all six `fd-3m`
    diamond-Si allotropes at ~`[6,6,6]`.  It also overturned the
    prediction above that si_cmce "still bails cheaply": removing
    the coarse gate exposed a near-metal *runaway* instead,
    captured and analysed as C125 below.

- [x] C125. Close the near-metal dead zone the C124 seed re-run
  exposed -- RESOLVED, by classifying metals directly on the gap.
  CODE-COMPLETE down the whole chain (DESIGN 3.12.3/3.12.4/3.12.6/5.7
  -> PSEUDOCODE 4e.2/4e.3 + knobs -> code); 991 non-integration tests
  pass.  Code: `guidance_harvest.is_gapless` (replaces `stride_rose`);
  producer `_ACTION_METAL` settles + RECORDS the rung (only `ceiling`
  is non-converged now), gap check atop `bracket_refine_next`, `Rung`
  gains `gap` (from `gap_ev`), `build_climb_config` passes the knob
  directly; `metallic_rise_multiple` -> `metal_gap_threshold` (eV,
  default 0.05, checked `> 0`) across mesh_climb / curation_manifest.
  Committed 61429b9.  DEFERRED (minimal-for-now): a metal is recorded
  as a plain rung, no distinguishing flag -- the harvest (7.8) /
  dataspace (7.2) metal-flag + predictor-learning question is left
  for later, and should be settled before the guidance predictor is
  ever trained on a database that contains metals.

  **VALIDATED LIVE 2026-07-20**, twice.  Job 15026798 confirmed the
  fix directly: si_cmce read a gap of `0.0` at its very first rung,
  was declared a metal, and settled at the floor mesh `[2,4,4]` after
  a single rung instead of the 21 it had run away through -- and it
  was RECORDED, taking the producer from 6/8 to 8/8 harvested.  The
  seven insulators were untouched, converging at `[6,6,6]` as before,
  which is the outcome the gap threshold was chosen to give.  Job
  15032332 then repeated it as a clean production run with smearing
  off, harvesting 8/8 into `share/atomicPDB/` (see C91).
  C124 worked as intended and, in doing so, removed the
  *accidental* early stop that used to terminate the si_cmce
  near-metal -- the coarse `[1,1,1] -> [2,2,2]` Gamma-artifact
  rise, which tripped the near-metal bail for a reason unrelated
  to metallicity.  With that gone, si_cmce (42-atom Cmce, floor
  `[2,4,4]`) climbed 21 rungs to `[6,10,11]` without ever
  converging or bailing, and was cancelled only because it was
  still short of the per-axis ceiling (`DEFAULT_MAX_COUNT = 20`).

  **Root cause -- a dead zone between the two stop tests.**  Along
  the refining (finer-mesh) direction si_cmce's energy oscillates
  with amplitude ~1-3x the convergence threshold (`5e-4`
  eV/atom): too rough for the flatness test to latch (it needs a
  stride below 1x) yet too gentle for the near-metal bail to fire
  (it needs a finer-raises-energy stride above 50x = `0.025`
  eV/atom).  The large `+135x` / `+25x` strides in its trace are
  bracket-fills to *coarser* meshes, which the one-sided bail
  rightly ignores.  So neither test bites and the climb runs to
  the count ceiling, dragging through exactly the expensive
  high-mesh rungs the bail is meant to avoid.

  **This falsifies a specific DESIGN 3.12.3 claim** (~lines
  1898-1902: the bail "saves the expensive high meshes a
  near-metal would otherwise be dragged through -- si_cmce's
  ladder ran to thousands of k-points per rung before the count
  ceiling bit").  The bail never fires for si_cmce, so the
  section's si_cmce example must be revised as part of the fix.

  **Smearing was tried and ruled out (2026-07-20).**  Thermal
  smearing is wired end to end (engine
  `THERMAL_SMEARING_SIGMA` / makeinput `-thermsmear` + rc
  `therm_smear_main` / producer `gaussian-<width>` token), so
  turning it on is a value choice, not construction.  Three live
  si_cmce runs settle it: `0.0` (off) -> runaway, 21 rungs;
  `0.026` (room-temperature kT) -> still runaway, 16+ rungs, the
  oscillation only slightly damped; `0.1` (~4x room T) -> still
  not converging, its per-step energy changes NEARLY IDENTICAL to
  the `0.026` run (same `+7.4x` reversal at `4-6-7`).  Quadrupling
  the width barely moved the wobble, so a wider Gaussian smear is
  not the lever.  Smearing stays available via the token, but the
  default stays OFF, which keeps every insulator exact.

  **Resolution -- classify on the gap, then settle.**  The gap is
  already computed and stored (`gap_ev` in every `result.toml`)
  and separates the cases cleanly: si_cmce reads ~`0.000` at
  nearly every mesh, while si_ia-3 (`0.24`-`0.92`) and diamond Si
  (`1.1`-`1.9`) stay well above.  It is a DIRECT metal signal,
  better than the indirect rising-energy proxy the bail uses.  And
  the deliverable is a ROUGH starting potential, not a converged
  energy: a metal's energy never settles cleanly with mesh, but
  its potential at a modest mesh is a fine starting guess -- far
  better than the isolated-atom potential we use now.  So chasing
  convergence on a metal is wasted effort.  The rule:
  - As the climb proceeds, check the gap at each mesh.  The FIRST
    mesh whose gap is essentially zero (below a small threshold)
    declares the system a metal.  This is a LIVE trigger, not a
    pre-scan: a near-metal may show a small non-zero gap at coarse
    meshes and collapse to zero at a finer one.  The collapse to
    zero always eventually returns (or is already there) for a
    true metal, and that returning zero is the trigger -- so a
    material that starts at, say, `0.15` and later reads `0`
    settles at that later mesh.
  - On the trigger, STOP the convergence chase and settle at the
    current mesh (or one step further for a slightly better
    sampling), recording the result as a metal / rough potential.
    This guarantees cheap termination -- no runaway, no smearing,
    no stall heuristic.  si_cmce's gap is ~0 already at its floor
    `[2,4,4]`, so it would settle within a rung or two.
  - Insulators are unchanged: they never read gap ~0 at floor-and-
    above meshes, so they never enter the metal path and converge
    by the existing flatness rule.

  **What this simplifies away.**  The gap classifier can RETIRE
  the indirect rising-energy near-metal bail, and it makes the
  stall / two-sided-oscillation ideas we weighed earlier
  unnecessary: branch once on the gap and treat metals and
  insulators each simply.  (C124 already removed the coarse-mesh
  gate.)

  **Two small decisions to settle in DESIGN.**  (i) the gap
  threshold for "essentially zero" -- ~`0.05` eV cleanly separates
  a real metal from a small-gap insulator (si_ia-3's converged
  ~`0.25` eV sits safely above); (ii) settle at the triggering
  mesh, or `+1` step.

  **Chain / next step.**  Rewrite DESIGN 3.12.3 around gap-based
  metal detection -- replacing the falsified bail narrative -- then
  PSEUDOCODE 4e.3, then code.  Evidence preserved under
  `share/curation/workspace/wingbeats/si_cmce_64_1999/`.

- [x] C126. The reduce shell code counts atoms IN THE CELL, so it is
  not the transferable descriptor DESIGN says it is.  Found
  2026-07-21 by the C109 full-vs-prim comparison, which the defect
  crashed outright.  RESOLVED 2026-07-21 by option A (make it
  transferable).  DESIGN + CODE; DESIGN 5.2 (the `shell_code`
  record) / 5.6.5 (the consumer's match) / 5.10 (the family split).

  **What was measured.**  The same material, the same reduce recipe,
  two cells of it -- reading the neighbour geometry
  `ReduceMatcher.compute_query` actually sees (`min_dist` after
  `set_limit_dist(5.0)`), for diamond silicon `si_fd-3m_227_2001`:

      conventional (8 atoms):  2.33 x4,  3.80 x3
      primitive    (2 atoms):  2.33 x1

  `structure.min_dist` is an `N x N` MINIMUM-IMAGE matrix over the
  atoms of the cell.  `set_limit_dist` sizes the periodic search so
  each PAIR gets its shortest periodic distance, but the matrix
  still has one row per atom in the cell: no periodic neighbour list
  is ever built.  So the shell walk enumerates CELL CONTENTS, and
  the descriptor it produces is a property of the cell as much as of
  the environment.

  **Why that is a defect and not a documented limitation.**  DESIGN
  5.2 introduces the `shell_code` as the cross-structure descriptor
  and justifies its element-only neighbour multiset precisely so
  that it "would transfer to the query structures this stored
  fingerprint is later matched against (5.6.5)".  Transferability is
  the stated purpose.  A descriptor that reports four neighbours or
  one for the same atom, depending on how the curator drew the cell,
  does not have it.

  **It is already wrong in the cell we ship.**  Diamond silicon has
  4 nearest neighbours and 12 second neighbours.  The conventional
  cell reports 4 and 3: the twelve second neighbours are periodic
  images of only three distinct cell atoms, so the second shell is
  truncated by a factor of four.  The first shell is right only
  because an 8-atom cell happens to contain all four of them.  Every
  reduce record harvested so far is therefore a cell artifact that
  agrees with the physics by luck of cell size, not a coordination
  environment.

  **The bispectrum is NOT affected, and this was verified rather
  than assumed.**  The loen descriptors of the two cells are
  bit-identical across all nine channels
  (`0.4249608E+01 ... 0.3259187E+01`), because the Fortran engine
  builds a real neighbour list under periodic boundary conditions
  out to the sub_spec cutoff.  So the dedup key (5.2.3 keys on the
  preferred bispectrum) and the transferable descriptor every
  harvested entry carries are sound; the damage is confined to the
  reduce family.

  **Interim state (done, commit with this entry).**  The exhaustion
  case now REFUSES with a message naming the level, the cell's atom
  count, and the two ways out, instead of crashing with
  `'>=' not supported between instances of 'int' and 'NoneType'`
  (the exhausted search left the atom index at 0, and
  `min_dist[atom][0]` is the 1-indexed padding slot).  Note the
  crash was never prim-specific: ANY cell with `num_atoms <= level`
  hit it, including a 2-atom conventional cell.  Refusing rather
  than emitting an empty shell is deliberate -- an empty shell is a
  value the walk did not find, and inventing one would put a
  descriptor in the database that no structure produced.

  **The work.**  Decide what the reduce descriptor is FOR, then make
  it that.  If it is meant to be transferable (DESIGN's claim), the
  shell walk must run over a periodic neighbour list built to the
  sub_spec cutoff -- the same geometry the bispectrum already uses
  -- rather than over cell atoms, and every stored reduce record is
  then invalidated and must be re-harvested.  If it is meant to stay
  a cheap within-one-structure grouping key (which is what
  `group_reduce` uses it for, and where cell-dependence is harmless
  because the comparison never leaves one structure), then DESIGN
  5.2 must stop calling it transferable and 5.6.5 must stop matching
  it across structures.  Those are different descriptors and the
  chain currently claims both.

  **Chain note.**  The shell walk was specified at NO level -- neither
  DESIGN nor PSEUDOCODE described the closest-atom / thick-band
  algorithm; it was ported from the historical `group_reduce` and
  PSEUDOCODE 11.3 only delegated to `run_reduce_in_python`.  That
  absence is why a cell-dependence this basic went unreviewed.

  **RESOLUTION -- option A, make it transferable.**  Chosen after
  measuring that the change does NOT disturb grouping, which was the
  only reason to hesitate.  The `compare_walks.py` study ran both the
  old cell-atom walk and a periodic neighbour-list walk over a
  1296-atom amorphous silica model and four small crystals: on the
  glass the two agree atom-for-atom on the shells themselves, and on
  every structure -- including an 8-atom diamond cell where the shells
  differ completely (second-level counts of 3 against 12) -- the
  species PARTITION is identical.  Grouping compares atoms WITHIN one
  structure, and the old cap truncated every symmetry-equivalent atom
  the same way, so the relative comparison survives even where the
  absolute counts were wrong.  So option A corrects the descriptor
  without changing what grouping does with it, and A's walk is
  strictly more correct for grouping too -- no reason left to keep two
  descriptors (option C) or merely re-document the defect (option B).

  Written down the chain: new DESIGN 5.11 (what the descriptor IS --
  a periodic neighbour list, why that makes it transferable, the
  walk, exhaustion) with 5.11.1 recording why it replaced the
  cell-atom walk and that grouping was measured unchanged; DESIGN 5.2
  updated where it introduces `shell_code`; PSEUDOCODE 11.3's
  `compute_query` now spells out the `shellCode` walk instead of
  delegating to a named-but-unwritten helper -- closing the chain gap
  above.  Code: `ReduceMatcher.compute_query` walks the extended-cell
  images via a new `_neighbor_list` helper (a neighbour is a periodic
  IMAGE, counted once per image, the central atom's own images
  included; only distance zero is excluded); `ReduceStructureView`
  swaps `min_dist` for the `direct_xyz` / `num_atoms_ext` /
  `ext_direct_xyz_list` / `ext_to_central_item_map` the walk reads,
  all already populated by `create_min_dist_matrix`; both hand-built
  views in makeinput (`group_reduce`, `_file_reduce_query`) updated.
  No new geometry is computed -- the extended arrays already existed,
  which is what made A a day's work rather than a rewrite.

  The exhaustion guard from the earlier crash-only commit survives in
  new form: a cutoff too short to seed every level is refused (a
  cutoff problem now, not a cell-size one, since a neighbour list is
  not bounded by the atom count).  Verified on the real full-vs-prim
  diamond cells: both now report identical shells (4 nearest + 12
  second), where before they gave 4+3 and 1.  A real-structure
  regression test reads the shipped diamond fixture through the
  production matcher and asserts the physical 4-and-12 multiplicities
  -- the test that would have caught this originally.  1021
  non-integration tests pass.

  **Consequence for C109.**  The blocker is gone: adopting `cell =
  "prim"` no longer ships reduce records that disagree with the
  conventional ones, because they no longer disagree.  C109's default
  decision can now be made on cost alone.

  **Left for later (small):** the ~1.3x slower per-atom walk (it scans
  the extended list rather than a row of a matrix) is invisible at
  seed scale but could be cached per structure if a large campaign
  ever makes it matter.

