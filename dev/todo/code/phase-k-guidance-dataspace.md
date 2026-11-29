### Phase K -- historical guidance dataspace (VISION 5, ARCH 10, DESIGN 7)

The accumulation prong, post-Path-B rewrite.  Each task
wants P9 landed and the relevant DESIGN 7 subsection
consulted before code lands.  The library + predictor
(C70) is foundational; the flight-builder helper (C71)
is what makes predict-then-verify a real workflow; the
imago result.toml extension (C76) is a small Fortran-side
prerequisite for harvest; the harvest hook (C72) closes
the loop back into the dataspace; the curator helper (C73)
gates staging into canonical entries; the seed flight
(C75) trains the predictor over the chemistry surface;
the C48.3 wiring (C74) is the first major consumer.

- [x] C70. Implement `src/scripts/guidance_db.py` per
  DESIGN 7.2 / 7.4 / 7.5 / 7.6 and PSEUDOCODE P9(a)+(b).
  Two halves rolled into one library because they share
  the in-memory Dataspace:
  **I/O half.** GuidanceDataspaceError; dataclasses
  (Signature, Measured, Context, Verification, Provenance,
  GuidanceEntry, Dataspace, PredictionResult);
  `elemental_groups.toml` loader with element-to-group lookup;
  compute_signature(structure, system_type, group_table)
  building the 13-d composition_vector and the
  lattice_family one-hot; load(root) walking
  entries/<system_type>/ with all 12 validation rules
  yielding clear file/block/field error messages;
  save_entry(entry, root) using the deterministic hand-
  formatted emitter (16-sig-digit floats, fixed block
  sequence, multi-line composition vector layout,
  comma-trailing per-line array layout); the
  `<system_type>-<short_sha>` slug derivation.
  **Predictor half.** predict(dataspace, query, basis,
  functional) returning a PredictionResult; the
  system_type switch (canonical entry for non-crystalline;
  two-stage k-NN for crystalline); sub-model selection
  by (basis, functional) with the fallback chain;
  stage-1 distance d1 over composition + lattice_family
  with inverse-distance weights yielding predicted_gap,
  predicted_magnetization, confidence_1; stage-2 distance d2
  over predicted electronic character yielding
  predicted_kpoint_density and confidence_2; combined
  confidence; the is_under_trained flag whose semantics
  drive the flight-builder's wide-grid fallback.
  Tests: every validation rule fires with the expected
  message; emitter is bit-deterministic; round-trip
  load(save_entry(...)) preserves all fields; the k-NN
  distance and weight formulas produce expected scores
  on a handful of curated pairs; sub-model fallback chain
  exercised under sparse-data conditions; the canonical-
  non-crystalline path returns the expected canonical
  entry.
  Done 2026-05-29 in four tested increments: foundation
  (c7223b2: constants/dataclasses + elemental_groups.toml +
  load_elemental_groups + compute_signature/bravais),
  reader (b82d872: load + 12 rules), emitter (4593d0a:
  save_entry/format_entry, byte-deterministic), predictor
  (cddf68f: predict + two-stage k-NN).  84 tests in
  test_guidance_db.py, all green.  Three §15.2 details
  resolved against the real StructureControl: Bravais via the
  IT space_group_num ranges (hard error on the 0 = "no space
  group"); element symbols matched case-insensitively (SC
  stores them lower-cased).
- [x] C71. Implement the flight-builder helper inside
  `src/scripts/kaleidoscope/` per DESIGN 6.2.8 / 7.7 and
  PSEUDOCODE P9(c).  **Prerequisite (model catch-up):** the
  C68 code shipped `CalcUnit.calc` as `Optional[str]` and
  `Flight` with no `sweep`, but findings 2/3 (2026-05-28
  refine) moved the design to `calc: tuple[str, ...]` (one
  directory component per varied sweep axis) plus a
  `Flight.sweep: SweepRecord | None` field (DESIGN 6.2.1,
  PSEUDOCODE 13.1).  Land that model change first --
  `model.py` (calc -> tuple, add SweepRecord + Flight.sweep,
  plus a generic opaque `Flight.metadata: dict` field per
  PSEUDOCODE 15.6 -- the seam by which the flight-builder
  attaches its PredictionRecord without the dispatch core
  interpreting it, Principle 9),
  `workspace.py` (unit_run_dir splats the tuple onto the path,
  validate_flight slugs each component and keys collisions
  on the tuple, serialize_flight emits calc as a TOML array,
  a `[flight.sweep]` block, and each `metadata[key]` as a
  verbatim `[flight.<key>]` table), and the test suite -- so
  build_calc_tag has a tuple-shaped target to populate and the
  PredictionRecord round-trips through flight.toml.  This
  also implies a one-line DESIGN 6.2.1 / PSEUDOCODE 13.1
  addition (the Flight.metadata field + its serialize line),
  flagged in PSEUDOCODE 15.6.
  predict_settings(structure, options,
  dataspace, system_type, basis, functional, verify, id,
  extra_axes) returning (Flight, PredictionRecord).
  build_verification_grid(center, confidence) lays out
  the logspace grid whose width and point count scale
  inversely with predictor confidence (the 7.7 starting
  heuristics).  is_under_trained falls through to
  default_wide_kpoint_density_grid() (the 8-point bracket
  list in DESIGN 7.9).  trust mode (verify=False)
  collapses to a length-1 grid at the predicted center.
  build_calc_tag(calc_axes) emits the tree-per-varied-
  axis paths per DESIGN 6.2.4.  Tests: prediction record
  shape; high-confidence returns a 3-point tight grid and
  low-confidence returns a 6-point wider grid; log-spacing
  centered on the predicted value; empty dataspace
  returns the wide-grid default with
  policy = "wide_grid_no_prior"; trust mode returns
  length 1; tag derivation matches the 6.2.4 examples.
  **DONE.** Part A model catch-up (72a67b6): calc->tuple,
  SweepRecord, Flight.sweep/metadata, toml_line arrays,
  serialize_flight [flight.sweep]/[flight.<key>] tables.
  Part B builder (8c37c42): organized as a
  `kaleidoscope/builders/` subpackage (one module per
  builder, anticipating XANES/basis-size siblings);
  `builders/predict_verify.py` with predict_settings +
  build_verification_grid + the wide/trust paths +
  build_calc_tag.  16 tests, physics layer monkeypatched
  (no $IMAGO_DATA); full src/tests 576 passed.  C70
  predictor confirmed present (the §15.5 "in progress" note
  was stale).  Unblocks C72.
  **Deferred to C74** (PSEUDOCODE-15.6 elisions resolved with
  documented defaults, none affecting C71's tested logic):
  (a) `imago_commit` is producer-injected via options, not
  yet sourced -- a build-identity concern shared with C78;
  (b) when `structure` is a pre-loaded StructureControl the
  caller must pass an explicit `id` and the key-file source
  falls back to `imago_skl`; (c) `predict_settings` takes an
  optional `root` kwarg (15.6 left the flight root to the
  caller).  Also (from C76, still open for C72): the
  predictor's spin character should key on
  total_magnetization, not spin_polarization.
- [x] C72. Implement `src/scripts/guidance_harvest.py`
  per DESIGN 7.8 (harvest half) and PSEUDOCODE P9(d).
  Walks each structure's verification sub-grid, parses
  each converged calc's result.toml for the measured
  electronic-structure quantities (gap_ev, gap_kind,
  total_magnetization) plus total_energy for the
  convergence test, picks the converged grid point per
  the two-sided delta-below-threshold rule (DESIGN 7.8
  step 3c), SKIPs and tags `prediction_mismatch = true`
  on non-convergence at the top, recovers
  predictor_confidence and predictor_neighbor_ids from
  the flight's [flight.prediction] block, builds a
  rich GuidanceEntry, and writes it to
  staging/<system_type>/ via save_entry().
  **DONE.**  Settled the three-source "Model 1" sourcing
  with the programmer (2026-05-30): flight.toml = the
  plan (units, sweep, prediction; each grid point's kpd
  decoded from its `kpt-density-<int>` calc tag, since
  options are not persisted); result.toml = per-run facts
  (total_energy, gap_ev, gap_kind, total_magnetization,
  and a NEW `scf_threshold` field added to ImagoResult +
  the wingbeat writer); the structure .skl = structural
  facts (cell_atom_count, cell_volume_per_formula_unit in
  Bohr^3, Z=1).  Conventions: `metric_threshold =
  scf_threshold`; `imago_commit` falls back to "unknown".
  `spin_polarization` is recorded as 0.0 (not measured) --
  the predictor's spin character was switched to the
  intensive magnetization `|M|/N_atoms` (guidance_db
  stage1/stage2; `predicted_spin_pol` renamed
  `predicted_magnetization` across guidance_db /
  predict_verify / DESIGN 7.6-7.7 / ARCH 10 / PSEUDOCODE
  15; AFM-blindness noted in DESIGN 7.10).  Added
  `read_flight_toml` + `flight_id_of` to
  kaleidoscope.workspace.  Tests: test_guidance_harvest.py
  (16, synthetic workspaces, no $IMAGO_DATA) covering the
  converged / two-sided-delta / mismatch / record-recovery
  / trust-mode / non-crystalline / no-sweep paths, plus
  read_flight_toml round-trip + 3 intensive-magnetization
  predictor tests.  Full src/tests 594 passed.  Registered
  guidance_harvest.py in scripts CMakeLists.
- [x] C73. Implement `src/scripts/guidance_promote.py`
  per DESIGN 7.8 (curator half).  Four modes:
  interactive review (default), `--auto-promote` (with
  the middle-60%-of-grid + top-three-energy-variance
  rule from DESIGN 7.8), `--all`, `--dry-run`.
  Interactive printed summary covers signature,
  measured, verification, provenance.  Tests exercise
  each mode against a synthetic staging directory.
  **DONE.**  Implemented faithfully to PSEUDOCODE 15.7
  (no design deviation): `auto_promote_ok` (the three
  conditions: mid-60%-of-grid convergence,
  top-three-energy population variance <
  metric_threshold*10, gap_ev/gap_kind consistency, all
  read from the staged file alone); `move_to_entries`
  (a rename, refusing a destination collision);
  `format_summary`; `_ask_choice` (p/s/d, empty ->
  SKIP); the `promote(db_root, mode, *, ask, output)`
  driver returning (entry_id, action) records with
  `ask`/`output` injected for testability.  Reuses
  `guidance_db.load_entry` for schema validation.
  Registered in scripts CMakeLists.  Tests:
  test_guidance_promote.py (14) -- the rule's accept +
  four reject paths, variance, move/collision, and all
  four driver modes against a save_entry-built staging
  dir.  Full src/tests 608 passed.
- [ ] C74. Wire the kaleidoscope flight-builder helper
  (C71) into the C48.3 producer.  Replaces the current
  "user picks settings up front" pattern with predict-
  then-verify: for each reference solid in the curation
  manifest, build_kpoint_convergence(...) returns a
  verification sub-grid Flight, kaleidoscope dispatches it,
  the harvest hook reads back both the converged potential
  (for the C48.3 deliverable) and the rich measured
  quantities (for guidance contribution).  Bundled with
  C48.3 once C70+C71+C72+C76 are in place.
  **BLOCKING OPEN DESIGN QUESTION -- RESOLVED 2026-06-12,
  Option B (per-record sub-model), single-source variant.**
  The (basis, functional, kpoint_integration) sub-model is
  carried ONLY on each per-structure PredictionRecord and is
  NOT duplicated into sweep.fixed_axes (which is now {} for
  builder flights) -- one home, no drift, no reader
  confusion.  The harvest reads the sub-model per-id from the
  record; a structure with NO record is SKIPPED (the record
  is the sole source of both system_type and the sub-model,
  so the old fixed_axes read AND the "default crystalline"
  fallback are both retired).  Propagated this session
  (DESIGN 6.2.8 steps 5/6 / 6.2.9 / 7.7 steps 5/6 / 7.8
  step 3 guard + 3f; PSEUDOCODE 15.6 dataclass + builder
  SweepRecord={} + record, 15.7 harvest skip + per-id reads).
  Matching CODE rides with C74 proper: add
  basis/functional/kpoint_integration to
  predict_verify.PredictionRecord; set them in the builder;
  make the builder's SweepRecord fixed_axes empty; switch
  guidance_harvest's context read onto the per-id record;
  add the no-record skip; drop the crystalline default.
  **Update the test fixtures regardless of size** (record-
  less synthetic flights must now attach a record or be
  recognized as skipped).
  Also clarified (same session) that a sweep-less / one-off
  calc is not blocked: it is a length-1 sweep, harvested for
  the potential deliverable (5.7) and skipped for guidance
  staging; guidance for a known density is seeded manually
  (DESIGN 7.8 intro / 7.9).
  **PROGRESS (2026-06-12): incr 1 (builder, 94ba551) + incr 2
  (harvest, 838878d) DONE -- the fully unit-testable layers,
  612 passed.**  Incr 1 = the #7 renames (predict_verify.py ->
  kpoint_convergence.py, predict_settings ->
  build_kpoint_convergence, predicted_value ->
  predicted_kpoint_density, + import sites), the per-record
  sub-model + empty fixed_axes, the per-id
  metadata["predictions"] stash, and the curator-override
  (center) path.  Incr 2 = the harvest per-id read + no-record
  skip + crystalline-default retired + #8 (gap required via
  _require_field) + len==1 single-point skip + the rts/rt
  rename.  **Incr 3 DONE (3a manifest 55376bb, 3b CalcUnit.kind
  349efc7, 3c producer pipeline 7016ff9):** load_manifest_v2
  rule 2 now requires system_type (4-value domain) +
  basis/functional/kpoint_integration on ReferenceSolid;
  CalcUnit.kind + the harvest kind=="convergence" filter; and
  the full three-phase producer (materialize_structure [Option
  A], make_producer_options, pick_converged_unit,
  extract_potential, the run-log/provenance helpers,
  curation_executor, the CLI) wired predict->dispatch->harvest
  with the guidance contribution.  The ipdb emitter gained
  dict/array provenance support (first Imago-source entry) +
  the system_type forensic extra.  imago_commit injection (C71
  deferral) landed via _git_sha.  **C74 is CODE-COMPLETE,
  full suite 630 passed** -- the toolchain seam (dispatch /
  extract_potential per-site scfV / COD fetch / force cache
  bypass) is injected + mocked in tests and needs a live Imago
  run on the cluster to validate end-to-end.  STILL DEFERRED:
  build_loen_units / harvest_fingerprints stub to [] pending the
  C54 matcher registry + C60 fingerprint harvest.
  **LIVE SMOKE RUN 2026-06-13 surfaced the makeinput/imago
  option-contract gap** (the validation C74 was waiting on).  The
  first live producer run aborted every unit with `unknown
  makeinput option: 'basis'`: the producer emits one options
  dictionary forwarded to both a strict makeinput and a lenient
  imago, but 6 of its 7 keys do not match makeinput's real argparse
  dests, and `basis` is an imago run-time selection (makeinput
  writes all bases into imago.dat), not a makeinput setting at all.
  **Resolved in DESIGN 6.2.10** ("option-contract seam") + a 6.3.6
  pointer; propagated to DESIGN 6.2.2 / 5.7 and PSEUDOCODE 11.4 /
  13.2 / 14.4.  Decisions: the **wingbeat** owns the split; the
  **producer** emits dest-keyed, coded options; SCF convergence
  threads like xccode via a new makeinput `-converg` dest; routing
  is by each tool's recognised-key set, so `basis` can migrate to
  makeinput later without reworking the seam.
  **Refinement (during the code work): the two-dictionary split.**
  Wiring (b) surfaced a conflict between 6.2.10 (producer emits
  dest-keyed options) and 6.2.8 (the builder reads the human
  basis/functional/kpoint_integration FROM options for the
  predictor + record): one shared dict cannot be both coded (for
  the tools) and human (for the builder).  Resolved with the
  programmer as a **two-dictionary** design -- `options` carries
  tool-facing coded keys only, and a separate `submodel` dict
  ({basis, functional, kpoint_integration}, the established name)
  carries the human physics names into `build_kpoint_convergence`.
  Only the basis appears in both channels (as `submodel["basis"]`
  and `scf_basis`), which is intrinsic and benign; `functional` /
  `kpoint_integration` carry different values in each and never
  collide.  Propagated to DESIGN 6.2.8 (signature + predict +
  record reads) / 6.2.9 (input-channel note) / 6.2.10 (decision-2
  "physics names feed the builder through their own channel") / 5.7
  (step 3b) and PSEUDOCODE 11.4 + 15.6.  **Follow-on CODE
  (rides with the live-validation step of C74):** (a) add makeinput
  `-converg` (dest `converg`, overrides rc `converg_main`); (b)
  rewrite `make_producer_options` to emit the dest-keyed vocabulary
  (functional->xccode, kpoint_integration->scfkpint, basis->
  scf_basis, scf_threshold->converg, shift->kpshift) as TOOL-FACING
  keys only, AND give `build_kpoint_convergence` a separate
  `submodel` dict arg ({basis, functional, kpoint_integration}) for
  the predictor + PredictionRecord, so the physics names never enter
  `options` (the two-dictionary split, DESIGN 6.2.8/6.2.9/6.2.10);
  the producer builds `submodel` from the ref and passes it; (c)
  export
  `imago.OPTION_KEYS` + a `CACHE_ONLY_KEYS` set from
  `kaleidoscope.wingbeats`; (d) move the
  partition into `ImagoWingbeat.run`, retire the shared-options
  `run_structure` call; (e) `_KEY_SCALAR_NAMES` ->
  `("converg", "imago_commit")`; (f) harden `pick_converged_unit`
  against a missing `result.toml` (treat a failed / result-less
  unit as non-converged, reading `status.toml`).  Reminder: the
  pinned `kpoint_spec.density` builds a 3-point tight grid, not a
  single point; re-run needs `--force` or a cleared
  `$IMAGO_DATA/curation/workspace/`.
  **Follow-on code (a)-(f) DONE + tested (2026-06-13, full suite 640
  passed).**  Includes the two-dictionary `submodel` refinement
  (DESIGN 6.2.8/6.2.10).  makeinput grew `-converg`;
  `make_producer_options` now emits dest-keyed coded tool settings
  only (functional->xccode, kpoint_integration->scfkpint via a
  smearing-aware mapper, basis->scf_basis, scf_threshold->converg,
  shift->kpshift) while the builder takes the human sub-model in its
  own `submodel` dict; `imago.OPTION_KEYS` +
  `wingbeats.CACHE_ONLY_KEYS` exported; `ImagoWingbeat.run`
  partitions options across makeinput/imago and drops the cache-only
  build identity (retiring the shared-options `run_structure` call);
  `_KEY_SCALAR_NAMES` keys on `converg`; `pick_converged_unit` reads
  `status.toml` first and skips failed/result-less units.  **What
  remains for C74: the live cluster smoke run** to validate the seam
  end to end (the `jobs/c74_si_test/` manifest, re-run with `--force`
  per the reminder above).  C54 and the C60 light half (the reduce
  fingerprint harvest) are done; only the C55/C58 bispectrum half of
  the harvest remains stubbed.
- [ ] C75. Seed `share/historicalGuidanceDB/entries/`
  via a deliberate stratified seed flight.  ~150-250
  calculations covering the chemistry surface
  representatively rather than at random: for each
  pair of element groups (alkali x halide, TM x
  chalcogen, group_iv x chalcogen, etc.) and each common
  stoichiometry pattern (binary AB, A2B, ABO3
  perovskite), pick 3-5 representative COD entries.
  Avoids over-sampling Si compounds and under-sampling
  heavy elements + actinides + lanthanides.  Plus the
  three day-1 canonical entries seeded manually for
  amorphous, nanostructure, and molecular system_types
  per DESIGN 7.9.  Uses kaleidoscope wide-grid sweeps
  (no prior available); harvest via C72; promotes via
  C73 `--auto-promote` so the curator reviews only
  ~20% outliers.  This is the bootstrap that makes the
  predictor non-trivial for the crystalline subtree
  from day-2 on.  Needs cluster time and is a real
  sub-project of its own: stratified-sampling design,
  COD query scripting, allocation budget, post-seed
  calibration of the k-NN tuning knobs per DESIGN 7.10.
- [x] C76. Surface the electronic-structure quantities the
  guidance harvest (C72) needs by making the **iteration
  file the single primary read surface** (programmer
  guidance, 2026-05-29).  It already carries `total_energy`
  and -- spin-polarized runs only -- the magnetization
  column.  Add to the iteration data: `gap_ev` + `gap_kind`
  -- the raw none/direct/indirect electronic-character
  signal that feeds the two-stage predictor.  (dos_at_fermi
  was considered and dropped 2026-05-29: gap/gap_kind alone
  carry the character signal.)  Putting these in the
  iteration data means any
  plain SCF run yields them, so the harvest never has to
  decide whether to run `-scfdos`.  `imago.py` extends its
  iteration-file parser (the primary read), populating
  `result.toml` from it.  Each field optional in the
  guidance schema (a non-spin calc omits magnetization).
  Small Fortran-side change to the iteration-file writer +
  the imago.py parser (DESIGN 6.1).  Prerequisite for C72.
  NOTE: gap / spin depend on the k-point integration
  method, now recorded as Context
  `kpoint_integration` and part of the predictor sub-model
  key (DESIGN 7.2/7.6); the harvest fills it from the flight
  options.
  **Python half DONE (16156a4):** imago.py reads the fixed
  8-column row (col 6 Mag._Mom. -> total_magnetization, col 7
  gap Hartree -> gap_ev in eV, col 8 code -> gap_kind via
  {0:none,1:direct,2:indirect}), length-gated for pre-gap
  files; ImagoResult + the wingbeat result.toml serializer
  carry the fields.
  **Fortran half DONE (f44e6dd):** populate.F90 computes the raw
  gap (CBM-VBM, a.u.) + kind from the sorted spectrum (kpoint
  recovered via the existing 1+(index-1)/(numStates*spin)
  idiom); potentialUpdate.F90 writes the fixed 8-column row in
  both spin branches with explicit 1x field separators (no
  column collisions); imago.F90 emits a single 8-column header.
  Metal detection uses a dedicated `metalGapThresh = 1.0e-3`
  a.u. (~0.027 eV ~ kT, NOT smallThresh) so finite-mesh metal
  artifacts collapse to a zero-gap metal -- see DESIGN 6.1.
  gap_kind code order confirmed against GAP_KIND_BY_CODE
  (0 metal/1 direct/2 indirect).  Verified end to end: diamond
  -> 0.184 a.u. ~ 5.0 eV, kind 2 (indirect); aluminum -> 0.0,
  kind 0 (metal).  C76 COMPLETE; unblocks C72.
- [ ] C92. Make historical guidance reachable from an INDIVIDUAL
  Imago run, not only through a flight.  Today the predictor
  (`guidance_db.predict`) is consumed exclusively by the
  flight-builder helper (`build_kpoint_convergence`, C71), so a
  user who wants to run one structure must hand-write a flight to
  borrow the cluster's accumulated guidance.  Provide a direct
  path: EITHER a `-guidance` switch on `makeinput.py` (load the
  dataspace, build the Signature query from the structure +
  settings, call `predict`, and fill the k-point density from the
  prediction unless the user pinned one explicitly) OR a thin
  standalone tool (`predict_settings.py`) that takes a structure +
  the calculation settings and prints the recommended settings for
  the user to apply by hand.  Decision pending on switch-vs-tool
  (the makeinput switch is the lower-friction default; the standalone
  tool keeps makeinput free of a dataspace dependency).  Must reuse
  the same predict-then-fallback contract as the flight path
  (under-trained -> wide-grid default, DESIGN 7.9) so individual and
  flight runs never disagree.  Needs a seeded dataspace (C75) to do
  anything useful, but the wiring is independent of the seed.

