## PSEUDOCODE

- [x] P11. Write pseudocode for the runtime output control
  facility and the citation banner (ARCHITECTURE 12, DESIGN
  10).  Written 2026-07-28 as PSEUDOCODE 17.  THREE modules,
  not the two ARCHITECTURE 12.4 planned: one module holding
  both the identity block and the methods registry closes the
  Fortran cycle O_CommandLine -> O_Banner -> O_KPoints ->
  O_CommandLine, because kpoints.f90:1093 already uses
  O_CommandLine.  The split falls on the seam DESIGN 10.2 drew
  -- a block that prints before the work begins can depend on
  nothing the work produces -- so O_Banner keeps the identity
  block and depends only on O_Verboseness, while a new
  O_MethodCitations holds the registry and may read engine
  state freely.  ARCHITECTURE 12.4 corrected to match; that is
  the legitimate upward edit, since the constraint is factual
  and was only visible at this level.  Also settled here: the
  category table pairs name with bit implicitly (bit = row
  index - 1), so no second column can drift; `normal` and
  `none` are reserved set-valued aliases, not categories;
  tokens combine by union and nothing subtracts; matching is
  case-insensitive; every failure path warns to unit 20 and
  continues, unlike elementData's fatal IMAGO_DATA check.  The
  read and write formats must be '(a)' and never list-directed,
  or every line of art shifts one column right of the len=51
  timestamp rules; and the read buffer is 132, not 51, because
  the citation lines run to 64 today and would truncate.  Two
  registry entries, not three: UFF appears nowhere in
  src/imago/, so the Rappe reference belongs to the Python
  force-field path and an entry for it would be dead on
  arrival.  Feeds C133.
- [x] P1. Transcribe exact Bloechl middle-range DOS formula
  for e2 <= E < e3 (PSEUDOCODE 2, Bloechl eqs. 14-16)
- [x] P2. Transcribe cornerIntgWt_LAT formulas for partial
  properties (PSEUDOCODE 3a, derived from first principles)
- [x] P3. Write pseudocode for angle clustering and force
  constant computation: greedy cluster-by-triplet, K from
  geometric mean of arm bond stiffnesses, integration
  into create_lammps_files and normalize_types
  (PSEUDOCODE 10, DESIGN 4.8.3-4.8.8)
- [x] P4. Write pseudocode for initial SCF potential
  database: TOML reader with six-rule validation
  (11.1), deterministic hand-formatted emitter (11.2),
  makeinput.py lookup with fallback chain (11.3),
  build pipeline (11.4), and validation harness
  (11.5) (PSEUDOCODE 11, DESIGN 5)
- [x] P5. Write Phase-2 pseudocode for the matcher
  protocol and the new selection path: matcher base
  class plus `ReduceMatcher` / `BispecMatcher`
  concrete subclasses (ARCHITECTURE 8.9); registry
  lookup; preflight coverage check (DESIGN 5.6.3 step
  4); species-pass composition with `scope=NAME`
  spatial reference resolution (DESIGN 5.6.4);
  manifest-entry pick per species via fingerprint
  match, similarity floor, default-tag fallback
  (DESIGN 5.6.5); type-pass inheritance from parent
  species (DESIGN 5.6.6); the Fortran-side loen flow
  (DESIGN 5.10; since revised to the makegroups
  sequence -- no nested bootstrap or recursion guard).
  Update existing PSEUDOCODE 11.3 to reflect the
  Phase-2 selection flow rather than the Phase-1
  literal-label flow.  Done 2026-05-19: PSEUDOCODE
  11.3 expanded into seven sub-sections (11.3.a
  matcher protocol; 11.3.b preflight + coverage
  check; 11.3.c species pass with scope resolution;
  11.3.d entry pick with three-step precedence;
  11.3.e type pass with XANES split; 11.3.f the loen
  flow -- since revised to makegroups; 11.3.g driver)
  and 11.4 was
  refreshed to schema v2 in the same pass (manifest
  rules 1-9, is_cached_v2 with field-by-field +
  byte-compare, fingerprint harvest split between
  Python-side and Fortran-side matchers, default tag
  carried into PotentialEntry).

### Kaleidoscope prong (VISION Goal 4, ARCHITECTURE 9)

- [x] P6. Write PSEUDOCODE for the imago.py callable API
  (DESIGN 6.1, D11): the `ImagoResult` dataclass and
  `RunStatus` enum (6.1.2); the `run_prepared` and
  `run_structure` entry points and the CLI wrapper's
  parse-argv / pick-mode / translate-result-to-exit-code
  split (6.1.3); the private run core with cwd-restore
  discipline and the returned-status-vs-raised-error
  boundary (6.1.4); the per-run-dir lock lifecycle and
  the within-run-dir checkpoint short-circuit yielding
  SKIPPED (6.1.5).  Resolve the 6.1.6 open details where
  pseudocode forces the choice: the per-job-type
  `outputs{}` key enumeration factored out of the
  `_manage_*_output` helpers, and the iteration/energy
  parse sources.  Foundation for C63.

  Done 2026-05-21.  Landed as PSEUDOCODE section 12
  (12.1 result/status; 12.2 the `project_home_outputs`
  single-source-of-truth output-name table; 12.3 entry
  points + CLI wrapper with the `ScriptSettings`
  from_command_line/from_options split; 12.4 the
  reentrant `_run_core` with lock lifecycle, cwd restore
  in `finally`, and the raise-vs-return error boundary;
  12.5 harvesting).  Two facts grounded against the code:
  `safe_append` skip is 1-based so the iteration file has
  ONE header line written only on first creation, and
  reruns append data rows.  P6 surfaced a gap DESIGN
  6.1.2 had assumed away -- the driver only checks fort.2
  (ran-without-abort), with no converged-vs-ceiling
  signal -- and resolved it WITHOUT a Fortran change: read
  the iteration file's last data row once for the
  convergence metric (col 4, vs the line after
  CONVERGENCE_TEST in imago.dat), the total energy (col
  5), and the per-run iteration count (col 1, a counter
  that resets each SCF run so appends never inflate it).
  Note for the next refine: DESIGN 6.1.6 correctly
  pre-deferred these to the pseudocode pass (no drift),
  but a refine may want to record in DESIGN 6.1.2 that
  NOT_CONVERGED is now backed by the col-4/CONVERGENCE_TEST
  mechanism.
- [x] P7. Write PSEUDOCODE for the kaleidoscope flight
  wingbeat (DESIGN 6.2, D13): the `CalcUnit` / `Flight`
  data model and `flight.toml` serialization (6.2.1);
  the `Wingbeat` protocol and `WingbeatOutcome`, with
  `ImagoWingbeat` mapping `ImagoResult` and persisting
  `result.toml` (6.2.2); the Parsl per-unit dispatch with
  per-future exception capture for complete-and-report
  (6.2.3); the workspace id/`<calc>`/`status.toml`
  scheme (6.2.4); the cache hit-test (scalar-field
  compare + key-file byte-compare) and resume-as-re-run
  (6.2.5); the `FlightReport` and client-side harvest
  handoff (6.2.6).  Foundation for C68.

  Done 2026-05-21.  Landed as PSEUDOCODE section 13,
  helpers-first then driver: 13.1 data model
  (CalcUnit/KeyFields/Flight) + serialize_flight;
  13.2 Wingbeat protocol + WingbeatOutcome + ImagoWingbeat (calls
  the §12 API, persists result.toml, maps status ->
  ok/detail); 13.3 unit_run_dir + validate_flight (slug
  rule, <calc> derivation, collision abort) + status.toml
  read/write; 13.4 is_cache_hit / cache_key_matches
  (verbatim scalar compare + key-file byte-compare, no
  hashing) / write_cache_key; 13.5 dispatch +
  dispatch_unit (hit -> completed_future; miss -> queued
  + python_app) + execute_wingbeat_task + collect_future (the
  ParslTaskLost -> "lost" vs worker-exception -> "failed"
  split, per-future capture); 13.6 ReportEntry /
  FlightReport / report_entry_from_status + the
  client-side harvest_converged_potentials example fixing
  the C48.3 producer contract.  All five PSEUDOCODE items
  for the kaleidoscope prong (with §12) now done; the
  D11/D13 design + pseudocode chain is complete and
  consistent.  Next: code -- C63 (imago.py API, P6/§12)
  then C68 (kaleidoscope, P7/§13), then C69 + C48.3.
- [x] P8. Write PSEUDOCODE for the makeinput callable build
  API (DESIGN 6.3, D15): the `ScriptSettings`
  from_command_line / from_options split sharing reconcile
  (6.3.3); `build_run_dir(structure, options, wingbeat_dir)` with
  skl staging and the chdir / restore-in-finally cwd
  discipline (6.3.4); `build_inputs(settings, sc)` factored
  out of main() so CLI and API share one build sequence;
  the CLI wrapper's parse-argv / build / translate-error
  split and the `MakeinputError` raise-vs-sys.exit boundary
  (6.3.2, 6.3.5); and `imago.run_structure` as build_run_dir
  -> run_prepared (6.3.6).  Resolve the 6.3.7 open details
  pseudocode forces: the options-dict normalization of the
  multi-valued flags (reduce / target / block / xanes) into
  the args namespace reconcile expects.  Foundation for
  C68(a).

  Done 2026-05-21.  Landed as PSEUDOCODE section 14: 14.1
  the ScriptSettings split + build_args_namespace, with the
  multi-valued-flag normalization pinned (client supplies
  the same list-of-token-lists shape argparse yields, placed
  under args.<dest> verbatim, so a dict-described and a
  flag-described run are byte-identical after reconcile);
  14.2 build_inputs (main()'s body, one shared definition)
  and build_run_dir (skl staging + chdir/restore-in-finally,
  lock-free since the per-run-dir lock is taken later by
  _run_core); 14.3 the cli_main wrapper with record_clp
  CLI-only and MakeinputError -> exit code; 14.4 the
  completed run_structure.  Also reconciled §12.3's
  run_structure (P6 wrote it calling _run_core directly) to
  call run_prepared, matching DESIGN 6.3.6 and §14.4 -- no
  functional change (the dir exists post-build), removes
  chain drift.  Next: code -- C68(a).

### Historical guidance dataspace (VISION 5, ARCH 10, DESIGN 7)

- [x] P9. Write PSEUDOCODE for the historical-guidance
  dataspace library, the predictor, the flight-builder
  helper, and the harvest pipeline (DESIGN 7, D16).  Four
  blocks:
  (a) **Library + I/O.**  load() walking
  entries/<system_type>/ with all 12 validation rules
  yielding clear file/block/field error messages; the
  elemental_groups.toml loader and the element-to-group lookup;
  compute_signature(structure, system_type) producing the
  13-d composition_vector via atom-fraction + the
  lattice_family one-hot; save_entry() with the
  deterministic hand-formatted emitter (16-sig-digit
  floats, fixed block sequence, multi-line composition
  vector layout, comma-trailing array layout) and the
  `<system_type>-<short_sha>` slug derivation; the
  in-memory Dataspace partitioned by system_type.
  (b) **Predictor (DESIGN 7.6).**  The system_type switch
  (canonical entry for non-crystalline; two-stage k-NN for
  crystalline); sub-model selection by (basis, functional)
  with the (basis -> functional-family -> overall pool)
  fallback chain; stage-1 distance d1 over composition +
  lattice_family with inverse-distance weights;
  predicted_gap + predicted_magnetization + confidence_1
  via weighted variance; stage-2 distance d2 over predicted
  electronic character with inverse-distance weights;
  predicted_kpoint_density + confidence_2; combined
  confidence; PredictionResult assembly including the
  is_under_trained flag.
  (c) **Flight-builder helper in
  src/scripts/kaleidoscope/.**  predict_settings(structure,
  options, dataspace, system_type, basis, functional,
  verify, id, extra_axes) per DESIGN 6.2.8; the
  build_verification_grid(center, confidence) widening
  function; the wide-grid fallback for is_under_trained;
  the trust-mode (verify=False) length-1 grid;
  build_calc_tag(calc_axes) emitting the
  tree-per-varied-axis paths per DESIGN 6.2.4;
  PredictionRecord attachment to the flight.
  (d) **Harvest pipeline (guidance_harvest.py).**  Group
  CalcUnits by id; sort each verification sub-grid by
  k-density; parse result.toml for each converged calc
  (gap_ev, gap_kind, spin_polarization,
  total_magnetization, total_energy);
  pick the converged grid point with the two-sided
  delta-below-threshold rule (DESIGN 7.8 step 3c);
  SKIP-and-tag-prediction_mismatch on non-convergence at
  the top; recover predictor_confidence and
  predictor_neighbor_ids from [flight.prediction];
  build a GuidanceEntry; write it to
  staging/<system_type>/ via save_entry().  Plus a
  smaller block describing guidance_promote.py's three
  modes (interactive review default, --auto-promote with
  the middle-60%-of-grid + top-three-energy-variance
  rule, --dry-run).
  Foundation for C70-C73.

  Done 2026-05-28.  Landed as PSEUDOCODE section 15, in
  seven subsections: 15.1 constants + the 7.4 dataclasses
  restated in field order (Verification carries the new
  grid_energies); 15.2 load_elemental_groups + compute_signature
  with the CRYSTAL_SYSTEM_TO_FAMILY map (trigonal lumped
  into hex per 7.10); 15.3 load() + load_entry/
  load_verification enforcing all 12 rules with file/
  block/field messages; 15.4 the hand-formatted emitter
  (save_entry, short_sha slug, format_entry, the float-
  array layout); 15.5 the predictor (predict switch,
  predict_non_crystalline, select_submodel three-tier
  fallback + functional_family, the shared knn_weights,
  stage1/stage2 with d1/d2 + variance confidences);
  15.6 the flight-builder helper (PredictionRecord,
  default_wide_kpoint_density_grid, logspace +
  build_verification_grid, encode_axis_value/
  build_calc_tag, predict_settings, standard_key_fields);
  15.7 harvest_flight + pick_converged and promote +
  auto_promote_ok.  Two design decisions the pseudocode
  forced, both pre-cleaned in DESIGN/ARCH before P9 was
  written (commits 7976c05 + 194b041): the predict() seam
  (free function predict(dataspace, query, basis,
  functional), not a stale db.predict method) and the
  grid_energies array (so auto-promote runs from a staging
  file alone).  One smaller pinning surfaced WHILE writing
  P9 and is recorded inside 15.6: the PredictionRecord
  reaches flight.toml via a generic opaque Flight.metadata
  dict that serialize_flight emits verbatim as
  [flight.<key>], keeping the dispatch core domain-agnostic
  (Principle 9).  The doc-level definition is now in place
  (the metadata field + serialize loop added to DESIGN 6.2.1
  + PSEUDOCODE 13.1, 2026-05-29); only the model.py
  implementation of that field remains, as part of C71's
  model catch-up.

### Resource & cost dataspace (VISION 6, ARCH 11, DESIGN 8)

- [ ] P10. Write PSEUDOCODE (new §16) for the resource & cost
  dataspace, paralleling §15.  Four blocks: (a) **library +
  I/O** -- load() walking entries/<hardware_fingerprint>/ with
  all 12 validation rules and file/block/field error messages;
  the hardware_registry.toml loader + the fingerprint recipe
  (8.5); the three registry validators (execution / build /
  resource) with the unknown-key-fails-loudly rule; save_entry()
  with the deterministic hand-formatted emitter and the
  two-layer build record (coarse knobs + verbatim
  compile_string); the Observation dataclass + the
  ResourceDataspace partitioned by fingerprint.  (b)
  **Predictor (DESIGN 8.6)** -- the per-(fingerprint,
  build-bucket) physics-informed power-law fit in
  secular_dimension (log-log least squares recovering the
  exponent), the parallel + spin corrections, the k-NN fallback
  for thin groups, and the censored (oom / timeout bound)
  handling.  (c) **Provisioning consumer** -- predict
  mem/disk/walltime for a proposed config + safety margin ->
  SLURM request; the cold-start fallback for empty or
  under-populated fingerprints (8.8).  (d) **Harvest** --
  resource_harvest.py joining the four capture sources (8.7),
  one Observation per run dir, censored failed-run staging,
  staging-then-promote.

---

