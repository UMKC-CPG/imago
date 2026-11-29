### Phase J -- kaleidoscope flight infrastructure (VISION 4, ARCH 9)

The shared submit / track / harvest infrastructure.
Its first client is the C48 potential-DB producer
(C48.3 is blocked on a usable slice of this phase),
but it is general -- convergence sweeps, the C50 bench
harness, and future AIMD / high-throughput screening
are all clients.  Each task wants its DESIGN (D11-D14)
and PSEUDOCODE landed before code.

- [x] C63. Refactor imago.py to expose the callable API
  (ARCH 9.2, D11): the CLI becomes a thin wrapper;
  support both entry modes (prepared dir; structure +
  options); preserve checkpoint and lock behavior.
  Foundation for C65 and C68.

  Done 2026-05-21 (core; run_structure wiring folded into
  C68 per programmer decision).  Implemented PSEUDOCODE §12
  in imago.py -- RunStatus /
  ImagoError / JobIdentity / ImagoResult (12.1); the
  ScriptSettings split into from_command_line /
  from_options sharing reconcile(), with parse_command_line
  taking optional argv (12.3); project_home_outputs (12.2);
  the harvest helpers _read_scf_threshold /
  _last_data_row / _harvest_result reading the iteration
  file's last row for verdict/energy/count (12.5); the
  reentrant _run_core with the per-run-dir lock, cwd
  restore in finally, and the SystemExit->FAILED /
  ImagoError contract boundary (12.4); run_prepared; and
  main() rewritten as the thin CLI wrapper.  15 new tests
  in src/tests/test_imago_api.py; full unit suite green
  (224 passed).
  DEFERRED -- run_structure (structure-and-options mode) is
  an explicit stub that raises: it needs a makeinput
  "build a run dir" API that does not exist yet, which
  lands with C64 (ASE-free StructureControl factory) and
  C68 (kaleidoscope's makeinput->API dispatch, ARCH 9.4).
  Proposal: fold the run_structure wiring into C68 and
  treat the rest of C63 as done.
  Two intentional changes to record: (1) the CLI now exits
  non-zero on SCF NON-convergence (the old driver checked
  only fort.2 = ran-without-abort and exited 0); (2)
  reused_checkpoint / SKIPPED are not yet surfaced (the
  Fortran's within-run-dir checkpointing is preserved
  unchanged, but no Python-visible completion marker exists
  to report it), so they stay False/absent for now.
- [x] C64. Add the ASE-free StructureControl factory to
  structure_control.py (ARCH 9.3, D12): build a
  StructureControl from (lattice, fractional coords,
  element symbols).  No ASE import; shared by C65 and
  C67.
- [ ] C65. Implement ase_imago.py ImagoCalculator (ARCH
  9.3, D12): calls the C63 API; the Atoms-reading glue
  uses the C64 factory.  Stays a flat module.
- [x] C66. Implement cod_fish.py (ARCH 9.5, D14): the
  four-verb COD front-end -- get (strict pinned urllib
  fetch, revision-verified), search (result.php query by
  composition/author, exact-composition element-count
  bounds, numbered table saved to a cwd session file),
  pin (index -> resolved revision -> manifest fragment),
  rank (advisory triage).  build_initial_potentials
  imports its get for the canonical fetch (DRY with
  _fetch_cod_structure).
- [x] C67. Implement cif2skl.py (ARCH 9.5, D14): ASE CIF
  read -> authored asymmetric unit + IT#/setting; resolve
  the spaceDB variant by apply_space_group verification
  against ASE's expansion; write asymmetric unit + token;
  hard error + --space override on no match.  No spglib.
- [ ] C68. Implement kaleidoscope/ (ARCH 9.4, 9.6, D13):
  Parsl dispatch, the pluggable wingbeat seam, status
  tracking (complete-and-report), the flight
  workspace, and the run-reuse cache mechanism.  Also
  carries the C63 deferral: the run_structure ->
  makeinput "build a run dir" wiring (ARCH 9.4).

  Increment 1, 2026-05-21 (package core + both executors):
  Created src/scripts/kaleidoscope/ implementing PSEUDOCODE
  §13 -- model.py (KeyFields/KeyFile/CalcUnit/Flight/
  WingbeatOutcome/ReportEntry/FlightReport + KaleidoscopeError);
  workspace.py (slug rule, unit_run_dir, <calc> derivation,
  validate_flight, status.toml read/merge-write,
  serialize_flight); cache.py (write_cache_key,
  cache_key_matches with verbatim scalar compare + key-file
  byte-compare, is_cache_hit); wingbeats.py (Wingbeat base,
  ImagoWingbeat mapping ImagoResult + persisting result.toml,
  WINGBEATS registry); dispatch.py (dispatch +
  dispatch_unit + module-level _execute_wingbeat_task + collect,
  the per-future capture, LocalExecutor and a real
  ParslExecutor -- the programmer installed parsl
  2026.05.18, so the Parsl path is implemented and tested
  against a ThreadPoolExecutor Config).  Executor chosen by
  flight.parsl_config (present -> Parsl; absent -> local).
  Tests in src/tests/test_kaleidoscope.py with a fake
  wingbeat (no Imago binary): validate/slug/collision, cache
  hit/miss/byte-compare, dispatch under BOTH executors,
  complete-and-report (one failure does not abort), status
  lifecycle, and ImagoWingbeat mapping.
  Increment 2, 2026-05-21 (item (a): makeinput callable
  build API + run_structure wiring, per D15/P8).  Refactored
  makeinput.py to the §14 shape: added MakeinputError;
  ScriptSettings.__init__ now loads rc defaults only, with
  from_command_line / from_options classmethods +
  _args_from_options (reuses _build_parser().parse_args([])
  for defaults, raises on unknown keys); split
  parse_command_line into _build_parser + parse(argv);
  record_clp takes argv and is CLI-only; factored main()'s
  body into build_inputs(settings, sc); added
  build_run_dir(structure, options, wingbeat_dir, settings=None)
  with skl staging + chdir/restore-in-finally; rewrote main()
  as the thin CLI wrapper (sys.exit(main())).  Wired
  imago.run_structure to build_run_dir -> run_prepared
  (DESIGN 6.3.6).  Tests: test_makeinput_build_api.py (new;
  from_options/_args_from_options, build_run_dir staging +
  cwd discipline on success AND failure, record_clp,
  contract-fault raises -- build_inputs monkeypatched so no
  binaries needed); flipped test_imago_api's stub test into a
  build-then-run delegation test; updated test_makeinput_pot's
  missing-label test (SystemExit -> MakeinputError).  All 55
  affected tests pass.
  WORKER-SAFETY NOTE (refine landed 2026-05-21): 6.3.5
  originally named only the _load_rc sys.exit, but the build
  path held two more (an unsupported reduce op; a -pot override
  naming an absent db entry), each able to kill a worker on one
  bad unit because SystemExit bypasses the dispatcher's
  `except Exception`.  All three were converted to
  MakeinputError.  The refine generalized DESIGN 6.3.5 to "no
  sys.exit may remain on the build path" and tightened 6.3.1's
  fault taxonomy to make the SystemExit-vs-Exception mechanism
  explicit.  The residual helper-module audit came back clean:
  structure_control / initial_potential_db / element_data
  (every in-process module the build reaches) have no sys.exit;
  subprocess execs are exempt.
  C68(b) progress, 2026-05-21 (local multi-process level
  validated; recorded here, no committed test per programmer
  call).  Three cross-process checks on parsl 2026.05.18:
  (1) every arg ParslExecutor ships to a worker (CalcUnit with
  nested KeyFields/KeyFile, wingbeat_dir, default_wingbeat,
  _execute_wingbeat_task, WingbeatOutcome) pickles and round-trips with
  equality; (2) a fresh interpreter auto-registers ['imago'] on
  `import kaleidoscope` (DESIGN 6.2.2 holds cross-process);
  (3) a 4-unit flight run through the REAL dispatch /
  ParslExecutor path on HighThroughputExecutor + LocalProvider
  (max_workers_per_node=2) came back all done+converged across
  TWO distinct worker PIDs, both != main -- proving genuine
  process separation, status written by the worker and
  collected by main, and dfk cleanup.  Finding: a custom wingbeat
  must have its module imported in the worker (PYTHONPATH +
  sitecustomize/worker_init); the default 'imago' auto-registers
  so the real producer path needs nothing extra.  Note the HTEX
  worker-count knob in this parsl is `max_workers_per_node`
  (not `max_workers`); `worker_init` lives on the provider.
  C68(b-cont) DONE -- real SlurmProvider VALIDATED 2026-05-22.
  Hands-on 4-unit flight (silicon/diamond/graphite/silica) from
  jobs/kaleido_slurm/ via HTEX + SlurmProvider(rulisp-lab,
  nodes_per_block=1, cores_per_node=2, exclusive=False,
  max_workers_per_node=2). Proven: submission; worker_init env
  propagation (imago ran, HDF5 from the cpg conda env lib,
  makeinput built inputs); CROSS-NODE TCP (interchange on driver
  c159 <-> worker pool on c083); 2-worker parallelism;
  complete-and-report (2 failures isolated, 2 successes kept);
  status.toml lifecycle worker->main; CACHE HITS on re-run
  (silicon/diamond skipped, only misses re-dispatched). Verified
  worker_init: source conda.sh; conda activate cpg; export
  LD_LIBRARY_PATH=.../mamba/envs/cpg/lib; source the imago venv
  activate; THEN source imagorc (the venv activate clobbers
  PYTHONPATH, so imagorc must come after); OMP_NUM_THREADS=1.
  TWO defects surfaced (kaleidoscope isolated both as failed):
  (1) FIXED makeSGDB.py Perl->Python symlink escaping -- it
  shell-escaped os.symlink targets, leaving 314 broken spaceDB
  links (special-char space groups); now raw name -> 0 broken.
  Committed as bdb5b14. (2) FIXED buildAtomPerm Fortran
  STOP "no atom match found" for hexagonal/trigonal (gamma=120)
  graphite(186)+silica(152); cubic converged all along. Root
  cause was point-op conjugation done in the wrong basis;
  redesigned to T^-1 R_c T with a reciprocal inverse-transpose,
  plus a repeating-decimal input gate.  All 4 demo structures
  now converge.  Committed as ff33f5c.
  REMAINING for C68: (c) lost-vs-failed fine-graining under a
  real worker loss (validate dispatch._is_lost vs this parsl's
  ManagerLost/WorkerLost/BadState names). Plus a diversity-of-
  options study (multi-node, workers/node, launcher) per the
  user goal -- off critical path, later cluster session.
  Whether to claim whole nodes is outside this study: C119
  settles it in DESIGN 6.2.11.
- [x] C69. Revise DESIGN 5.7 / PSEUDOCODE 11.4 /
  ARCHITECTURE 8.5 so the producer delegates SCF running
  to kaleidoscope (drops the bespoke run_imago_scf, COD
  fetch, and per-solid cache).  Pairs with C48.3.
  In-scope addition (2026-05-29 refine): the curation
  manifest's per-solid `system_type` field landed in §5.7
  at the same time, so C69's producer rewrite needs to
  thread it through (parse it from the manifest, supply
  it to the guidance-dataspace predictor as the
  `system_type` argument when calling predict(), record
  it on the produced potential-DB entry for forensics).
  DONE (2026-06-11): all three docs rewritten to the
  three-phase build/dispatch/harvest shape.  Settled
  decisions: COD materialization = **Option A** (thin
  `materialize_structure`: local read, or one-shot fetch
  of the pinned `cod_revision` to a plain local file,
  decoupled from any cache; the producer is NOT
  network-free and the strict COD-fetch error contract is
  preserved); `kpoint_spec.density` = optional curator
  override that pins/centres the grid.  Also: validation
  rule 2 now enforces `system_type` presence + the
  four-value domain; `system_type` recorded in the
  produced entry's provenance (not a new 5.2 field); the
  per-solid SCF cache, `is_cached_v2`, and `is_cached_loen`
  are deleted (kaleidoscope run-reuse cache subsumes them);
  Fortran-side fingerprints fold into the dispatched flight
  as structure-only `-loen` units and are read from the
  run dir's `fort.21` at harvest; the converged grid point
  dual-harvests into `historicalGuidanceDB/staging/` via
  C72 `harvest_flight`.  ARCH 9.8 open item marked
  RESOLVED.  Code is C74.

