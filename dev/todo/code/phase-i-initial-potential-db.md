### Phase I -- Initial SCF potential database (DESIGN 5)

> **Documentation requirement (phase-wide).**  Every
> script created or modified in this phase must carry
> a module-level docstring that captures its purpose
> and role in the pipeline (library / producer /
> consumer per DESIGN 5.4) so future students reading
> the source can build the mental model from the file
> itself.  For `build_initial_potentials.py` the
> docstring must additionally include the manifest
> rationale and build analogy from DESIGN 5.7.  This
> requirement reflects the project's documentation
> policy in CLAUDE.md and is not optional.

- [x] C44. Implement src/scripts/initial_potential_db.py
  reader: PotentialEntry and ElementDatabase
  dataclasses; load() enforcing all six DESIGN 5.2
  validation rules (top-level and per-entry presence,
  schema_version == 1, element_symbol vs parent dir,
  coefficients/alphas length, label uniqueness,
  required "isolated" baseline); require_provenance()
  with Imago-source extra fields; lookup() and
  baseline() helpers (PSEUDOCODE 11.1).  Landed
  2026-05-18 alongside C45 and C46 as one commit.
- [x] C45. Implement initial_potential_db.save() --
  deterministic hand-formatted TOML emitter with fixed
  key ordering, %.16e floats, per-block = alignment,
  and multi-line array layout (PSEUDOCODE 11.2,
  DESIGN 5.5).  Landed 2026-05-18 alongside C44/C46.
- [x] C46. Add unit tests for initial_potential_db.py:
  each validation rule fires with the expected error
  message and field name; emitter is bit-deterministic
  for a fixed in-memory database; round-trip
  load(save(db)) preserves all numerical and
  provenance fields.  Landed 2026-05-18 in
  src/tests/test_initial_potential_db.py with 37
  tests covering all six validation rules, emitter
  alignment/format/escapes, %.16e bit-exact
  round-trip, and save idempotency.
- [x] C47. Add -pot CLI argument to makeinput.py and
  integrate the augmented per-element potential database
  per PSEUDOCODE 11.3.0 (reduced flow): load augmented
  per-element database when present; pick the entry via
  -pot LABEL override (FATAL on a missing label) else the
  default-tagged entry; fall back to legacy pot1/coeff1
  when no augmented file exists; emit the potential in the
  current on-the-wire format.

  Done 2026-05-20.  NOTE the original task text above said
  "fall back to 'isolated' on missing label (with
  warning)" -- that was the stale Phase-1 wording.  The
  reconciled spec (PSEUDOCODE 11.3.0, written this session)
  and the programmer's decisions superseded it:
  * Activation: the augmented db is used whenever
    share/atomicPDB/<elem>/s_gaussian_pot.toml is present
    (no files exist yet, so behavior is unchanged until
    curation in C49).
  * -pot LABEL missing from a present db is FATAL (not a
    silent fall-back).  -pot requested for an element with
    NO db warns and uses legacy.
  * Precedence per (element, species): -subpot target wins
    (legacy pot<N>); else augmented db; else legacy pot1.
  Implementation: rather than branch the imago.dat writer
  / Imago's scfV.dat reader, the augmented path
  materializes legacy-format pot/coeff files in
  .inputTemp/ from the chosen PotentialEntry
  (_write_legacy_pot_files_from_entry) and the reduced
  entry pick lives in _select_augmented_pot_entry; both in
  makeinput.py, both behind _obtain_pot_info.  Imago's
  scfV reader consumes only coeff column 1, so the
  generated term lines carry 5 columns with cols 2-5
  harmless (alpha + zeros).  6 new helper tests in
  src/tests/test_makeinput_pot.py; smoke-tested the full
  _obtain_pot_info wiring (default pick, -pot override,
  legacy fallback, -subpot precedence).  Library load
  passes known_methods=None (rule 9 registry arrives with
  C54).
- [ ] C48. Implement src/scripts/build_initial_potentials.py
  per PSEUDOCODE 11.4.  Split into sub-steps:
  - [x] C48.1. Manifest reader: load_manifest_v2 +
    dataclasses (CurationManifest / ReferenceSolid /
    ReferenceEntry / ManifestFingerprint); DESIGN 5.7
    rules 1-8, rule 9 gated on known_methods; missing
    manifest fatal.  Done 2026-05-20 (commit abcccae).
  - [x] C48.2. "isolated" baseline refresh from current
    pot1/coeff1: _parse_pot_file / _parse_coeff_file,
    build_isolated_entry, is_isolated_default_for,
    element_path, refresh_isolated_entries (step 1),
    save_databases (step 3).  Working producer->consumer
    loop with no SCF.  Done 2026-05-20 (commit abcccae).
  - [ ] C48.3. RE-SCOPED by ARCH §9: the producer no
    longer runs SCFs itself.  It becomes a kaleidoscope
    client -- hands kaleidoscope the curated structures
    plus makeinput options, lets it run and track the
    batch, then harvests converged potentials from the
    run dirs (converged scfV matches input scfV; alphas
    from input min/max/number; coeffs and alphas taken
    together).  Carries the C69 doc revisions.
    DEPENDENCY UPDATE 2026-05-28: the original "BLOCKED on
    a usable kaleidoscope slice (C63 + C68)" is satisfied
    -- C63 done, C68(a)+(b)+(b-cont) done and validated
    against real SlurmProvider; only C68(c) lost-vs-failed
    remains and is off the critical path.  NEW dependencies
    in priority order: C69 (DESIGN 5.7 / PSEUDOCODE 11.4 /
    ARCH 8.5 revisions for producer-delegates-SCF); C70
    (guidance_db.py library); C71 (kaleidoscope
    flight-builder helper consuming a guidance entry);
    and -- to actually deliver the acceleration -- C75
    (seed run populating share/historicalGuidanceDB/entries/
    so the producer's predict() calls return useful priors
    rather than the wide-grid fallback).  Without C75 the
    producer still works correctly; it just runs every
    reference solid through the wide-grid sweep, doing as
    much work as if predict-then-verify were not wired in.
- [ ] C49. Curate the first reference solid (e.g.,
  Au fcc) and add its manifest entry; populate the
  first non-trivial "default_solid" potential at
  share/atomicPDB/au/s_gaussian_pot.toml.  Establishes
  the curation pattern for subsequent elements.  A curation
  run of the shipped producer, not new machinery.  CODE;
  DESIGN 5.7
- [ ] C50. Implement src/scripts/bench_initial_potential.py
  per PSEUDOCODE 11.5: load benchmark manifest with
  held-out sanity check; run each test system under
  both -pot isolated and -pot default_solid; emit
  share/curation/bench_report.md with per-system
  iteration counts, mean_pct, held-out mean, and
  PASS/FAIL verdict; exit 0/1 gated on mean_pct >= 20.0
- [ ] C51. Validate end-to-end: regenerate the
  database via build_initial_potentials.py, run
  bench_initial_potential.py, and confirm mean_pct
  >= 20% reduction per VISION Principle 7

#### Further lists

The tasks above are the ones filed directly under Phase I. The rest
of the phase is in `phase-i-initial-potential-db/`, one file per
sub-heading:

| List |
| --- |
| [Phase 2 -- fingerprint-driven manifest selection][phase-2] |
| [Seed-run refinement -- producer code tasks][seed-run] |
| [Phase 2 follow-up -- element-aware bispectrum (parked)][bispectrum] |
| [CLI override cleanup (DESIGN 5.6.1)][cli] |
| [Producer-derived entry labels (DESIGN 5.2.1)][labels] |

[phase-2]: phase-i-initial-potential-db/phase-2-manifest-selection.md
[seed-run]: phase-i-initial-potential-db/seed-run-refinement.md
[bispectrum]: phase-i-initial-potential-db/element-aware-bispectrum.md
[cli]: phase-i-initial-potential-db/cli-override-cleanup.md
[labels]: phase-i-initial-potential-db/producer-entry-labels.md

