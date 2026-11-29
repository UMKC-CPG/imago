#### Phase 2 -- fingerprint-driven manifest selection

Builds on Phase 1 (C47-C51).  Phase 1 must be at
least functionally complete (literal-label selection
working end-to-end) before this chain lands, because
the matcher protocol and the makegroups sequential
loen flow both invoke makeinput's Phase-1 emission
path.  The chain may be developed in parallel
with Phase 1 but cannot ship until Phase 1 has
shipped.

- [x] C53. initial_potential_db.py: bump schema
  validation from v1 to v2.  Add `default: bool` to
  `PotentialEntry`; add `FingerprintRecord` dataclass
  with `method` / `sub_spec` / `payload`; add
  `fingerprints` list to `PotentialEntry`; add
  `default_entry(db)` and `find_fingerprint(entry,
  method, sub_spec)` public functions; extend the
  reader to enforce the new rules 7/8/9 (DESIGN 5.2);
  extend the emitter to write the new fields
  deterministically (DESIGN 5.5 layout extended to the
  new blocks); update C44/C45/C46 tests for the v2
  schema.  Existing v1 files in `share/atomicPDB/` are
  out-of-tree at the moment (C47 not yet shipped); the
  v1-to-v2 migration is handled by C60 regenerating
  them through the producer.

  Done 2026-05-20.  Library now schema v2: reader
  rejects `schema_version != 2`, requires per-entry
  `default`, enforces rule 7 (exactly one default),
  parses `[[potential.fingerprint]]` records under
  rules 8 (per-entry `(method, sub_spec)` uniqueness
  via the new `canonicalize_sub_spec` freeze) and 9
  (`method` in the optional `known_methods` registry
  arg, skipped when None).  Emitter slots `default`
  after `label` and emits fingerprint sub-blocks
  (`method`, `sub_spec` inline table, payload float-
  vectors as multi-line arrays) via
  `_emit_fingerprint_block` + `_format_inline_table`.
  Added `default_entry` and `find_fingerprint`.  Tests
  grew 37 -> 62 (rules 7/8/9, default_entry,
  find_fingerprint, canonicalize_sub_spec, fingerprint
  emit + round-trip); all green.  Confirmed no on-disk
  augmented db files exist yet, so nothing to migrate.
  Doc reconciliation done in the same session:
  PSEUDOCODE 11.3.0 "Reduced Flow" added (the
  no-environment-matcher path C47 will target), and a
  stale memory claim that "v1 files still load" was
  corrected against DESIGN 5.2's no-v1-compatibility
  rule.
- [x] C54. makeinput.py: introduce the Matcher
  protocol (ARCHITECTURE 8.9) and the `MATCHERS`
  registry.  Refactor the existing `group_reduce`
  algorithm into `ReduceMatcher` (with
  `needs_loen_run = false`); preserve current
  behavior of `-reduce` as the regression target.
  This lands before the new schemes so the existing
  test surface validates the refactor.  DONE
  (f772484): Matcher base + ReduceShellCode/
  ReduceShellLevel + ReduceStructureView +
  ReduceMatcher + BispecMatcher placeholder + MATCHERS;
  group_reduce reduced to the species-assignment
  workflow.  New test_makeinput_reduce.py adds two
  hand-traced regression fixtures plus matcher-surface
  unit tests; full suite 648 passed.
- [x] C55. makeinput.py: add `BispecMatcher` class
  with `needs_loen_run = true`.  Implement
  `to_loen_input(sub_spec)` returning the full LOEN
  parameter dict per DESIGN 5.10.5 (`loenCode`,
  `twoj1`, `twoj2`, `max_neigh`, `cutoff`,
  `angleSqueeze`; required keys `twoj1`/`twoj2`, the
  others with documented defaults matching today's
  hardcoded values);
  `parse_loen_output(path, sub_spec)` returning the
  per-site real-vector rows of `fort.21`; a
  `distance` metric over those vectors; and
  `representative(members)` returning the
  element-wise mean (ARCHITECTURE 8.9).  Reject the
  optional `by_element` sub_spec key with a clear
  "not yet implemented" error (placeholder for C62).
  DONE: `to_loen_input` rejects `by_element` (the
  guard C62 will replace), requires `twoj1`/`twoj2`,
  defaults the other three; `distance` is L2 (rejects
  unequal length); `representative` is the element-wise
  mean (rejects empty); also added `build_payload`/
  `extract_query_vector` (the `values` field) to
  complete the protocol surface.  14 unit tests in
  `test_makeinput_bispec.py`.  `compute_query` is NOT
  implemented for bispectrum -- the makegroups flow
  (C58) reads `fort.21` via `parse_loen_output` instead.
  KNOWN BUG: `parse_loen_output` was written against an
  incomplete `fort.21` spec (no header, no `site#`
  column); C89 revises it to the real enriched format.
- [ ] C56. makeinput.py: add `name=NAME` keyword to
  the `-target` and `-block` argparse handlers.
  Validate uniqueness across the run; store the name
  in the existing spatial-flag records so subsequent
  scope references can resolve it.
- [~] C57. makeinput.py: add `scope=NAME` /
  `scope=~NAME` to the `-reduce` handler.  Add a
  LOEN-block flag (e.g. `-loeninput`) that fills the
  `LOEN_INPUT_DATA` block from
  a `to_loen_input(sub_spec)` parameter dict instead of
  the hardcoded `4 4` -- this is a plain input-writer
  flag, NOT a grouping flag, used by makegroups' first
  makeinput call (DESIGN 5.10.2).  The `-bispec`
  *grouping* handler does NOT live in makeinput; it
  belongs to makegroups (C58).
  LOEN HALF DONE: `-loeninput CODE TWOJ1 TWOJ2 MAXNEIGH
  CUTOFF ANGLESQUEEZE` (six values in LOEN-block order)
  reconciles into six `loen_*` settings whose defaults
  reproduce the old hardcoded `1 / 4 4 / 50 9.0 0.85`
  and match the descriptor contract; the writer now
  emits them.  Flows through `_args_from_options` too,
  so the producer can drive it in-process.  REMAINING:
  the `scope=NAME` reduce handler (belongs with the C59
  reduce species pass, not the bispectrum path).
- [x] C58. makegroups.py (new; DESIGN 5.10, PSEUDOCODE
  11.3.f): the sequential bispectrum grouping helper,
  dual-mode (importable `group_by_bispectrum` + a
  `__main__` CLI; shebang + exec bit).  Steps: run
  makeinput on the skeleton with the LOEN params (C57)
  and no grouping; run `imago.py -loen -scf no`; read
  the enriched `fort.21` via
  `BispecMatcher.parse_loen_output` (C89); bucket atoms
  by fingerprint distance within the floor; rewrite the
  skeleton with explicit per-element species tags
  (`Si1,Si2,...,O1,O2,...` restarting at 1 per element,
  DESIGN 5.10.4).  Round-trip test on the per-element
  numbering.  No makeinput self-invocation, no recursion
  guard.  Replaces the retired nested-bootstrap design.
  DONE: pure core (P1 guard `_require_p1`; per-element
  bucketing `_assign_species_from_rows` via the shared
  `bucket_by_fingerprint`; in-place tag rewrite
  `_rewrite_skeleton_species`) + subprocess
  orchestration (`_run_makeinput`/`_run_loen`, fort.21
  discovery, `<skeleton>.orig` backup, scratch workdir).
  Row->atom mapping keys on (element, first-pass
  species) off the self-describing fort.21 -- no
  datSkl.map.  17 tests (round-trip via StructureControl,
  crystal/supercell rejection, CLI).  LIVE-VALIDATED
  2026-06-16 against the real engine (4-carbon P1 cell:
  c1 alone, symmetric c2/c3/c4 merged -> 2 species).  The
  live run fixed two seam bugs: makeinput takes no
  skeleton positional (reads ./imago.skl in cwd), and the
  loen descriptor is renamed by imago.py to
  `<edge>_loen<basis>.plot` (e.g. `gs_loen-fb.plot`), NOT
  `fort.21` -- `_find_loen_descriptor` globs `*loen*.plot`
  and raises if absent (absence = the loen run failed).
  Also confirms the C89 enriched fort.21 format live.
- [x] C59. makeinput.py: implement the Phase-2 species
  pass (DESIGN 5.6.4-5.6.7) for the schemes makeinput
  still owns -- position-based (`-target`, `-block`) and
  reduce.  Bucket reduce atoms by fingerprint distance
  (in-Python) with the matcher's similarity floor; pick
  one manifest entry per reduce species via fingerprint
  match + floor + default-tag fallback; propagate
  species choices through the type pass (XANES intact);
  emit per-type potentials in today's on-the-wire format.
  Bispectrum grouping and bispectrum potential-picking
  are NOT here -- makegroups (C58) / the orchestrator do
  them and hand makeinput explicit types (and `-pot`).
  DONE 2026-06-16 in two commits.  Part 1 (08d87ca): the
  matcher protocol gained `match_distance` (reduce
  element-only per DESIGN 5.2; bispectrum L2);
  `bucket_by_fingerprint` fixed to compare
  distance(representative, candidate) so the asymmetric
  reduce distance keeps the seed as reference; precedence
  2 (fingerprint match) added to `_select_augmented_pot_
  entry`; `_obtain_pot_info` picks per (element, species);
  `group_reduce` stores per-atom fingerprints + sub_spec
  and now buckets via the shared helper (retiring its own
  loop).  Part 2 (this commit): `scope=NAME`/`scope=~NAME`
  on `-reduce` + `name=NAME` on `-target`/`-block` with a
  `settings.named_regions` registry, so reduce regroups
  only inside/outside a position region (new species
  offset past preserved out-of-scope ones; relax_group
  compresses).  This also finishes C57's deferred
  `scope=NAME` reduce handler.  REMAINING (-> C61): a full
  end-to-end "small reference -> deterministic imago.dat"
  test; the unit-level pieces are covered.
- [~] C60. build_initial_potentials.py: bump the
  manifest reader to v2 (new `default` per entry,
  new `[[reference_solid.entry.fingerprint]]`
  declarations; new validation rules 7/8/9 per
  DESIGN 5.7).  Add the fingerprint-harvest step
  to the per-entry loop: invoke Python-side
  matchers in-process and Fortran-side matchers
  via cached `imago.py -loen -scf no` runs.
  Attach `FingerprintRecord`s and the `default`
  flag to each produced `PotentialEntry`.
  LIGHT HALF DONE (b88ba01 docs; a9be84f matcher
  build_payload; 9ba7f31 outputs["structure"];
  d761cec producer harvest): the manifest reader
  (already v2 with rules 7/8/9; rule 9 now wired to
  MATCHERS) plus the Python-side (reduce) harvest --
  it reads the run's expanded imago.fract-mi, maps
  atom_site->dat via datSkl.map, computes the shell
  code with ReduceMatcher, and stores an element-only
  `shell_code` (DESIGN 5.2, species dropped as
  non-transferable).  FORTRAN-SIDE (bispectrum) HARVEST
  DONE 2026-06-16: `build_loen_units(ref, struct, options)`
  now builds one structure-only `-loen -scf no` CalcUnit
  per distinct (method, sub_spec) -- kind="fingerprint"
  (convergence harvest skips it), job=loen/scf_basis=no,
  LOEN block via makegroups.loen_input_values, calc tag
  `loen-<method>-<sub_spec slug>` (slug-safe, %.6g floats).
  `harvest_loen_fingerprint` reconstructs that run dir from
  the same tag, finds the `*loen*.plot` descriptor
  (makegroups.find_loen_descriptor, live-validated),
  maps atom_site->dat via datSkl.map, guards the row's
  self-describing element, and wraps the vector via
  build_payload.  harvest_fingerprints now dispatches
  per-declaration (reduce in-process / bispectrum from the
  loen run) sharing one skeleton_to_dat.  This is the
  WITNESS path (per-entry atom_site = one fingerprint per
  declared type, no grouping) -- correct for crystalline
  references.  REMAINING (follow-on): a NON-crystalline
  reference would need the producer to call
  makegroups.group_by_bispectrum first (rewrite skeleton
  -> re-materialize) before harvest; not wired, since the
  current manifest references are crystalline.  C55 + C58
  + C89 all DONE; loen seam live-validated via makegroups.
  NOTE (2026-06-26): the DESIGN 5.7 harvest model is now
  *auto-discover one representative per distinct environment*,
  with manifest entries as optional customizations and the
  fingerprint recipe lifted to a `[characterization]` block
  (C101).  The per-entry witness path above is the interim
  crystalline-only implementation; it is superseded by C101
  plus the C88 bispectrum-keyed insert-or-skip.
- [x] C93. Revise the design chain to DECOUPLE the
  fingerprint-based initial-potential pick from the grouping
  scheme.  Decision 2026-06-17: precedence 2 (the environment
  fingerprint match, DESIGN 5.6.5) was wired to fire only when a
  `-reduce` scheme populated per-atom fingerprints, so a crystalline
  run using the normal crystallographic/space-group type grouping
  never matched and always fell through to the default isolated-atom
  entry.  That conflates two independent concerns -- how species are
  GROUPED vs which DB entry each species PICKS (the phase-i
  potential/type unification note).  Fix: the pick runs for every
  species, default-on, with a `-nofingerprint` opt-out that disables
  it (forcing the default-tagged entry; `-pot` still applies).
  TWO REGIMES settled across this session:
  (a) USER chose `-reduce`/`-bispec`: that family + the user's
  sub_spec drive both grouping and the match (grouping descriptors
  reused for the representative); the database NEVER overrules the
  user -- if it carries no fingerprint at that sub_spec the species
  misses to the default SILENTLY (best-effort, NOT a hard error;
  this SUPERSEDES the earlier "require-to-match / abort on mismatch"
  decision).
  (b) FILE-DICTATED species (crystalline / pre-assigned, no env
  flag): the database decides via the `preferred` record per family;
  the bispectrum-then-reduce priority applies ONLY here (prefer a
  preferred bispectrum record, else reduce).  Exactly one family,
  one sub_spec, one query -- a simple best-effort lookup, never a
  search across multiple sub_specs, never more than one loen run.
  The bispectrum (loen) query is fast, so the file-dictated case
  pays it up front; no loen run when the element has no preferred
  bispectrum record.
  PREFERRED-RECORD MECHANISM (the linchpin): the schema keeps
  allowing many sub_specs per family, but exactly one per family is
  flagged `preferred = true`, and the preferred sub_spec for a
  family is UNIFORM database-wide (set once in the manifest, stamped
  on every element file).  A non-preferred record at another
  sub_spec is always storable; only a divergent preferred flag is
  rejected.  This is what makes the file-dictated lookup
  unambiguous and one-loen-run.
  DESIGN DONE this session: 5.6.1 (`-nofingerprint`), 5.6.3 step 4
  (coverage note generalized, never fatal, no step 5), 5.6.4
  (grouping/pick decoupling + the two regimes + group->
  representative->match order + descriptor reuse), 5.6.5 step 2
  (two-regime single-sub_spec best-effort pick), 5.2 (FingerprintRecord
  `preferred` field + dataclass + per-element rule 10), 5.7 (manifest
  `preferred` field + canonical-sub_spec convention note + rules
  10/11).  PSEUDOCODE DONE: 11.3 intro + 11.3.0 (reduced flow now
  the -nofingerprint / no-preferred path), 11.3.a (consumer-side
  loen query via loen_descriptors), 11.3.b (noteCoverage
  generalized, fingerprinting_enabled), 11.3.c (env_species_ids
  pick-gate dropped), 11.3.d (two-regime preferred-driven pick +
  find_preferred), 11.3.g driver (new signatures, step renumber).
  ARCH DONE: 8.9 ("the pick is a per-species step" -- regime split,
  -nofingerprint, preferred/convention, consumer loen seam).
  DESIGN-CHAIN COMPLETE for C93; only the C94 code remains.  C61's
  negative tests follow the new default-on, never-abort behavior.
- [x] C94. Implement the C93 decoupling in code.
  makeinput.py: lift the reduce-only gate in
  `_species_query_fingerprint` (today it returns None unless
  `group_reduce` populated `atom_reduce_fingerprint`).  Implement
  the two-regime precedence-2 pick: when the user chose an env
  scheme, match that family at the user's sub_spec (reuse the
  grouping descriptors), miss -> default SILENTLY, never error on a
  DB that lacks the sub_spec; when species are file-dictated, read
  the element db's `preferred` record per family and use bispectrum
  if a preferred bispectrum record exists else reduce -- one family,
  one sub_spec, one query, accept misses.  Add the `-nofingerprint`
  CLI flag (disables precedence 2; `-pot` still wins).  Keep
  precedence 1 (`-pot` override) and the similarity-floor warn-and-
  fall-through unchanged.  initial_potential_db.py: parse, validate
  (per-element rule 10: exactly one preferred per PRESENT method --
  a family with records but no preferred is a load error), expose,
  and `save()` the `preferred` field on FingerprintRecord.
  build_initial_potentials.py (ties into C60): the harvest stamps
  `preferred` per manifest rules 10/11 (one preferred per
  (element, method); preferred sub_spec uniform database-wide).
  Depends on C93 (design); most meaningful once C91 seeds real
  fingerprints, but the wiring is independent of the seed.
- [x] C95. `--materialize-only` structure pre-flight in
  build_initial_potentials.py.  Expose Phase 1 (fetch + cif2skl
  convert) as a standalone CLI mode so a curator can get every
  reference structure materializing cleanly before filling in
  the run and harvest fields.  Adds `structure_cache_dir`, the
  relaxed reader `load_structure_sources` (only the rule 1/4/5
  checks materializing needs), `materialize_only` (per-solid
  report, continues past failures), and the `--materialize-only`
  / `--materialize-dir` flags.  CODE; PSEUDOCODE 11.4.
- [x] C96. Wire the `kpoint_integration` Gaussian smearing end
  to end.  The `gaussian-<sigma>` token's width was parsed but
  discarded (only the integration code reached makeinput); now
  the producer's `_thermsmear_for` extracts the sigma (eV) and
  `make_producer_options` forwards it as the `thermsmear`
  option, makeinput gains a `-thermsmear` dest that overrides
  the rc `therm_smear_main` and writes `THERMAL_SMEARING_SIGMA`.
  A bare `gaussian` keeps the rc default (0.0).  CODE; DESIGN
  5.7; PSEUDOCODE 11.4.  Also captured in VISION Goal 3: use the
  database to benchmark non-Wigner functionals (and a possible
  future libxc/xclib integration).
- [x] C97. Manifest authoring pipeline ("Approach C").  Extract
  the manifest schema (the dataclasses, `load_manifest_v2`, and
  `load_structure_sources`) out of the producer into a leaf
  library `curation_manifest.py` (which imports only
  initial_potential_db / guidance_db, nothing in the tool
  layer); add the manifest writer (`format_manifest` /
  `write_manifest`, human-readable TOML that round-trips through
  `load_manifest_v2`); and add `expand_manifest.py`, the
  sketch-to-manifest authoring tool (interactive `-i` and
  mechanical modes, with an injected prompt for testability).
  cod_fish stays a pure discovery tool.  CODE; DESIGN 5.7; ARCH
  8.5/8.7; PSEUDOCODE 11.4/11.6.
- [x] C98. `cod_fish pin` emits a ready-to-use sketch. It now
  prints a complete sketch -- a `schema_version = 2` header plus
  one `[[reference_solid]]` stub per pinned structure -- and
  auto-derives each `reference_id` from the CIF metadata it already
  downloads: `<formula>_<H-M symbol>_<IT number>_<year>` (e.g.
  `si_fd-3m_227_2010`). The year dates the entry and separates
  phases sharing a space group (4H vs hcp Si, both P6_3/mmc); a
  residual clash gets a trailing counter (rule 5). Removes the
  hand-prepend of schema_version and the per-entry rename from the
  seeding workflow, so `cod_fish.py pin <ids> > sketch.toml` is a
  ready sketch. Each stub also carries two CIF-read discovery hints
  -- `elements` (composition) and `source_description` (chemical
  name + space group + year) -- which `expand_manifest` auto-fills
  into each entry's element and description, so the curator invents
  neither (they are not schema fields; the producer ignores them and
  the finished manifest omits them). CODE; DESIGN 5.7; ARCH 9.5.
- [x] C99. cif2skl tolerates near-full site occupancy. Experimental
  CIFs report a fully-occupied site as a refined value just below 1
  (e.g. BC8 silicon, COD 4350826, lists `Si 0.9999`); the old check
  refused anything below `1 - 1e-6`, spuriously rejecting it. Now a
  new `_FULL_OCCUPANCY_TOLERANCE` (1e-2) treats occupancy within 1%
  of full as full, while genuine partial occupancy (disorder /
  vacancies, well below the band) is still refused. CODE; ARCH 9.5.
- [x] C91. **Side-quest: populate the augmented potential
  database with real fingerprint records.**  Today every
  `share/atomicPDB/<elem>/s_gaussian_pot.toml` is
  Phase-1-shaped -- a single `default = true` entry and zero
  `[[potential.fingerprint]]` records (an audit of all 103
  element files on 2026-06-16 found no fingerprints anywhere
  in the installed database).  The Phase-2 consumer path
  (the `-reduce` / `-bispec` per-species entry pick,
  precedence 2 in DESIGN 5.6.5) therefore has nothing to
  match against: grouping still runs, but every species
  falls through to the default entry, so the fingerprint
  pick cannot be exercised against live data at all.  This
  task runs the producer chain end-to-end to seed real
  fingerprints: curate a small reference set (building on
  C49's first solid), run `build_initial_potentials.py` as a
  kaleidoscope client (C48.3 / C74) so each reference solid
  converges its SCF and the C60 harvest attaches both the
  reduce (Python-side, in-process) and bispectrum (loen)
  `FingerprintRecord`s, and land the updated per-element
  TOML files back under `share/atomicPDB/`.  Deliverable: at
  least the benchmark elements carry one or more
  fingerprint-bearing entries so the Phase-2 selection (C61)
  and the later dedup harvest (C88) have genuine data to
  work with.  Dependencies: C49 (curation pattern), C74 (the
  one remaining live producer-as-client validation seam),
  and cluster time for the SCF + loen runs.  Note: C61's
  synthetic-DB fixture for its positive case still stands
  (deterministic, no cluster needed), but seeding real data
  lets C61's positive path also be confirmed against the
  wild database and surfaces any producer<->consumer schema
  drift that hand-built fixtures would miss.

  **DONE 2026-07-20**, by the clean production run (orchestrator
  job 15032332, build `61429b9`, smearing off).  The eight-solid
  Si manifest ran end to end and
  `share/atomicPDB/si/s_gaussian_pot.toml` now carries seven
  reference-derived entries beside `isolated`, each bearing a
  `reduce` and a `bispectrum` record -- fourteen fingerprints in
  all -- so the Phase-2 consumer path finally has live data to
  match against.  Seven and not eight because
  `si_fd-3m_227_1962_3` fell within the similarity floor of an
  already-stored diamond entry and was dropped by
  `insert_or_skip`: the DESIGN 5.2.3 dedup behaving exactly as
  specified.  That the other five diamond allotropes were each
  judged novel is a floor-calibration observation for C88/C103,
  not a defect -- small lattice-constant differences currently
  read as distinct environments.
- [ ] C61. Add end-to-end Phase-2 tests.  For the
  in-makeinput path: a small reference runs through
  reduce bucketing + entry-pick + emit producing a
  deterministic Imago input file, with negative tests
  for the missing-fingerprint-family case (the run does
  NOT abort -- it emits the coverage info note and every
  species falls through to the default entry, DESIGN
  5.6.3 step 4 / PSEUDOCODE 11.3.b `noteCoverage`) and
  the similarity floor (sub-threshold match falls back to
  default with a warning).  For the makegroups path
  (C58): the sequential loen -> bucket -> skeleton-rewrite
  chain produces the expected per-element species tags.
- [~] C89. fort.21 enrichment + parser fix (DESIGN
  5.10.3).  CODE DONE, pending a live recompile + loen
  run to validate the Fortran format.  Fortran (loen.f90,
  the `open(unit=21,...)` block): each row now leads with
  `site#`, `element`, `species`, `type_in_species`,
  `type_flat` (looked up from
  `potTypes(potSites(i)%potTypeAssn)`), and the header
  names them.  Python (`BispecMatcher.parse_loen_output`):
  skips the header, reads the 5 identity columns + the
  `twoj2+1` components, returns a `LoenSite` record per
  site.  Also fixed the second bug: the component count is
  `twoj2+1` (coupling channels j in `|j1-j2| <= j <=
  j1+j2`), NOT `2*twoj2+1` -- corrected in code, DESIGN
  (5.2/5.3/5.10), PSEUDOCODE, ARCHITECTURE 8.9, and the
  tests.  `test_makeinput_bispec.py` updated to the real
  format.  REMAINING: the live recompile/run check.
  Prerequisite for C58 and the C60 loen harvest.
- [x] C89.1. Extract the matcher protocol from
  makeinput.py into a neutral `src/scripts/matchers.py`
  library (Matcher / Reduce* / Bispec* / LoenSite /
  MATCHERS).  makeinput imports ReduceMatcher +
  ReduceStructureView inside `group_reduce`;
  build_initial_potentials and the bispec/reduce tests
  import from `matchers`.  Done so `makegroups.py` (C58)
  can import `BispecMatcher` without a makeinput<->makegroups
  import cycle.  ARCHITECTURE 8.9 "Location" + layout
  updated.  669 tests pass.
- [ ] C90. Full grouping extraction (the makeinput /
  makegroups split proper).  Move the geometric species
  pass -- `group_reduce`, the `-target` / `-block`
  handlers, and `scope=` resolution -- out of makeinput
  into makegroups, so makeinput becomes a pure
  input-writer (reading explicit skeleton types + the
  xanes electronic pass).  Deferred deliberately: reduce
  grouping composes with the position-based flags via the
  `scope=` feature (a `-reduce scope=region` confined to a
  `-target`/`-block` region, in CLI order, DESIGN 5.6.4),
  so this is a real refactor with the reduce regression
  tests (C54 fixtures) to carry, not a mechanical move.
- [ ] C88. Dedup storage model + native/witness
  fingerprints (DESIGN 5.2.2-5.2.4).  The database
  stores *distinct environments, not atoms*, so a
  tens-of-thousands-atom model adds entries only for
  its genuinely distinct environments.  Work:
  (a) add the `type_assignment` provenance field
  (already in 5.2's table) and derive each
  fingerprint's native/witness role from it
  (`M == type_assignment`); the producer must record
  the run's grouping scheme.  Reduce is always a
  witness, never the assigning method (5.2.2), so it
  stays a droppable column.  (b) Symmetric dual
  harvest: compute *both* registered methods (native +
  witness) for every harvested environment -- reduce
  is free given the structure, a bispectrum loen pass
  is cheap next to the SCF.  (c) Make the build
  INCREMENTAL: load each existing per-element file (or
  seed an empty one), refresh only the `"isolated"`
  baseline, and append this run's harvest -- never
  reset -- so several manifests accrete into one
  database (DESIGN 5.7).  (d) Make the harvest an
  *insert-or-skip* keyed on the **bispectrum**
  descriptor at the preferred sub_spec (the
  transferable one every entry carries -- NOT a
  conservative all-methods union and NOT symmetry,
  which cannot compare across structures; 5.2.3): a
  duplicate is SKIPPED (the first representative's
  potential stands), a novel environment appends.  The
  dedup tolerance is the producer-side mirror of C61's
  similarity floor.  The leaner model stores NOTHING
  extra per entry -- no counts, no spread, no
  contributor list; `coefficients` is the
  representative's potential verbatim.  Optional: carry
  the origin label onto records so the per-atom cross-
  method pairing survives normalization.  Lands after
  the Phase-2 base chain (C53-C61); the
  bundled->normalized (potential pool + per-method
  index) migration and the learned-predictor training
  pipeline are separate, later items this sets up.  The
  statistical merge (mean/spread/counts) is the
  deferred C103 upgrade.
- [ ] C101. Manifest characterization + customization model +
  auto-harvest (DESIGN 5.2.1/5.2.2/5.7).  Recast the
  manifest and harvest from "one entry per declared atom
  site" to "auto-discover one representative per distinct
  environment; entries are optional customizations."  Work:
  (a) curation_manifest.py: add the top-level
  `[characterization]` block (the database-wide preferred
  fingerprint recipe, one sub_spec per method; makes rule
  11 structural), add a persisted per-solid
  `source_description` field, and relax `ReferenceEntry`
  so `atom_site`, `element`, `default`, and `description`
  are all optional customizations (label already optional via
  C87).  Update validation rules 2/3/6/7/8/10/11 to the
  revised DESIGN 5.7.  (b) build_initial_potentials.py:
  harvest one order-independent representative per
  distinct environment (the assigning method's partition;
  5.6.5), compute the `[characterization]` fingerprints
  for every environment (preferred), apply per-entry
  overrides (rare, non-preferred), and auto-compose each
  environment's description from `source_description` +
  species/site when no customization supplies one.
  (c) expand_manifest.py: emit the `[characterization]`
  block and per-solid settings; entry customizations optional.
  Pairs with C88 (the insert-or-skip the auto-harvest
  feeds) and reframes the C60 per-entry witness path.
  CODE; DESIGN 5.2.1/5.2.2/5.7; PSEUDOCODE 11.4; ARCH 8.5.
- [ ] C103. Statistical merge + exact rebuild (deferred
  upgrade of C88's skip-on-match; DESIGN 5.2.3
  "Deferred").  Replace insert-or-skip with a merge that
  folds EVERY atom mapping to an environment into the
  stored entry, adding: (a) per-coefficient `coefficients`
  as a running **mean** plus a per-coefficient
  `coefficient_std` spread (the empirical test of the
  fingerprint's fidelity, and a per-entry confidence /
  predictor variance, 5.2.4); (b) an atom `multiplicity`
  (sample weight) and a `model_count` (distinct-solid
  corroboration); (c) one **contribution record per
  reference solid** (`reference_id`, `atom_count`,
  `coeff_sum`, `coeff_sumsq`) as the order-free source of
  truth the summaries derive from -- which also unlocks
  **removal** of a solid (drop its record, re-derive) and
  an **exact wholesale rebuild** to a byte-identical
  file, the two properties skip-on-match gives up.
  Thread the new fields through the field list +
  validation (5.2), the `PotentialEntry` dataclass (5.4),
  the reader/emitter (5.5 / PSEUDOCODE 11.1-11.2), and
  the harvest (5.7); the merge asserts equal alpha SETS
  before averaging.  CODE; DESIGN 5.2.3; PSEUDOCODE 11.4.
- [x] C104. Manifest `[defaults]` hoist + cod_fish complete
  manifest (DESIGN 5.7; ARCH 8.5).  Design DONE (this commit).
  Code work: (a) curation_manifest.py: add a top-level
  `[defaults]` block holding the five shared run settings
  (`basis`, `functional`, `kpoint_integration`, `kpoint_spec`,
  `scf_threshold`); make those per-solid fields optional; the
  reader parses `[defaults]` and RESOLVES each solid's omitted
  setting from it (so the producer reads fully-populated solids
  unchanged), validating that every setting is resolvable
  (rule 2); the writer emits a `[defaults]` block and per-solid
  settings only when they differ from the default.  Move the
  default-value constants, `default_run_settings()`,
  `default_characterization()`, and the customization-comment
  template into curation_manifest.py as the shared source.
  (b) cod_fish.py: emit a complete, runnable manifest by default
  (the recipe + `[defaults]` + stubs, values from the shared
  library), with `--sketch-only` for the bare stubs.
  (c) expand_manifest.py: read the sketch from stdin when no
  file is named; emit the `[defaults]` block instead of
  repeating settings per solid; source defaults from the shared
  library.  `system_type` stays per-solid (structure metadata,
  not defaulted).  CODE; DESIGN 5.7; ARCH 8.5.
  DONE: all three sub-items shipped -- `curation_manifest`
  parses, resolves, and writes `[defaults]`; `cod_fish` emits a
  complete runnable manifest with `--sketch-only` for bare stubs;
  `expand_manifest` reads a sketch from stdin and hoists the
  shared settings via `shared_defaults()` + `sparse_solid()`.
  The box stayed unchecked past the work because the matching
  PSEUDOCODE 11.6 sync was still outstanding; that sync is C114,
  which is now done as well.
- [x] C105. On-disk potential-file schema migration / version
  guard (initial_potential_db).  Surfaced 2026-07-01 during the
  C91 Si seed: the incremental producer loads each existing
  `share/atomicPDB/<elem>/s_gaussian_pot.toml` through the strict
  reader, so a file written before a now-required field was added
  is rejected with a bare `missing required field` ValueError and
  no recovery but hand-deletion.  The concrete trigger was a
  pre-B3 `si/s_gaussian_pot.toml` whose Imago provenance predated
  the required `type_assignment` field (added by C88(a)); deleting
  the stale file let the producer re-seed and re-harvest cleanly.
  This is acceptable now while the databases are disposable seed
  data, but once a curated set accretes across many manifests that
  we do NOT want to rebuild, an older file must be handled
  gracefully.  Work: have `initial_potential_db.load()` compare
  the file's `schema_version` against the current one and EITHER
  migrate a known-older file forward (fill newly required fields
  with a documented default, e.g. `type_assignment` from the
  provenance already present) OR raise a clear, actionable error
  ("this file predates schema vN; regenerate it with
  build_initial_potentials.py, or migrate with <tool>") instead of
  the low-level missing-field message.  Pairs with the guidance /
  resource dataspaces, which have their own `*_migrate.py` tools
  (ARCH 10 / 11) -- the initial-potential DB should grow the same
  story.  CODE; DESIGN 5.2/5.5.

  **DONE 2026-07-21.**  Reading the code first reframed the task:
  the version guard already existed (rule 1) and did NOT fire,
  because `type_assignment` was added to the required Imago
  provenance set without moving `schema_version` off 2.  The file
  was a legal-looking v2 that failed a v2 field check, so no guard
  could have caught it.  The fix therefore starts with a policy,
  not a migrator: **the required-field set IS the version**, and
  changing it is a bump.  Written top-down as new DESIGN 5.2.5
  (versioning rule, the reader's four outcomes, the honesty test
  for a derivation, the error contract, where the machinery
  lives), rippled into DESIGN 5.2's key table and 5.4's rule 1,
  ARCHITECTURE 8.7 (which now names the future
  `potential_migrate.py` beside `guidance_migrate` /
  `resource_migrate`), then PSEUDOCODE 11.1, then the code.

  Policy chosen: **migrate when honest, else refuse.**  Each bump
  declares, per newly required field, either a derivation from
  what an older file already carries or `NOT_DERIVABLE`; a
  plausible default is not a derivation, because an invented value
  leaves the file well-formed and wrong where no later check can
  catch it.  `type_assignment` is the worked example of
  not-derivable -- nothing else in an older file records which
  scheme drew the type partition, so filling it would silently
  mislabel every fingerprint's native/witness role.

  Code (`initial_potential_db.py`): `CURRENT_SCHEMA_VERSION`, the
  `NOT_DERIVABLE` sentinel, a `SchemaMigration` dataclass and the
  `SCHEMA_MIGRATIONS` table (empty -- version 2 is current), and
  the `apply_schema_migrations` gate.  `load` checks
  `schema_version`'s presence on its own and runs the gate BEFORE
  the required-field sweep, which is the ordering the whole fix
  turns on: an out-of-date file is diagnosed as out of date rather
  than as missing a field.  Every refusal names the file, both
  versions, and a recovery; a newer-than-us file is told to update
  Imago and explicitly warned NOT to regenerate.  Seven tests
  cover the four outcomes plus the two ordering guarantees; 997
  non-integration tests pass, and all 103 installed element
  databases load through the gate unchanged.

  Deferred, as ARCHITECTURE 8.7 now records: the bulk
  `potential_migrate.py`.  It is a convenience, not a correctness
  requirement -- in-memory migration plus the producer's next save
  already carries forward every file a run touches -- so it earns
  its keep only for files no producer run will revisit.
- [x] C106. Single-source the producer's fingerprint-declaration
  set so the build and harvest sides cannot drift (DESIGN
  5.7/5.10).  Back-burner.  Scenario that surfaced it (2026-07-02,
  C91 Si seed live run): the producer dispatched every SCF
  convergence run for a solid, then died at harvest with
  `FileNotFoundError: no loen descriptor ... the loen run did not
  complete`.  Root cause was a split source of truth --
  `harvest_fingerprints` reads the declaration set as
  `characterization + entry.overrides` (the database-wide recipe
  plus per-entry overrides), but `build_loen_units` only iterated
  `entry.fingerprints`.  After the C93/C94 decoupling moved the
  bispectrum recipe into the database-wide `[characterization]`
  block (with no per-entry overrides in a Si default manifest),
  the build side built no loen unit at all, so the harvest read a
  descriptor that was never dispatched.  The immediate bug is
  fixed by passing `characterization` into `build_loen_units` and
  unioning both sources (calc-tag deduped), but nothing ENFORCES
  that the two sides stay in agreement: a future third path (a new
  fingerprint family, an override-precedence rule) could
  reintroduce the same drift.  Work: compute the
  `(method, sub_spec)` declaration set ONCE (e.g. a
  `producer_fingerprint_declarations(ref, characterization)`
  helper) and have BOTH the loen-unit build and the harvest
  consume that single list, so the build set is the harvest set by
  construction.  CODE; DESIGN 5.7/5.10.

  **DONE 2026-07-21**, with C107 (they share a design rung and a
  commit).  New DESIGN 5.10.6 states the rule and why the drift is
  structural rather than incidental; PSEUDOCODE 11.4 gains
  `fingerprintDeclarations` and `producerFingerprintDeclarations`;
  the code follows.  The shapes differ between the two sides, which
  is what made the single source non-obvious: the harvest composes
  the set for ONE environment, while the build cannot know the
  environments yet (they are discovered from the converged run).
  So the rule is defined per-environment and the build applies it
  to every case that could arise -- the override-less environment,
  plus each manifest entry -- and unions.  The build set is then a
  superset of any harvest set by construction.  Two consequences
  documented: a site-less customization may build one spare
  geometry-only run (the right direction to err), and the calc-tag
  dedup still collapses the repeated recipe to one unit per
  `(method, sub_spec)`.

  A prerequisite surfaced on the way in and was done first, as its
  own commit (aa6f341): PSEUDOCODE 11.4's `harvestFingerprints`
  still carried the interim C55/C58 guard refusing every loen-side
  declaration, and `harvestLoenFingerprint` was spec'd as an unbuilt
  path with naive positional indexing, though the code had
  implemented the finished state since C60 and DESIGN 5.10 described
  it correctly.  Writing the single-source rule into a spec that
  still refused loen declarations would have been incoherent.  That
  repair was a legitimate upward edit (code verified faithful to
  DESIGN first, per the chain rules), kept separate so a later
  reader can tell catching-up from new specification.

- [x] C107. Fail fast before dispatch when a fingerprint the
  harvest will read has no dispatched unit (DESIGN 5.10/6.2).
  Back-burner.  Same scenario as C106: the missing loen unit was
  not detected until the HARVEST phase, after the producer had
  already spent minutes of cluster SCF time on all eight solids'
  convergence sweeps -- the failure was silent-until-harvest.  A
  cheap pre-dispatch invariant would catch it before any run
  launches: after assembling `all_units`, assert that every
  Fortran-side declaration the harvest will read (per solid, over
  `characterization + overrides`) has a matching loen unit in the
  flight, and raise a clear error naming the solid and sub_spec if
  not.  This is a defensive backstop that makes the C106 class of
  bug loud and free instead of expensive and late; it is worth
  keeping even after C106 single-sources the declaration set,
  since it also guards against a unit that was built but dropped
  during dispatch assembly.  CODE; DESIGN 5.10/6.2.

  **DONE 2026-07-21**, with C106.  `assert_loen_coverage` runs in
  the producer main once the units are assembled and before any is
  sent; it is a set comparison over calc tags, so it costs nothing
  next to the minutes of cluster SCF time it protects.  The error
  names the solid AND the sub_spec, since the curator needs to know
  which declaration went unrun.  Kept even though C106 should make
  it unreachable, exactly as this entry argued -- it guards what
  the rule does not, and a cheap invariant that can only fire when
  something else is already broken is the kind worth asserting.
  Four tests, including one that a convergence-tagged unit sharing
  the calc tag does NOT satisfy the check.

- [x] C108. Intermediate-scratch cleanup for the producer (and a
  reusable cleanup subsystem).  Motivation: the Si seed run
  (2026-07-02) left 3.7 GB of per-calc scratch under each run
  directory's `intermediate ->` symlink (roughly 20 MB per calc
  dir), against only 18 MB of kept home-side artifacts
  (status/result/scfV/descriptor).  Scratch of this kind fills up
  fast and is tedious to locate and remove by hand -- and stale
  units from earlier manifests linger in the shared workspace (the
  seed run's workspace still held `si_diamond`, `si_fd-3m_227_2010`,
  and a half-finished `si_p63mmc_194_2018` from prior experiments).
  Three layers.  The build order below was originally written two
  ways -- (b) is labelled NEAR-TERM "before (c) lands" yet listed
  after it -- and was settled 2026-07-21 in favour of (c) first:
  measurement showed scratch is 99.7% of the bytes and that
  pruning it is provably safe (DESIGN 6.2.12), so the standalone
  tool recovers essentially the whole saving at once, while (b)
  only matters for a campaign large enough to exhaust scratch
  MID-flight, which nothing has yet reached.  Order: (c), (a),
  then (b) when that pressure arrives.
    (c) A STANDALONE cleanup script -- the eventual home of the
        logic: a generic, selective find/remove over intermediate
        scratch, with options that let the user target what to
        prune (by workspace, by unit, by calc kind, by age, dry-run
        preview, keep-the-harvestable-artifacts).  This is the real
        deliverable and can be written later.
    (a) Once (c) exists, the build/harvest script gains a
        `--clean-after` option that simply invokes the standalone
        script with the known-good options a just-finished harvest
        can supply (which units harvested, what to keep) -- so the
        post-harvest cleanup and the standalone tool are one code
        path, not two.
    (b) NEAR-TERM, before (c) lands: no cleanup option implies NO
        cleaning (today's behaviour, unchanged).  A `--tidy-run`
        option turns on prune-as-you-go, discarding a unit's
        superseded intermediate scratch as the flight advances.  The
        pruning ACTION must be written generically -- a
        builder-supplied policy/hook -- so builders other than the
        k-point convergence producer can define what "safe to prune
        now" means for their own units.
  Level note: this introduces a small cleanup subsystem, so the
  standalone-script boundary and the generic-pruning-hook belong in
  ARCHITECTURE/DESIGN before (c) is coded.  CODE + DESIGN.

  **DONE.  (c) and (a) built 2026-07-21; (b) built 2026-07-23.**

  Measured first, which reshaped the task.  Scratch is **99.7%** of
  the bytes a run leaves behind -- 3.17 GB of 3.2 GB on a seed-scale
  run, essentially all the HDF5 carrying the wavefunctions, about 25
  MB per calculation -- against 222 KB of kept files per calc.  So
  reclaiming scratch is nearly all of the available saving, and the
  motivation's "roughly 20 MB per calc dir" was about right.

  **Why it is safe, established rather than assumed.**  Every path
  in a `result.toml` `outputs` table resolves INSIDE the run
  directory; none points through `intermediate`.  And `is_cache_hit`
  decides from `status.toml` plus `cache_key.toml` alone.  So a
  reclaimed run still harvests and still counts as a cache hit --
  verified on the live workspace after reclaiming it: the potential
  still extracted (16 coefficients), every output still present, the
  cache key and status intact.

  Chain: ARCHITECTURE 9.6 gains the two-tier kept/scratch model and
  names `tidy_scratch.py`; DESIGN 6.2.12 defines the subsystem --
  the mechanism/policy split (mirroring the cache's split in 6.2.5,
  and for the same reason: only the client knows when a finished run
  is finished WITH), the refusals, dry-run-by-default, and all
  three layers; PSEUDOCODE 13.8 gives the walk.  (The tool began as
  `tidy_workspace.py` with four refusals; the hand-run block below
  records its growth to two roots and seven refusals.)

  Code: `src/scripts/tidy_scratch.py` (layer (c)) -- selective by
  id, calc glob, and age, previewing by default and removing nothing
  without `--apply`.  Producer `--clean-after` (layer (a)) calls
  that same planner rather than reimplementing the walk, so the two
  cannot drift about what is safe to delete.  Reclamation runs after
  the databases and run log are written, and swallows failures: a
  stuck directory must not turn a successful build into a failed
  one.  28 tests; 1049 non-integration tests pass.  Proven live:
  1.6 GB reclaimed from the C109 full workspace, 6 KB left, every
  kept file intact.

  **(b) PRUNE-AS-YOU-GO BUILT 2026-07-23.**  There is no fixed
  headroom to name as its trigger: `$IMAGO_TEMP` has no per-user
  quota, so the ceiling is whatever a SHARED filesystem happens to
  have free at the time -- unguaranteed, and reduced by everyone
  else's jobs.  (An earlier note here claimed 37 TB free and a
  ~40,000-calculation threshold; that was the whole shared
  filesystem, not an allowance, and the figure derived from it is
  withdrawn.)  A campaign cannot know in advance how much room it
  will get, which argues for pruning in flight rather than
  against it.

  **The seam, decided 2026-07-23.**  Layer (b) adds NOTHING to
  kaleidoscope.  A flight already fires `on_outcome` once per unit,
  in landing order, carrying that unit's run directory -- exactly
  the moment and the fact a prune needs -- so (b) is a producer
  wiring: `make_prune_callback` builds the callback, and both the
  loen pre-flight and the climb flight carry it.  The alternative,
  a reclaim-policy field on the flight that the dispatcher acts on,
  was rejected: reclamation reads imago's own names, and inside
  kaleidoscope the one place engine knowledge belongs is the
  wingbeat.  The dispatch core beneath it names no imago file at
  all, and this must not be the change that teaches it one.

  That also corrected a claim the earlier documents carried:
  DESIGN 6.2.12 and ARCHITECTURE 9.6 both said the reclamation
  MECHANISM was kaleidoscope's.  It never was -- it lives in
  `tidy_scratch.py`, a sibling tool -- and both now say so and say
  why.

  **A prune that fails is contained but never hidden.**  The
  callback runs inside `collect`, which does NOT guard the hook, so
  an escaping exception would abandon the whole campaign over
  housekeeping.  Nothing may escape.  But a REFUSAL (unfinished,
  nested, too recent) is the mechanism working and is reported
  quietly, while a FAILURE (a removal attempted and declined, or
  the mechanism raising) means a permission/mount/lock assumption
  has broken -- so it is printed when it happens AND carried to an
  end-of-run summary, because a line an hour deep in a log is lost.
  Deliberately not fatal: the databases and run log are intact.

  Code: `plan_one_dir` / `reclaim_one_dir` in `tidy_scratch.py`
  (the per-directory decision the whole-tree sweep now also calls,
  so in-flight and after-the-fact cannot diverge); the nesting
  refusal takes its comparison set as an argument, since it is the
  one refusal a single directory cannot judge alone.  Producer
  `--tidy-run`, `make_prune_callback`, `report_prune_problems`.
  17 new tests; 1093 non-integration tests pass.  NOT yet exercised
  on a live campaign.

  **HAND-RUN GAP CLOSED 2026-07-22 (the actual daily cost).**  The
  tool only ever saw kaleidoscope workspaces, but an ordinary
  `imago.py` run plants the same `intermediate` link -- and those
  are the common case, not the exception.  On this machine they
  held ~1.0 GB the tool could not reach: no `wingbeats/` (so the
  CLI refused the root) and no `status.toml` (so the default
  policy would have refused each run anyway).

  Renamed `tidy_workspace.py` -> **`tidy_scratch.py`**, since a
  workspace is now one of two roots it recognizes.  The root's
  kind is DETECTED, and one call handles exactly one kind, so a
  single report never gathers two safety contracts under one set
  of totals.  Two refusals were added for the job tree (a run must
  hold no `imagoLock` AND end its `runtime` log with the
  completion marker; a workspace nested in a job tree is named but
  never descended into).

  Two findings worth keeping.  First, `runtime` is opened in
  APPEND mode, so a directory run four times holds four completion
  markers -- only the TAIL is truthful, and `c/diamond/full2` is
  the live proof: four markers, a log ending mid-run, and a stale
  lock.  Searching the file would have deleted a killed run's
  scratch.  Second, the marker is written from a `finally`, so it
  means the driver reached cleanup, NOT that the run succeeded; a
  job tree has no `result.toml` with which to preserve failures
  the way the workspace contract does.

  **A safety hole the live run exposed, now refusal 5.**  Scratch
  mirrors the run directory's path, so a run nested inside another
  (`knbo3/cubic/debug` inside `knbo3/cubic`) has its scratch
  nested too.  Removing the outer tree would have taken the inner
  one with it -- double-counting the saving, and deleting the
  working files of a run the other refusals had just declined to
  touch, which would make "never touch an unfinished run" a
  formality.  An outer tree holding another run's scratch is now
  deferred and named; a second pass takes it once the inner ones
  are gone.  Containment is tested against every run the walk
  found, not only the selected ones, since a filtered-out inner
  run is exactly the collateral case.  On the live tree this
  corrected the reported saving from 895.9 MB to 787.3 MB.

  Chain: DESIGN 6.2.12 (two roots, refusals 5-7), PSEUDOCODE 13.8
  (`detect_root_kind`, `find_job_run_dirs`, `hand_run_policy`,
  resolve-then-judge planner), ARCHITECTURE 9.6.  1075 tests pass.

  Layer (b)'s chain: DESIGN 6.2.12 (mechanism placement corrected,
  how (b) hooks, contained-not-hidden failures), PSEUDOCODE 13.8
  (`plan_one_dir`, `reclaim_one_dir`) and 11.4 (`make_prune_callback`
  plus the producer's `clean_after` / `tidy_run` wiring, which had
  never been specified for layer (a) either), ARCHITECTURE 9.6.

- [x] C109. Decide the default cell -- full (conventional) vs
  primitive -- for the materialized `imago.skl`.  Surfaced by the
  Si seed run (2026-07-02): a primitive cell has fewer atoms, so a
  smaller secular equation and a faster SCF, and the harvested
  quantity is a per-species / per-environment POTENTIAL, which is
  cell-invariant -- so the choice changes run COST, not the
  science.  Two wrinkles to work through before picking a default:
  (1) COD CIFs arrive as the conventional or as-published cell, so
  going primitive means a symmetry reduction (spglib / ASE
  `find_primitive`) inside `cif2skl`, and the reference_id <->
  structure mapping and `datSkl.map` type assignment must stay
  consistent through that reduction; (2) the `kpt-density-N` sweep
  metric must be defined so a primitive and a conventional cell
  receive EQUIVALENT k-meshes -- automatic if the density is a
  reciprocal-space length target, but not if it is a per-axis
  count.  Decide the default and whether it becomes a manifest
  knob.  DESIGN 5.7 (materialize_structure) / ARCH 9.5 (cif2skl).

  **IN PROGRESS 2026-07-21.  Both wrinkles above turned out to be
  already resolved -- neither the way this entry assumed.**

  (1) The reduction needs no spglib and no `cif2skl` work: the
  skeleton carries a `full` / `prim` token on a line of its own,
  `structure_control` reads it (`do_full_cell`), and the reduction
  is done with the space-group operations already in hand.  It runs
  one way only (`full -> prim`), which is the direction needed,
  since `cif2skl` writes the conventional cell.  The whole climb
  path was already prim-ready too: `axis_classes_for_cell` has an
  explicit `"prim"` branch conjugating the conventional-abc point
  ops into the loaded basis (DESIGN 2.7), and the producer already
  computes `cell_mode` from the loaded skeleton and recomputes the
  reciprocal lattice from the final cell.  Only ONE line forced the
  conventional cell: a hardcoded `"full\n"` in `cif2skl`.

  (2) C118 settled the k-mesh question by construction.  The
  density ladder that prompted the worry is gone, and the climb
  picks meshes from a reciprocal-space SPACING (`counts_at_spacing`:
  `|b_i| / h`) derived from a volume density.  A primitive cell has
  an n-fold larger reciprocal cell and so receives n-fold more
  k-points at the same density -- the physically equivalent
  sampling, with nothing to decide.

  **The knob is built** (this commit): `cell` joins `[defaults]` as
  a sixth run setting, `"full"` (default) or `"prim"`, per-solid
  overridable.  It is a COST setting, not a physics one -- the
  harvested potential and every fingerprint are cell-invariant --
  so DESIGN 5.7 records that it selects no predictor sub-model,
  that a recorded `converged_mesh` is NOT comparable across cells,
  and that a curator's own `structure_path` skeleton keeps its own
  token.  Alone among the run settings it is exempt from rule 2's
  resolvability requirement, with the exemption's expiry stated:
  the moment `cell` is recorded on an entry it becomes emitted
  knowledge (VISION Principle 11) and rejoins the rule.

  **A cache trap was found and fixed with it.**  The materialized
  skeleton was cached as `<reference_id>.skl` and reused whenever
  present, so changing the cell and re-running would silently hand
  back the earlier cell's file -- no error, a well-formed skeleton,
  the wrong answer reported as success.  A full-vs-prim comparison
  would then have compared full against full and read as a
  confirmation.  Cached skeletons are now `<reference_id>-<cell>.skl`,
  and DESIGN 5.7 states the general rule: the cached name carries
  every manifest setting that changes what the conversion writes.
  The relaxed `--materialize-only` reader resolves `cell` for real
  rather than leaving it at a placeholder, so a pre-flight and the
  run that follows it still share one cache.

  **First evidence, no cluster time needed.**  New `cif2skl` tests
  drive the reduction through `structure_control` end to end: fcc
  gold goes 4 -> 1 atom and diamond silicon 8 -> 2, with the stored
  asymmetric unit identical either way.  So the reduction is
  correct at least for F-centred cubic.  A regression test also
  pins the ordering the conversion depends on: the space-group
  candidates must be built and verified as `full` (the CIF's atom
  list is a conventional list), and only the winner is rebuilt with
  the caller's cell.

  **NEXT: the live comparison.**  Same manifest twice, `cell =
  "full"` and `cell = "prim"`, into two `--pdb-root`s (which
  separates the structure cache, the workspace, and the database in
  one flag).  The eight seed solids already span three centrings --
  F (six diamond allotropes), I (si_ia-3), C (si_cmce) -- so they
  exercise the reduction broadly with nothing new to curate.
  Compare fingerprints and coefficients for cell-invariance, and
  converged mesh and wall time for the payoff, which scales as
  `1/n^2` (both dominant cost terms carry atom count cubed against
  one factor of k-point count): about 16x for the diamond cells and
  4x for the other two.  THEN decide the default.

  **DECIDED 2026-07-21: the default is `prim`.**  Both live runs
  completed 8/8 (jobs 15165434 full, 15167972 prim) from a wiped
  workspace, so nothing was served from the run-reuse cache, and
  they were run SEQUENTIALLY rather than side by side -- the
  earlier attempt had both on one node, which made its timings
  worthless.

  Cost, per converged calculation:

      diamond Si   (8 -> 2 atoms)   5.1 s -> 2.7 s    1.9x
      Si III BC8   (16 -> 8 atoms)  43.6 s -> 22.8 s  1.9x
      si_cmce      (metal)          13.8 s -> 12.1 s  1.1x

  So about **twice**, not the 16x the `1/n^2` scaling argument
  predicted -- at these sizes the cubic term simply does not
  dominate, and the 8x more k-points a primitive F-centred cell
  needs ([6,6,6] -> [12,12,12]) nearly cancels the cheaper
  diagonalization.  The whole-campaign figure is smaller again,
  1.33x (492 s -> 369 s), because the primitive climb walks
  eleven rungs to the conventional seven.  The campaign number is
  the pessimistic one and NOT the one that governs: a climb is a
  one-time seeding cost per material, while a production run reads
  its density from the guidance dataspace and pays only the single
  converged calculation.  At thousands of simulations, 1.9x is the
  figure that compounds.

  Correctness cost: none measurable.  Converged energies agree to
  **0.002 meV/atom** on every insulator (0.8 meV/atom on si_cmce,
  the metal, which settles at a deliberately rough mesh anyway).
  Reduce and bispectrum fingerprints match across cells in both
  directions for all three centrings, once C126 made the reduce
  descriptor transferable.

  The one genuine risk -- the prim-only conjugation in
  `axis_classes_for_cell` (DESIGN 2.7), the same class of math as
  the `buildAtomPerm` hex/trig bug -- is now directly validated
  rather than merely unexercised.  si_cmce's reduction GENUINELY
  changes its axis classes (`1 2 3` conventional -> `1 1 3`
  primitive, because a C-centred lattice's primitive vectors
  `(a +/- b)/2` have equal length), and the Python port and imago's
  own runtime `computeAxisClasses` agree on the partition for every
  cell and centring tested.  Two independent implementations
  agreeing on a non-trivial answer is much stronger evidence than
  an absence of errors.

  Changed: `DEFAULT_CELL` -> `"prim"` with the measurement recorded
  beside it, `default_run_settings()` emits it, DESIGN 5.7 rewritten
  around the measured figures (replacing the `1/n^2` estimate),
  PSEUDOCODE constant updated.  A manifest naming no cell now gets
  the primitive reduction; `cell = "full"` per solid or in
  `[defaults]` restores the old behaviour for any structure that
  needs it.

  **Follow-up:** recording `cell` in each entry's provenance, so a
  run can be reconstructed from its entry and the cost dataspace
  can tell an 8-atom run from a 2-atom one.  Tracked as C127.  Note
  it does NOT affect dedup -- an earlier draft of this entry claimed
  it did, and that was wrong; see C127 for the measurement that
  corrected it.

- [ ] C127. Record `cell` in each entry's provenance, and make it a
  required, resolvable run setting.  Raised when C109 moved the
  default to `prim` (2026-07-21), so a database can now hold entries
  harvested under either cell.  LOW priority -- see the correction
  below, which removed the urgency the first draft claimed.  DESIGN
  + CODE; DESIGN 5.2 (provenance block) / 5.2.5 (the version gate) /
  5.7 (the run setting) / 8.2 (the cost size signature).

  **A correction, recorded because the reasoning is the useful
  part.**  This entry was first written claiming that mixing cells
  would leave DUPLICATE environments the dedup could not collapse,
  because two harvests of one environment in different cells differ
  in the last digits of their stored distances.  That was wrong, and
  measuring it took one script.  The dedup keys on the preferred
  BISPECTRUM descriptor (5.2.3), not on the reduce shell code: the
  engine computes it from a periodic neighbour list, emits seven
  significant figures, and both cells produce the SAME seven --
  bitwise identical across all nine channels, L2 distance 0.0
  against a similarity floor of 0.10.  Inserting every prim entry
  into a full-harvested database under deliberately different labels
  (so the label-replace path could not mask the question) skipped
  all seven as duplicates: 8 entries before, 8 after.  The last-digit
  differences that prompted the worry are in the REDUCE distances,
  computed in Python from coordinates at double precision -- a
  different fingerprint family, and one the dedup never consults.

  **`cell` must never enter the dedup or the match.**  This is the
  trap the correction exposes, and it is worth stating as a rule
  rather than leaving implicit.  Folding `cell` into either key
  would manufacture distinctions the physics does not have: one
  environment stored twice because a curator drew a different cell,
  inflating the database with redundancy and teaching the learned
  predictor (5.2.4) that cell choice is a property of an atom's
  surroundings.  C126 and the C109 validation exist precisely to
  establish that it is not.  `cell` belongs beside `commit` and
  `generated_at` -- provenance describing where a number came from,
  never a key describing what it means.

  **What recording it actually buys.**  Two things, both real but
  neither urgent:
    (a) RECONSTRUCTION.  The Imago provenance fields exist so an
        entry's originating SCF can be identified and re-run.  The
        cell is now part of what defines that run -- it fixes the
        atom count and, through the reciprocal cell, the mesh the
        climb converges on -- so an entry without it cannot be
        reproduced from what it records.
    (b) THE COST DATASPACE (section 8), whose size signature is
        built on `atom_count` and `secular_dimension`.  A primitive
        cell halves both.  A resource model fitted across mixed
        cells with no field distinguishing them would be fitting
        the cell choice as unexplained scatter.  This is the
        stronger of the two, and it only bites once the cost
        dataspace is actually being trained (C77-C82).

  **The work.**  Add `cell` to the required Imago provenance set
  beside `type_assignment`, which by the C105 rule (the
  required-field set IS the version) makes it a v2 -> v3 schema
  bump.  Register the migration: `cell` IS derivable for every file
  written before C109, because the default was `full` throughout, so
  the derivation fills `"full"` honestly.  Then drop `cell` from
  `EXEMPT_RUN_SETTING_KEYS` so a manifest must resolve it -- the
  exemption in DESIGN 5.7 lasts exactly as long as `cell` is
  recorded nowhere, since the rule it is exempt from exists so that
  nothing EMITTED rides on an implicit default (VISION Principle
  11).  Recording it ends the exemption by definition.

  **Also the first real exercise of the C105 machinery**, which so
  far has an empty `SCHEMA_MIGRATIONS` table and a version gate that
  only ever refuses.  Doing it here would prove the migrate-when-
  honest path with a derivation that is genuinely derivable.  The
  one time-sensitive aspect: that derivation is honest only while
  the pre-C109 history is entirely `full`, so it gets murkier the
  longer mixed-cell harvesting runs -- though since every database
  can simply be regenerated at this stage, that is a mild argument
  rather than a deadline.

