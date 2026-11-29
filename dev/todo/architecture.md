## ARCHITECTURE

- [x] A1. Add numTetrahedra, tetraVol, tetrahedra(:,:),
  numFullMeshKP, fullKPToIBZKPMap(:) to O_KPoints module
  (ARCHITECTURE 2, DESIGN 2.5)
- [x] A2. electronPopulation_LAT lives in populate.F90
  (O_Populate), alongside electronPopulation. Tetrahedra
  data passed from O_KPoints as arguments.
  (ARCHITECTURE 2)
- [ ] A3. Introduce compile-time working precision kind
  (`wp`) in kinds.f90; propagate to all floating-point
  declarations, constants, and I/O type tags so a single
  build flag switches between double and single precision
  (ARCHITECTURE 6.1)
- [ ] A4. Restructure alpha-pair inner loops in
  integrals.F90 (gaussOverlapOL and siblings): separate
  selection phase (which pairs survive alphaDist test)
  from compute phase (evaluate integral), producing a
  packed list for branchless SIMD execution
  (ARCHITECTURE 6.2)
- [ ] A5. Identify accumulation sites that require
  compensated (Kahan) summation or reordering for
  numerical stability at single precision; implement
  guards and validate (ARCHITECTURE 6.1)
- [ ] A6. GPU offload of restructured integral compute
  phase via OpenACC, CUDA Fortran, or OpenMP target
  (ARCHITECTURE 6.3)
- [x] A8. Write ARCHITECTURE §10 (historical guidance
  dataspace, VISION Goal 5).  Done 2026-05-28 (categorical
  signature shape); rewritten 2026-05-29 (Path B) when
  signature changed from (elements + stoichiometry +
  structural_class) to (system_type + composition_vector +
  lattice_family) with k-NN regression replacing the
  categorical lookup.  Final shape (eight subsections):
  10.1 layout under share/historicalGuidanceDB/ with
  entries/<system_type>/, staging/<system_type>/,
  SCHEMA_VERSION marker, and elemental_groups.toml table; 10.2
  TOML format with signature-first + measured + context +
  verification + provenance invariants; 10.3 data flow
  diagram showing the two-stage k-NN predictor and the
  variance-aware widening; 10.4 feature space (13-d
  composition + 6-axis lattice family + 4-way system_type)
  and the k-NN predictor; 10.5 curation/regeneration/harvest
  with seed-flight auto-promote rule; 10.6 module impact
  (guidance_db.py library, kaleidoscope helper,
  guidance_harvest.py, guidance_promote.py, future
  guidance_migrate.py, plus a small imago.py extension to
  expose gap/spin/dos in result.toml, tracked as C76); 10.7
  relationship to other prongs (no-link with DESIGN 5
  closed by decision); 10.8 open architectural questions
  including polytype confusion + spin-pol-vs-AFM
  interpretation + functional/basis as sub-models vs
  features.
- [x] A7. Write ARCHITECTURE §9 (high-throughput
  calculation flights / "kaleidoscope", VISION Goal
  4).  Layers + one-directional dependency graph (9.1);
  imago.py CLI+callable API with two entry modes (9.2);
  ase_imago.py ASE Calculator kept separate, with the
  ASE-free StructureControl factory / adapter-glue split
  (9.3); kaleidoscope/ Parsl dispatcher with a pluggable
  wingbeat seam (9.4); cod_fish.py + cif2skl.py
  acquisition front-end (9.5); workspace layout +
  general run-reuse cache (mechanism in kaleidoscope,
  key fields per client) (9.6); clients +
  producer-as-client reframing (9.7).  Done 2026-05-20
  (commit 2dc5b30).  The workspace scheme (9.8), left
  open then, is now resolved by D13 / DESIGN 6.2.4 and
  ARCH 9.6/9.8 updated to match (2026-05-21).
- [x] A9. Write ARCHITECTURE §11 (resource & cost guidance
  dataspace, VISION Goal 6).  Done 2026-05-29.  Eight
  subsections paralleling §10: 11.1 relationship to §10 (sibling
  not extension; portability is why they stay separate); 11.2
  layout partitioned by hardware fingerprint + the
  single-execution-observation atomic unit; 11.3 the four
  observation blocks (size signature incl. 1-Schrodinger /
  4-Dirac components + secular dimension, execution config,
  two-layer build config, measured resources); 11.4 capture
  from four sources (dispatch config, CMake build_info, sacct,
  imago self-report) + retained censored failed runs; 11.5
  feature space + physics-informed regressor + provisioning
  consumer; 11.6 module impact (resource_db.py,
  resource_harvest.py, provisioning consumer, future
  resource_migrate.py, CMake build_info hook); 11.7 relationship
  to other prongs; 11.8 open questions (fingerprint + build-knob
  granularity, peak-memory capture, node contention, censored
  data, portable normalization).
- [x] A10. Licensing and attribution machinery (ARCHITECTURE
  1.1).  Done 2026-07-27.  Imago shipped with no license at all,
  which made it technically all-rights-reserved and left nothing
  for a downstream reader to attribute to.  Settled on ECL-2.0,
  continuing OLCAO's choice: verbatim LICENSE, NOTICE carrying
  the OLCAO lineage and the Birkbeck College space group
  provenance, CITATION.cff with ORCID, CONTRIBUTING.md stating
  the copyright-versus-authorship policy, README.md, and a
  two-line SPDX + copyright header on all 259 shipped source
  files (256 under src/ plus rappture/ and middleware/).  The
  tree is REUSE 3.3 compliant, verified by `reuse lint` at
  313/313 files, with REUSE.toml covering data and documentation
  that cannot hold a comment.  Governed at ARCHITECTURE rather
  than PSEUDOCODE because file headers carry no algorithmic
  content; see the "Why this level" note in 1.1.
- [ ] A11. Decide the licensing status of src/data/spaceDB.tgz
  (ARCHITECTURE 1.1).  The REUSE.toml blanket rule declares
  src/data/** as ECL-2.0, which sweeps in spaceDB.tgz -- whose
  contents derive from the Birkbeck College crystallographic
  tables credited in NOTICE.  The compilation and encoding are
  ours; the underlying tables are not, so the blanket
  declaration asserts a license over material that did not
  originate here.  Crystallographic tables are largely
  uncopyrightable facts, so this may well be fine, but it is a
  claim rather than a formality and should not rest on a glob
  pattern.  Resolve by either confirming the blanket rule or
  splitting spaceDB.tgz into its own annotation.  A NOTE in
  REUSE.toml flags the question at the point of decision.
- [ ] A12. Mint a DOI and complete CITATION.cff (ARCHITECTURE
  1.1).  Connect the repository to Zenodo, tag a release, and
  backfill the three fields left commented in CITATION.cff:
  version, date-released, and doi.  The DOI is what a reference
  list can actually point at -- a repository URL is not a
  citable object and does not accrue credit through the
  indexing services -- so this is the step that converts the
  citation metadata from a statement of intent into something
  a reader can cite.  Feeds D20, which needs the DOI for the
  banner text.

- [x] A13. Establish the runtime output control facility
  (ARCHITECTURE 12).  Written 2026-07-27 alongside D20, which
  is its first client.  IMAGO_VERBOSENESS takes a
  comma-separated list of category NAMES; the bitmask is
  private.  A numeric form was considered and deliberately
  rejected: accepting one publishes the bit assignment as soon
  as anyone writes it into a job script, and this project
  records every invocation into a `command` file, so those
  settings persist -- renumbering afterward silently changes
  what old scripts do.  Names can be reordered freely and an
  unrecognized one can be reported; a numeric form can be added
  later without breaking anything, but cannot be withdrawn.
  Three behaviours fixed: unset means `normal` not silent,
  unknown names warn and continue, `none` is explicit.  Only
  the `banner` category is defined; the categories that matter
  for the debugging and parallelization campaigns are
  deliberately left unenumerated so that work names them.
---

