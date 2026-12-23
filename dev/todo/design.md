## DESIGN

- [x] D1. Resolve memory strategy for PDOS projection array
  P(alpha, n, k): store at IBZ k-points only, apply
  atom permutation on-the-fly during tetrahedron
  corner assembly (DESIGN 1.4)
- [x] D2. Verify that electronPopulation_LAT correctly
  replaces electronPopulation for bond order in all
  cases (DESIGN 1.5, 2.5) -- resolved: weight is
  correct but accumulation needs atom permutation
- [x] D3. Design IBZ warning/detection for Gaussian PDOS
  path -- resolved: makeinput mesh mode now writes
  style code 1 (axial counts), so Imago builds the
  full mesh internally for both Gaussian and LAT.
  Style code 0 (explicit list) retained for special
  cases with a prominent warning (DESIGN 2.6)
- [x] D4. Write PSEUDOCODE for atom permutation fix:
  atomPerm table (section 4), fullKPToIBZOpMap save
  (section 5), corrected Q* (section 6), corrected
  bond order (section 7) (DESIGN 2.4, 2.5)
- [x] D7. Design initial SCF potential database: TOML
  schema and validation rules (5.2), in-memory
  representation (5.4), deterministic hand-formatted
  emitter (5.5), lookup with isolated/legacy fallback
  (5.6), layered-reproducibility build pipeline
  (5.7), and 20%-iteration-reduction validation harness
  (5.8) (DESIGN 5; VISION Goal 3; ARCHITECTURE 8)
- [x] D8. Finalize curation manifest schema.  Done 2026-05-11.
  Schema v1 (TOML), validation rules, cache layout, and COD-fetch
  contract are fully specified in DESIGN 5.7.  ARCHITECTURE 8.8's
  open question on file format is closed in favor of TOML, with
  the full spec referenced into DESIGN 5.7.  Key decisions: TOML
  format; two-level `[[reference_solid]]` / `[[reference_solid.entry]]`
  shape with all fields required in v1; manifest lives in
  `share/atomicBDB/`; per-solid source is `cod_id + cod_revision`
  XOR `structure_path`, with structures fetched from the
  Crystallography Open Database at regeneration time using the
  pinned revision; six strict-refusal validation rules;
  direct-comparison cache under `share/atomicBDB/cache/scf/<reference_id>/`
  with byte-compared structure file copies (no hashing) for
  debuggability; strict refusal on COD-fetch failures.
- [x] D9. Phase 2 design: schema v2 with per-entry
  `default` tag and `[[potential.fingerprint]]` sub-blocks
  (DESIGN 5.2); gold sketch update (DESIGN 5.3); in-memory
  `FingerprintRecord` and `default_entry()` (DESIGN 5.4);
  full composition selection algorithm with spatial-scope
  references between `-target`/`-block name=NAME` and
  `-reduce`/`-bispec scope=NAME` (DESIGN 5.6); producer-
  side fingerprint harvest with loen runs cached per
  `(method, sub_spec)` (DESIGN 5.7 v2); two of three
  Phase-2 open questions resolved (DESIGN 5.9, with
  interpolation parked for Phase 3 and element-aware
  bispec carried as a Phase-2 follow-up D10);
  sequential loen for Fortran-side matchers (DESIGN
  5.10; later revised from a nested bootstrap to the
  makegroups sequence); matcher protocol architectural
  section
  inside `makeinput.py` (ARCHITECTURE 8.9).  Done
  2026-05-19, refined the same day to shrink
  ARCHITECTURE 8.2 to a pointer at DESIGN 5.2/5.3,
  rewrite ARCHITECTURE 8.4 around the matcher-driven
  reality, clarify ARCHITECTURE 8.7's
  Fortran-changes scope (Phase-2 base vs follow-up),
  swap "species centroid" for a per-matcher
  `representative` method (DESIGN 5.6.5 / ARCHITECTURE
  8.9), correct DESIGN 5.10.2 step 2 (no `-pot` flag in
  the nested call; default tag flows through), and
  enumerate the full bispec LOEN parameter contract
  (DESIGN 5.10.5).  Element-aware bispectrum design
  is now its own task D10.
- [ ] D10. Design the element-aware bispectrum
  (Phase-2 follow-up).  Specify the `bispecByElement`
  parameter in `O_Input`; the per-neighbor-element
  accumulation in `computeBispectrumComponent`; the
  extended `fort.21` output format (per-element
  vector slices labeled in atomic-number order); the
  `(neighbor_element, vector)` payload shape in
  `[[potential.fingerprint]]` records; the matcher-
  distance semantics that zip by neighbor-element
  symbol with missing-element fallback to L2 of the
  present side; the `by_element = true` sub_spec key
  in `BispecMatcher.to_loen_input` per DESIGN 5.10.5;
  and how the producer harvests the element-aware
  variant.  Adds at least one new sub-section under
  DESIGN 5 (proposed 5.11) and updates DESIGN 5.9 to
  fold this back in.  Must land before C62
  implementation begins.

### Kaleidoscope prong (VISION Goal 4, ARCHITECTURE 9)

- [x] D11. Design the imago.py callable API (ARCH 9.2):
  the result object, the two entry granularities
  (prepared run dir; structure+options driving
  makeinput), the CLI-as-thin-wrapper refactor, and how
  the existing checkpoint and lock-file behavior is
  preserved.  Foundation for D12/D13.

  Done 2026-05-21.  Landed as new DESIGN section 6
  (the kaleidoscope DESIGN home; DESIGN 6 <-> ARCH 9,
  same offset as DESIGN 5 <-> ARCH 8).  Section 6.1
  covers: 6.1.1 the C48.3 client requirements stated up
  front (converge verdict, converged-scfV path, run
  conditions, iteration count); 6.1.2 the `ImagoResult`
  dataclass + `RunStatus` enum (CONVERGED /
  NOT_CONVERGED / FAILED / SKIPPED); 6.1.3 the two entry
  modes (`run_prepared`, `run_structure`) and the CLI
  split into parse-argv / pick-mode / translate-result;
  6.1.4 the private run core and cwd-restore discipline
  for the long-lived kaleidoscope worker; 6.1.5
  lock-file (already per-run-dir) and within-run-dir
  checkpoint preservation, with the boundary against
  kaleidoscope's coarser run-reuse cache; 6.1.6 open
  details deferred to PSEUDOCODE/C63 (output-key
  enumeration, iteration/energy parsing, StructureControl
  input type, API-mode call provenance).  Key judgments:
  run-level failures are returned as statuses while only
  contract failures raise (Principle 10, never sys.exit
  in the API path); cwd restored on exit.  PSEUDOCODE for
  D11 still pending (after D13 lands, then /refine).
- [ ] D12. Design ase_imago.py ImagoCalculator (ARCH
  9.3): implemented_properties (energy / forces / stress
  / charges / ... plus Imago specialties as custom
  result keys), unit conversions, and the ASE-free
  StructureControl factory in structure_control.py plus
  the adapter-layer Atoms-reading glue.
- [x] D13. Design the kaleidoscope flight dispatcher (ARCH
  9.4, 9.6): the Parsl dispatch model, the pluggable
  wingbeat seam, complete-and-report status tracking, the
  workspace layout + id / <calc> tag / status.toml
  scheme (resolves the ARCH 9.8 open item), and the
  run-reuse cache mechanism with client-supplied key
  fields.

  Done 2026-05-21.  Landed as DESIGN section 6.2,
  building on 6.1 (the default wingbeat calls the 6.1 API
  and persists the 6.1.2 ImagoResult).  Subsections:
  6.2.1 the domain-agnostic data model (CalcUnit /
  Flight, with flight.toml as a generated record);
  6.2.2 the pluggable wingbeat seam (Wingbeat.run -> generic
  WingbeatOutcome with an opaque wingbeat-supplied `detail`;
  ImagoWingbeat maps ImagoResult and persists result.toml);
  6.2.3 Parsl dispatch (one python_app per unit; both
  sweep and tight-loop shapes; per-future exception catch
  for Principle 10); 6.2.4 the workspace layout that
  RESOLVES ARCH 9.8 (id charset/uniqueness rule, optional
  <calc> tag + derivation, the five-value status.toml
  schema with convergence carried in `detail` not
  `status`); 6.2.5 the run-reuse cache (mechanism/policy
  split; key = verbatim scalar fields + byte-compared key
  files, generalizing the producer's is_cached_v2;
  resume == re-run); 6.2.6 client-side harvest via the
  run dir + the FlightReport (subsumes C48.3's
  producer-as-client shape); 6.2.7 open details for
  PSEUDOCODE/C68.  Key judgment: kaleidoscope stays
  domain-agnostic (Principle 9) -- it tracks generic
  lifecycle status and records but never interprets the
  wingbeat's `detail`; all harvest is client-side.

  Refined 2026-05-21: ARCH 9.6/9.8 updated to mark the
  workspace scheme resolved by DESIGN 6.2.4 (the open
  item under A7).  PSEUDOCODE follows as P6/P7.
- [x] D14. Design structure acquisition (ARCH 9.5):
  cod_fish.py and cif2skl.py.  cod_fish.py is a four-verb
  COD front-end -- get (strict pinned fetch), search
  (composition/author query over COD result.php, exact
  composition via strictmin=strictmax=len(elements), a
  numbered candidate table saved to a session file), pin
  (resolve chosen rows' revisions by index -> manifest
  fragment), and rank (advisory triage by ambient
  conditions / named phase / spacegroup consensus / volume
  outliers).  cif2skl.py PRESERVES the space group: ASE
  parses the CIF (authored asymmetric unit + IT#/setting +
  full expansion), the spaceDB <IT#>_<letter> variant is
  chosen by VERIFICATION (write asymmetric unit + token,
  apply_space_group, match ASE's expansion -- no operation
  parsing, origin falls out), and the skl is written as
  asymmetric unit + token; no match is a hard error with a
  --space override.  No spglib (CIF symmetry taken as
  authored, checked not re-derived).  PSEUDOCODE for
  D11-D14 follows once each design lands.
- [ ] D19. Design the user-facing flight-construction surface
  (ARCH 9 / DESIGN 6).  Today a flight exists only as a
  hand-written Python `Flight` of `CalcUnit`s built on the C71
  `build_kpoint_convergence` helper; there is no way for a user to
  assemble a campaign without writing Python.  Decision 2026-06-17:
  design the front-end BEFORE coding it (design-first).  Settle the
  surface: a CLI, a config/spec file (e.g. a campaign TOML listing
  structures x option axes), or a thin convenience module; how the
  structure list is supplied (skl paths now; CIF/COD once D14 lands);
  how option-axis sweeps are expressed and mapped onto the existing
  SweepRecord; and where this sits relative to kaleidoscope's
  domain-agnostic core (Principle 9 -- the builder is a client of
  the dispatcher, never inside it).  Pairs later with a C-level
  implementation task once the surface is fixed.  Relates to D14
  (structure intake) and the C92 single-structure guidance path.
- [ ] D21. The convergence threshold sits BELOW the ladder's own
  noise floor, so passing it is luck rather than convergence.
  This one sentence accounts for the whole cluster of symptoms
  chased on 2026-07-31: si_cmce's Gaussian ladder "converging" on
  scatter, three separate one-rung-short near-misses, and four of
  five elemental metals running to the ceiling.  A bar beneath the
  noise can only be cleared by a coin landing the same way twice.
  **The measurement.**  Top-of-ladder rung-to-rung scatter, all in
  eV per atom: Al 0.00082 under LAT and 0.00469 under Gaussian,
  Fe ~0.0015, the transition metals ~0.001.  The threshold is
  5e-4.
  **What relaxing it does.**  Converged mesh by threshold, mesh
  order, failed rungs excluded throughout:

        solid              5e-4        1e-3        2e-3        5e-3
        Al                 --          [16,16,16]  [16,16,16]  [16,16,16]
        Co                 [16,16,16]  [16,16,16]  [16,16,16]  [12,12,12]
        Cu                 --          [12,12,12]  [10,10,10]  [8,8,8]
        Fe                 --          --          [13,13,13]  [12,12,12]
        Ni                 --          --          [16,16,16]  [12,12,12]
        si_cmce            [14,14,13]  [11,11,10]  [8,8,7]     [8,8,7]
        si_fd-3m (six)     [12,12,12]  [10,10,10]  [10,10,10]  [8,8,8]
        si_ia-3            [11,11,11]  [9,9,9]     [7,7,7]     [6,6,6]

  **The si_ia-3 row is CORRECTED, 2026-08-04.**  It previously read
  `--  --  [11,11,11]  [9,9,9]`, i.e. failing at the two tightest
  bars.  That is wrong in a specific and instructive way: the whole
  row was shifted one column right, so every entry was attributed
  to the next looser threshold.  D22's numbers for the same solid
  disagreed with it and turned out to be the correct ones.
  Re-measured from scratch on a clean 17-rung ladder (meshes 4 to
  20, one binary, one integration scheme, every rung converged,
  computed in a single run) under `jobs/si_ia3_remeasure/`.  The
  new energies match the old ones digit for digit, so the shift was
  in the SCORING, not the physics.
  Consequence: si_ia-3 converges at every bar, including 5e-4.  The
  claim that tightening the threshold would cost us this solid --
  which nearly blocked C146 -- was never true.

  At 2e-3, ALL THIRTEEN converge.  The insulators degrade
  gracefully -- [12,12,12] to [10,10,10] -- while si_cmce, a
  metal, pays most ([14,14,13] to [8,8,7]), which is precisely the
  case DESIGN 3.12.3 already concedes should be rough.
  The Al row was first recorded as failing at every threshold
  below 5e-3.  That row had been read off the GAUSSIAN ladder --
  the al_parity comparison ran its two arms into the same run
  directory and Gaussian went second, so one row of an otherwise
  all-LAT table was a different scheme.  For the record, the two
  differ sharply and the difference is the point:

        Al LAT       --   [16,16,16]  [16,16,16]  [16,16,16]
        Al GAUSSIAN  --   --          --          [18,18,18]

  Under LAT Al converges at 1e-3; under unsmeared Gaussian it
  needs 5e-3.  "Al resists relaxation" was an artifact of the
  mislabelled row, not a property of aluminium.
  **Why this suits the deliverable.**  3.12.3 justifies the metal
  short-circuit by observing that "the initial-potential database
  wants a *rough* good starting point for a later self-consistent
  calculation, not a converged energy".  The threshold never got
  the same scrutiny.  5e-4 eV/atom is 0.5 meV/atom -- a
  publication-grade bar applied to a starting guess that the next
  calculation re-converges anyway, and to guidance a curator reads
  as advice rather than as an answer.
  **Two properties that make this cheap and honest.**  It needs no
  code: `kpoint_convergence_threshold` is already a per-solid
  manifest key (`HARVEST_SETTING_KEYS`, curation_manifest.py), so
  a curator wanting a tighter bar on one material can still ask
  for it.  And it is self-describing: a staged entry carries
  `metric_threshold` in `entry.verification`, so a looser entry is
  labelled as such and the dataspace does not degrade silently.
  **Proposed:** raise the default to sit above the measured noise
  floor -- 2e-3 on this evidence -- and say in DESIGN that the
  threshold MUST sit above it, with these numbers as the reason.
  A later reader should not tighten it back without re-measuring
  the floor.
  **Confirmed live, 2026-07-31.**  Both campaigns re-run with
  `kpoint_convergence_threshold = 2e-3` in the top-level
  `[harvest]` block.  Every rung hit the cache -- the threshold is
  a harvest setting and is not part of the cache key -- so this
  cost minutes and tested the rule as the climb GROWS a ladder
  rather than as a re-score of a finished one.  Al [16,16,16], Cu
  [10,10,10] and all six si_fd-3m [10,10,10] matched the table
  exactly, and staged entries carry
  `metric_threshold = 2.0e-03` as intended.
  Two rows did not match, both for understood reasons.  si_cmce
  settled at [5,5,5] because the Si manifest carries no
  `climb_shape`, so the automatic climb's metal short-circuit
  fired -- a different question, not a different answer.  si_ia-3
  gave [7,7,7] against a predicted [11,11,11] because it computed
  a NEW rung at [3,3,3]: `stride_threshold` is
  `threshold * stride_flatness_multiple`, so relaxing the
  threshold also loosens the bracket and the climb takes a
  different PATH, not merely a different verdict on fixed rungs.
  Offline re-scoring is therefore exact for `unit_step` solids
  (all five metals matched) and only indicative for bracket-refine
  ones.  Worth remembering before trusting any future re-score.
  **What this does NOT resolve.**  It makes the ladder's
  non-monotonicity stop mattering; it does not remove it.  That
  property is real, measured, and recorded below, and this entry
  should not be closed as though the ladder were fixed.

  ---

  **The recorded property: the mesh ladder is not a monotone
  refinement.**  DESIGN 3.12.1 separates the roles cleanly --
  density is the currency, the mesh is the step -- and 3.12.2
  justifies the step as "each is the *finest* mesh the symmetry
  permits".  Both hold.  Neither establishes what the two-sided
  flatness test assumes: that a later rung is a BETTER sampling
  than the one before it.  For fcc at the standard shift it is
  not.  Irreducible point counts by parity:

        odd  n:  19  44  85 146 231 344 489 670
        even n:   8  16  29  47  72 104 145 195 256

  At comparable n the odd meshes carry 2-3x the sampling, so
  [20,20,20] (256 points) is a step BACKWARDS from [19,19,19]
  (670).  The ladder alternates between a good sampling and a poor
  one and the energy zigzags accordingly.
  How much of the metals' non-convergence this explains is
  PARTIAL, and the distinction matters: Cu converges once the
  rungs are ordered by sampling, so for Cu the ladder was the
  whole problem.  Al and Fe converge under NEITHER ordering, so
  something further is at work for them -- Fe especially, which is
  bcc and has no parity split to begin with (counts 6, 10, 14 ...
  250, already monotone) yet still scatters at ~1.5e-3.  Do not
  close this expecting the ladder fix to convert every metal.
  **Not a LAT defect -- measured, not assumed.**  fcc Al, same
  manifest, one token changed, run directories/prepare/scratch
  cleared before each arm, `atomicPDB` verified to hold only
  "isolated" both times so neither arm warm-started from the
  other's potential, both arms opening on [4,4,4] and agreeing on
  the irreducible count at every rung.  Top-four rung-to-rung
  scatter (eV/atom):

        family      LAT       gaussian
        full      0.00082     0.00469
        odd-only  0.00120     0.00127
        even-only 0.00943     0.01803

  BOTH schemes zigzag and Gaussian zigzags worse, so the
  alternation belongs to the k-mesh sequence.  `generateTetrahedra`
  and the `fullKPToIBZKPMap` unfolding are exonerated; no code bug
  is in play.  A by-product worth keeping: on a parity-consistent
  ladder LAT reaches 1e-4 flatness at [17,17,17] while unsmeared
  Gaussian is still scattering at 1.3e-3 -- LAT converges Al and
  Gaussian does not.  Ladders kept at
  `jobs/al_parity/ladders/{linear-tetrahedral,gaussian}/`.
  **Secondary options, kept because they were measured, not
  because they are the fix.**  Raising the threshold above the
  noise floor buys twelve of thirteen; ordering buys two of five.
  Reach for these only if the threshold change proves
  insufficient, or in combination where a solid still resists.
  (a) Walk a sampling-consistent ladder.  Two candidates: fix a
  parity and step cubic n by 2, or order rungs by IRREDUCIBLE
  COUNT.  Re-scoring the existing metal ladders both ways favours
  the second, and not marginally:

        solid  mesh order      irreducible-count order
        Al     NOT converged   NOT converged
        Cu     NOT converged   converges at n=16
        Ni     converges n=18  converges at n=13
        Co     converges n=16  converges at n=13
        Fe     NOT converged   NOT converged

  Three of five against two, and Ni and Co settle at n=13 rather
  than 18 and 16 -- cheaper meshes, not merely more passes.
  Ordering also generalises: Fe is bcc and its counts are already
  monotone (6, 10, 14, ... 250) with no parity split at all, and a
  low-symmetry cell increments one axis class at a time so
  "parity" is not even defined for it.  Fixing a parity would also
  commit every rung to the EXPENSIVE family, since for fcc the odd
  meshes are the well-sampled ones.  Read the parity split as the
  symptom that exposed the problem in fcc, not as the thing to
  fix.
  (b) Extend by one rung when the ceiling is reached with the
  PENULTIMATE rung two-sided flat.  Endpoints are never eligible
  (3.12.3), so a ladder can stop exactly one rung short of being
  able to confirm what it has already found.  Observed three
  times and re-verified against `pick_converged_climb`: si_cmce
  uncorrected LAT at `max_count = 18` (penultimate [17,17,15]), Al
  re-sorted by irreducible count, and Al's odd-only family here.
  The trigger is the CONJUNCTION -- ceiling reached, verdict not
  converged, penultimate rung two-sided flat.  Penultimate
  flatness alone is not the signal; converged ladders show it too,
  which is unsurprising since they settle near the top.  Cheap to
  detect, and it converts near-misses into results.
  (d) `gap_ev` is measured on a mesh chosen to converge the
  ENERGY, which mis-classifies metals and degrades insulator
  entries.  Split out as **D22** -- it concerns what a guidance
  entry measures, not how the climb stops.  It belongs here only
  in that raising the threshold makes it worse, by moving the rung
  the gap is read from.
  (c) Exclude rungs whose SCF did not converge from the flatness
  test.  NOT secondary -- this one is a plain defect and survives
  every threshold.  Today such rungs are read as ordinary energies
  and can be SELECTED: ni_fm-3m_225_2006 reported
  `converged_mesh = [18,18,18]`, a rung whose own `result.toml`
  says `status = "not_converged"`.  Cu and Fe carry failed rungs
  inside their ladders too.  Do this regardless of what happens to
  the threshold.
  DESIGN 3.12.1 / 3.12.2 / 3.12.3.

- [ ] D22. A gap read at the energy-converged mesh is not a
  converged gap.  `gap_ev` is recorded from whichever rung the
  climb happens to stop on -- a mesh chosen to converge the
  ENERGY -- and it is then used as a predictor key (DESIGN 7.6)
  and as the metal test's sole input (3.12.3).  Neither use was
  ever argued for.  Split out of D21(d) on 2026-07-31.
  **Failure 1: metals recorded as gapped insulators.**  The 2e-3
  confirmation staged these:

        al_fm-3m_225       converged_mesh=[16,16,16]  gap_ev=0.124
        cu_fm-3m_225_2011  converged_mesh=[10,10,10]  gap_ev=0.185

  both with `gap_kind = "indirect"`, against
  `metal_gap_threshold = 0.05`.  Aluminium is the textbook
  free-electron metal.  The 0.124 eV is the finite-mesh artifact
  of C138(e) -- a level SPACING in the globally sorted spectrum,
  not a gap at E_F -- and at the rung this climb stopped on it
  cleared the metal cutoff by 2.5x.  Ni, Co and Fe were gated
  correctly on the same run, so this is not a blanket failure but
  a silent, material-dependent one, which is worse.  Both entries
  were deleted from staging before promotion could fix them in
  place; the underlying defect is untouched.
  **Failure 2: the recorded gap moves with the convergence bar.**
  si_ia-3, same material and same scheme, differing only in the
  bar (numbers confirmed 2026-08-04 on a clean re-measured ladder):

        thr=5e-4   mesh=[11,11,11]   gap_ev=0.193
        thr=1e-3   mesh=[9,9,9]      gap_ev=0.257
        thr=2e-3   mesh=[7,7,7]      gap_ev=0.370
        thr=5e-3   mesh=[6,6,6]      gap_ev=0.429

  **This entry's reading of that was WRONG, and the truth is
  worse.**  It said "si_ia-3 really is an insulator" and called the
  move a degraded gap.  The premise is false.  Scored over 17 rungs
  from [4,4,4] to [20,20,20], si_ia-3's gap goes to ZERO as 1/n^2:

        n     gap      gap*n^2
        10    0.1682   16.82
        14    0.0900   17.64
        18    0.0564   18.27
        20    0.0464   18.56

  `gap*n^2` is flat -- it rises by a factor of 1.10 while n
  DOUBLES.  A real gap approaches a constant, so that product would
  have grown by a factor of 4 over the same span.  This is not a
  gap converging; it is the level spacing at the Fermi surface
  shrinking with the mesh, the artifact `populate.F90:253-265`
  describes in advance.  Si III in the BC8 structure is reported as
  semimetallic, which fits.
  So the 0.193-to-0.370 move is not a real gap degrading.  It is
  the SAME artifact read at two different meshes, and every value
  in the table above is fictitious.
  At [20,20,20] the gap reads 0.0464 eV -- BELOW the 0.05 eV metal
  cut.  Push the ladder a little further and this solid classifies
  as a metal.
  **Failure 2 as originally stated is REFUTED, and the real defect
  is a different one.**  Measured 2026-08-04 on diamond silicon,
  the unambiguous insulator of the seed set: 21 rungs from [4,4,4]
  to [24,24,24], one build, one scheme, every rung converged
  (`jobs/si_fd3m_gapcheck/`).  Its gap IS real -- `gap*n^2` grew
  30.45x from n=4 to n=24 against 36x predicted for a constant gap,
  as against si_ia-3's 1.10x -- and it settles near 0.805 eV.
  The threshold costs that gap almost nothing:

        thr=5e-4   mesh=[12,12,12]   gap_ev=0.8046
        thr=1e-3   mesh=[10,10,10]   gap_ev=0.8061
        thr=2e-3   mesh=[10,10,10]   gap_ev=0.8061
        thr=5e-3   mesh=[8,8,8]      gap_ev=0.8285

  A TENFOLD change in the bar moves the recorded gap by 3% -- 24
  meV.  The 0.18 eV move this entry was built on came entirely from
  si_ia-3, where the gap was fictitious at every mesh.  On a
  material with a real gap, the convergence bar is not the problem.
  **What IS the problem: mesh parity.**  Consecutive rungs of the
  same ladder disagree far more than any two thresholds do:

        [11,11,11]  0.9572
        [12,12,12]  0.8046
        [13,13,13]  0.9145

  19% between neighbours.  The ladder carries a strong parity
  sawtooth -- even meshes settle to ~0.805 by n=12 while odd meshes
  are still 4.6% high at n=23 (0.8419) -- so the two families
  approach the same limit at very different rates.  The recorded
  gap therefore depends on the PARITY of whichever rung the climb
  stops at.  This run landed on 12, 10, 10 and 8, all even, and
  agreed with itself by luck; a bar settling on [11,11,11] would
  have recorded 0.957 against 0.806.
  So the headline claim survives intact -- a gap read at the
  energy-converged mesh is not a converged gap -- but the mechanism
  is mesh-family sensitivity of order 19% between neighbours, not
  threshold sensitivity of order 2x.  That is a smaller error and a
  much more erratic one: it does not scale with anything a curator
  controls, and it cannot be reasoned about from the threshold.
  The energy on that same ladder is settled to the eighth decimal,
  -7.77652760 repeated across the top nine rungs.
  Caveat on provenance: the si_fd-3m ladder was built by commit
  9e5a936b and the si_ia-3 one by a5fc5bc9, a POPTC commit having
  landed between them.  Each ladder is internally consistent, which
  is what the scaling test needs, and the change was to the optical
  path rather than the ground-state SCF -- but the two solids were
  not measured by one binary, and that is worth saying rather than
  assuming away.
  **And this is a live miss by the metal machinery.**  At the
  meshes the climb actually stops on -- 7, 9, 11 -- the gap reads
  0.37, 0.26, 0.19 and looks solidly insulating.  Nothing C142,
  C143 or C144 added catches it, because all of those read gaps at
  meshes the ENERGY chose.  The classification's reliability
  therefore depends on the energy threshold, which was never meant
  to carry that weight: a tighter bar climbs higher and is more
  likely to see the collapse.  This is the same defect as Failure
  1, reached from the other end.
  Note the contrast with the energy on that same ladder, which is
  genuinely settled: scatter across meshes 14-20 is 9.8e-5 eV/atom,
  five times below even the old 5e-4 bar.  The energy converges and
  the gap does not, on one ladder, which is this item in one line.
  **Why this is not just a D21 side-effect.**  The case for a
  looser threshold (D21) was argued about the ENERGY, and holds
  there: the deliverable is a rough starting potential and a rough
  guide, and the SCF that consumes the potential re-converges it.
  Nothing re-converges `gap_ev`.  It is stored, predicted from,
  and compared across materials.  So the trade D21 makes is energy
  roughness we accept in exchange for gap roughness nobody agreed
  to -- and the defect predates D21, which only widened it.
  **Candidates** -- three possible fixes, in increasing cost:
  (1) **Record which mesh the gap came from**, in the entry, so a
      consumer can discount it.  Bookkeeping only: it does not
      improve the number, it makes the number inspectable.
  (2) **Require the gap to persist as the mesh densifies** -- the
      same two-sided, flat-over-consecutive-rungs test the ENERGY
      already gets, applied to the gap.  A gap that has not gone
      flat is not recorded as though it had.
  (3) **Converge the gap on its own terms**, climbing until the gap
      settles regardless of where the energy settled.  Most
      correct, most expensive: it can demand meshes the energy
      never needed.
  **DECIDED 2026-08-04: (1) with the flatness measurement recorded.
  (3) is out** -- not as a controller for initial-potential
  generation, nor for guidance, for now.
  **(1) as literally worded was already done.**  The entry has
  carried `verification.converged_mesh` since C118, and `gap_ev` is
  read off that same rung, so the mesh the gap came from was always
  recorded.  What was missing is any statement of how far that gap
  could be trusted.  So the work became: measure (2)'s test, record
  the number, act on nothing.  Landed as C147.
  **A number, not a boolean.**  Storing a verdict would freeze a
  tolerance nobody has chosen, and entries written under different
  tolerances would then disagree silently -- exactly what
  `metric_threshold` exists to prevent for the energy.  The stored
  `gap_spread` is the raw relative movement, so a consumer picks
  its own bar and every entry stays comparable.  It also means the
  later decision about unsettled gaps can be taken from data
  gathered during the rebuild rather than guessed at now.
  **The 2026-08-04 measurements point at (2), and (1) is worth
  doing anyway.**  The defect turned out to be a parity sawtooth
  rather than a slow drift, and a sawtooth is precisely what a
  two-sided flatness test rejects: at [12,12,12] the gap sits 19%
  below both its neighbours, so it cannot read flat, while a
  genuinely settled gap passes.  The test would also have caught
  si_ia-3, whose gap falls monotonically and never goes flat at
  all -- so one rule covers both failures.  (3) is not obviously
  needed: on diamond silicon the even-mesh family settles by n=12,
  which is where the energy converges anyway, so the cost may be
  ladder-shape rather than extra rungs.  (1) is cheap, independent,
  and would have made both of these findings visible from the
  stored entries instead of requiring a re-measure.
  The metal test needs the same treatment either way -- reading
  one rung's gap is what let a free-electron metal past it.
  Relates to C138(e) (what `gap_ev` measures, and why a coarse
  mesh reports a spacing as a gap) and to D21 (which rung the
  climb stops on).
  DESIGN 3.12.3 / 7.6; guidance schema in DESIGN 7.2.

- [x] D23. A declared cache key file that a unit's job never stages
  makes that unit permanently uncacheable.  Found 2026-08-05 while
  checking whether the producer works at its own defaults
  (`jobs/defaults_live_check/`).  Two consecutive campaigns under a
  byte-identical manifest each reported the fingerprint calculation
  as `run (no usable result)` while all ten ladder rungs reused, so
  the miss is deterministic rather than a stale-workspace accident.
  **The mechanism.**  `standard_key_fields` declares the same two
  key files for every unit
  (`kaleidoscope/builders/kpoint_convergence.py:276`):

        _KEY_FILE_NAMES = ("structure.dat", "kp-scf.dat")

  `cache_key_matches` requires each of them to exist at the run
  directory's ROOT and to byte-equal the freshly prepared copy, and
  returns a miss when the staged side is absent (`cache.py:90-93`).
  The fingerprint unit is a `loen` job built with `scf_basis = "no"`
  (`build_initial_potentials.py:1067-1069`): it runs no SCF, so the
  flattening step puts `kp-pscf.dat` at its run-directory root and
  never `kp-scf.dat`.  The staged side is therefore absent forever
  and the unit can never be reused.  Read off disk, the fingerprint
  unit beside a mesh rung of the same solid:

        unit             structure.dat       kp-scf.dat
        loen-bispectrum  present, identical  ABSENT from run dir
        kpt-mesh-10      present, identical  present, identical

  **Introduced 2026-07-30 by C135** (`f7bfc96`), which added
  `kp-scf.dat` as a second key file so that a change of integration
  scheme could not silently return another scheme's answer.  Its own
  comment states the assumption that broke: "A key FILE costs
  nothing, because every run directory already stages this one."
  True of the SCF rungs it was reasoned about; false of the
  fingerprint job, which was not in view.
  **What it costs.**  Every fingerprint calculation in every
  campaign since 2026-07-30 has been recomputed from scratch.  On
  the one-atom silicon cell that is 0.28 s, which is why it went
  unseen, but the cost scales with cell size and with the
  fingerprint cutoff.  Second, for that unit the discrimination C135
  bought does not operate at all, because the file it compares is
  not there to compare.  It fails SAFE -- a permanent miss rather
  than a wrong hit -- but that is not the designed behaviour and no
  document says it is what should happen.
  **Candidates** -- three, in increasing damage:
  (1) **Compare the `inputs/` copies rather than the flattened root
      copies.**  Both sides keep an `inputs/` carrying
      `structure.dat`, `kp-scf.dat` and `kp-pscf.dat` for every
      unit -- verified on the fingerprint unit itself -- so the
      comparison becomes symmetric and every declared key file
      exists for every unit.  This also dissolves the prepare step's
      asymmetry, which `build_initial_potentials.py:1896-1918`
      spends a paragraph explaining.
  **DECIDED: (1).  Its preconditions were CHECKED 2026-08-05, all
  three clear.**
  *Nothing reclaims a run directory's `inputs/`.*  The whole path
  holds two deletion sites.  `tidy_scratch.py:703` removes
  `scratch_target(run_dir, scratch_root)`, which must lie under
  `$IMAGO_TEMP` -- the tree the `intermediate` symlink points at,
  never the run directory; both `--clean-after` and `--tidy-run`
  route here and both skip when `$IMAGO_TEMP` is unset.
  `wingbeats.py:265` removes the flattened ROOT copies on every
  commit, by design, so `imago.py` stays their only writer.  That
  second site corroborates the defect rather than threatening the
  fix: the root copies are cleared on each commit and refilled only
  for names the unit's job reads.
  *Every wingbeat stages an `inputs/`.*  `ImagoWingbeat` is the only
  one registered (`wingbeats.py:361`); `Wingbeat` is a
  documentation-only base class.  The suite's fakes build no
  `inputs/`, but the generic cache tests pass names with no
  directory component and are indifferent -- which confirms the
  shape: `KeyFile.name` should carry a path RELATIVE to the run
  directory, so `cache.py` only joins it and never learns about
  `inputs/` or imports `makeinput`.
  *No existing cache is invalidated.*  Over every run directory in
  the workspace, comparing each key file's root copy against its
  `inputs/` copy: 411 identical, 0 differing, 0 missing an
  `inputs/` copy, and 13 missing a root copy -- exactly the
  fingerprint units, ONE PER SOLID, all thirteen solids.  The
  defect is universal, not a silicon quirk.  Forward-checking the
  proposed rule for the one solid with prepare directories on disk:
  22 of 22 units would hit, the fingerprint among them.  The
  load-bearing row is `kpt-mesh-10-10-10`, whose prepare copy was
  built under HEAD `76eff98` and whose run copy was staged a day
  earlier under `9e5a936b` -- different campaigns, different builds,
  byte-identical, which is the cross-build reuse the fix must
  preserve.  Weaker for the fingerprint unit itself, whose two
  copies are same-campaign: that shows the structural blocker is
  removed, not that its inputs are reproducible across campaigns.
  Only the live re-run closes that.
  **Test impact, bounded:** `test_kpoint_convergence.py:184-186`
  asserts the literal name pair and
  `test_build_initial_potentials.py:4232-4301` stages copies at the
  root, so both change; the generic cache tests
  (`test_kaleidoscope.py:396-526`) and the C139 root-copy tests
  (`1253-1361`) are untouched.
  (2) **Declare key files per job type**, so the fingerprint unit
      keys on `kp-pscf.dat`.  Correct, but it restores the
      hand-maintained list of "options that matter" that
      `standard_key_fields` was written to avoid.
  (3) **Treat a declared-but-unstaged key file as not applicable**
      rather than as a miss.  Cheapest and worst: it silently
      weakens the key in exactly the way C135 existed to prevent.
  Whichever is chosen, DESIGN 6.2.5 must first say what a declared
  key file means for a unit whose job does not produce it.  The
  contract is silent on that today, which is how the two halves of
  the mechanism came to disagree without either one looking wrong on
  its own.
  Relates to C135 (which added the second key file) and to C134
  (which made the cache key physics-only, so a surviving workspace
  is now expected to be reused across builds and this miss is felt
  on every campaign rather than only after a rebuild).
  **DONE 2026-08-05, candidate (1), down the chain in order:**
  DESIGN 6.2.5 (`095517e`), then PSEUDOCODE 13.1 / 13.4 / 11.4
  Phase 1b (`1d277b8`), then the code (`b2babdc`), then the tests
  (`512baef`).  `KeyFile.name` became `KeyFile.path` and holds a
  path relative to the unit's directory; the producer declares
  `inputs/structure.dat` and `inputs/kp-scf.dat`; `prepare_units`
  collapsed to the same join the hit-test makes.
  **The agreement test was added rather than the property being
  handed to C139.**  Moving identity off the run-directory root
  would have transferred a guarantee: today the cache compares the
  very file the engine reads, so the key necessarily describes what
  runs.  So a root copy that EXISTS must byte-equal its `inputs/`
  copy, which separates the two cases one test could not -- absent
  means this job does not read that file, present-and-disagreeing
  means the engine would run inputs the key does not describe.
  C139 still prevents the second at the source; this is the
  backstop, and 6.2.5 says neither may be dropped for the other.
  **A second, pre-existing defect fell out of the tests.**  The
  agreement test passed, then failed, then passed.  `filecmp.cmp`
  memoizes on a (mode, size, mtime) signature, which is blind to
  precisely what this cache must catch: a same-size rewrite in
  place.  Two writes microseconds apart routinely share one mtime
  tick -- 169 of 200 measured here -- and in EVERY one of those the
  comparison reported differing files as equal.  That is a false
  HIT, a stored result returned for inputs that changed, and it is
  the failure with no escape valve, since nobody knows to reach for
  `--force`.  It predates this work: `filecmp` was already how
  bytes were compared, and the agreement test is simply the first
  test that compares one pair twice with a change in between.
  PSEUDOCODE 13.4 already specified an unconditional read, so the
  constraint was written there and `cache_key_matches` now clears
  the memo first.  A test forces the condition with `os.utime`
  rather than leaving it to luck.
  **Confirmed live 2026-08-05**, campaign `15725038` after
  `cmake --install`: 11 of 11 units reused, 0 run, the fingerprint
  line reading `reuse` for the first time since C135 landed.  The
  ten rungs still reuse from `9e5a936b` while the fingerprint
  reuses from `76eff98`, so the physics-only key still works across
  builds and no existing hit was lost.  The staged entry diffs
  IDENTICAL against the pre-fix run apart from `entry_id` and
  `generated_at` -- same mesh, same `gap_ev`, same `gap_spread` --
  so the cache change moved no science.
  Each campaign stages a fresh entry file for the same solid at the
  same settings (three now, byte-identical in content), which is
  the REGENERATE model working as designed: promotion resolves
  duplicates into one entry plus superseded ones.  Noted only
  because promotion has been seen to handle two copies and not yet
  three.
  DESIGN 6.2.5; PSEUDOCODE 13.1 / 13.4 / 11.4.

- [ ] D25. A check in the engine that a finished run is
  physically possible, so that a numerical fault cannot be
  reported as success. Moved here from AB22 (2026-12-16) because
  it is the engine's matter and has nothing to do with the
  fitter. The case that showed the need: in the third round of
  Stage 1 (AB3 of `atomic-basis.md`), before the Boys function
  was repaired (BUG-034), a hydrogen molecule came out at -88.2
  Hartree with an occupied level at -43 Hartree, and methane at
  -3776 Hartree; the self-consistency cycle settled, the run
  was reported as converged and the success signal was written
  exactly as for a good run. That cause is repaired, but
  nothing in the engine would catch the next fault of the kind,
  and the harvest that feeds the convergence database stores
  any run that reports success. A fault of 5% would not be
  plain even to a person. To be designed: which bounds no real
  system can cross (for one, no level can lie below the deepest
  level of the heaviest atom present, which its nuclear charge
  alone fixes), where in the run they are tested, and that a
  run crossing one stops with a plain message and no success
  signal. Not designed; needs its own DESIGN and PSEUDOCODE
  sections before any code.

- [ ] D24. Revive the Anderson-mixing SCF convergence effort.
  Four routines in `potentialUpdate.F90` (`blendPotentialsSCF`,
  `blendPotentialsTE`, `shiftPotentials`, `blendJointPotentials`)
  implement accelerated SCF convergence following D. G. Anderson
  (J. Assoc. Comp. Mach. 12, 547 (1965)) but never reached working
  form; as of 2026-08-10 they sit unreachable behind an `#if 0`
  guard with every call site commented out (see BUG-008 in
  `dev/campaigns/debug.md`, which records the decision to retain them).
  Reviving them is design work before it is code work: diagnose
  why the method failed to converge, write the algorithm into
  DESIGN and PSEUDOCODE (the extensive comments above the guarded
  block are the raw material), and only then delete the two guard
  lines and restore the call sites.

- [x] D16. Design the historical-guidance dataspace
  (VISION Goal 5, ARCHITECTURE §10).  Done 2026-05-28
  (categorical signature shape, Jaccard lookup); rewritten
  2026-05-29 (Path B) when the signature changed from
  (elements + stoichiometry + structural_class) to
  (system_type + 13-d composition_vector + 6-axis
  lattice_family) and the lookup became a two-stage k-NN
  regression with variance-based confidence.  Final shape
  (ten subsections): 7.1 motivation + why a dataspace and
  predictor rather than a categorical lookup; 7.2 TOML
  schema v1 (signature / measured / context / verification /
  provenance blocks with 12 validation rules); 7.3 worked
  gold sketch (TiO2-rutile entry); 7.4 in-memory dataclasses
  (Signature, Measured, Context, Verification, Provenance,
  GuidanceEntry, Dataspace, PredictionResult) + the public
  surface (load, save_entry, compute_signature, predict) +
  the elemental_groups.toml element-classification table layout
  per Principle 11; 7.5 deterministic hand-formatted TOML
  emitter + the `<system_type>-<short_sha>` slug derivation;
  7.6 PREDICTOR ALGORITHM (two-stage k-NN with
  inverse-distance weighting for crystalline; canonical
  entry for non-crystalline; sub-models per
  (basis, functional); variance-based confidence;
  is_under_trained flag); 7.7 predict-then-verify flight
  construction + verification-grid widening driven by
  predictor confidence + trust-mode (verify=False) for
  nearly-identical-family flights; 7.8 harvest pipeline
  (reads gap/spin/dos from result.toml; auto-promote rule
  for the seed flight + interactive curator review);
  7.9 bootstrap (canonical entries seeded by hand for
  non-crystalline; wide-grid default for under-trained
  crystalline; non-convergence recovery); 7.10 open
  questions (metalloid assignment, k-NN tuning knobs,
  polytype confusion, AFM total_magnetization, cell-size
  for defects, multi-metric verification, functional/basis
  as sub-models vs features, staleness) + the two
  closed-by-decision records (no link to DESIGN 5 from
  2026-05-28; chemistry not as primary signature axis from
  2026-05-29).
- [x] D17. Patch DESIGN 6.2 for the kaleidoscope <-> guidance
  DB seam.  Done 2026-05-29 in the Path B rewrite session:
  (a) §6.2.4 extended with the **tree-per-varied-axis**
  convention for sweep flights (one directory level per
  varied axis in stable order, with single-tag rules for
  axis names / values / decimal-points, bidirectional path
  parsing, and `flight.toml` recording the axis order +
  fixed axes; chosen over a flat axis-value-string after
  the user flagged filename-length growth); (b) the §6.2.1
  worked example now describes the producer as a
  predict-then-verify client expanding each reference
  solid into a verification sub-grid, including a
  "trust mode for nearly-identical families"
  (`verify=False`) note that builds a length-1 sub-grid
  and skips auto-staging the result; (c) §6.2.8 added as
  a new subsection describing the flight-builder helper
  inside src/scripts/kaleidoscope/ (predict_settings,
  build_verification_grid, build_calc_tag, the
  PredictionRecord shape, cross-references to DESIGN 7.6 /
  7.7 / 7.9 and to 6.2.4's tag convention); (d) the §6.2
  intro paragraph now names Principles 8 / 10 / 12 and
  documents the flight-builder split (option-axis sweeps
  inside kaleidoscope; structure-axis sweeps in
  structure_control / acquisition).
- [x] D15. Design the makeinput callable build API (the
  makeinput-side twin of D11/C63): turn makeinput.py from
  an argv-and-cwd-bound script into one that also exposes a
  callable `build_run_dir(structure, options, wingbeat_dir)`,
  with the CLI a thin wrapper.  This is the design rung
  that was missing under C68 item (a): DESIGN 6.1.3 deferred
  `run_structure`'s structure-and-options mode to "drive
  makeinput," but no in-process makeinput entry point
  existed to drive.

  Done 2026-05-21.  Landed as DESIGN section 6.3 (sibling
  to 6.1 imago API and 6.2 kaleidoscope): 6.3.1 why a
  callable build API + the contract/build error boundary
  (new `MakeinputError`, analog of `ImagoError`); 6.3.2 the
  single `build_run_dir` entry point (skl-path structure for
  now) + CLI-as-thin-wrapper; 6.3.3 the `ScriptSettings`
  split (from_command_line / from_options sharing
  reconcile), mirroring C63; 6.3.4 cwd discipline -- stage
  the skl into wingbeat_dir, chdir in, restore cwd in finally
  (reuse the 6.1.4 pattern rather than rewrite makeinput's
  cwd-relative paths) + factor main()'s body into a callable
  build_inputs(settings, sc); 6.3.5 record_clp and the
  _load_rc sys.exit become CLI-only / worker-safe; 6.3.6
  run_structure becomes build_run_dir -> run_prepared,
  closing 6.1.3; 6.3.7 open details for PSEUDOCODE §14
  (options-dict normalization of multi-valued flags,
  StructureControl structure type per C64; the loen flow
  is now the makegroups sequence, not a makeinput
  subprocess).  Key judgment: cwd
  discipline over path-rewriting -- safe because
  kaleidoscope parallelism is across separate workers, each
  with its own cwd.  PSEUDOCODE follows as P8.
- [x] D18. Write DESIGN §8 (resource & cost dataspace schema,
  VISION 6 / ARCH 11).  Done 2026-05-29.  Parallels DESIGN 7:
  TOML schema with 12 validation rules + four observation
  blocks + provenance (8.2); gold sketch (8.3); in-memory
  dataclasses + the three checked-in registries
  (EXECUTION_KNOB_REGISTRY / BUILD_KNOB_REGISTRY /
  RESOURCE_METRIC_REGISTRY) (8.4); hardware-fingerprint recipe
  with microarch normalization (8.5); physics-informed
  power-law regressor in secular_dimension with k-NN fallback
  (8.6); capture + harvest with censored-data handling (8.7);
  cold-start provisioning + manual seed (8.8); open questions
  (8.9).  Pins the two-layer build record: coarse bucketed
  knobs as features + the full verbatim compile_string as
  provenance.
- [x] D20. Design the runtime citation banner (VISION
  Principles.15, ARCHITECTURE 1.1 and 12).  Written 2026-07-27
  as DESIGN 10.  Imago prints a "if you use these results,
  please cite" block, the way LAMMPS, VASP, and Quantum
  ESPRESSO do -- the highest-leverage attribution mechanism
  available, because unlike a license header or CITATION.cff it
  reaches the person at the moment they have results in hand
  and are writing the paper.  Every open question is now
  settled.  SPLIT IN TWO (10.2): an identity block at startup
  (art, version, Imago's own citation) and a methods block at
  the end, because at startup the program does not yet know
  which methods a run will exercise.  Art is LITERAL TEXT, not
  generated (10.3) -- it was hand-kerned from the project logo
  and no script reproduces that; 51 columns to match the
  character(len=51) opLabels.  Art AND citation text live in
  src/data/banner.txt (10.3, 10.4), installed to share and
  found through IMAGO_DATA exactly as elementData.f90 and
  potential.f90 already find elements.dat -- no new mechanism
  and no new failure mode, since a broken IMAGO_DATA kills
  elementData before the banner is ever reached.  An earlier
  draft argued for compiling the citation in; that rested on a
  false premise about the cost of a data file and was corrected
  once the existing mechanism was checked.  Destination (10.6) is
  the log and nothing else: not the tabular DOS/bond/optc
  outputs, which are parsed positionally, and not the three
  HDF5 files either -- an attribute was considered and rejected,
  because citation guidance belongs in the human-readable
  output and cluttering data files to restate it buys nothing a
  reader sees.  Methods block (10.5) is a
  registry pairing each DESIGN References entry with a
  predicate reading state the engine already holds
  (kPointIntgCode and the like).  Suppression via
  ARCHITECTURE 12 rather than a flag (10.7): the engine's
  arguments are positional, so a flag would change the argv
  contract in Fortran and Python together.
---

