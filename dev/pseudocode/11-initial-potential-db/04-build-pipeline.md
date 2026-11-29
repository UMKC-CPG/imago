### 11.4 Build Pipeline (DESIGN 5.7, schema v2)

Incremental build of the affected
`s_gaussian_pot.toml` files (see DESIGN 5.7 for the
layered reproducibility contract: bit-level emitter,
precision-level numerics, free metadata).  The
producer is a **kaleidoscope client**: it runs no SCF
itself.  It works in three phases -- *build*,
*converge*, *harvest*.  The build phase loads each
existing database and refreshes its "isolated" entry
from current `pot1`/`coeff1` files (so atomSCF changes
propagate), then, per reference solid, materializes the
structure, asks the guidance predictor for a **seed
density** (`predict_kpoint_density`, 4e.7 -- prediction
only, no grid) and builds the solid's `ClimbConfig` from
that prediction's confidence and the run's climb policy.
It also emits one structure-only `imago.py -loen -scf no`
unit per Fortran-side fingerprint; these are geometry-only,
so they dispatch once in a small pre-flight batch before
the climb.  The converge phase drives every solid through
the adaptive mesh climb (`converge_by_climb`, 4e.5): serial
within a solid, concurrent across, each solid climbing on
the instant its own rung lands so no solid waits on another,
each rung's mesh (`build_mesh_unit`, 4e.7) launched as the
climb chooses it, until each solid's energy flattens (its
converged rung) or hits the `max_count` ceiling
(NON_CONVERGED).  The
harvest phase, for each converged solid, locates the
converged rung's `kpt-mesh-<a>-<b>-<c>` run, then for each
distinct environment the run discovered takes one
representative, extracts its potential, computes the
database-wide `[characterization]` fingerprints (plus any
rare per-entry override), and insert-or-skips the result
into the per-element database (DESIGN 5.2.3).  It then
contributes the same converged rung back to the guidance
dataspace **in memory** -- `record_converged` (4e.6) feeds
the shared `build_entry` (15.7) -- with no re-read of the
workspace.

**The injected-step convention.**  Five of the pipeline's steps
are taken as *parameters* rather than called by name:
`prepare_fn`, `dispatch_fn`, `extract_fn`, `identity_fn`, and
`fingerprint_fn`.  Each defaults to the real thing -- the
driver-side prepare pass, kaleidoscope's dispatch, the `scfV`
potential reader, the `datSkl.map` site-identity reader, and the
fingerprint harvest -- so a production run names none of them and
reads exactly as the phases above describe.

They exist because every one of those five steps needs a live
Imago run underneath it, and the producer's *orchestration* is
what the tests need to exercise: whether the manifest resolves,
whether one flight is built, whether a converged rung is picked,
whether the insert-or-skip is idempotent.  Injecting the five
lets that orchestration be tested end to end with the toolchain
mocked, and keeps the seam explicit at the signature rather than
hidden behind patched module globals.  The convention is named
once here so a reader meets it once rather than five times; the
pseudocode below calls each step by its plain name.

The v2 manifest reader (`load_manifest_v2` below)
enforces the validation rules of DESIGN 5.7.
That reader, the relaxed structure-only reader
(`load_structure_sources`), and the writer
(`format_manifest`) live in the shared schema
library `curation_manifest.py`, imported by both the
producer and the `expand_manifest.py` authoring tool
that writes manifests from `cod_fish.py` sketches.
Producer-side fingerprint
harvest splits Python-side matchers (in-process,
descriptor-agnostic) from Fortran-side matchers, which
read the `fort.21` of the `-loen` unit kaleidoscope
already dispatched (no separate loen cache; the
kaleidoscope run-reuse cache of DESIGN 6.2.5 subsumes
it).

```
function prepare_units(flight, workspace, units = None):
    # The driver-side prepare pass (DESIGN 6.2.5).  The cache
    # keys on makeinput's OUTPUT, so makeinput must run before
    # the hit-test can read it -- and it runs HERE, in the
    # driver, which is what lets a hit be decided from local
    # files and never reach the scheduler.
    #
    # `units` selects which of the flight's units to prepare.
    # It defaults to every unit (a one-shot flight); the climb
    # passes only the rungs it has newly decided (4e.7), so an
    # accreting flight re-prepares nothing it already staged.
    targets = flight.units if units is None else units
    for unit in targets:
        # Each unit is staged into its own area, deliberately
        # SEPARATE from its run directory: the hit-test is about
        # to byte-compare against the PRIOR run's staged copy,
        # so building over that copy first would destroy the
        # very reference the comparison needs (the "must not
        # clobber" rule).
        staging = join(workspace, "prepare", unit.id, *unit.calc)
        makeinput_options, _ = partition_options(unit.options)
        build_run_dir(unit.structure, makeinput_options, staging)
        unit.prepared_dir = staging

        # Re-point each KeyFile's source at the copy just built.
        # standard_key_fields left it provisional because only
        # this pass knows where the unit was staged.
        #
        # The join is the unit's directory plus the declared
        # PATH, and it is the same join the hit-test makes on the
        # run directory (13.4).  That symmetry is the point: the
        # declared path already carries the `inputs/` level, so
        # this pass adds nothing to it and has no layout of its
        # own to keep in step (DESIGN 6.2.5).
        for key_file in unit.key_fields.files:
            key_file.source = join(staging, key_file.path)
```

```
function buildInitialPotentials(manifest_path,
        force, single_element, dispatch_shape,
        partition, nodes, walltime, profile,
        save_config, clean_after, tidy_run):
    manifest     = load_manifest_v2(manifest_path)
    # Fill each sparse solid from the shared blocks before the
    #   pipeline reads it (11.4): run settings from [defaults],
    #   the k-point flatness tolerance from [harvest] or its
    #   built-in default (DESIGN 5.7).  After this pass every
    #   setting is populated -- harvest (Phase 3) reads the
    #   resolved kpoint_convergence_threshold per solid.
    apply_manifest_defaults(manifest)
    # Resolve the climb policy ONCE for the run (4e.4 / DESIGN
    #   3.12.6): the manifest's optional [harvest.kpoint_climb] knobs
    #   merged over the provisional defaults into the confidence
    #   `thresholds` bundle and the per-axis `max_count` ceiling that
    #   every solid's ClimbConfig reads.  A mistyped knob already
    #   failed loudly at load (load_manifest_v2 validates the keys).
    thresholds, max_count = climb_policy_from_manifest(
        manifest.harvest.kpoint_climb)
    dataspace    = guidance_db.load(
        "share/historicalGuidanceDB/")
    imago_commit = git_sha("HEAD")
    timestamp    = iso8601_now_utc()
    workspace    = curation_workspace_root()

    # The producer's per-run bookkeeping, hung on every unit it
    #   dispatches (DESIGN 6.2.4).  It is what the reuse plan prints
    #   behind a reused result (13.5) and what a guidance entry's
    #   provenance records (15.7), and it is never compared: a
    #   rebuilt engine does not invalidate a stored starting
    #   potential (DESIGN 6.2.5).  One value for the whole build --
    #   it describes this run of the producer, not any one solid --
    #   and deliberately NOT a member of any solid's `options`,
    #   because it reaches neither makeinput nor imago.
    record = {"imago_commit": imago_commit}

    # ===== Phase 1: build =============================
    # Step 1a: refresh "isolated" entries.  atomSCF
    # changes propagate every run.  The isolated
    # entry's `default` flag is computed at build
    # time per is_isolated_default_for() below: true
    # iff the manifest contributes no other entry
    # for this element.
    elements = list_dirs("share/atomicPDB/")
    if single_element is not None:
        elements = [single_element]

    databases = {}      # elem -> ElementDatabase
    for elem in elements:
        path = element_path(elem)
        if file_exists(path):
            db = load(path,
                known_methods = MATCHERS.keys())
        else:
            pot1 = read_pot1(elem)
            db = ElementDatabase(
                schema_version  = 2,
                element_symbol  = elem,
                nuclear_z       = pot1.nuclear_z,
                nuclear_alpha   = pot1.nuclear_alpha,
                covalent_radius = pot1.covalent_radius,
                potentials      = [])
        # INCREMENTAL (DESIGN 5.7): the existing database was
        # loaded above (or started empty), so every environment
        # harvested by earlier runs is preserved -- there is no
        # reset.  Refresh only the "isolated" baseline from the
        # current pot1/coeff1 (so atomSCF changes propagate):
        # drop the old isolated entry by label and append the
        # fresh one, leaving all harvested entries untouched.
        # The harvest phase (below) then inserts-or-skips this
        # run's solids on top; re-running an unchanged manifest
        # moves nothing, because every duplicate is skipped
        # (5.2.3), so no count can inflate.
        iso = build_isolated_entry(elem, imago_commit,
            timestamp, manifest)
        db.potentials = [p for p in db.potentials
                         if p.label != "isolated"]
        db.potentials.append(iso)
        databases[elem] = db

    # Step 1b: per reference solid, materialize the structure,
    # PREDICT its seed density (no grid), and gather everything the
    # climb needs for it.  The CONVERGENCE units are NOT built here
    # -- the climb builds each round's meshes as it runs (Phase 2).
    # Only the geometry-only fingerprint units are built now, all
    # collected into one pre-flight batch (they are mesh-independent,
    # so they belong to no climb round -- DESIGN 5.7 / Q3).
    struct_of      = {}   # reference_id -> local struct path
    options_of     = {}   # reference_id -> tool-facing options
    configs        = {}   # reference_id -> ClimbConfig
    seed_densities = {}   # reference_id -> round-0 seed density
    predictions    = {}   # reference_id -> PredictionRecord dict
    loen_units     = []   # every solid's fingerprint units, one batch
    for ref in manifest.reference_solids:
        struct = materialize_structure(ref)
        struct_of[ref.reference_id] = struct

        # Fixed RUN SETTINGS in each tool's coded vocabulary
        # (DESIGN 6.2.10): make_producer_options maps the manifest
        # physics -- functional -> xccode, kpoint_integration ->
        # scfkpint (a "gaussian-0.1" width -> thermsmear /
        # THERMAL_SMEARING_SIGMA), basis -> scf_basis, scf_threshold
        # -> converg, shift -> kpshift.  EVERY key here is a real
        # tool input; the build identity is not one and travels on
        # unit.record instead (DESIGN 6.2.10, and see `record` just
        # below).  Kept for the whole climb: every round's mesh unit
        # copies them (build_mesh_unit, 4e.7).
        options = make_producer_options(ref)
        options_of[ref.reference_id] = options

        # The predictor and the PredictionRecord speak the human
        # physics names, not the codes, so the sub-model travels in
        # its OWN dict -- never mixed into the tool-facing options
        # (DESIGN 6.2.8 / 6.2.10), which would both duplicate the
        # basis and make makeinput reject "functional" /
        # "kpoint_integration".
        submodel = {"basis":              ref.basis,
                    "functional":         ref.functional,
                    "kpoint_integration": ref.kpoint_integration}

        # PREDICTION ONLY (4e.7): signature -> predict -> record.
        # It lays NO grid; the climb seeds from the density and
        # picks its mode and persistence from the confidence
        # (3.12.4 / 3.12.6).  `center` carries a curator-pinned
        # density (bypasses the predictor); otherwise None and
        # predict runs, returning is_under_trained when the
        # dataspace has no useful prior (7.9).
        # The two resolved knobs the harvest cannot look up travel
        #   with the prediction (15.6): this solid's per-atom
        #   flatness tolerance, and the database-wide metal gap cut
        #   the climb reads as config.metal_gap_threshold (4e.3), so
        #   the climb's short-circuit and the harvest's metal skip
        #   apply the SAME resolved number.  Named `prediction`
        #   here, since `record` above is the unit bookkeeping.
        harvest_thresholds = {
            "kpoint_convergence_threshold":
                ref.kpoint_convergence_threshold,
            "metal_gap_threshold": thresholds.metal_gap_threshold}
        density, confidence, under_trained, prediction = \
            predict_kpoint_density(
                struct, dataspace, ref.system_type,
                submodel, center = ref.kpoint_spec.density,
                harvest_thresholds = harvest_thresholds)
        seed_densities[ref.reference_id] = density

        # Everything the climb needs for THIS solid, gathered once
        # (build_climb_config below): the reciprocal-cell geometry
        # the rung mechanics read, the confidence-derived mode /
        # persistence / grid from the resolved policy, and the
        # energy / ceiling knobs.
        configs[ref.reference_id] = build_climb_config(
            ref, struct, confidence, under_trained,
            thresholds, max_count)

        # Store it as a plain dict (metadata must be TOML-
        # serializable).  Both resolved thresholds are already
        # fields of the record itself (15.6) rather than stamped on
        # afterwards, so there is exactly one list of what a
        # prediction record carries and the harvest's reads cannot
        # outrun it (DESIGN 7.8 / 5.7).
        predictions[ref.reference_id] = as_dict(prediction)

        # Geometry-only fingerprint units: one structure-only
        # `-loen -scf no` unit per Fortran-side declaration, tagged
        # kind = "fingerprint" (DESIGN 6.2.9).  The bispectrum
        # fingerprint depends on geometry alone, so these need not
        # wait for a converged mesh; they dispatch in the pre-flight
        # below, and their run dirs persist for the harvest.
        loen_units.extend(build_loen_units(
            ref, struct, options, record,
            manifest.characterization))

    # Fail fast, before anything is dispatched (DESIGN 5.10.6).
    # Every Fortran-side declaration the Phase 3 harvest could
    # read must already have a unit above.  This can only fire
    # when something upstream is already broken -- which is
    # precisely why it is worth asserting here, where it costs a
    # set comparison, rather than discovering it in Phase 3 after
    # the whole convergence sweep has been paid for.
    assertLoenCoverage(loen_units, manifest.reference_solids,
                       manifest.characterization)

    # ===== Phase 1b: loen pre-flight (DESIGN 5.7 / Q3) ==
    # The fingerprint units are geometry-only and mesh-independent,
    # so they belong to no climb round: dispatch them ONCE as a
    # small flat batch, and their run dirs persist for the Phase 3
    # fingerprint harvest.  makeinput runs HERE in the driver
    # (DESIGN 6.2.5): the cache keys on structure.dat, so it must
    # exist before the hit-test; prepare_units stages each unit
    # into its own `prepare/` area, separate from its run dir (the
    # "must not clobber" rule).  The CONVERGENCE units are prepared
    # as the climb dispatcher sends each rung instead (4e.7), not
    # here.
    #
    # Resolve the dispatch Config once for the whole run (13.7):
    # local -> None (the driver runs in process); a cluster shape ->
    # a real Config.  Both the pre-flight and every climb round
    # dispatch under it; `force` bypasses the run-reuse cache and
    # fresh results still repopulate it (6.2.5).
    parsl_config, choices = resolve_dispatch(
        dispatch_shape, partition, nodes, walltime, profile)
    if save_config and choices is not None:
        write_resolved_dispatch(workspace, choices, profile)

    # One executor for the whole run's dispatch (DESIGN 6.2.11's
    # pooled shape, 13.5): the pre-flight and every climb round
    # share one warm pool.  Build it ONCE and close it ONCE, in a
    # finally so a mid-climb error still releases the SLURM
    # allocation.  Phase 3 harvest reads run dirs only and needs no
    # dispatch, so the pool is freed the moment convergence ends.
    executor = make_executor(parsl_config)            # 13.5

    # Layer (b), prune-as-you-go (DESIGN 6.2.12).  When --tidy-run
    # is asked for, each flight is handed a callback that kaleido-
    # scope fires as each unit reaches a terminal state, and that
    # callback prunes that unit's scratch there and then, while the
    # rest of the campaign is still running.  Nothing is added to
    # kaleidoscope for this: on_outcome already reports a landing
    # and already carries the run directory.
    #
    # A campaign that is not asked to tidy passes None and behaves
    # exactly as before.  $IMAGO_TEMP unset means the check that
    # scratch lies where it should cannot run, so the prune is
    # declined out loud rather than performed unchecked -- the same
    # rule layer (a) applies after the harvest.
    #
    # Prune failures are collected across BOTH flights into one
    # list and reported again at the very end (below).  A failure
    # cannot be allowed to stop the campaign, but it must not be
    # able to scroll away either: it says a filesystem assumption
    # of 6.2.12 has broken, and that is the user's to act on.
    scratch_root = env("IMAGO_TEMP")
    prune_enabled = tidy_run and scratch_root != ""
    prune_problems = []
    if tidy_run and not prune_enabled:
        report("--tidy-run skipped: $IMAGO_TEMP is unset")

    try:
        # The flight is built whether or not there is anything to
        # dispatch: Phase 3's fingerprint harvest reads it below.
        loen_flight = Flight(
            units        = loen_units,
            root         = workspace,
            parsl_config = parsl_config,
            sweep        = SweepRecord(
                varied_axes = (), fixed_axes = {}))
        if prune_enabled:
            loen_flight.on_outcome = make_prune_callback(
                loen_flight, workspace, scratch_root,
                prune_problems)
        if loen_units is not empty:
            prepare_units(loen_flight)    # driver-side makeinput
            dispatch(loen_flight, executor = executor,
                     force = force)

        # ===== Phase 2: converge ======================
        # The climb dispatcher (4e.7) closes over each solid's
        # structure, its coded options, and the shared executor,
        # and owns one flight whose unit list accretes as rungs are
        # decided.  Its send(mesh_lists) builds one mesh unit per
        # requested mesh (build_mesh_unit), prepares the new units
        # driver-side, and launches them under that one executor
        # WITHOUT waiting (send_off); its next_rung() blocks until
        # the next rung lands (collect_next) and reads its
        # result.toml back into a Rung -- returning the FAILED
        # marker for any mesh whose run did not complete (7.7).
        # converge_by_climb (4e.5) drives every solid to a verdict,
        # serial within a solid and concurrent across, judging each
        # solid the moment its own rung lands.  A mesh re-run later
        # is a cache hit (6.2.5).  on_non_converged tags the solid's
        # workspace with a prediction mismatch (7.8 3d); it is
        # injected so the climb loop stays free of the workspace.
        #
        # The climb's flight gets the same prune callback.  This is
        # where prune-as-you-go earns its keep: the pre-flight is a
        # handful of geometry-only runs, while the climb dispatches
        # many rungs per solid and is the phase long enough to
        # exhaust scratch before it ends.
        dispatcher = make_climb_dispatcher(
            struct_of, options_of, workspace,
            parsl_config = parsl_config, executor = executor,
            force = force, record = record,
            tidy_run = prune_enabled,
            scratch_root = scratch_root,
            prune_problems = prune_problems)
        materials = [ref.reference_id
                     for ref in manifest.reference_solids]
        outcomes, rungs, verdicts = converge_by_climb(
            materials, configs, seed_densities, dispatcher,
            on_non_converged =
                lambda m: tag_prediction_mismatch(workspace, m))
    finally:
        executor.close()      # release the pool (also on error)

    # ===== Phase 3: harvest ===========================
    log = []
    for ref in manifest.reference_solids:
        struct  = struct_of[ref.reference_id]
        outcome = outcomes[ref.reference_id]
        if outcome is NON_CONVERGED:
            # A ceiling stop or a run failure (4e.5): flag it,
            # harvest neither a potential nor a guidance entry.
            log.append(make_nonconverged_log_entry(ref))
            continue

        # record_converged (4e.6) turns this solid's converged rung
        # and its ladder into the guidance density, exact mesh, and
        # flatness trace IN MEMORY.  Both the run log and the guidance
        # entry read it, so it is computed once, here.
        harvest = record_converged(outcome, rungs[ref.reference_id],
                                   configs[ref.reference_id])

        # The converged rung names the mesh whose run carries the
        # converged potential (Q4).  Rebuild the SAME mesh unit the
        # climb dispatched (build_mesh_unit, 4e.7) to point at that
        # run dir -- a cache hit (6.2.5), so it costs nothing -- and
        # read its result.toml for the SCF iteration count and the
        # measured character the guidance entry needs.
        converged = build_mesh_unit(
            struct, options_of[ref.reference_id], outcome.mesh,
            id = ref.reference_id, record = record)
        converged_result = read_result_toml(workspace, converged)
        # The run log records the settled mesh AND its k-density
        # (both from record_converged), the SCF iteration count, and
        # the climb's VERDICT verbatim.  The row's `converged` flag
        # is derived from the verdict rather than asserted: it means
        # k-point converged, so it is FALSE for a metal even though
        # the row names a mesh and a potential WAS harvested (DESIGN
        # 5.7).  Asserting it true here is what made a metal
        # indistinguishable from an insulator on disk.
        log.append(make_run_log_entry(
            ref, harvest, converged_result,
            verdicts[ref.reference_id]))

        # Harvest one representative per DISTINCT ENVIRONMENT the
        # converged run discovered (DESIGN 5.7).  The grouping pass
        # gave every atom a species; the assigning method's
        # partition (symmetry for an ordered solid, bispectrum for a
        # disordered one) defines the environments.  When a curator
        # customization addresses an environment it pins the
        # representative atom_site and supplies label / default /
        # description; otherwise the representative is the order-
        # independent one (DESIGN 5.6.5) and label / description are
        # derived / auto-composed from ref.source_description.
        #
        # INTERIM (C88): environment auto-discovery is built
        # (discover_environments below partitions the run by
        # (element, species, type) and yields one representative per
        # group, with customizations layered on); the cross-run
        # insert_or_skip dedup is not, so it still degrades to
        # append-or-replace-by-label.
        for env in discover_environments(converged, ref):
            elem = env.element
            if elem not in databases:
                continue   # filtered out by --element
            # extract_potential reads the representative site's TYPE
            # block from the converged scfV (NUM_TYPES + per-type;
            # the type number comes from datSkl.map, 9.7).
            coeffs, alphas = extract_potential(
                converged, env.atom_site)
            # Every environment computes the database-wide
            # [characterization] preferred fingerprints; a rare
            # per-entry override adds extra non-preferred sub_specs.
            # Fortran-side matchers read the pre-flight loen run
            # (loen_flight, dispatched in Phase 1b); Python-side
            # matchers compute in-process (DESIGN 5.7 step 5c ii).
            fingerprints = harvestFingerprints(loen_flight,
                ref, env, struct,
                manifest.characterization)
            new = PotentialEntry(
                label         = env.label,
                default       = env.default,
                description   = env.description,
                num_gaussians = len(coeffs),
                alpha_min     = min(alphas),
                alpha_max     = max(alphas),
                # The entry stores this representative's harvested
                # potential verbatim (DESIGN 5.2.3): no mean,
                # spread, or counts -- the leaner skip-on-match
                # model keeps one representative per environment and
                # nothing more.  insert_or_skip appends it when the
                # environment is new and drops it on a match.
                coefficients    = coeffs,
                alphas          = alphas,
                # Provenance records ref.system_type for forensics
                # (DESIGN 5.7 rule 2) and the converged run's SCF
                # iteration count (from its result.toml).
                provenance    = make_imago_provenance(
                    imago_commit, timestamp,
                    ref, env.atom_site,
                    converged_result.iterations),
                fingerprints  = fingerprints)
            insert_or_skip(databases[elem], new, ref)

        # Step 3d: in-memory guidance contribution (DESIGN 5.7).
        # The harvest facts record_converged produced above (the
        # density and the flatness ladder), with the converged run's
        # result.toml (gap / magnetization / SCF threshold / exact
        # mesh / commit), feed the SHARED build_entry (15.7) -- the
        # same builder the standalone density harvest uses, so the
        # two paths cannot diverge -- and save_entry stages it.
        # build_entry reads the exact converged mesh from the
        # result.toml (15.7), the same source in both paths, so the
        # climb hands only the density and ladder here.  A climb
        # that stopped on its TWO-SIDED test carries at least the
        # three distinct rungs that test required (4e.3), so its
        # ladder is long enough for the curator to re-judge.  The
        # metal short-circuit is the exception -- it stops at the
        # first gapless rung, so its ladder can be a single point
        # and its density is no convergence claim -- and build_entry
        # returns None for it (15.7).  Not every converged solid
        # contributes an entry; every converged NON-METAL does.
        #
        # ladder_is_metal hands build_entry the climb's VERDICT
        # rather than making it re-derive the classification from the
        # one settled rung it can see (DESIGN 7.8 d').  The climb read
        # every rung; the builder reads one, and one rung's apparent
        # gap on a discrete mesh is close to a coin toss (DESIGN 1.6).
        entry = build_entry(
            workspace, struct, predictions[ref.reference_id],
            dataspace, load_structure(struct),
            ref.kpoint_convergence_threshold,
            harvest.grid_values, harvest.grid_energies,
            harvest.converged_kpoint_density,
            converged_result,
            ladder_is_metal =
                (verdicts[ref.reference_id] is METAL))
        if entry is not None:
            save_entry(entry, "share/historicalGuidanceDB/")
        else:
            log(ref.reference_id + ": metal -- potential harvested,"
                + " no guidance entry")

    # ===== Write outputs ==============================
    # All affected element files via the deterministic
    # emitter (5.5).
    for elem, db in databases.items():
        save(db, element_path(elem))

    # Run log capturing the manifest snapshot, per-run
    # iteration counts, the converged mesh and its k-density
    # per solid, and the Imago commit.  The validation
    # harness (11.5) reads this log.
    write_run_log(
        "share/curation/run_log.toml",
        manifest_snapshot = manifest,
        imago_commit      = imago_commit,
        per_run_log       = log)

    # Layer (a), the post-harvest sweep (DESIGN 6.2.12).  Placed
    # deliberately AFTER the databases and the run log are on disk:
    # everything harvested is then safe, so a reclamation that went
    # wrong could not cost us the results.  It calls the standalone
    # tool's own planner rather than reimplementing the walk, and
    # supplies only the workspace -- the default policy is the same
    # "spent once `done` with a result.toml" rule this producer
    # would apply anyway, so the two cannot diverge.
    #
    # It remains useful alongside --tidy-run, because the in-flight
    # prune deliberately leaves some units behind: one still nested
    # inside another (REFUSAL 5), and one whose scratch appeared
    # after it landed.  This is the second pass that takes them.
    if clean_after:
        reclaim_run_scratch(workspace)

    # Say again, at the end and all together, anything that went
    # wrong while tidying in flight.  Each was already printed when
    # it happened, but a campaign is hours long and that line is
    # far up the log by now.  This is the summary the user is
    # actually looking at when the run finishes, so a broken
    # filesystem assumption gets named where it will be seen -- and
    # named as something to look into, not as a run that failed,
    # because every database and every log above is intact.
    if prune_problems is not empty:
        report("")
        report("tidy-run: " + count(prune_problems) + " scratch "
               "tree(s) could NOT be removed.  The results above "
               "are complete and unaffected, but reclamation is "
               "not working -- check permissions and the mount, "
               "and sweep with tidy_scratch.py when fixed:")
        for (label, message) in prune_problems:
            report("    " + label + ": " + message)


function make_prune_callback(flight, workspace, scratch_root,
                             problems):
    # Layer (b) (DESIGN 6.2.12): build the on_outcome callback a
    # flight is handed when --tidy-run is asked for.  Kaleidoscope
    # fires it once per unit, in LANDING order, as that unit
    # reaches a terminal state.
    #
    # It closes over the FLIGHT, not over a fixed unit list,
    # because the climb's list ACCRETES as rungs are decided
    # (4e.7): reading flight.units at call time therefore sees
    # every rung decided so far, which is exactly the set that
    # could own scratch right now.
    #
    # `problems` is the shared list every prune failure is appended
    # to, so the end of the run can say plainly that tidying went
    # wrong.  A REFUSAL is not a problem and never lands there: a
    # unit skipped because it is unfinished, nested, or too recent
    # is the mechanism working.  A FAILURE is a removal that was
    # attempted and did not happen, or the mechanism itself
    # throwing -- and that means an assumption of 6.2.12 no longer
    # holds, which the user needs to know about.
    function on_landed(entry):
        # The comparison set for REFUSAL 5 is this flight's OTHER
        # units.  A unit not yet run owns no scratch and so
        # contributes nothing, which is right: it has nothing to
        # lose, and it will create its own tree when it runs.
        others = []
        for unit in flight.units:
            run_dir = unit_run_dir(flight, unit)
            if run_dir == entry.wingbeat_dir:
                continue
            (target, _) = scratch_target(run_dir, scratch_root)
            if target != None:
                others.append(target)

        # Nothing raised here may escape.  This runs inside
        # kaleidoscope's collect (13.5), which does NOT guard the
        # hook, so an exception would propagate out through the
        # climb and abandon the whole campaign -- losing a run of
        # cluster time to a piece of housekeeping.  Tidying may
        # fail; a campaign may not fail because tidying did.
        #
        # Contained is not the same as ignored.  A failure is
        # printed the moment it happens AND recorded in `problems`,
        # because a mid-campaign line is easily lost in hours of
        # scrollback and this is exactly the kind of thing that
        # must not be lost: a scratch tree that will not remove
        # means a permission, mount, or lock assumption has broken,
        # and the next campaign will hit it too.
        label = relpath(entry.wingbeat_dir,
                        join(workspace, "wingbeats"))
        try:
            record = reclaim_one_dir(
                entry.wingbeat_dir, scratch_root,
                other_targets = others, label = label)
        except Exception as exc:
            # The mechanism itself threw -- a stronger signal than
            # a removal that merely failed, since 6.2.12's refusals
            # are meant to leave no uncaught path.
            problems.append((label, "prune raised: " + str(exc)))
            report("tidy-run: FAILED to prune " + label + ": " +
                   str(exc))
            return

        if record.ok and not record.removed:
            problems.append((label, record.failure))
            report("tidy-run: FAILED to prune " + label + ": " +
                   record.failure)
        else:
            # A removal, or an ordinary refusal.  Both are the
            # mechanism working as designed, so both are
            # NARRATION under the 5.7 reporting rule: silent
            # unless --verbose asked to see them.  The two
            # FAILURE branches above print either way, because
            # those say an assumption has stopped holding.
            if record.removed:
                narrate("tidy-run: pruned " + label
                        + ", freeing " + human_bytes(record.bytes))
            else:
                narrate("tidy-run: kept " + label + ": "
                        + record.reason)
    return on_landed


function build_climb_config(ref, structure, confidence,
                            under_trained, thresholds, max_count):
    # Assemble one solid's ClimbConfig (DESIGN 3.12 / 5.7) from
    # three sources: the loaded cell's reciprocal geometry (the rung
    # mechanics search there), the confidence-derived policy, and
    # the energy / ceiling knobs.  Called once per solid in Phase 1b,
    # BEFORE any run -- the climb needs the axis classes to seed and
    # step, so they are recomputed here, never read back from a run.
    cell = load_structure(structure)          # StructureControl

    # Reciprocal-cell geometry (the density <-> mesh map, 4c.2): the
    # three reciprocal-axis magnitudes |b_i| and the reciprocal cell
    # volume, from the reciprocal lattice the mesh writer uses
    # (structure_control.make_inv_or_recip_lattice, which fills the
    # cell's recip_lattice and recip_cell_volume).  UNLIKE the real
    # lattice (whose ROWS are the cell vectors), the reciprocal is
    # stored as an inverse, so its reciprocal vectors b_i are its
    # COLUMNS: the magnitude of reciprocal axis i is the norm DOWN
    # column i.  (A row-wise read transposes the vectors and silently
    # mis-scales every non-cubic cell -- a cubic cell hides it, since
    # its row and column norms match.)
    make_inv_or_recip_lattice(cell)           # fills recip_lattice
    recip = cell.recip_lattice
    recip_mag = [norm(column i of recip) for i in 0..2]
    recip_cell_volume = cell.recip_cell_volume

    # Axis classes (4c.7 / DESIGN 2.7): which reciprocal axes must
    # share a k-point count.  Recomputed from the SAME two
    # ingredients imago uses at runtime -- the conventional-abc
    # space-group rotations and the loaded / conventional cells --
    # so a run's emitted RESOLVED_KP_CLASSES (4d.5) can later
    # self-check this value (the 6c self-test).  The rotations come
    # from the shared reader (4b.4) via the cell's `point_ops`
    # accessor -- the SAME parser the kp writer uses, so the climb
    # seeds from the operations imago will run under.  cell_mode is
    # "prim" for a primitive reduction, else "full".
    classes = axis_classes_for_cell(
        cell.point_ops,
        cell.loaded_lattice, cell.conventional_lattice,
        cell.cell_mode)

    # Confidence -> the shape of the search (4e.4): dispatch mode,
    # flatness persistence, grid width, climb start offset.  The
    # knob thresholds were resolved once for the run from the
    # manifest (climb_policy_from_manifest, above).
    policy = resolve_climb_policy(confidence, under_trained,
                                  thresholds)

    # The crystalline floor rung (DESIGN 3.12.4 / 4e.4): the mesh
    # whose densest axis holds crystalline_floor_axis_count points
    # and whose other axes scale DOWN from there by their |b_i|
    # ratios (never exceeding the cap), so [4,4,4] on a cubic cell
    # and [4,4,2] / [4,3,2] / [4,1,1] on an anisotropic one.  None
    # for a non-crystalline solid, which seeds at or near Gamma (7.9)
    # and must not be floored up off it.  Built from the same recip
    # geometry and classes the seeding will read, so the floor is a
    # rung the climb can actually open on.
    if ref.system_type == "crystalline":
        opening_floor = crystallineFloorMesh(
            recip_mag, classes,
            thresholds.crystalline_floor_axis_count)
    else:
        opening_floor = None

    return ClimbConfig(
        classes           = classes,
        recip_mag         = recip_mag,
        recip_cell_volume = recip_cell_volume,
        mode              = policy.mode,
        flat_needed       = policy.flat_needed,
        grid_width        = policy.grid_width,
        start_offset      = policy.start_offset,
        opening_floor     = opening_floor,
        cell_atom_count   = cell.num_atoms,
        threshold         = ref.kpoint_convergence_threshold,
        max_count         = max_count)


function discover_environments(converged, ref):
    # DESIGN 5.7 / 5.2.3: yield one record per DISTINCT
    # ENVIRONMENT in the converged run.  The run's site-identity
    # map (datSkl.map) partitions every atom by
    # (element, species, type); atoms sharing that key are
    # equivalent under the assigning method (symmetry for a
    # crystalline reference) and carry the same potential, so
    # one representative speaks for the whole group.  The
    # representative is order-independent -- the lowest skeleton
    # index in the group (DESIGN 5.6.5).
    #
    # A customization annotates the environment that contains
    # its pinned atom_site, supplying the curator's label /
    # default / description / fingerprint overrides and the
    # representative site to harvest; an auto-discovered
    # environment derives its label, takes default=false, and
    # auto-composes its description from ref.source_description.
    # A site-less customization cannot yet be matched and is
    # skipped (INTERIM C88; matching by label is later work).
    site_identity = read_site_identity_map(converged)
    sites_by_env = {}
    for skeleton_atom, key in site_identity.items():
        sites_by_env.setdefault(key, []).append(skeleton_atom)

    # Map each pinned customization to its environment; two on
    # one environment is ambiguous and is an error.
    custom_by_env = {}
    for spec in ref.entries:
        if spec.atom_site is None:
            continue
        require(spec.atom_site in site_identity, ...)
        key = site_identity[spec.atom_site]
        require(key not in custom_by_env, ...)
        custom_by_env[key] = spec

    envs = []
    for key in sorted(sites_by_env):
        (site_element, species, type_number) = key
        spec = custom_by_env.get(key)
        atom_site = (spec.atom_site if spec and spec.atom_site
                     else min(sites_by_env[key]))
        element = resolve_element(spec, site_element)   # cross-check
        label = (spec.label if spec and spec.label
                 else assemble_entry_label(ref.reference_id,
                     element, species, type_number, atom_site))
        description = (spec.description if spec and spec.description
                       else compose_auto_description(
                           ref.source_description, ref.reference_id,
                           element, species, atom_site))
        envs.append(Environment(
            element     = element,
            atom_site   = atom_site,
            species     = species,
            type_number = type_number,
            label       = label,
            default     = spec.default if spec else false,
            description = description,
            overrides   = spec.fingerprints if spec else []))
    return envs


function insert_or_skip(db, new, ref):
    # DESIGN 5.2.3: the per-element database stores DISTINCT
    # ENVIRONMENTS, not atoms.  An explicit customization
    # label replaces by label first; otherwise the dedup
    # LOCATES a match on the BISPECTRUM descriptor at the
    # preferred sub_spec -- the transferable one every entry
    # carries (native or witness, 5.2.2); symmetry has no
    # meaning across structures and reduce is the disposable
    # witness, so neither gates the dedup.  A match is
    # SKIPPED (the stored representative stands); a new
    # environment is appended.  Skipping is what makes the
    # build idempotent: re-running an unchanged manifest finds
    # every environment already present and moves nothing.
    if new.label is not None:
        existing = find_by_label(db, new.label)
        if existing is not None:
            replace(db, existing, new)
            return
    # INTERIM (C88): the fingerprint dedup is not built yet.
    # The present build appends (the C60 witness path);
    # duplicates are not yet detected.
    dup = find_bispectrum_duplicate(db, new)        # C88
    if dup is None:
        db.potentials.append(new)
    # else: a duplicate environment is already stored, so skip
    # `new` entirely -- the first representative's potential
    # is kept (DESIGN 5.2.3).  Reconciling duplicates into a
    # statistical mean (with the spread, counts, and the
    # alpha-set-equality assertion that averaging needs) is
    # the deferred upgrade (TODO C103).


function load_manifest_v2(path):
    # Strict-refusal validator implementing manifest
    # rules 1-11 of DESIGN 5.7.  Every failure names
    # the failing rule and the offending entry; no
    # warning-and-continue path exists.
    raw = tomllib.load(path)

    # Rule 1: schema_version must equal 2.
    require(raw.get("schema_version") == 2, path,
        "manifest rule 1: schema_version must equal"
        + " 2 (found "
        + str(raw.get("schema_version")) + ")")

    # Rule 10: the [characterization] block declares the
    # database-wide preferred recipe -- at most one
    # fingerprint per method, each a known matcher (rule 9).
    # That single declaration per method IS the family's
    # preferred record; per-entry declarations may not be
    # preferred (checked in the entry loop below).
    char_methods = set()
    for fp in raw.get("characterization", {}).get(
            "fingerprint", []):
        require("method" in fp and "sub_spec" in fp, path,
            "manifest rule 10: [characterization]"
            + " fingerprint needs method and sub_spec")
        require(fp["method"] in MATCHERS, path,
            "manifest rule 9: unknown matcher method '"
            + fp["method"] + "' in [characterization]")
        require(fp["method"] not in char_methods, path,
            "manifest rule 10: method '" + fp["method"]
            + "' declared twice in [characterization]"
            + " (the preferred recipe has one home)")
        char_methods.add(fp["method"])

    # Rule 2: the recipe is required.  A manifest must declare a
    # [characterization] block with at least one fingerprint, so
    # the build cannot silently produce a database with no
    # preferred descriptors for the consumer to match against
    # (VISION Principles 5 and 11).  The relaxed
    # load_structure_sources reader does NOT apply this -- it
    # only materializes structures and never harvests.
    require(len(char_methods) > 0, path,
        "manifest rule 2: a [characterization] block"
        + " declaring at least one fingerprint is required")

    # The optional [defaults] block: shared run settings a solid
    #   inherits when it omits them (DESIGN 5.7).  Only the five
    #   run-setting keys are meaningful.  Solids stay sparse here
    #   (a missing setting is None) and are resolved after load by
    #   apply_manifest_defaults (below) -- the writer (11.6) needs
    #   them sparse to emit the compact [defaults]-plus-overrides
    #   form.
    raw_defaults = { k : raw["defaults"][k]
                     for k in RUN_SETTING_KEYS
                     if k in raw.get("defaults", {}) }
    # The optional [harvest] block: shared HARVEST settings, read
    #   back after the runs finish rather than fed into any run
    #   (DESIGN 5.7).  kpoint_convergence_threshold carries a built-in
    #   producer default, and the [harvest.kpoint_climb] sub-table's
    #   knobs each do too (3.12.6), so the block -- and every key --
    #   may be omitted entirely.  The sub-table's keys are validated
    #   against KPOINT_CLIMB_KEYS so a mistyped knob fails loudly at
    #   load rather than silently taking its default.
    raw_harvest = raw.get("harvest", {})
    climb = raw_harvest.get("kpoint_climb", {})
    for knob in climb:
        require(knob in KPOINT_CLIMB_KEYS, path,
            "unknown [harvest.kpoint_climb] knob: " + knob)

    solids               = raw.get("reference_solid",
                                   [])
    seen_ref_ids         = set()
    seen_element_label   = set()
    default_per_element  = {}    # elem -> count of
                                 #   default=true
                                 #   customizations

    for ref in solids:
        # Rule 2: reference_id and system_type are always named
        # per solid.  The five run settings may be named here OR
        # inherited from [defaults], but each must be RESOLVABLE
        # one way or the other -- together with system_type they
        # select the guidance predictor's sub-model (DESIGN 7.6)
        # and land on every produced entry, so nothing emitted
        # rides on an implicit default (VISION Principles 5, 11).
        for f in ("reference_id", "system_type"):
            require(f in ref, path,
                "manifest rule 2: [[reference_solid"
                + "]] missing field: " + f)
        for f in RUN_SETTING_KEYS:
            if f in EXEMPT_RUN_SETTING_KEYS:
                continue
            require(f in ref or f in raw_defaults, path,
                "manifest rule 2: [[reference_solid "
                + ref.get("reference_id", "?")
                + "]] run setting " + f + " not resolvable"
                + " (absent here and from [defaults])")
        # `cell` is EXEMPT: it carries a built-in default
        # (DEFAULT_CELL) and is recorded nowhere -- it selects no
        # predictor sub-model and no harvested value depends on
        # it -- so a manifest that never names a cell leaves no
        # provenance gap, only accepts the conventional cell.
        # The exemption ends the moment `cell` is recorded on an
        # entry: it becomes emitted knowledge and rejoins the
        # rule (DESIGN 5.7).
        # The harvest setting kpoint_convergence_threshold is
        # EXEMPT from this resolvability rule: it carries a
        # built-in default (2e-3 eV/atom; DESIGN 5.7 / 7.8 and the
        # noise-floor rule of 3.12.3), so a solid naming neither it
        # nor a [harvest] block is accepted --
        # apply_manifest_defaults supplies the default.

        rid = ref["reference_id"]

        # Rule 2 (domain): a named cell must be one of the two
        # valid values, wherever it is named.  A typo would
        # otherwise reach structure_control, which refuses any
        # token that is neither `full` nor `prim` -- but only
        # after the fetch, so catching it at load is both earlier
        # and clearer.
        for source in (ref, raw_defaults):
            if "cell" in source:
                require(source["cell"] in VALID_CELLS, path,
                    "manifest rule 2: cell must be one of "
                    + " / ".join(VALID_CELLS) + " (found "
                    + str(source["cell"]) + ")")

        # Rule 2 (domain): system_type must be one of
        # the four valid values; the guidance predictor
        # (DESIGN 7) switches its sub-model on it.
        require(ref["system_type"] in (
                "crystalline", "amorphous",
                "nanostructure", "molecular"),
            path,
            "manifest rule 2: [[reference_solid "
            + rid + "]] system_type must be one of"
            + " crystalline / amorphous /"
            + " nanostructure / molecular (found "
            + str(ref["system_type"]) + ")")

        # Rule 4: exactly one of cod_id /
        # structure_path; cod_revision required and
        # non-empty whenever cod_id is set.
        has_cod = "cod_id" in ref
        has_pth = "structure_path" in ref
        require(has_cod != has_pth, path,
            "manifest rule 4: [[reference_solid "
            + rid + "]] must set exactly one of"
            + " cod_id or structure_path")
        if has_cod:
            require("cod_revision" in ref
                    and len(ref["cod_revision"]) > 0,
                path,
                "manifest rule 4: cod_revision"
                + " required (non-empty) when"
                + " cod_id is set (" + rid + ")")
        else:
            sp = path_join(dirname(path),
                ref["structure_path"])
            require(file_exists(sp), path,
                "manifest rule 4: structure_path"
                + " resolves to a missing file: "
                + sp)

        # Rule 5: reference_id uniqueness.
        require(rid not in seen_ref_ids, path,
            "manifest rule 5: duplicate"
            + " reference_id: " + rid)
        seen_ref_ids.add(rid)

        # Per-entry checks (rules 3, 6, 7, 8, 9, 10).
        # Entries are OPTIONAL customizations (rule 3); a
        # solid may carry none, and every customization
        # field is optional.  atom_site, when given, is the
        # representative-atom handle; element is cross-
        # checked at harvest; label / default / description
        # override the derived / auto-composed values.
        for entry in ref.get("entry", []):
            elem  = entry.get("element")
            label = entry.get("label")

            # Rule 6: only an EXPLICIT customization label needs
            # the cross-manifest (element, label) check;
            # derived labels are unique by construction per
            # environment (DESIGN 5.7).
            if label is not None and elem is not None:
                key = (elem, label)
                require(key not in seen_element_label,
                    path,
                    "manifest rule 6: duplicate"
                    + " (element, label): " + str(key))
                seen_element_label.add(key)

            # Rule 7 (load half): no element may carry two
            # default=true customizations.  The "exactly one
            # harvested element" half is checked at harvest,
            # once the run reveals which elements exist.
            if entry.get("default", False) and (
                    elem is not None):
                default_per_element[elem] = (
                    default_per_element.get(elem, 0) + 1)

            # Per-entry fingerprints are RARE overrides
            # (extra NON-preferred sub_specs); the preferred
            # recipe lives in [characterization] (rule 10).
            seen_fp = set()
            for fp in entry.get("fingerprint", []):
                require("method" in fp
                        and "sub_spec" in fp, path,
                    "manifest rule 8: fingerprint"
                    + " declaration must carry both"
                    + " method and sub_spec (" + rid + ")")
                # Rule 10: a per-entry declaration may not
                # be preferred -- the preferred record is
                # the [characterization] one.
                require(not fp.get("preferred", False),
                    path,
                    "manifest rule 10: per-entry"
                    + " fingerprint may not be preferred ("
                    + rid + "); set it in"
                    + " [characterization]")
                # Rule 9: method must be a known matcher.
                require(fp["method"] in MATCHERS, path,
                    "manifest rule 9: unknown matcher"
                    + " method '" + fp["method"] + "' ("
                    + rid + ")")
                # Rule 8: (method, sub_spec) unique within
                # this entry.  Same canonicalization the
                # per-element-database reader uses (11.1).
                canon = canonicalize_sub_spec(
                    fp["sub_spec"])
                k2 = (fp["method"], canon)
                require(k2 not in seen_fp, path,
                    "manifest rule 8: duplicate"
                    + " (method, sub_spec) in " + rid)
                seen_fp.add(k2)

    # Rule 7 (load half): no element may carry more than
    # one default=true customization.  Zero is allowed here --
    # element may take its default at harvest, or the
    # isolated baseline is the default when the manifest
    # adds nothing for it.  The "exactly one per HARVESTED
    # element" check runs at harvest time (DESIGN 5.7).
    for elem, count in default_per_element.items():
        require(count <= 1, path,
            "manifest rule 7: element " + elem
            + " has " + str(count)
            + " default=true customizations (at most one)")

    # The manifest object carries the two shared blocks alongside
    #   the sparse solids -- manifest.defaults (the five run
    #   settings) and manifest.harvest (the harvest block) -- so
    #   apply_manifest_defaults can resolve each solid after load.
    return parse_manifest_object(raw, raw_defaults, raw_harvest)


# The six run settings that may live in [defaults] and be
#   inherited per solid (DESIGN 5.7).  system_type is NOT among
#   them -- it is structure metadata, always named per solid.
RUN_SETTING_KEYS = ("basis", "functional",
    "kpoint_integration", "kpoint_spec", "scf_threshold",
    "cell")

# The cell a reference run computes in (DESIGN 5.7): the
#   conventional cell of the structure's space group, or its
#   primitive reduction.  A cost setting, not a physics one --
#   the harvested potential and every fingerprint are
#   cell-invariant -- so it is NOT a predictor sub-model
#   selector.  The default is the PRIMITIVE reduction, which
#   costs about half as much per converged calculation and
#   agrees with the conventional cell to 0.002 meV/atom.
VALID_CELLS  = ("full", "prim")
DEFAULT_CELL = "prim"

# The run settings exempt from rule 2's resolvability requirement,
#   because they are recorded nowhere and so leave no provenance
#   gap when omitted (DESIGN 5.7).  A key leaves this set the
#   moment the producer starts emitting it.
EXEMPT_RUN_SETTING_KEYS = ("cell",)

# The producer's built-in k-point flatness tolerance, used when a
#   solid names neither its own kpoint_convergence_threshold nor a
#   [harvest] block (DESIGN 5.7 / 7.8).  Per atom, in eV.
#
# The value is a FLOOR set by the ladder, not a taste (DESIGN
#   3.12.3).  It must sit ABOVE the rung-to-rung scatter of the
#   energies it judges, because a bar beneath the noise can be
#   cleared only by two coincidences in a row.  The former 5.0e-4
#   sat below all measured scatter and converged two of thirteen
#   seed solids.
#
# The scatter that once argued for 2e-3 -- 0.0008 to 0.0047
#   eV/atom -- was measured on METALS, whose energies oscillate as
#   the mesh crosses the Fermi surface.  Those ladders no longer
#   reach this test at all: the gap test stops a metal on every
#   search shape before any convergence work (4e.3).  What is left
#   to judge is insulators, which settle rather than oscillate,
#   and for the six ordinary si_fd-3m seeds 1e-3 and 2e-3 pick the
#   IDENTICAL mesh, [10,10,10].
#
# Tightening buys gap quality: gap_ev is read off whichever rung
#   the climb stopped on and is a predictor key nothing downstream
#   re-converges, so a looser bar records a coarser-mesh gap
#   (DESIGN 7.6, and the defect carried as D22).
DEFAULT_KPOINT_CONVERGENCE_THRESHOLD = 1.0e-3    # 1 meV/atom

# The adaptive-climb tuning knobs that may live in the optional
#   [harvest.kpoint_climb] sub-table (DESIGN 5.7 / 3.12.6).  All but
#   max_count name the confidence-to-policy PolicyThresholds (4e.4):
#   the confidence split, the grid width and two start offsets, the
#   two flat-rung persistence counts, the stride cap and climb shape,
#   the stride-flatness multiple and the metal_gap_threshold, and
#   the crystalline_floor_axis_count that sets the opening floor
#   (3.12.4).  max_count is the per-axis ceiling (4e.2).  Each carries
#   a provisional built-in default (mesh_climb), so the sub-table --
#   and any knob -- may be omitted.  Database-wide: no per-solid
#   override.
KPOINT_CLIMB_KEYS = ("confidence_high", "grid_width",
    "start_offset_moderate", "start_offset_cold",
    "flat_needed_confident", "flat_needed_cold",
    "max_stride", "climb_shape", "stride_flatness_multiple",
    "metal_gap_threshold", "crystalline_floor_axis_count",
    "max_count")


function apply_manifest_defaults(manifest):
    # Producer-side resolve pass (build_initial_potentials), run
    #   once after load so the pipeline reads fully-populated
    #   solids while the library keeps them sparse for the compact
    #   writer (11.6).  One shared step fills BOTH shared blocks.
    manifest.reference_solids = [
        resolve_settings(solid, manifest.defaults,
                         manifest.harvest)
        for solid in manifest.reference_solids]


function resolve_settings(solid, defaults, harvest):
    # DESIGN 5.7: return a copy of `solid` with its settings
    #   filled from the shared blocks.  Precedence is the solid's
    #   own value first, then the shared block; the harvest setting
    #   alone falls back further, to a built-in producer default.
    #
    # Run settings have NO built-in fallback: the loader already
    #   proved each one resolvable from the solid or [defaults]
    #   (rule 2), so pick() never returns None for them.
    function pick(key):
        own = getattr(solid, key)
        return own if own is not None else defaults.get(key)

    # The one harvest setting: solid's own -> [harvest] -> the
    #   built-in default.  This is the arm C112 adds; the run-
    #   setting arm above already ships as resolve_run_settings.
    threshold = solid.kpoint_convergence_threshold
    if threshold is None:
        threshold = harvest.get(
            "kpoint_convergence_threshold",
            DEFAULT_KPOINT_CONVERGENCE_THRESHOLD)

    return copy_of(solid,
        basis              = pick("basis"),
        functional         = pick("functional"),
        kpoint_integration = pick("kpoint_integration"),
        kpoint_spec        = pick("kpoint_spec"),
        scf_threshold      = pick("scf_threshold"),
        kpoint_convergence_threshold = threshold)


function structure_cache_dir(pdb_root):
    # Where materialized reference structures are cached
    # (ARCHITECTURE 8.1): under the producer's `curation`
    # tree beside its workspace and run log, NOT under a
    # database.  Everything there is reconstructible by
    # re-running the producer, so the whole campaign
    # footprint clears in one gesture.  Derived from
    # pdb_root's parent so a relocated data root carries
    # the cache with it.
    return dirname(pdb_root) + "/curation/structures/"


function materialize_structure(ref):
    # Option A (DESIGN 5.7): guarantee that the
    # reference solid's structure exists as a local
    # file and return its path.  This is the producer's
    # ONLY network access and is deliberately decoupled
    # from any run cache -- it carries no SCF state and
    # makes no hit/miss decision.  Recompute avoidance
    # belongs to kaleidoscope's run-reuse cache (DESIGN
    # 6.2.5), which keys on this file's contents.
    if ref.structure_path is not None:
        # Disk read; the loader already resolved the
        # path under the manifest directory (rule 4).
        # No network.  The curator's skeleton carries its
        # OWN full/prim token and that token stands --
        # ref.cell governs only what the producer writes,
        # and the producer never rewrites a curator's file
        # (DESIGN 5.7).
        return ref.structure_path

    # cod_id ref: fetch the pinned revision once to a
    # plain local location.  Strict on failure (network
    # down / COD outage / pinned revision missing) --
    # never falls back to another revision, because a
    # silent fallback would desync the build from the
    # pinned manifest (DESIGN 5.7).
    cache = "share/curation/structures/"
    cif = cache + ref.reference_id + cod_extension(ref)
    # The CACHED SKELETON's name carries every manifest
    # setting that changes what the conversion writes --
    # today just `cell` (DESIGN 5.7).  Without the
    # qualifier a later run under a different cell is
    # handed the earlier run's file: no error, a
    # well-formed skeleton, and the wrong answer reported
    # as a success.  The CIF needs no qualifier, since
    # cod_id + cod_revision already pin its bytes.
    skl = cache + ref.reference_id + "-" + ref.cell + ".skl"

    if not file_exists(skl):
        if not file_exists(cif):
            fetch_cod_structure(
                cod_id       = ref.cod_id,
                cod_revision = ref.cod_revision,
                dest         = cif)
        # Convert with the space group PRESERVED, writing
        # ref.cell as the skeleton's full/prim token.  A
        # CIF whose space group cannot be resolved to a
        # spaceDB setting is a hard error -- no silent P1
        # fallback for a crystal (DESIGN 5.7).
        cif_to_skeleton(cif, skl, cell = ref.cell,
                        title = ref.reference_id)
    return skl


function load_structure_sources(path):
    # The relaxed read behind --materialize-only (DESIGN
    # 5.7), and the read expand_manifest (11.6) uses to
    # complete a sketch.  It enforces only what materializing
    # a structure needs -- schema version (rule 1), a
    # label-safe unique reference_id (rule 5), and exactly one
    # structure source (rule 4) -- and captures system_type
    # when present.  Run and harvest fields are left at
    # placeholders; this view is never dispatched, only
    # materialized, so the full rule set does not apply.
    raw = toml_load(path)
    require(raw.schema_version == 2)               # rule 1
    seen = empty_set
    sources = []
    for ref in raw.reference_solid:
        require("reference_id" in ref)
        rid = ref.reference_id
        require(is_label_safe(rid))                # rule 5
        require(rid not in seen); seen.add(rid)
        require(has(ref,"cod_id") != has(ref,"structure_path"))
        # cod_id (positive int + non-empty cod_revision) or a
        # structure_path; the path's existence is checked at
        # materialize time, not here.
        sources.append(ReferenceSolid(
            reference_id   = rid,
            system_type    = ref.get("system_type", ""),
            cod_id         = ref.get("cod_id"),
            cod_revision   = ref.get("cod_revision"),
            structure_path = ref.get("structure_path"),
            <run + harvest fields left at placeholders>))
    return sources


function materialize_only(manifest_path, pdb_root,
        cache_dir = None):
    # The --materialize-only pre-flight (DESIGN 5.7): fetch
    # and convert every reference structure, then STOP -- no
    # SCF dispatch.  Lets a curator get a freshly pinned set
    # materializing cleanly before the run and harvest fields
    # are filled in.  A per-solid failure does NOT abort the
    # batch: it is recorded and the next solid is tried.
    sources = load_structure_sources(manifest_path)
    if cache_dir is None:
        cache_dir = structure_cache_dir(pdb_root)
    report = []
    for ref in sources:
        try:
            skl = materialize_structure(ref)   # fetch + convert
            report.append(ok_row(ref, skl))
        except materialize_error as e:
            report.append(fail_row(ref, e))
    return report   # the CLI reports it: failures always, the
                    #   rest only when asked (print_materialize_
                    #   report, below)


# ---- Reporting (DESIGN 5.7) ----------------------------------
# Outcomes and problems always; narration only on request.  The
#   setting is module-level, established once from the parsed
#   flags before any work starts, because how the process talks
#   to its user is not a property of how a flight converges --
#   threading it down into the prune hook would put a reporting
#   concern inside four functions about physics and dispatch.

module_state narrate_progress = false

function set_verbosity(verbose):
    # Called by main() as its FIRST action, before the manifest
    #   is read or a structure fetched, so that every later
    #   report -- including one from a failure during start-up --
    #   is already governed by what the user asked for.
    narrate_progress = verbose

function narrate(message):
    # Per-item progress.  Silent unless --verbose was given.
    if narrate_progress:
        print(message)


function print_materialize_report(report):
    # A clean pre-flight is SILENT.  Eight structures that all
    #   arrived tell the curator nothing to act on, and a line
    #   printed on every successful run is a line that stops
    #   being read -- which is how a real failure would come to
    #   hide among them.
    failures = [row for row in report if not row.ok]

    for row in report:
        if row.ok:
            narrate("  [ok  ] " + row.reference_id + ": "
                    + row.source)
            narrate("          -> " + row.skl_path)
        else:
            # Always, and regardless of --verbose: this is the
            #   fetch error the curator needs in order to act.
            print("  [FAIL] " + row.reference_id + ": "
                  + row.source)
            print("          " + row.message)

    # The tally earns its line only when it says something: how
    #   much of the set survived a partial failure, or the
    #   confirmation someone asked for with --verbose.
    if failures or narrate_progress:
        print("materialize: " + count(ok rows) + "/"
              + count(report) + " reference structures fetched "
              + "and converted")


function main_submit_mode(argv, args, data_root):
    # `argv` is the flag vector main() parsed, threaded through
    # rather than re-read from the process (13.7 explains why).
    # --submit: run the producer as its OWN batch job (DESIGN
    # 6.2.11; the sbatch generator is 13.7).  Materialize every
    # structure HERE, on the login node, because it is the one
    # step that needs the network and a compute node may have
    # none.  Only then submit the batch job that re-runs this
    # producer, which finds every structure already cached.
    #
    # A materialize failure STOPS the submission: a batch job
    # that cannot read its structures would burn a queue slot to
    # fail, and the curator needs the fetch error, not a job id.
    report = materialize_only(args.manifest, args.pdb_root)
    print_materialize_report(report)
    if not all(row.ok for row in report):
        return error("materialize failed; not submitting")
    job_id = submit_orchestrator_batch(argv, args, data_root)
    print("submitted orchestrator batch job " + job_id)
    return ok

# --submit and --materialize-only are mutually exclusive: each
#   names a different stopping point (submit the driver's job
#   versus stop after the fetch), so the CLI rejects both at once.


function fingerprintDeclarations(characterization,
                                 overrides):
    # THE declaration-set rule (DESIGN 5.10.6).  Defined once
    # and used by BOTH ends of the producer: the harvest, to
    # know which fingerprints to store, and the build, to know
    # which `-loen -scf no` units to dispatch.  Writing it once
    # is what keeps the set that is harvested identical to the
    # set that was run; the drift this prevents cost a whole
    # flight before the rule existed.
    #
    # An environment harvests the database-wide
    # [characterization] preferred recipe (one sub_spec per
    # method, marked preferred = true), plus any rare per-entry
    # override the customization added (extra NON-preferred
    # sub_specs).  DESIGN 5.7.  Each record already carries its
    # own `preferred` flag, so composing is plain concatenation,
    # recipe first.
    return characterization + overrides


function producerFingerprintDeclarations(ref,
                                         characterization):
    # Every declaration ANY environment of this solid could
    # present at harvest (DESIGN 5.10.6).  The build side needs
    # this superset because the environments themselves are not
    # known yet -- they are discovered from the converged run --
    # so it applies the one rule above to each case that could
    # arise and unions the results:
    #   * an environment with no customization  -> no overrides;
    #   * an environment a customization annotates -> that
    #     entry's overrides.
    # A declaration for an entry no environment turns out to
    # claim (a site-less customization, which environment
    # discovery cannot yet match) merely builds one extra
    # geometry-only run.  That is the right direction to err:
    # a spare descriptor costs one short run, a missing one
    # costs the flight.  Callers dedup by calc tag, so the
    # repeated recipe collapses to one unit per (method,
    # sub_spec).
    decls = fingerprintDeclarations(characterization, [])
    for entry in ref.entries:
        decls = decls + fingerprintDeclarations(
            characterization, entry.fingerprints)
    return decls


function harvestFingerprints(flight, ref, env,
        result_toml, characterization):
    # This environment's declarations, by the one rule above --
    # the same rule the build side used to decide what to
    # dispatch, so what is read here was certainly run.
    decls = fingerprintDeclarations(
        characterization, env.overrides)
    if decls is empty:
        return []

    # The two matcher families split here (DESIGN 5.10).  A
    # Python-side declaration (reduce) computes in process from
    # the run's expanded structure, below; a Fortran-side one
    # (bispectrum) reads the descriptor of the `-loen -scf no`
    # unit the pre-flight already dispatched, via
    # harvestLoenFingerprint.  The split is by the matcher's
    # own needs_loen_run flag, so a new family joins the right
    # branch without editing this function.
    python_decls = [d for d in decls
                    if not MATCHERS[d["method"]]().needs_loen_run]

    # The run's EXPANDED full-cell structure is read only when a
    # Python-side declaration needs it -- a bispectrum-only
    # entry never touches it -- and then only once.  Read it
    # (outputs["structure"], makeinput's imago.fract-mi) and
    # build its minimum-image distance matrix ONCE, sized to
    # the LARGEST cutoff any declaration requests, then reuse
    # the one structure for them all.  Reading the run's own
    # expansion -- not re-expanding the materialized source --
    # reuses the exact geometry and numbering the run computed
    # and avoids duplicating applySpaceGroup.  No subprocess
    # and no on-disk cache: recomputing the shells in process
    # is cheaper than the cache bookkeeping would be.  Sharing
    # one matrix built to the max cutoff is safe because
    # compute_query independently trims neighbors to each
    # declaration's own sub_spec cutoff, so a smaller request
    # ignores the matrix's extra reach (periodic boundary
    # conditions enter only here).  The [characterization]
    # recipe plus any override can contribute several reduce
    # sub_specs, so building once to the max cutoff genuinely
    # applies -- but only over the PYTHON-side declarations,
    # since a loen-side sub_spec's cutoff sizes the engine run,
    # not this matrix.

    # The map step comes first, because BOTH families need it.
    # The expanded skeleton is ordered by the run's sorted
    # (dat) numbering, but atom_site is a skeleton index, so
    # map it to the structure row through datSkl.map; the map
    # yields both the row and that row's element symbol.
    # Resolve it once and reuse the pair for every declaration.
    (dat_index, map_element) = skeleton_to_dat(
        result_toml.outputs["datSkl_map"])[env.atom_site]

    structure = None
    if python_decls is not empty:
        max_cutoff = max(d["sub_spec"]["cutoff"]
                         for d in python_decls)
        structure = read_structure(
            result_toml.outputs["structure"])
        build_min_dist_matrix(structure, max_cutoff)

        # Guard the numbering assumption: the structure row and
        # the map must name the same element, or the expansion
        # and the map have desynced and the fingerprint would
        # describe the wrong atom.  Strict refusal beats a
        # silent mismatch.  (The loen branch guards the same
        # way, against the descriptor's own identity column.)
        if lower(structure.atom_element_name[dat_index])
                != lower(map_element):
            raise ValueError(
                f"site {env.atom_site}: datSkl.map names "
                f"{map_element} but the expanded structure row "
                f"{dat_index} is a different element; "
                f"numbering desync")

    fingerprints = []
    for d in decls:
        method   = d["method"]
        sub_spec = d["sub_spec"]
        matcher  = MATCHERS[method]()
        if matcher.needs_loen_run:
            # Fortran-side: read the descriptor of the unit the
            # pre-flight already dispatched.  No engine run
            # happens here (DESIGN 5.10).
            payload = harvestLoenFingerprint(
                flight, ref, dat_index, map_element,
                matcher, sub_spec)
        else:
            # Python-side: in-process compute against the shared
            # structure; compute_query trims to this
            # declaration's own sub_spec cutoff.
            vectors = matcher.compute_query(structure, sub_spec)
            payload = matcher.build_payload(vectors[dat_index])
        # Both branches wrap their vector via
        # matcher.build_payload, so the per-matcher payload
        # field name (DESIGN 5.2: bispec uses `values`, reduce
        # uses `shell_code`) flows through one accessor and the
        # two families stay symmetric on field naming.
        fingerprints.append(FingerprintRecord(
            method    = method,
            sub_spec  = sub_spec,
            preferred = d["preferred"],
            payload   = payload))
    return fingerprints


function buildLoenUnits(ref, struct_path, options, record,
                        characterization):
    # One structure-only `imago -loen -scf no` unit per distinct
    # Fortran-side declaration (DESIGN 5.10).  A bispectrum
    # descriptor is computed by the engine, so each declaration
    # needs its own dispatched run -- but the bispectrum is
    # geometry-only, so these runs need no converged SCF and
    # belong to no climb round.
    #
    # The declaration set comes from the SAME rule the harvest
    # applies, widened to every environment this solid could
    # present (DESIGN 5.10.6).  That is the whole point: the
    # build set is a superset of the harvest set by
    # construction, not by inspection.
    declarations = producerFingerprintDeclarations(
        ref, characterization)

    units     = []
    seen_tags = {}
    for d in declarations:
        matcher = MATCHERS[d["method"]]()
        if not matcher.needs_loen_run:
            continue      # Python-side: harvested in process.
        # One run serves every site sharing a (method,
        # sub_spec), because the descriptor table holds one row
        # per atom.  The calc tag is the dedup key, and it is
        # the same tag harvestLoenFingerprint rebuilds to find
        # the run directory.
        calc_tag = "loen-" + matcher.name + "-" + \
                   sub_spec_slug(d["sub_spec"])
        if calc_tag in seen_tags:
            continue
        seen_tags.add(calc_tag)

        # Layer the loen overrides on a COPY of the solid's
        # options, so the convergence units are untouched.
        loen_options = copy(options)
        loen_options["job"]       = "loen"
        loen_options["scf_basis"] = "no"
        loen_options["loeninput"] = loen_input_values(
            matcher, d["sub_spec"])
        # `record` carries the build identity here too (DESIGN
        #   6.2.4): a reused loen run is reported in the reuse plan
        #   with the build behind it, exactly as a reused rung is.
        units.append(CalcUnit(
            id        = ref.reference_id,
            structure = struct_path,
            calc      = [calc_tag],
            options   = loen_options,
            record    = record,
            kind      = "fingerprint"))
    return units


function assertLoenCoverage(units, refs, characterization):
    # The pre-dispatch invariant (DESIGN 5.10.6).  Structural
    # agreement is an argument, and an argument can be wrong, so
    # assert it directly: every Fortran-side declaration the
    # harvest could read must already have a unit in the flight.
    #
    # Called once the units are assembled and BEFORE any is
    # sent.  It is a set comparison over calc tags, so it costs
    # nothing -- and it converts build/harvest drift from a
    # failure found after minutes of cluster SCF time into one
    # raised before a single job is submitted.
    dispatched = {(u.id, u.calc[0]) for u in units
                  if u.kind == "fingerprint"}
    for ref in refs:
        for d in producerFingerprintDeclarations(
                ref, characterization):
            matcher = MATCHERS[d["method"]]()
            if not matcher.needs_loen_run:
                continue
            calc_tag = "loen-" + matcher.name + "-" + \
                       sub_spec_slug(d["sub_spec"])
            if (ref.reference_id, calc_tag) not in dispatched:
                # Name the solid AND the sub_spec: the curator
                # needs to know which declaration went unrun,
                # not merely that one did.
                raise ValueError(
                    f"{ref.reference_id}: fingerprint "
                    f"{d['method']} {d['sub_spec']} has no "
                    f"dispatched loen unit; the harvest would "
                    f"read a descriptor that was never "
                    f"computed")


function harvestLoenFingerprint(flight, ref,
        dat_atom, element, matcher, sub_spec):
    # Read the descriptor of the `-loen -scf no` unit that
    # kaleidoscope already dispatched for this
    # (solid, method, sub_spec) back in step 1b.  No loen run
    # happens here and there is no separate loen cache --
    # kaleidoscope's run-reuse cache (DESIGN 6.2.5) already
    # owns recompute avoidance.  The unit's run directory
    # follows the calc-tag convention (DESIGN 6.2.4): id =
    # reference_id, calc = "loen-<method>-<slug>"; the slug
    # encodes the sub_spec so two declarations differing in
    # any key or value land in different run directories by
    # construction.  Rebuilding the tag here from the SAME
    # helper the build side used is what makes the two agree.
    slug     = sub_spec_slug(sub_spec)
    calc_tag = "loen-" + matcher.name + "-" + slug
    run_dir  = unit_run_dir(flight.root,
        ref.reference_id, calc_tag)
    # The descriptor file is located by makegroups' finder
    # rather than named literally: the engine writes
    # `<edge>_loen<basis>.plot`, whose name varies with the
    # run's edge and basis (DESIGN 5.10.3).
    out_path = find_loen_descriptor(run_dir)

    rows = matcher.parse_loen_output(out_path, sub_spec)

    # The descriptor table holds one row per atom in dat order,
    # and `dat_atom` is the row this site maps to -- the CALLER
    # resolved it through datSkl.map, so both families index by
    # the same resolved row rather than each re-deriving it.
    # Index by the row's own site column instead of by position:
    # the table is self-describing (5.10.3), so a table that
    # omits or reorders a site is caught here rather than
    # silently returning a neighbour's fingerprint.
    rows_by_site = {row.site: row for row in rows}
    if dat_atom not in rows_by_site:
        raise ValueError(
            f"loen descriptor {out_path} has no row for dat "
            f"site {dat_atom} (it holds {sorted(rows_by_site)}); "
            f"the descriptor and the run's numbering desynced")
    row = rows_by_site[dat_atom]
    # The same element cross-check the Python-side branch makes,
    # against the descriptor's own identity column: a numbering
    # desync must fail loudly, never store the wrong atom's
    # fingerprint.
    if lower(row.element) != lower(element):
        raise ValueError(
            f"dat site {dat_atom}: datSkl.map names {element} "
            f"but the loen descriptor row is {row.element}; "
            f"numbering desync")
    # The matcher's build_payload accessor wraps the vector in
    # the per-matcher payload shape (DESIGN 5.2: bispec uses
    # `values`, reduce uses `shell_code`) so producer and
    # consumer stay symmetric on field naming.
    return matcher.build_payload(row.vector)


function sub_spec_slug(sub_spec):
    # Deterministic slug for the -loen unit's calc tag
    # (DESIGN 6.2.4).  Keys in alphabetical order,
    # joined as "key_value" segments, hyphen-separated.
    # Floats format as "%.6g" -- long enough to
    # disambiguate the parameters humans actually pick,
    # short enough to fit on a calc-tag line.
    parts = []
    for k in sorted(sub_spec.keys()):
        v = sub_spec[k]
        if isinstance(v, float):
            parts.append(k + "_"
                + sprintf("%.6g", v))
        else:
            parts.append(k + "_" + str(v))
    return "-".join(parts)


function build_isolated_entry(elem, commit, ts,
        manifest):
    # The isolated entry is rebuilt from current
    # atomSCF output every run.  Its `default` flag
    # is true iff no customization designates a default
    # environment for `elem`, so the isolated
    # baseline is the FALLBACK default and the per-
    # element database always has exactly one
    # default-tagged entry (rule 7 of 5.2).  As a
    # It stores the single atomSCF potential verbatim,
    # like any other environment (DESIGN 5.2.3).
    pot1   = read_pot1(elem)
    coeff1 = read_coeff1(elem)
    return PotentialEntry(
        label         = "isolated",
        default       = is_isolated_default_for(
                            elem, manifest),
        description   = ("Single isolated " + elem
                       + " atom (from atomSCF)."),
        num_gaussians = pot1.num_gaussians,
        alpha_min     = pot1.alpha_min,
        alpha_max     = pot1.alpha_max,
        coefficients    = coeff1.coefficients,
        alphas          = coeff1.alphas,
        provenance    = {
            "source"       : "atomSCF",
            "commit"       : commit,
            "generated_at" : ts},
        fingerprints  = [])


function is_isolated_default_for(elem, manifest):
    # True iff no customization designates a default
    # environment for `elem`.  The default tag goes
    # to the customized environment when one
    # exists; otherwise the isolated baseline is the
    # fallback default, so the per-element file always
    # carries exactly one default (rule 7 of 5.2) with
    # no missing-default error.  This also covers the
    # common case of an element with no manifest
    # contribution, whose only entry is the isolated
    # baseline.  `default` is an optional customization
    # field, false when absent.
    for ref in manifest.reference_solids:
        for entry in ref.entries:
            if (entry.element == elem
                    and entry.default):
                return False
    return True


function element_path(elem):
    return ("share/atomicPDB/" + lower(elem)
            + "/s_gaussian_pot.toml")
```

---

