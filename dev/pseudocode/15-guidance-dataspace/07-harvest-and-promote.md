### 15.7 Harvest and promote (DESIGN 7.8)

**`guidance_harvest.py`** turns a finished flight into
staged guidance entries.  It reads the flight workspace
(it is the producer that has workspace access; the curator
later works on staging files alone).

**The three-source rule (Model 1, settled 2026-05-30).**  Each
entry field is filled from exactly ONE of three inputs, so the
information flow stays simple:

- **`flight.toml`** -- the *plan*: the unit list (id, structure,
  calc tags), the `[flight.sweep]` block (which axis varied; in
  v1 nothing is held fixed), and the
  `[flight.predictions.<id>]` tables (one per structure, each
  carrying that structure's prediction AND the (basis,
  functional, kpoint_integration) sub-model it ran under).  Each
  grid point's swept k-density is read out of its
  calc tag (`kpt-density-<int>`) using the sweep's ordered
  `varied_axes` -- the makeinput `options` are deliberately NOT
  persisted in `flight.toml`, so the calc tag is the on-disk
  source of the swept value.
- **each run's `result.toml`** -- the *per-run facts*: the final
  SCF `total_energy`, the measured `gap_ev` / `gap_kind` /
  `total_magnetization`, and the `scf_threshold` the run used
  (imago.py writes all of these; the per-run record is
  self-contained, DESIGN 6.1).
- **the structure `.skl`** -- the *structural facts*: the harvest
  loads it anyway for `compute_signature`, and the same load
  yields `cell_atom_count` (`num_atoms`) and
  `cell_volume_per_formula_unit` (the cell volume in Bohr^3,
  formula-unit count Z = 1 in v1).

Three v1 conventions.  The grid-flatness `metric_threshold` is
the solid's resolved `kpoint_convergence_threshold` -- energy per
atom, in eV (DESIGN 7.8 / 5.7) -- and rides on the structure's
prediction record, a manifest/resolved fact absent from any run's
`result.toml`; it is distinct from the SCF's own `scf_threshold`,
which stays a per-run context fact.  `grid_energies` are stored
RAW -- total-cell energies in hartree, exactly as the runs
produced them -- and every site that compares them against the
per-atom eV `metric_threshold` normalizes at the point of use
(`pick_converged` here, `auto_promote_ok` in the promoter); the
physical values keep the record honest, and `cell_atom_count` is
recorded alongside for the conversion.  `imago_commit` is a
*recorded* fact rather than a measured one: the producer hangs it on
each unit's `record` (11.4), the driver stamps it into `status.toml`
and the wingbeat echoes it into `result.toml` (13.2/13.5), and this
harvest reads it there with the other per-run facts, falling back to
`"unknown"` for a run that recorded none.  `spin_polarization`
is recorded as `0.0` -- imago surfaces the magnetic *moment*, not
a polarization, so the predictor keys its spin character on
`total_magnetization` instead (DESIGN 7.6).

```
function harvest_flight(workspace_root, db_root, dataspace):
    flight = read_flight_toml(
        join(workspace_root, "flight.toml"))
    # Per-structure predictions, keyed by structure id (DESIGN
    # 6.2.9); a single-structure flight carries a one-entry map.
    predictions = flight.metadata.get("predictions", {})  # 15.6

    # The swept axis names which calc-tag component carries each
    #   grid point's value.  A flight that declared no sweep
    #   (sweep is None) cannot feed THIS harvester -- it is the
    #   GUIDANCE harvester, and a guidance entry IS the claim
    #   "this k-density is converged," which only a grid can
    #   establish; with no varied axis there is nothing to read a
    #   swept value along.  A single one-off calculation is not
    #   blocked by this: it is a length-1 SWEEP (trust mode or a
    #   pinned kpoint_spec), still harvested for the producer's
    #   potential deliverable, and merely skipped for guidance
    #   staging at step (c) below (one point is not convergence
    #   evidence); a known-good k-density can instead be seeded by
    #   hand as a source="manual" entry (DESIGN 7.9).
    #   The sub-model (basis/functional/kpoint_integration) is NOT
    #   read here from sweep.fixed_axes: it rides on each
    #   structure's prediction record so a combined
    #   mixed-sub-model flight is harvestable (DESIGN 6.2.9 / 7.8
    #   step 3f); the per-structure read is in step (g) below.
    axis = flight.sweep.varied_axes[0]            # v1: single axis

    # Only convergence-sweep runs are grid points; other kinds
    # (e.g. "fingerprint" loen runs) share a structure id but
    # belong to a different harvester (DESIGN 6.2.9).
    convergence_units = [u for u in flight.units
                         if u.kind == "convergence"]

    for unit_id, units in group_by_id(convergence_units):
        # The prediction this structure was launched under.  It is
        #   the SOLE source of system_type (step f) and the
        #   sub-model (step g), so a structure with no record cannot
        #   be staged -- skip it.  The helper (15.6) always attaches
        #   one; a record-less sweep is a hand-built flight outside
        #   the predict-then-verify path (DESIGN 7.8 / 7.9).
        prediction = predictions.get(unit_id)
        if prediction is None:
            log(unit_id + ": no prediction record (not staged)")
            continue
        # a. The verification sub-grid for this structure, sorted
        #    by swept k-density (read out of each unit's calc tag).
        grid = sort(units, key = lambda u: swept_value_of(u, axis))

        # b. Parse each converged run's result.toml.  meshes[i]
        #    is the run's resolved kpoint_mesh -- the axial counts
        #    imago integrated over (6.1.2 / PSEUDOCODE 4c.6) --
        #    and feeds the duplicate-mesh guard in step (d).  It
        #    is None when result.toml carries no kpoint_mesh (an
        #    older run, or imago not yet emitting it), which the
        #    guard treats as "cannot collapse" (see collapse_by_mesh).
        #    A point whose SCF did not converge is DROPPED here, so
        #    it never reaches the flatness test (DESIGN 7.8 step 3b).
        #    Its energy is wherever the iteration stopped, for a
        #    reason unrelated to the mesh, so it can read flat by
        #    coincidence and can break a plateau that was real.
        #    Dropping (rather than stopping the structure, as the
        #    climb does) is right here because this grid is a fixed
        #    set of points, not a sequence that chooses its next
        #    member -- removing one cannot stall anything.  If too
        #    few survive, step (e)'s "too few distinct meshes" arm
        #    already covers it.  Only an EXPLICIT false drops a
        #    point; a result.toml with no such field cannot be judged
        #    and is kept.  Never silent: the drops are reported.
        kpoint_densities, energies, meshes, rts = [], [], [], []
        dropped = []
        for u in grid:
            rt = read_result_toml(
                join(workspace_root, "wingbeats", u.id, *u.calc,
                     "result.toml"))
            if rt.get("converged") is false:
                dropped.append(swept_value_of(u, axis))
                continue
            kpoint_densities.append(swept_value_of(u, axis))
            energies.append(rt["total_energy"])
            meshes.append(rt.get("kpoint_mesh"))
            rts.append(rt)
        if dropped:
            warn(unit_id + ": dropped " + str(len(dropped))
                 + " grid point(s) whose SCF did not converge: "
                 + str(dropped))

        # c. A single-point grid harvests deliverables but does
        #    NOT auto-stage a guidance entry (DESIGN 6.2.1 / 7.7):
        #    one converged calc is weaker evidence than a grid.
        #    This covers both trust_no_verify and a single-point
        #    curator_override, and MUST precede pick_converged:
        #    the two-sided convergence test below needs >= 3
        #    points and would otherwise misreport one as "energy
        #    still moving."
        #
        #    Counted over the SURVIVING points, not the requested
        #    ones, since everything downstream reads the survivors --
        #    and the zero case has to be caught before scf_threshold
        #    is read off rts[0].
        if len(rts) == 0:
            log(unit_id + ": every grid point failed to converge"
                + " (not staged)")
            continue
        if len(rts) == 1:
            log(unit_id + ": single point (not staged)")
            continue

        # The k-point flatness tolerance rode in on this
        #   structure's prediction record (15.6): per atom, in eV,
        #   the solid's resolved kpoint_convergence_threshold
        #   (DESIGN 7.8 / 5.7).  The SCF's own criterion is a
        #   separate per-run fact kept for context below.
        kpoint_threshold = prediction[
            "kpoint_convergence_threshold"]
        scf_threshold    = rts[0]["scf_threshold"]

        # The per-atom comparison needs the cell size, so load the
        #   structure once here; step (f) reuses it for the
        #   signature and the cell facts.
        sc = load_structure(grid[0].structure)   # read_input_file
        cell_atom_count = sc.num_atoms

        # d. Collapse duplicate-mesh rungs, then pick the
        #    converged grid point (DESIGN 7.8 step 3c).  Two rungs
        #    that resolved to the same mesh are one calculation run
        #    twice; their zero energy delta would fool the two-
        #    sided test, so collapse_by_mesh reduces the grid to one
        #    rung per distinct mesh (keeping the lowest-density
        #    member) before the test.  `kept[j]` maps a collapsed
        #    index back to its original grid position.  The energies
        #    are raw total-cell hartree, so pick_converged
        #    normalizes each delta to eV per atom before comparing.
        c_kpoint_densities, c_energies, kept = collapse_by_mesh(
            kpoint_densities, energies, meshes)
        j = pick_converged(c_energies, cell_atom_count,
                           kpoint_threshold)

        # e. No flat interior point -- energy still moving at the
        #    top of the range, or the grid collapsed below the
        #    three distinct meshes the interior test needs.  Tag
        #    and SKIP: a non-converged sweep earns no entry.
        if j is None:
            warn(unit_id + ": no converged point (energy still"
                 + " moving, or too few distinct meshes) -- skipped")
            tag_prediction_mismatch(workspace_root, unit_id)
            continue
        idx = kept[j]              # original index of chosen rung

        # f/g. Build the rich entry from the already-chosen facts:
        #    the COLLAPSED distinct-mesh ladder (step d), the chosen
        #    rung's k-density, and its result.toml.  ONE entry
        #    builder feeds both harvests (the Q1-Q2 shared core,
        #    DESIGN 5.7): this density sweep -- which PICKED via
        #    collapse_by_mesh + pick_converged above -- and the
        #    producer's in-memory climb (11.4, which picks via the
        #    climb and record_converged) hand build_entry the SAME
        #    shape, so they stage identical entries and cannot drift.
        #
        #    This path has no climb to take a verdict FROM, so it
        #    makes the multi-rung reading itself, over the gaps of
        #    every point in its own grid -- the same any-rung rule
        #    the climb applies to its ladder (4e.3), on the evidence
        #    this path happens to hold.  The gaps were parsed in step
        #    (b) and simply never looked at before.
        ladder_is_metal = any(
            is_gapless_value(rt.get("gap_ev"),
                             prediction["metal_gap_threshold"])
            for rt in rts)
        entry = build_entry(
            workspace_root, grid[0].structure, prediction,
            dataspace, sc, kpoint_threshold,
            c_kpoint_densities, c_energies,
            kpoint_densities[idx], rts[idx],
            ladder_is_metal = ladder_is_metal)

        # g'. A metal builds no entry (DESIGN 7.8).  build_entry
        #    returns None and BOTH harvests skip on it, so the one
        #    place the rule lives is the one builder they share.
        if entry is None:
            log(unit_id + ": metal -- no guidance entry staged")
            continue

        # h. Stage it.  save_entry fills entry_id = slug.
        path = save_entry(entry, db_root)
        log(unit_id + ": staged " + path)
```

`swept_value_of(unit, axis)` reads the value out of the calc
component whose prefix matches `axis` (each component is
`"<axis>-<encoded-value>"`, DESIGN 6.2.4), inverting the
builder's `encode_axis_value` (`"p"` -> decimal point, leading
`"m"` -> minus).  `flight_id_of(workspace_root)` is the
workspace root's basename; both live in
`kaleidoscope.workspace` alongside `read_flight_toml`.

```
function build_entry(workspace_root, source_structure, prediction,
                     dataspace, structure, kpoint_threshold,
                     grid_values, grid_energies, converged_density,
                     chosen_result, ladder_is_metal = false,
                     ladder_gaps = None):
    # Assemble one converged structure's GuidanceEntry (DESIGN 7.8
    # step 3f).  The ONE entry builder both harvests feed (the
    # Q1-Q2 shared core, DESIGN 5.7): the density sweep
    # (harvest_flight, picking via collapse_by_mesh + pick_converged)
    # and the producer's in-memory climb (11.4, picking via the
    # climb + record_converged) each PICK their converged rung, then
    # hand the identical already-chosen facts here --
    #   grid_values / grid_energies  the distinct-mesh flatness
    #                                ladder (ascending), raw total-
    #                                cell hartree (Option B; the
    #                                consumer normalizes per atom)
    #   converged_density            the chosen rung's k-density
    #   chosen_result                the chosen run's result.toml
    # -- so the two paths stage identical entries and cannot drift.
    # Everything measured, the SCF threshold, the exact mesh, and
    # the commit come from chosen_result; the sub-model and
    # system_type from the prediction record (its sole home,
    # 6.2.9); the cell facts and signature from the loaded structure.
    #
    # A METAL BUILDS NO ENTRY -- return None (DESIGN 7.8).  An
    # entry's whole content is "for a structure like this, this
    # k-density is converged," and a metal cannot make that claim:
    # its energy does not converge in k-points, and the climb
    # short-circuits at the FIRST gapless rung and settles there
    # as a deliberately rough potential (DESIGN 3.12.3).  That
    # settled rung is a stopping point, not a converged density,
    # and the predictor would read it as evidence -- often as the
    # only member of its lattice family, and so as the dominant
    # neighbor for every later query in that family (7.6).  The
    # guard sits HERE, in the shared builder, so neither harvest
    # path can grow its own version of the rule.
    #
    # TWO readings, EITHER sufficient (DESIGN 7.8 d').
    #
    # `ladder_is_metal` is the CALLER's multi-rung reading, passed in
    # rather than re-derived here, because only the caller has the
    # ladder: the producer passes the climb's verdict (11.4), the
    # standalone harvest passes the any-rung test over its own grid
    # (below).  It defaults to false, which means "no multi-rung
    # evidence offered" and leaves the chosen-rung test as the only
    # one -- never "known not to be a metal".
    #
    # The chosen rung's own gap is the second reading.  Neither is
    # redundant.  A metal on a discrete mesh shows an artificial gap
    # whose size depends on where the mesh points fall (DESIGN 1.6),
    # so the single chosen rung is weak evidence -- fcc Al reads zero
    # at several meshes and 0.124 eV at another -- while the ladder
    # taken whole is strong.  Taking either as sufficient means the
    # stronger reading cannot be overruled by the weaker one, and
    # nothing the chosen-rung test already caught stops being caught.
    #
    # The cut is read off the prediction record, which is how a
    # manifest knob reaches a standalone tool that never sees a
    # manifest (15.6, the same channel kpoint_threshold uses).  The
    # test itself is `is_gapless_value`, the scalar core the climb's
    # rung-shaped `is_gapless` also calls (4e.2), so one rule serves
    # both -- including its side on missing data: an UNKNOWN gap is
    # not metallic, because a missing reading must never silently
    # suppress an entry a real insulator earned.
    if ladder_is_metal:
        return None
    if is_gapless_value(chosen_result.get("gap_ev"),
                        prediction["metal_gap_threshold"]):
        return None
    system_type = prediction["system_type"]
    sig = compute_signature(structure, system_type,
                            dataspace.group_table)
    return GuidanceEntry(
        entry_id     = "",                    # set by save_entry
        generated_at = now_iso8601_utc(),
        source       = "flight",
        signature    = sig,
        measured     = Measured(
            gap_ev              = chosen_result["gap_ev"],
            gap_kind            = chosen_result["gap_kind"],
            spin_polarization   = 0.0,        # not measured (7.6)
            total_magnetization = chosen_result.get(
                                    "total_magnetization", 0.0),
            kpoint_density      = converged_density),
        context      = Context(
            # sub-model from THIS structure's record (the sole home;
            #   DESIGN 7.8 step 3f / 6.2.9), never sweep.fixed_axes.
            basis      = prediction["basis"],
            functional = prediction["functional"],
            kpoint_integration = prediction["kpoint_integration"],
            scf_threshold   = chosen_result["scf_threshold"],
            cell_atom_count = structure.num_atoms,
            cell_volume_per_formula_unit =
                structure.real_cell_volume * ANGSTROM3_TO_BOHR3),
        verification = Verification(
            # The distinct-mesh ladder the picker judged, so the
            #   curator's auto_promote_ok re-judges flatness on the
            #   same calculations (DESIGN 7.8 step 3f).
            grid_values   = tuple(grid_values),
            grid_energies = tuple(grid_energies),
            converged_at  = converged_density,
            # The chosen rung's resolved mesh, stored exact beside
            #   the density (DESIGN 3.12.4 / 7.2); read from its
            #   result.toml (6.1.2), absent -> None.  Both harvests
            #   supply chosen_result, so both fill it identically.
            converged_mesh = (tuple(chosen_result["kpoint_mesh"])
                              if "kpoint_mesh" in chosen_result
                              else None),
            metric           = "total_energy",
            metric_threshold = kpoint_threshold,
            predictor_confidence   = prediction["confidence"],
            predictor_neighbor_ids =
                tuple(prediction["neighbor_entry_ids"])),
        provenance   = Provenance(
            flight_id        = flight_id_of(workspace_root),
            source_structure = source_structure,
            # The build behind the run, read from result.toml like
            #   every other per-run fact -- the wingbeat echoed it
            #   there out of the unit's `record` (13.2), so this
            #   harvest stays on its three sources and never opens
            #   the dispatch core's status.toml.  "unknown" remains
            #   the floor for a run that recorded nothing; it is
            #   non-empty, so the schema's rule-11 check passes and
            #   a curator can spot it on review.
            imago_commit     = chosen_result.get("imago_commit")
                               or "unknown",
            curator          = "guidance_harvest.py"))


# How many ladder positions away the gap's flatness is measured.
# TWO, not one, and forced by measurement rather than chosen: a
# k-point ladder carries a strong parity sawtooth in the gap.  On
# diamond silicon adjacent rungs disagree by 19% -- [11,11,11]
# reads 0.9572 eV against [12,12,12]'s 0.8046 -- even where the gap
# has settled to about 1% within one parity family.  Odd and even
# meshes sample the zone differently near the band edges and reach
# the same limit at different rates, so comparing a rung to its
# immediate neighbours calls every ladder unsettled and
# discriminates nothing (DESIGN 7.2).
GAP_SPREAD_STRIDE = 2


function measure_gap_spread(ladder_gaps, chosen_index):
    # How far the gap still moves with the mesh at the chosen rung:
    # the largest RELATIVE change between its gap and the rungs
    # GAP_SPREAD_STRIDE positions either side, as a fraction of the
    # chosen gap.  None when it cannot be measured (DESIGN 7.2).
    #
    # Relative rather than absolute, for a reason the seed ladders
    # supply: near the top of its ladder si_ia-3's gap moves by
    # 0.010-0.014 eV per two rungs, SMALLER in absolute terms than
    # diamond silicon's mid-ladder movement -- yet si_ia-3's gap is
    # collapsing to zero while silicon's has settled.  As fractions
    # they separate cleanly, ~20% against ~1%.
    #
    # None means NOT MEASURED, never "settled": too short a ladder,
    # a missing reading, or a zero gap (a metal, whose relative
    # change is undefined and which stages no entry anyway).
    if ladder_gaps is None or chosen_index is None:
        return None
    if chosen_index outside range(ladder_gaps):
        return None
    chosen_gap = ladder_gaps[chosen_index]
    if chosen_gap is None or chosen_gap <= 0:
        return None
    # Either side alone suffices.  The converged rung often sits
    #   near the top of a ladder whose upper neighbours were never
    #   computed, and one side still answers the question asked:
    #   is the gap still moving?
    spreads = []
    for offset in (-GAP_SPREAD_STRIDE, +GAP_SPREAD_STRIDE):
        j = chosen_index + offset
        if j inside range(ladder_gaps) and ladder_gaps[j] is not None:
            spreads.append(abs(ladder_gaps[j] - chosen_gap)
                           / chosen_gap)
    return max(spreads) if spreads else None


function is_gapless_value(gap_ev, gap_threshold):
    # The metal test, on a bare gap reading (DESIGN 3.12.3 / 7.8).
    # `gap_threshold` is an ABSOLUTE band gap in eV -- not a per-atom
    # energy -- low enough that no real insulator crosses it and high
    # enough to catch a true metal's near-zero reading.
    #
    # A MISSING gap (None) is NOT metallic.  Both callers depend on
    # that side of it, for the same reason from opposite ends: in the
    # climb an absent reading must not stop a search that was
    # converging (4e.2), and in the harvest it must not suppress an
    # entry a genuine insulator earned.  Defaulting the other way
    # would make an unwired gap look like a collection with no
    # insulators in it, which is the failure nobody would question.
    #
    # The scalar core, so the rung-shaped is_gapless (4e.2) and the
    # result-dict-shaped call in build_entry share ONE rule; neither
    # caller has to build a shape it does not have.
    return gap_ev is not None and gap_ev <= gap_threshold


function per_atom_ev(total_energy_hartree, cell_atom_count):
    # A raw total-cell energy (hartree) expressed as eV per atom
    # -- the basis the k-point threshold is stated in (DESIGN 7.8
    # / 5.7, Option B).  HARTREE_TO_EV is the shared hartree->eV
    # constant.  Single-sourced here so pick_converged and
    # auto_promote_ok normalize identically and cannot drift.
    return total_energy_hartree * HARTREE_TO_EV / cell_atom_count


# Two runs of the same resolved mesh are the same calculation and
# must give the same total energy; ENERGY_MATCH_EPS is the gap
# below which they count as equal.  It is tight (near float noise,
# in hartree): a single-threaded imago run is deterministic, so
# genuine duplicates agree to the last digits and a wider gap
# means the runs were not in fact identical.
ENERGY_MATCH_EPS = 1e-9


function collapse_by_mesh(kpoint_densities, energies, meshes):
    # DESIGN 7.8 step 3c guard.  Reduce a density-sorted grid to
    # one rung per distinct resolved mesh, keeping the lowest-
    # density member.  Inputs are parallel arrays ordered by
    # ascending requested density; meshes[i] is rung i's resolved
    # kpoint_mesh (the axial counts, 6.1.2), or None.
    #
    # Returns (collapsed_densities, collapsed_energies, kept),
    # where kept[j] is the ORIGINAL index of the j-th surviving
    # rung, so a caller can map a collapsed index back to the run
    # it names.
    #
    # If any mesh is None -- an older result.toml, or imago not
    # yet emitting kpoint_mesh -- the guard cannot act: return the
    # grid unchanged with identity indices.  The guard is thus
    # INERT until result.toml carries the mesh (DESIGN 6.1.2 /
    # 3.11), and behavior matches the pre-guard code.
    if any(m is None for m in meshes):
        return kpoint_densities, energies, list(range(len(meshes)))

    kept = []
    for i in range(len(meshes)):
        # Same mesh as the last surviving rung?  Then rung i is
        # that calculation run again (the map is monotone in
        # density, 3.7, so equal meshes are contiguous).  An equal
        # mesh MUST give an equal energy; a mismatch means the
        # runs were not identical and is surfaced, not averaged.
        if kept and meshes[i] == meshes[kept[-1]]:
            if abs(energies[i] - energies[kept[-1]]) > ENERGY_MATCH_EPS:
                error("k-density rungs "
                      + kpoint_densities[kept[-1]] + " and "
                      + kpoint_densities[i]
                      + " resolved to the same mesh "
                      + str(meshes[i]) + " but disagree in total"
                      + " energy -- not the same calculation")
            continue                        # drop the duplicate
        kept.append(i)

    return ([kpoint_densities[i] for i in kept],
            [energies[i] for i in kept],
            kept)


function pick_converged(energies, cell_atom_count, threshold):
    # DESIGN 7.8 step 3c: the smallest interior grid index i
    # at which BOTH consecutive-pair energy deltas fall below
    # `threshold`.  Two-sided so a single-point fluke does not
    # masquerade as convergence.  Returns None if the energy
    # is still moving (no flat interior point).
    #
    # `energies` are raw total-cell hartree (Option B) and
    # `threshold` is per atom in eV, so normalize the whole
    # ladder to that basis once (per_atom_ev) before comparing.
    # The per-atom scale keeps a big cell from being held to a
    # tighter bound than a small one (DESIGN 7.8).
    e = [per_atom_ev(x, cell_atom_count) for x in energies]
    for i in range(1, len(e) - 1):
        below_up   = abs(e[i] - e[i + 1]) < threshold
        below_down = abs(e[i] - e[i - 1]) < threshold
        if below_up and below_down:
            return i
    return None
```

**`guidance_promote.py`** is the curator helper.  Four
modes; promotion is a `mv` of the file from
`staging/<system_type>/` to `entries/<system_type>/`, so the
contents (and provenance) never change.

```
function dedup_key(entry):
    # The identity of the CLAIM an entry makes (DESIGN 7.8):
    # same system, same settings, same structure.  The three
    # settings fields are the predictor's sub-model partition,
    # so a gaussian and a gaussian-0.1 run of one solid are
    # NOT re-runs of each other.  The structure's basename, not
    # its path, because the path records only where the
    # structure cache sat and that has moved (ARCH 8.1).
    # imago_commit is deliberately absent: it is what the
    # comparison examines, not what the key partitions on.
    return (entry.signature.system_type,
            entry.context.basis,
            entry.context.functional,
            entry.context.kpoint_integration,
            basename(entry.provenance.source_structure))


function mesh_of(entry):
    # The entry's converged mesh, or None when it has no
    # verification block at all (a manual entry, 7.9).  REPORTING
    # ONLY: no branch tests this value.  The occupied case acts
    # the same whether the meshes agree or not (DESIGN 7.8), so
    # the mesh is shown to the person and nothing else.
    if entry.verification is None:
        return None
    return entry.verification.converged_mesh
```

```
function promote(db_root, mode):
    # Load the promoted corpus ONCE, already keyed by claim, and
    # keep each entry's PATH beside it so REPLACE can retire the
    # file it names.  This is the one judgment the acceptance rule
    # cannot make from the staged file alone (DESIGN 7.8);
    # entries/ is small and local, so the cost is a directory
    # read, not a workspace re-read.  staging/ and superseded/ are
    # NOT loaded: only a promoted entry can hold a claim.
    #
    # The index is LIVE, not a snapshot: every branch below that
    # fills a slot updates it, which is what makes a within-batch
    # duplicate fall out of the ordinary rule (DESIGN 7.8).
    #
    # ONE shape throughout: key -> (path, entry), where `path` is
    # where that entry's file lives NOW, under entries/.  Every
    # slot-filling branch stores the pair, never a bare entry,
    # because REPLACE has to retire the file the promoted entry
    # occupies and therefore needs its path.  Store bare entries and
    # a SECOND replace against the same claim has nothing to retire.
    # load_promoted_entries walks entries/*/*.toml, so the paths cost
    # nothing to carry; deriving them from the entry_id instead would
    # work today only because save_entry happens to name each file
    # <entry_id>.toml, and that is an invariant not worth leaning on.
    promoted = load_promoted_entries(db_root)   # key -> (path,
                                                #         entry)

    # dry-run evaluates every decision below and moves nothing,
    # so a curator sees the whole outcome -- promotions,
    # retirements, and conflicts -- before a file is touched.
    dry = (mode == "dry-run")

    for system_type in VALID_SYSTEM_TYPES:
        # Sorted for determinism only.  There is NO separate
        # batch-resolution pass and no generated_at tie-break: the
        # index below is updated as entries are promoted, so a
        # second staged file making a claim the first just filled
        # simply finds it occupied and takes the ordinary branch
        # (DESIGN 7.8).  One rule, applied uniformly, is why
        # staging IS a uniqueness namespace without extra
        # machinery to make it one.
        staged = sorted(glob(
            join(db_root, "staging", system_type), "*.toml"))

        for path in staged:
            entry = load_entry(path, system_type, {})
            key = dedup_key(entry)
            prior = promoted.get(key)

            if prior is not None:
                prior_path, prior_entry = prior
                # OCCUPIED.  An existence test, not a comparison:
                #   the collection holds one record per structure
                #   per settings, and this claim is already held.
                #   Report both -- meshes, dates, builds -- and
                #   retire the newcomer.  The promoted entry is
                #   left byte-identical; nothing here can retract
                #   it.  The meshes are PRINTED, never tested: the
                #   action is the same whether they agree or not,
                #   and a disagreement is a person's question
                #   (DESIGN 7.8, VISION 16).
                report_occupied(entry, prior_entry)
                                        # meshes + dates + builds

                # Interactive review is the ONLY mode offering
                #   REPLACE, and REPLACE is the only route by
                #   which anything leaves entries/.  Unattended
                #   modes never retract.
                if mode == "interactive":
                    choice = ask("REPLACE / SKIP / DELETE")
                    if choice == "REPLACE":
                        # The promoted entry's own file is retired,
                        #   which is why its path had to be carried.
                        #   `destination` is where the newcomer now
                        #   lives, so the index keeps pointing at a
                        #   real file and a later REPLACE against
                        #   this same claim has something to retire.
                        destination = entries_path(
                            db_root, system_type, path)
                        if not dry:
                            move_to_superseded(
                                prior_path, db_root, system_type)
                            destination = move_to_entries(
                                path, db_root, system_type)
                        promoted[key] = (destination, entry)
                        record(entry, "replaced",
                               "replaced " + prior_entry.entry_id)
                        continue
                    if choice == "DELETE":
                        if not dry:
                            remove_file(path)
                        record(entry, "deleted", "")
                        continue
                    record(entry, "skipped", "left in staging")
                    continue

                if not dry:
                    move_to_superseded(path, db_root, system_type)
                record(entry, "superseded",
                       "already promoted as " + prior_entry.entry_id)
                continue

            # FREE: the ordinary path, decided by mode.  `all`
            # still passed the existence test above -- it waives
            # the quality rule, not the correctness guard.
            # Each branch that fills the slot stores (path, entry),
            # the one shape the index has; move_to_entries returns
            # the destination it renamed to, so the path recorded is
            # the file that now exists rather than a guess at it.
            if mode == "dry-run":
                print_would_promote(entry,
                    auto_promote_ok(entry))
                # A dry run must model the index too, or a second
                # staged file claiming this slot would be reported
                # as free when a real run would find it taken.  It
                # moves nothing, so it records where the file WOULD
                # land.
                if auto_promote_ok(entry):
                    promoted[key] = (entries_path(db_root,
                                         system_type, path), entry)
            elif mode == "all":
                promoted[key] = (
                    move_to_entries(path, db_root, system_type),
                    entry)
            elif mode == "auto-promote":
                if auto_promote_ok(entry):
                    promoted[key] = (
                        move_to_entries(path, db_root, system_type),
                        entry)
                # else: leave in staging for review.
            else:                                # interactive
                print_summary(entry)             # sig+measured
                                                 #   +verif+prov
                choice = ask("PROMOTE / SKIP / DELETE")
                if choice == "PROMOTE":
                    promoted[key] = (
                        move_to_entries(path, db_root, system_type),
                        entry)
                elif choice == "DELETE":
                    remove_file(path)
                # SKIP: leave in staging.
```

```
function load_promoted_entries(db_root):
    # The promoted corpus, keyed by claim: key -> (path, entry).  It
    # yields PAIRS, not bare entries, because REPLACE retires the
    # file a promoted entry occupies and so needs its path (above).
    # Only entries/ is read -- staging/ and superseded/ hold no
    # claims -- and it is a directory read of small local files, not
    # the flight-workspace re-read the single-file acceptance rule
    # exists to avoid (DESIGN 7.8).
    #
    # On two promoted files sharing one claim the later read wins,
    # silently.  That is a pre-existing state this pass cannot fix
    # (it has no verb for removing a promoted entry unasked), and
    # refusing to run would leave the curator unable to promote
    # anything else either.
    promoted = {}
    for system_type in VALID_SYSTEM_TYPES:
        for path in sorted(glob(
                join(db_root, "entries", system_type), "*.toml")):
            entry = load_entry(path, system_type, {})
            promoted[dedup_key(entry)] = (path, entry)
    return promoted


function entries_path(db_root, system_type, staged_path):
    # Where a staged file lands once promoted.  Promotion is a pure
    # rename that keeps the basename, so this is the one formula for
    # that destination; move_to_entries computes the same thing and
    # returns it, and dry-run -- which renames nothing but must still
    # model the index (above) -- asks here instead.
    return join(db_root, "entries", system_type,
                basename(staged_path))


function move_to_superseded(path, db_root, system_type):
    # Retire a staged entry that a promoted one already claims.
    # Mirrors move_to_entries: a pure rename into
    # superseded/<system_type>/, refusing a pre-existing
    # destination rather than overwriting.  Retired and not
    # deleted so the record of what a re-run produced stays
    # recoverable, and so staging/ does not accrete files that
    # every later promotion pass re-examines (ARCH 10.1).
    destination = join(db_root, "superseded", system_type,
                       basename(path))
    if exists(destination):
        raise "superseded collision; resolve by hand"
    rename(path, destination)
    return destination
```

`promote` returns one `(entry_id, action)` record per staged
file, so a caller or a test sees the outcome without parsing
printed text.  The uniqueness rule adds two actions to the
existing `promoted` / `skipped` / `deleted` (and the `would-`
forms): `superseded` for a retired re-run, and `replaced` for
the curator-driven swap that is the only way an entry ever
leaves `entries/`.

```
function auto_promote_ok(entry):
    # DESIGN 7.8 objective acceptance test, evaluated from
    # the staging file alone (this is why harvest records
    # grid_energies).
    v = entry.verification
    if v is None or v.grid_energies is None:
        return False                      # manual / no sweep

    # 1. Converged density in the middle 60% of the grid
    #    (not at either endpoint -- a grid that may have been
    #    too narrow).
    lo, hi = v.grid_values[0], v.grid_values[-1]
    if hi == lo:
        return False
    position = (v.converged_at - lo) / (hi - lo)
    if not (0.2 <= position <= 0.8):
        return False

    # 2. Top-three grid points convincingly flat: their SPREAD
    #    (max - min), per atom in eV, below metric_threshold * 10.
    #    grid_energies are raw total-cell hartree (Option B), so
    #    normalize each via the same per_atom_ev helper
    #    pick_converged uses; cell_atom_count rides on the entry's
    #    context.  A spread is a like-for-like linear quantity; a
    #    variance would be an energy squared against a linear
    #    threshold, so it is deliberately not used (DESIGN 7.8).
    n = entry.context.cell_atom_count
    top3 = [per_atom_ev(x, n) for x in v.grid_energies[-3:]]
    if (max(top3) - min(top3)) >= v.metric_threshold * 10.0:
        return False

    # 3. gap_ev / gap_kind consistent.
    is_metal = (entry.measured.gap_ev == 0.0)
    if (entry.measured.gap_kind == "none") != is_metal:
        return False

    return True
```

In practice the rule auto-promotes ~80% of a seed flight
(TODO C75) and leaves the ~20% endpoint-converged or
not-yet-flat outliers for the curator's interactive review
-- the friction that makes a 250-entry seed tractable
without rubber-stamping every entry (DESIGN 7.8).

