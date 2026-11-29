### 15.3 TOML reader load() (DESIGN 7.2 rules 1-12)

`load(root)` reads the `SCHEMA_VERSION` marker, the
`elemental_groups.toml` table, and every entry under
`entries/<system_type>/`, validating each against the 12
rules and partitioning by system_type.  Like
`initial_potential_db.load` (§11.1), every failure names the
file, block, and field at fault.

```
function load(root):
    # Rule 1 (marker half): the bare-integer marker file.
    marker = strip(read_file(join(root, "SCHEMA_VERSION")))
    require(marker == str(SCHEMA_VERSION),
        join(root, "SCHEMA_VERSION"),
        "marker " + marker + " != " + str(SCHEMA_VERSION))

    group_table = load_elemental_groups(
        join(root, "elemental_groups.toml"))

    entries_by_type = { t: [] for t in VALID_SYSTEM_TYPES }
    seen_ids = {}                       # entry_id -> path
    for system_type in VALID_SYSTEM_TYPES:
        subdir = join(root, "entries", system_type)
        if not exists(subdir):
            continue
        for path in sorted(glob(subdir, "*.toml")):
            entry = load_entry(path, system_type, seen_ids)
            entries_by_type[system_type].append(entry)

    return Dataspace(
        schema_version         = SCHEMA_VERSION,
        entries_by_system_type = entries_by_type,
        group_table            = group_table)
```

`load_entry` is the per-file validator.  It checks the
schema BEFORE building the dataclass (rule 12) so an
omission surfaces as a clear validation failure, not a bare
constructor TypeError -- the same discipline as DESIGN 5.2
rule 3.

```
function load_entry(path, system_type_dir, seen_ids):
    raw = tomllib.load(path)

    # Rule 12 (top-level half): required top-level keys.
    for f in ("schema_version", "entry_id", "generated_at",
              "source"):
        require(f in raw, path, "missing top-level: " + f)

    # Rule 1 (entry half): version agrees with the marker.
    require(raw["schema_version"] == SCHEMA_VERSION, path,
        "schema_version " + str(raw["schema_version"])
        + " != " + str(SCHEMA_VERSION))

    # Rule 11: source domain + provenance/verification
    # coupling.
    source = raw["source"]
    require(source in ("flight", "manual"), path,
        "source must be flight|manual, got " + source)

    # Rule 2: entry_id unique across the whole entries tree.
    eid = raw["entry_id"]
    require(eid not in seen_ids, path,
        "duplicate entry_id " + eid + " (also in "
        + seen_ids.get(eid, "?") + ")")
    seen_ids[eid] = path

    # --- signature block -------------------------------
    require("entry" in raw and "signature" in raw["entry"],
        path, "missing [entry.signature]")
    sig = raw["entry"]["signature"]
    require("system_type" in sig, path,
        "missing signature.system_type")
    st = sig["system_type"]

    # Rule 3: system_type valid AND matches the directory
    # the file lives under.
    require(st in VALID_SYSTEM_TYPES, path,
        "invalid system_type: " + st)
    require(st == system_type_dir, path,
        "system_type " + st + " under entries/"
        + system_type_dir + "/")

    # Rule 4: composition vector has exactly the 13 keys,
    # each in [0,1], summing to 1.0 +/- 1e-6.
    require("composition_vector" in sig, path,
        "missing signature.composition_vector")
    cv = sig["composition_vector"]
    require(set(cv.keys()) == set(CANONICAL_GROUP_ORDER),
        path, "composition_vector keys != the 13 groups")
    composition = tuple(cv[g] for g in CANONICAL_GROUP_ORDER)
    for g, x in zip(CANONICAL_GROUP_ORDER, composition):
        require(0.0 <= x <= 1.0, path,
            "composition_vector[" + g + "] out of [0,1]")
    require(abs(sum(composition) - 1.0) <= 1e-6, path,
        "composition_vector sums to "
        + str(sum(composition)) + " != 1.0")

    # Rule 5: lattice_family present+valid iff crystalline.
    family = sig.get("lattice_family", "")
    if st == "crystalline":
        require(family in CANONICAL_LATTICE_ORDER, path,
            "crystalline entry: lattice_family must be one"
            + " of the six families, got '" + family + "'")
        onehot = tuple(
            1.0 if f == family else 0.0
            for f in CANONICAL_LATTICE_ORDER)
    else:
        require(family == "", path,
            "non-crystalline entry must not set"
            + " lattice_family")
        onehot = tuple(0.0 for f in CANONICAL_LATTICE_ORDER)

    signature = Signature(st, composition, family, onehot)

    # --- measured block --------------------------------
    require("measured" in raw["entry"], path,
        "missing [entry.measured]")
    m = raw["entry"]["measured"]
    for f in ("gap_ev", "gap_kind", "spin_polarization",
              "total_magnetization", "kpoint_density"):
        require(f in m, path, "missing measured." + f)

    # Rule 6: gap_ev >= 0; gap_kind valid; none iff metal.
    require(m["gap_ev"] >= 0.0, path, "gap_ev < 0")
    require(m["gap_kind"] in VALID_GAP_KINDS, path,
        "invalid gap_kind: " + m["gap_kind"])
    is_metal = (m["gap_ev"] == 0.0)
    require((m["gap_kind"] == "none") == is_metal, path,
        "gap_kind=='none' iff gap_ev==0.0 violated")
    # Rule 7: kpoint_density > 0.
    require(m["kpoint_density"] > 0.0, path,
        "kpoint_density must be > 0")

    measured = Measured(
        gap_ev              = m["gap_ev"],
        gap_kind            = m["gap_kind"],
        spin_polarization   = m["spin_polarization"],
        total_magnetization = m["total_magnetization"],
        kpoint_density      = m["kpoint_density"])

    # --- context block ---------------------------------
    require("context" in raw["entry"], path,
        "missing [entry.context]")
    c = raw["entry"]["context"]
    for f in ("basis", "functional", "kpoint_integration",
              "scf_threshold", "cell_atom_count",
              "cell_volume_per_formula_unit"):
        require(f in c, path, "missing context." + f)
    # Rule 8: basis valid; functional + kpoint_integration
    # non-empty.
    require(c["basis"] in VALID_BASES, path,
        "invalid basis: " + c["basis"])
    require(len(c["functional"]) > 0, path,
        "functional must be non-empty")
    require(len(c["kpoint_integration"]) > 0, path,
        "kpoint_integration must be non-empty")
    # Rule 9: cell counts/volumes positive.
    require(c["cell_atom_count"] > 0, path,
        "cell_atom_count must be > 0")
    require(c["cell_volume_per_formula_unit"] > 0.0, path,
        "cell_volume_per_formula_unit must be > 0")
    context = Context(
        c["basis"], c["functional"], c["kpoint_integration"],
        c["scf_threshold"], c["cell_atom_count"],
        c["cell_volume_per_formula_unit"])

    # --- verification block ----------------------------
    # Required for source=flight (rule 11); optional for
    # source=manual.
    verification = None
    if "verification" in raw["entry"]:
        v = raw["entry"]["verification"]
        verification = load_verification(v, measured, path)
    require(verification is not None or source == "manual",
        path, "source=flight requires [entry.verification]")

    # --- provenance block ------------------------------
    require("provenance" in raw["entry"], path,
        "missing [entry.provenance]")
    p = raw["entry"]["provenance"]
    for f in ("flight_id", "source_structure",
              "imago_commit", "curator"):
        require(f in p, path, "missing provenance." + f)
    if source == "flight":
        # Rule 11: flight entries need non-empty source +
        # commit + flight id.
        for f in ("flight_id", "source_structure",
                  "imago_commit"):
            require(len(p[f]) > 0, path,
                "source=flight needs non-empty " + f)
    provenance = Provenance(
        p["flight_id"], p["source_structure"],
        p["imago_commit"], p["curator"])

    return GuidanceEntry(
        entry_id     = eid,
        generated_at = raw["generated_at"],
        source       = source,
        signature    = signature,
        measured     = measured,
        context      = context,
        verification = verification,
        provenance   = provenance)
```

```
function load_verification(v, measured, path):
    # Rule 10: verification internal consistency.
    for f in ("grid_values", "converged_at", "metric",
              "metric_threshold", "predictor_confidence",
              "predictor_neighbor_ids"):
        require(f in v, path, "missing verification." + f)
    grid = v["grid_values"]
    require(grid == sorted(grid), path,
        "grid_values not sorted ascending")
    require(v["converged_at"] in grid, path,
        "converged_at not present in grid_values")
    require(v["converged_at"] == measured["kpoint_density"],
        path, "converged_at != measured.kpoint_density")
    require(v["metric"] in METRIC_REGISTRY, path,
        "unknown metric: " + v["metric"])
    require(0.0 <= v["predictor_confidence"] <= 1.0, path,
        "predictor_confidence out of [0,1]")
    # grid_energies optional; if present, parallel length.
    energies = v.get("grid_energies")
    if energies is not None:
        require(len(energies) == len(grid), path,
            "grid_energies length != grid_values length")
    # converged_mesh optional (absent on pre-mesh / curator
    #   entries); when present it is the three axial counts (7.2).
    mesh = v.get("converged_mesh")
    if mesh is not None:
        require(len(mesh) == 3, path,
            "converged_mesh must be three axial counts")
    # gap_spread optional (absent when the ladder was too short to
    #   measure it).  It is a relative change, so a present one
    #   below zero is corrupt.  NOT bounded above: a gap that halves
    #   between two rungs gives a spread over 1, which is a real
    #   reading rather than an error (7.2).
    spread = v.get("gap_spread")
    if spread is not None:
        require(spread >= 0.0, path, "gap_spread must be >= 0")
    return Verification(
        grid_values            = tuple(grid),
        grid_energies          = (tuple(energies)
                                  if energies is not None
                                  else None),
        converged_at           = v["converged_at"],
        converged_mesh         = (tuple(mesh)
                                  if mesh is not None else None),
        gap_spread             = spread,
        metric                 = v["metric"],
        metric_threshold       = v["metric_threshold"],
        predictor_confidence   = v["predictor_confidence"],
        predictor_neighbor_ids = tuple(
            v["predictor_neighbor_ids"]))
```

