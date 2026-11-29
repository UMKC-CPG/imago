## 15. Historical Guidance Dataspace (DESIGN 7)

The accumulation prong: a dataspace of converged
calculations plus a small two-stage k-NN predictor that
turns a new system's chemistry into a predicted converged
k-density and an uncertainty, so a new flight verifies a
small grid around the prediction instead of scanning a wide
one (DESIGN 7.1).  Four blocks, helpers first then drivers:
the file-format-and-predictor library `guidance_db.py`
(15.1 shapes, 15.2 signatures, 15.3 reader, 15.4 emitter,
15.5 predictor); the flight-builder helper inside
`src/scripts/kaleidoscope/` (15.6); the harvest and curator
producers `guidance_harvest.py` / `guidance_promote.py`
(15.7).  All Python under `src/scripts/`; the Fortran side
changes only to expose gap/spin/dos in `result.toml`
(TODO C76).

The governing discipline (VISION Principle 11): the
dataspace is a curated artifact, not tribal knowledge.  The
library reads and validates; the producers stage and
promote; the consumer (the kaleidoscope helper) predicts.
The element-group classification lives in a checked-in data
file (`elemental_groups.toml`), never hardcoded.

### 15.1 Constants and in-memory shapes (DESIGN 7.4)

```
# Schema + partition constants.
SCHEMA_VERSION              = 1
VALID_SYSTEM_TYPES          = ("crystalline", "amorphous",
                               "nanostructure", "molecular")
NON_CRYSTALLINE_TYPES       = ("amorphous", "nanostructure",
                               "molecular")
VALID_BASES                 = ("mb", "fb", "eb")
VALID_GAP_KINDS             = ("direct", "indirect", "none")
METRIC_REGISTRY             = ("total_energy",)  # 7.2 rule 10

# Canonical slot orderings (DESIGN 7.4).  These pin which
# vector slot means which group / Bravais family, so the
# reader, emitter, compute_signature, and predictor all
# agree.  The composition vector sums to 1.0 (7.2 rule 4).
CANONICAL_GROUP_ORDER       = (   # 13 element groups
    "alkali", "alkali_earth", "halide", "chalcogen",
    "pnictogen", "group_iv", "group_iii", "transition_metal",
    "lanthanide", "actinide", "metalloid", "noble_gas",
    "hydrogen")
CANONICAL_LATTICE_ORDER     = (   # 6 Bravais families
    "cubic", "hex", "tet", "ortho", "mono", "tri")

# Predictor tuning knobs (DESIGN 7.6).  All named here so a
# post-seed-flight calibration is a one-file change.

# How many entries a sub-model needs before it is trusted, and
# how many neighbors each k-NN stage averages over.
min_submodel_entries = 3
neighbor_count       = 5

# Keeps the inverse-distance weight finite when a neighbor sits
# exactly on the query point.
distance_floor       = 1e-6

# Relative weights of the two terms in each stage's distance:
# d1 compares chemistry, d2 the electronic character d1 predicts.
composition_weight    = 1.0
lattice_family_weight = 0.25
gap_weight            = 1.0
magnetization_weight  = 0.5

# The physical scale each d2 term is measured against, so a gap
# difference in eV and a moment difference in Bohr magnetons per
# atom become comparable dimensionless numbers.
gap_distance_scale           = 1.0   # eV
magnetization_distance_scale = 0.5   # Bohr magnetons per atom

# The spread at which a stage's confidence has fallen to 1/e: a
# tight neighborhood means a trustworthy prediction, so the
# spread of the neighbors' values is what confidence measures.
gap_confidence_scale            = 1.0    # eV
kpoint_density_confidence_scale = 50.0
```

The dataclasses mirror DESIGN 7.4 exactly; restated here in
field order so the reader (15.3) and emitter (15.4) have a
single target.  `Verification.grid_energies` is the array
the harvest records so the curator's auto-promote rule
(15.7) reads flatness from a staging file alone.

```
dataclass Signature:        # the predictor's feature input
    system_type        : str            # one of the four
    composition_vector : tuple[float]   # 13, group order
    lattice_family     : str            # "" if non-crystalline
    lattice_onehot     : tuple[float]   # 6, lattice order;
                                        #   all zeros if non-
                                        #   crystalline

dataclass Measured:
    gap_ev              : float
    gap_kind            : str           # direct|indirect|none
    spin_polarization   : float
    total_magnetization : float
    kpoint_density      : float         # predictor target

dataclass Context:
    basis                        : str  # mb|fb|eb
    functional                   : str  # e.g. "gga-pbe"
    kpoint_integration           : str  # e.g. "gaussian-0.1"
    scf_threshold                : float
    cell_atom_count              : int
    cell_volume_per_formula_unit : float   # Bohr^3

dataclass Verification:
    grid_values            : tuple[float]
    grid_energies          : tuple[float] | None  # parallel
                                          #   to grid_values
    converged_at           : float
    converged_mesh         : tuple[int] | None    # resolved axial
                                          #   counts of the
                                          #   converged rung
                                          #   (3.12.4); None on
                                          #   pre-mesh / curator
                                          #   entries
    metric                 : str          # "total_energy"
    metric_threshold       : float
    predictor_confidence   : float        # [0.0, 1.0]
    predictor_neighbor_ids : tuple[str]
    gap_spread             : float | None = None
                                          #   how far measured.gap_ev
                                          #   still moves with the
                                          #   mesh AT the converged
                                          #   rung, as a fraction of
                                          #   it (7.2).  Recorded,
                                          #   never acted on.  Last
                                          #   and defaulted because
                                          #   it is OPTIONAL: a
                                          #   hand-written entry need
                                          #   not carry one.  None
                                          #   means NOT MEASURED,
                                          #   never "settled".

dataclass Provenance:
    flight_id        : str
    source_structure : str
    imago_commit     : str
    curator          : str

dataclass GuidanceEntry:
    entry_id     : str
    generated_at : str               # ISO-8601 UTC
    source       : str               # flight|manual
    signature    : Signature
    measured     : Measured
    context      : Context
    verification : Verification | None   # None only for
                                         #   source=manual
    provenance   : Provenance

dataclass Dataspace:
    schema_version         : int
    entries_by_system_type : dict        # system_type ->
                                         #   list[GuidanceEntry]
    group_table            : dict        # symbol -> group name

dataclass PredictionResult:    # what predict() returns
    predicted_kpoint_density : float
    confidence               : float     # [0.0, 1.0]
    is_under_trained         : bool
    neighbor_entry_ids       : tuple[str]
    predicted_gap            : float | None  # None if non-
    predicted_magnetization  : float | None  #   crystalline
#                              (intensive moment, muB/atom)
```

### 15.2 Element groups and compute_signature (DESIGN 7.4)

`elemental_groups.toml` is the checked-in element-to-group table
(Principle 11).  The loader inverts it into a symbol ->
group dict and refuses an element that lands in two groups
(a data-file typo must fail loudly, not silently win the
last assignment).

```
function load_elemental_groups(path):
    raw = tomllib.load(path)
    require(raw["schema_version"] == SCHEMA_VERSION, path,
        "elemental_groups.toml schema_version != "
        + str(SCHEMA_VERSION))
    table = {}                       # symbol -> group name
    for group in CANONICAL_GROUP_ORDER:
        # Every group key must be present (even metalloid,
        # which ships empty per DESIGN 7.4 / 7.10).
        require(group in raw["groups"], path,
            "elemental_groups.toml missing group: " + group)
        for symbol in raw["groups"][group]:
            require(symbol not in table, path,
                "element " + symbol + " assigned to two"
                + " groups (" + table.get(symbol, "?")
                + ", " + group + ")")
            table[symbol] = group
    return table
```

`compute_signature` turns a `StructureControl` into the
predictor's feature input.  Composition is atom-fraction
weighted across the 13 groups; lattice family is read off
the structure's Bravais detection (crystalline only).  An
element symbol missing from the table is a hard error here
-- at compute time -- so the message names the offending
structure, not the dataspace load (DESIGN 7.4).

```
function compute_signature(structure, system_type,
                           group_table):
    require(system_type in VALID_SYSTEM_TYPES,
        "unknown system_type: " + system_type)

    # Composition vector: count atoms per group, normalize
    # to atom-fraction, lay out in CANONICAL_GROUP_ORDER.
    counts = { g: 0 for g in CANONICAL_GROUP_ORDER }
    total_atoms = 0
    for site in structure.atom_sites:
        symbol = element_symbol_of(site)
        require(symbol in group_table,
            "element " + symbol + " (in structure "
            + structure.name + ") not in elemental_groups.toml")
        counts[group_table[symbol]] += 1
        total_atoms += 1
    require(total_atoms > 0, "structure has no atoms")
    composition = tuple(
        counts[g] / total_atoms for g in CANONICAL_GROUP_ORDER)

    # Lattice family + one-hot (crystalline only).  For non-
    # crystalline the family is "" and the one-hot all zeros
    # (DESIGN 7.4); the predictor's stage-1 distance then
    # never sees a lattice term for those system_types.
    if system_type == "crystalline":
        family = bravais_family_of(structure)   # 15.2 note
        require(family in CANONICAL_LATTICE_ORDER,
            "unrecognized lattice family: " + family)
        onehot = tuple(
            1.0 if f == family else 0.0
            for f in CANONICAL_LATTICE_ORDER)
    else:
        family = ""
        onehot = tuple(0.0 for f in CANONICAL_LATTICE_ORDER)

    return Signature(
        system_type        = system_type,
        composition_vector = composition,
        lattice_family     = family,
        lattice_onehot     = onehot)
```

`bravais_family_of(structure)` maps the structure's detected
crystal system to one of the six families.  It reuses the
StructureControl's existing space-group / Bravais detection
(the same machinery the applySpaceGroup path drives).  The
v1 mapping lumps trigonal into `hex`:

```
CRYSTAL_SYSTEM_TO_FAMILY = {
    "triclinic":    "tri",   "monoclinic":   "mono",
    "orthorhombic": "ortho", "tetragonal":   "tet",
    "trigonal":     "hex",   "hexagonal":    "hex",
    "cubic":        "cubic" }
```

The trigonal -> hex lumping (six families, not seven) is a
v1 simplification flagged in DESIGN 7.10; isolating it in
this one table makes a future split a one-line change.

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

### 15.4 Hand-formatted emitter save_entry() (DESIGN 7.5)

Deterministic hand-formatter, same philosophy as §11.2:
fixed block sequence, fixed key order, `%.16e` floats,
float arrays one-per-line with a trailing comma after every
element.  Byte-identical output for a given in-memory entry
so version-control diffs are meaningful.

```
function fmt_float(x):      return format(x, ".16e")
function fmt_string(s):
    # TOML basic string: escape backslash and quote.
    return '"' + s.replace("\\","\\\\").replace('"','\\"')
           + '"'
```

```
function short_sha(flight_id, source_structure,
                   generated_at):
    # DESIGN 7.5 slug guard: first 6 hex of SHA-256 over the
    # three provenance fields concatenated.  Two simultaneous
    # harvests differ in flight_id or source_structure, so
    # their hashes (and files) differ.
    blob = (flight_id + source_structure
            + generated_at).encode("utf-8")
    return sha256_hex(blob)[:6]

function slug_for(entry):
    return (entry.signature.system_type + "-"
            + short_sha(entry.provenance.flight_id,
                        entry.provenance.source_structure,
                        entry.generated_at))
```

```
function save_entry(entry, root):
    # Emit into staging/<system_type>/<slug>.toml.  Refuse a
    # collision (7.2 rule 2 / 7.5): the caller retries with a
    # fresh generated_at on the rare hash clash.
    slug = slug_for(entry)
    subdir = join(root, "staging", entry.signature.system_type)
    make_dirs(subdir)
    path = join(subdir, slug + ".toml")
    require(not exists(path), "save_entry: " + path
        + " already exists (entry_id collision)")
    write_file(path, format_entry(entry, slug))
    return path
```

```
function format_entry(entry, slug):
    out = []
    # Top-level block.  entry_id always equals the slug.
    out.append("schema_version = " + str(SCHEMA_VERSION))
    out.append("entry_id       = " + fmt_string(slug))
    out.append("generated_at   = "
        + fmt_string(entry.generated_at))
    out.append("source         = " + fmt_string(entry.source))
    out.append("")

    # [entry.signature] + the multi-line composition vector.
    out.append("[entry.signature]")
    out.append("system_type    = "
        + fmt_string(entry.signature.system_type))
    if entry.signature.system_type == "crystalline":
        out.append("lattice_family = "
            + fmt_string(entry.signature.lattice_family))
    out.append("")
    out.append("[entry.signature.composition_vector]")
    width = max(len(g) for g in CANONICAL_GROUP_ORDER)
    for g, x in zip(CANONICAL_GROUP_ORDER,
                    entry.signature.composition_vector):
        out.append(pad(g, width) + " = " + fmt_float(x))
    out.append("")

    # [entry.measured].
    out.append("[entry.measured]")
    emit_kv(out, "gap_ev",              entry.measured.gap_ev)
    emit_kv(out, "gap_kind",            entry.measured.gap_kind)
    emit_kv(out, "spin_polarization",
            entry.measured.spin_polarization)
    emit_kv(out, "total_magnetization",
            entry.measured.total_magnetization)
    emit_kv(out, "kpoint_density",
            entry.measured.kpoint_density)
    out.append("")

    # [entry.context].
    out.append("[entry.context]")
    emit_kv(out, "basis",      entry.context.basis)
    emit_kv(out, "functional", entry.context.functional)
    emit_kv(out, "kpoint_integration",
            entry.context.kpoint_integration)
    emit_kv(out, "scf_threshold", entry.context.scf_threshold)
    emit_kv(out, "cell_atom_count",
            entry.context.cell_atom_count)
    emit_kv(out, "cell_volume_per_formula_unit",
            entry.context.cell_volume_per_formula_unit)
    out.append("")

    # [entry.verification] when present.  grid_values and
    # grid_energies are one-float-per-line, trailing comma.
    if entry.verification is not None:
        v = entry.verification
        out.append("[entry.verification]")
        emit_float_array(out, "grid_values", v.grid_values)
        if v.grid_energies is not None:
            emit_float_array(out, "grid_energies",
                             v.grid_energies)
        emit_kv(out, "converged_at",     v.converged_at)
        # converged_mesh: an inline int array (the resolved axial
        #   counts), beside converged_at; omitted when None (7.2).
        if v.converged_mesh is not None:
            out.append("converged_mesh = ["
                + join_csv(str(n) for n in v.converged_mesh)
                + "]")
        # gap_spread: how settled the recorded gap was at that same
        #   rung (7.2).  Omitted when None, so an absent field reads
        #   as NOT MEASURED rather than as a settled gap.
        if v.gap_spread is not None:
            emit_kv(out, "gap_spread", v.gap_spread)
        emit_kv(out, "metric",           v.metric)
        emit_kv(out, "metric_threshold", v.metric_threshold)
        emit_kv(out, "predictor_confidence",
                v.predictor_confidence)
        out.append("predictor_neighbor_ids = ["
            + join_csv(fmt_string(i)
                       for i in v.predictor_neighbor_ids)
            + "]")
        out.append("")

    # [entry.provenance].
    out.append("[entry.provenance]")
    emit_kv(out, "flight_id",      entry.provenance.flight_id)
    emit_kv(out, "source_structure",
            entry.provenance.source_structure)
    emit_kv(out, "imago_commit",     entry.provenance.imago_commit)
    emit_kv(out, "curator",          entry.provenance.curator)

    return "\n".join(out) + "\n"
```

```
function emit_kv(out, key, value):
    # Render one key = value line.  Floats use %.16e; ints
    # bare; strings TOML-quoted.  Block-internal alignment
    # follows the 7.3 sketch's hand-aligned '=' columns.
    if value is a float:    text = fmt_float(value)
    elif value is an int:   text = str(value)
    else:                   text = fmt_string(value)
    out.append(key + " = " + text)

function emit_float_array(out, key, values):
    out.append(key + " = [")
    for x in values:
        out.append("    " + fmt_float(x) + ",")
    out.append("]")
```

(The exact `=`-column alignment per block matches the
DESIGN 7.3 gold sketch; a tiny `pad`/width pass like
§11.2's `format_block` produces it.  Omitted here for
brevity -- the byte-determinism that matters comes from the
fixed key order, the fixed float format, and the
one-element-per-line arrays.)

### 15.5 Predictor predict() (DESIGN 7.6)

`predict` switches on system_type: non-crystalline returns
the canonical entry; crystalline runs the two-stage k-NN.
It always returns a `PredictionResult` (never None); the
`is_under_trained` flag plus `confidence` tell the caller
how seriously to take it (DESIGN 7.4).

```
function predict(dataspace, query, basis, functional,
                 kpoint_integration):
    pool = dataspace.entries_by_system_type.get(
               query.system_type, [])

    if query.system_type in NON_CRYSTALLINE_TYPES:
        return predict_non_crystalline(pool)

    entries, under_trained = select_submodel(
        pool, basis, functional, kpoint_integration)
    if under_trained:
        # No usable sub-model: the caller (15.6) falls back
        # to the wide-grid default (DESIGN 7.9).  The
        # density field is unused in this branch.
        return PredictionResult(
            predicted_kpoint_density = 0.0,
            confidence               = 0.0,
            is_under_trained         = True,
            neighbor_entry_ids       = (),
            predicted_gap            = None,
            predicted_magnetization  = None)

    pgap, pmag, conf1, n1 = stage1(query, entries)
    pkpd, conf2, n2       = stage2(pgap, pmag, entries)
    return PredictionResult(
        predicted_kpoint_density = pkpd,
        confidence               = conf1 * conf2,
        is_under_trained         = False,
        neighbor_entry_ids       = dedup(n1 + n2),
        predicted_gap            = pgap,
        predicted_magnetization  = pmag)
```

```
function predict_non_crystalline(pool):
    # k-density is set by the cell-volume convention, not
    # chemistry, so the single hand-seeded canonical entry
    # (DESIGN 7.9) captures essentially all the signal.
    canon = [e for e in pool if e.source == "manual"]
    if len(canon) == 0:
        return PredictionResult(
            0.0, 0.0, True, (), None, None)  # under-trained
    # Day-1 there is exactly one; if several accumulate, the
    # most recent canonical wins (deterministic by
    # generated_at).
    entry = max(canon, key = lambda e: e.generated_at)
    return PredictionResult(
        predicted_kpoint_density = entry.measured.kpoint_density,
        confidence               = 1.0,
        is_under_trained         = False,
        neighbor_entry_ids       = (entry.entry_id,),
        predicted_gap            = None,
        predicted_magnetization  = None)
```

Sub-model selection is the
(basis, functional, kpoint_integration) ->
functional-family -> overall-pool fallback chain of DESIGN
7.6 step 2.  `is_under_trained` is set only when even the
overall pool is too thin.

```
function select_submodel(pool, basis, functional,
                         kpoint_integration):
    # 1. Exact (basis, functional, kpoint_integration)
    #    sub-model.
    exact = [e for e in pool
             if e.context.basis == basis
             and e.context.functional == functional
             and e.context.kpoint_integration
                 == kpoint_integration]
    if len(exact) >= min_submodel_entries:
        return exact, False

    # 2. Most-populous (basis, functional) sub-model within
    #    the same functional family (DESIGN 7.6: (mb,gga-pbe)
    #    -> (fb,gga-pbe)).
    fam = functional_family(functional)
    family = [e for e in pool
              if functional_family(e.context.functional) == fam]
    best = most_populous_submodel(family)
    if len(best) >= min_submodel_entries:
        return best, False

    # 3. The whole system_type pool, context ignored.
    if len(pool) >= min_submodel_entries:
        return pool, False

    # 4. Too thin everywhere -> under-trained.
    return pool, True

function functional_family(functional):
    # v1: the token before the first hyphen ("gga-pbe" ->
    # "gga", "lda" -> "lda").  Whether functional/basis are
    # sub-models or features is open (DESIGN 7.10); isolating
    # the rule here makes that a one-line change.
    return functional.split("-")[0]

function most_populous_submodel(entries):
    # Group by (basis, functional); return the largest group.
    groups = group_by(entries,
        key = lambda e: (e.context.basis, e.context.functional))
    if len(groups) == 0:
        return []
    return max(groups.values(), key = len)
```

The two k-NN stages share one inverse-distance-weighted
helper.  Weights are `1 / (d + distance_floor)`, normalized to
sum to 1.0, so an exact match dominates without dividing by
zero.

```
function knn_weights(entries, distance_of):
    # distance_of(entry) -> float >= 0.  Returns the
    # neighbor_count nearest as (entry, weight) pairs.
    scored = sort(entries, key = distance_of)        # ascending
    nearest = scored[: min(neighbor_count, len(scored))]
    raw = [1.0 / (distance_of(e) + distance_floor)
           for e in nearest]
    total = sum(raw)
    return [(e, r / total) for e, r in zip(nearest, raw)]
```

```
function stage1(query, entries):
    # Chemistry -> electronic character.  d1 combines the
    # composition L2 distance with the lattice-family one-hot
    # term, the latter halved so a full mismatch maps to the
    # same [0,1] range as composition (DESIGN 7.6 step 3).
    function d1(e):
        composition_sq = sum_sq(
            sub(query.composition_vector,
                e.signature.composition_vector))
        lattice_sq = sum_sq(
            sub(query.lattice_onehot,
                e.signature.lattice_onehot))
        return sqrt(composition_weight * composition_sq
                    + lattice_family_weight * lattice_sq / 2.0)

    nbrs = knn_weights(entries, d1)
    pgap = sum(w * e.measured.gap_ev   for e, w in nbrs)
    pmag = sum(w * intensive_mag(e)    for e, w in nbrs)
    # Confidence_1 from the weighted gap variance (7.6).
    var = sum(w * (e.measured.gap_ev - pgap) ** 2
              for e, w in nbrs)
    conf1 = exp(-sqrt(var) / gap_confidence_scale)
    return pgap, pmag, conf1, [e.entry_id for e, _ in nbrs]
```

`intensive_mag(e)` is the entry's net moment per atom --
`abs(e.measured.total_magnetization) / e.context.cell_atom_count`
(Bohr magnetons per atom) -- the predictor's spin-character
feature (DESIGN 7.6).  It is per-atom (intensive, so a cell and
its supercell compare equal), taken in magnitude (the up/down
labeling is arbitrary), and built from the measured moment
rather than `spin_polarization` (which imago never surfaces, so
it is always 0.0).

```
function stage2(pgap, pmag, entries):
    # Electronic character -> k-density.  d2 uses the
    # PREDICTED character (from stage 1), not the query's
    # chemistry: "find calcs whose gap-and-magnetization look
    # like what this query is likely to produce"
    # (DESIGN 7.6 step 4).
    function d2(e):
        gap_term = (gap_weight
                    * (pgap - e.measured.gap_ev) ** 2
                    / gap_distance_scale ** 2)
        mag_term = (magnetization_weight
                    * (pmag - intensive_mag(e)) ** 2
                    / magnetization_distance_scale ** 2)
        return sqrt(gap_term + mag_term)

    nbrs = knn_weights(entries, d2)
    pkpd = sum(w * e.measured.kpoint_density for e, w in nbrs)
    var = sum(w * (e.measured.kpoint_density - pkpd) ** 2
              for e, w in nbrs)
    conf2 = exp(-sqrt(var) / kpoint_density_confidence_scale)
    return pkpd, conf2, [e.entry_id for e, _ in nbrs]
```

### 15.6 Builder record and shared primitives (DESIGN 7.7)

These live in `src/scripts/kaleidoscope/` (domain-aware
convenience; the dispatch core stays dumb, Principle 12).  They
are the pieces the producer's convergence builders (`predict_-
kpoint_density` and `build_mesh_unit`, both 4e.7) and the harvest
share: the `PredictionRecord` the predictor fills and the harvest
hook later recovers, the calc-tag encoding a unit's directory name
uses, and the cache-identity key fields.  The mesh-climb search
that drives the builders is 4e; the prediction itself is 4e.7.

```
dataclass PredictionRecord:    # 7.7-derived; serialized as
                               # [flight.predictions.<id>]
    policy                  : str   # trust_no_verify |
                                    #   wide_grid_no_prior |
                                    #   verify_around_prediction |
                                    #   curator_override
    predicted_kpoint_density : float | None
    confidence              : float
    is_under_trained        : bool
    neighbor_entry_ids      : tuple[str]
    predicted_gap           : float | None
    predicted_magnetization : float | None
    system_type             : str
    feature_vector          : Signature
    basis                   : str   # the (basis, functional,
    functional              : str   #   kpoint_integration)
    kpoint_integration      : str   #   sub-model this run used;
                                    #   per-record (not flight-
                                    #   level fixed_axes) so a
                                    #   combined multi-structure
                                    #   flight whose structures
                                    #   differ in sub-model is
                                    #   still harvestable (DESIGN
                                    #   6.2.9 / 7.8 step 3f)
    kpoint_convergence_threshold : float  # the two RESOLVED
    metal_gap_threshold          : float  #   manifest knobs the
                                    #   harvest needs and cannot
                                    #   look up: it is a standalone
                                    #   tool pointed at a finished
                                    #   workspace and never sees a
                                    #   manifest, so the producer
                                    #   stamps both here when it
                                    #   builds the flight (DESIGN
                                    #   7.8 steps 3c / 3d').  The
                                    #   first is the grid-flatness
                                    #   tolerance, eV per atom, from
                                    #   the solid's own value else
                                    #   [harvest] else 2e-3 (5.7);
                                    #   the second is the absolute
                                    #   band gap in eV below which a
                                    #   run counts as metallic, the
                                    #   database-wide
                                    #   [kpoint_climb] knob the
                                    #   climb reads as
                                    #   config.metal_gap_threshold
                                    #   (4e.3), so both harvest
                                    #   paths and the climb apply
                                    #   ONE resolved value
```


```
function encode_axis_value(v):
    # DESIGN 6.2.4 rule 3: '.' -> 'p', leading '-' -> 'm'.
    # The flight builder rounds k-density to an integer
    # first (below), so in v1 this is just the decimal int;
    # the general encoder is kept for future axes.
    if v == round(v):
        text = str(int(round(v)))
    else:
        text = trim_trailing_zeros(repr_compact(v))
    negative = text.startswith("-")
    if negative:
        text = text[1:]
    text = text.replace(".", "p")
    return ("m" + text) if negative else text

function build_calc_tag(calc_axes):
    # calc_axes is an ORDERED mapping {axis: value}; the
    # order must match Flight.sweep.varied_axes.  Returns a
    # tuple of "<axis>-<encoded-value>" directory components
    # (DESIGN 6.2.1 / 6.2.4).  In v1 it is one component.
    components = []
    for axis, value in calc_axes.items():       # insertion order
        require(matches(axis, "^[a-z0-9-]+$"),
            "calc axis name not a slug: " + axis)
        components.append(axis + "-" + encode_axis_value(value))
    return tuple(components)
```


```
# The scalar option keys that define the producer's run identity
#   (DESIGN 6.2.1/6.2.10): just `converg`, the SCF convergence
#   limit, a makeinput option and the concrete name for DESIGN's
#   "scf_threshold".  Taken from a unit's options when present.
#
#   The engine build identity is NOT here.  The key asks whether
#   this is the same CALCULATION, not whether its result is still
#   good (DESIGN 6.2.5): a rebuilt engine does not make a stored
#   potential wrong, since that potential is a starting point every
#   later SCF re-converges, while comparing the build would miss
#   the cache on every ordinary development commit.  It travels on
#   `CalcUnit.record` instead -- recorded per run, printed in the
#   reuse plan, never compared (13.1 / 13.5).
KEY_SCALAR_NAMES = ("converg",)


# The makeinput outputs byte-compared as the producer's key
#   (DESIGN 6.2.5).  BOTH are needed, and the second is not
#   optional polish: `structure.dat` bakes in the type/species
#   assignment, the basis, the functional, and the potential, but
#   NOT the k-point integration scheme, which reaches `kp-scf.dat`
#   as KPOINT_INTG_CODE.  With `structure.dat` alone, one solid at
#   one mesh under two different integration schemes shares a run
#   directory and hits -- returning the other scheme's answer under
#   the name of the one asked for.  `kp-scf.dat` also carries the
#   point operations, so a run that suppresses the mesh reduction
#   while keeping its atomic symmetry is likewise distinguished.
#
#   Adding the scheme to KEY_SCALAR_NAMES instead would invalidate
#   every stored cache_key.toml at once (the scalars are compared
#   as a whole table), which is a mass false miss.  A key FILE
#   costs nothing PROVIDED the path names a file every unit has --
#   which is why both are declared under `inputs/`, where
#   makeinput writes them for every unit whatever its job reads.
#   Naming them at the run-directory root instead reaches them
#   only for jobs that run an SCF, so every fingerprint unit --
#   which runs none -- misses forever and in silence (TODO D23).
#   The paths are relative to the unit's directory and are joined
#   the same way on both sides of the compare (13.4 / 11.4).
KEY_FILE_PATHS = ("inputs/structure.dat", "inputs/kp-scf.dat")


function standard_key_fields(structure, options):
    # DESIGN 6.2.5: the producer's cache identity -- the scalars
    # taken from `options` (the SCF threshold, and nothing else)
    # plus the key files above, byte-compared.  The key files are
    # makeinput's OUTPUTS, not the raw skeleton, so an input that
    # changes the result misses the cache on its own, with no
    # hand-listed "options that matter" to fall stale.  Each
    # KeyFile `source` is provisional here (the skeleton
    # `structure`); the driver's prepare step (11.4) re-points
    # EVERY key file at its built copy once those files exist.
    return KeyFields(
        scalars = { name : options[name]
                    for name in KEY_SCALAR_NAMES
                    if name in options },
        files   = [KeyFile(path = path, source = structure)
                   for path in KEY_FILE_PATHS])
```


This rests on the generic `metadata` field on `Flight` plus
the `serialize_flight` loop that emits each `metadata[key]`
as a `[flight.<key>]` block -- both now defined canonically
in DESIGN 6.2.1 / PSEUDOCODE 13.1.  It keeps the core
domain-agnostic while letting the §7 helper persist the
prediction provenance the harvest needs.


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

