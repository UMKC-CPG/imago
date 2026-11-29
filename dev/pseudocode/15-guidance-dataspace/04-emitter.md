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

