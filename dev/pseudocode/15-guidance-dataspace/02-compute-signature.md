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

