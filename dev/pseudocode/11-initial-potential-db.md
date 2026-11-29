## 11. Initial SCF Potential Database (DESIGN 5)

Five algorithms support the augmented initial-potential
database: the TOML reader (11.1), the hand-formatted
emitter (11.2), the runtime lookup invoked from
`makeinput.py` (11.3), the build pipeline
(11.4), and the validation harness (11.5). All live in
Python under `src/scripts/`. The Fortran side does not
change.

### 11.1 TOML Reader (DESIGN 5.2, 5.2.5, 5.4)

Parses a per-element `s_gaussian_pot.toml` file and
applies the validation rules from DESIGN 5.2
(schema v2).  Returns an `ElementDatabase`; raises a
clear error on any rule violation, naming the file
path, label, and field at fault.

Rule 9 (method must be a registered matcher) requires
knowledge of the active matcher registry, which lives
in `makeinput.py` (ARCHITECTURE 8.9).  To keep
`initial_potential_db.py` free of any import from
`makeinput.py`, `load()` accepts an optional
`known_methods` parameter -- a set of matcher-name
strings.  Callers that have a registry (`makeinput.py`,
`build_initial_potentials.py`) pass it in; callers
that do not (isolated unit tests) pass `None` and
rule 9 is skipped.  This decouples the library from
the registry without weakening the rule for real
runs.

Rule 1 (the schema version) is enforced by the version
gate of DESIGN 5.2.5 rather than by a bare equality
test, and it runs BEFORE the general required-field
sweep.  The ordering is the whole point: a file older
than this build is very likely to be missing a field
that sweep requires, and the gate exists so that such a
file is told it is out of date instead of being told a
symptom.  Only `schema_version`'s own presence is
checked ahead of the gate, since the gate cannot speak
without it.

```
CURRENT_SCHEMA_VERSION = 2

# The version table (DESIGN 5.2.5).  One entry per bump,
# keyed by the version that bump PRODUCES.  Each entry
# lists the fields that bump newly requires, mapping
# each to a derivation -- a function rewriting older
# parsed data into the newer shape -- or to
# NOT_DERIVABLE when no honest fill exists.  A field is
# NOT_DERIVABLE whenever an older file simply does not
# record what the new field asserts; a plausible default
# is not a derivation (DESIGN 5.2.5).
#
# Empty today: version 2 is current, and the v1 -> v2
# bump predates any database worth carrying forward, so
# no migration was ever written for it.  A v1 file
# therefore takes the "no migration path" refusal below,
# which is the reject-and-regenerate behaviour DESIGN
# 5.2 already specified -- now reported in version terms
# with a recovery named.
SCHEMA_MIGRATIONS = {}


function apply_schema_migrations(raw, path):
    found = raw["schema_version"]

    # Outcome 1: current.  Nothing to do.
    if found == CURRENT_SCHEMA_VERSION:
        return raw

    # Outcome 4: the file is ahead of the code.  The
    # recovery is the opposite of outcome 3's -- the
    # database is right and this build is behind -- so
    # say so rather than inviting a regeneration that
    # would DESTROY correct data.
    if found > CURRENT_SCHEMA_VERSION:
        fail(path, "schema_version " + str(found)
             + " was written by a newer Imago; this "
             + "build reads and writes version "
             + str(CURRENT_SCHEMA_VERSION)
             + ".  Update Imago to read this file; do "
             + "not regenerate it.")

    # Outcomes 2 and 3: replay every bump between the
    # file's version and ours, in ascending order, so a
    # file may cross several versions in one load.
    for version in range(found + 1,
                         CURRENT_SCHEMA_VERSION + 1):
        if version not in SCHEMA_MIGRATIONS:
            fail(path, "schema_version " + str(found)
                 + "; this build writes version "
                 + str(CURRENT_SCHEMA_VERSION)
                 + ", and no migration to version "
                 + str(version) + " exists.  "
                 + "Regenerate this file with "
                 + "build_initial_potentials.py.")

        for (field, rule) in
                SCHEMA_MIGRATIONS[version].derivations:
            # Outcome 3: refuse rather than guess.  An
            # invented value would leave the file
            # well-formed and WRONG, which no later
            # check could catch (DESIGN 5.2.5).
            if rule is NOT_DERIVABLE:
                fail(path, "schema_version " + str(found)
                     + "; this build writes version "
                     + str(CURRENT_SCHEMA_VERSION)
                     + ".  Field '" + field + "', "
                     + "required from version "
                     + str(version) + ", cannot be "
                     + "inferred from a version-"
                     + str(found) + " file.  "
                     + "Regenerate this file with "
                     + "build_initial_potentials.py.")
            raw = rule(raw)

    # Outcome 2 completed.  Stamp the migrated data with
    # the current version so the next save (11.2), which
    # emits db.schema_version, writes the file forward.
    # The producer refreshes the isolated baseline on
    # every run (11.4), so any file it touches is
    # rewritten current and the migration is paid once.
    raw["schema_version"] = CURRENT_SCHEMA_VERSION
    return raw


function load(path, known_methods = None):
    raw = tomllib.load(path)

    # Rule 1, via the version gate.  Its own presence
    # check comes first and separately: the gate speaks
    # in versions, so it needs the version to speak at
    # all.
    require("schema_version" in raw, path,
        "missing top-level field: schema_version")
    raw = apply_schema_migrations(raw, path)

    # Rule 3 (top-level half): every required
    # top-level key must be present.  Check before
    # any value-level rule so the error message
    # names the missing field rather than failing
    # later with a value mismatch.  Safe to run after
    # the gate, and only safe there: `raw` is now known
    # to be at the current version, so a field missing
    # HERE is a corrupt or hand-edited file, not an old
    # one, and the bare message is the right report.
    for f in ("element_symbol",
              "nuclear_z", "nuclear_alpha",
              "covalent_radius"):
        require(f in raw, path,
            "missing top-level field: " + f)
    # Rule 2: element symbol must match parent dir.
    expected_elem = basename(dirname(path))
    require(lower(raw["element_symbol"])
            == lower(expected_elem),
        path, "element_symbol does not match dir")

    db = ElementDatabase(
        schema_version  = raw["schema_version"],
        element_symbol  = raw["element_symbol"],
        # Z is coerced to a real: nominally integral, but
        # Imago consumes it as a real number.
        nuclear_z       = float(raw["nuclear_z"]),
        nuclear_alpha   = raw["nuclear_alpha"],
        covalent_radius = raw["covalent_radius"],
        potentials      = [])

    seen_labels    = set()
    default_count  = 0
    # File-wide half of rule 10: the canonical sub_spec each
    # method's preferred records must agree on.  Filled by the
    # first preferred record of a method, checked against by
    # every later one.
    preferred_subspec = {}          # method -> canonical sub_spec

    for entry_dict in raw.get("potential", []):
        # Per-entry required fields (rule 3,
        # per-entry half).  Check "label" first so
        # that subsequent error messages can name
        # the entry; the "label" check itself can
        # only cite the file path and the
        # [[potential]] index.
        require("label" in entry_dict, path,
            "[[potential]] missing field: label")
        lbl = entry_dict["label"]
        for f in ("default", "description",
                  "num_gaussians", "alpha_min",
                  "alpha_max", "coefficients",
                  "alphas", "provenance"):
            require(f in entry_dict, path, lbl,
                "missing field: " + f)

        # Length consistency (rule 4): coefficients and
        # alphas are per-coefficient arrays of length
        # num_gaussians.
        n = entry_dict["num_gaussians"]
        require(len(entry_dict["coefficients"]) == n
                and len(entry_dict["alphas"]) == n,
            path, lbl,
            "coefficients/alphas length"
            + " != num_gaussians")

        # Label uniqueness (rule 5)
        require(lbl not in seen_labels, path,
            "duplicate label: " + lbl)
        seen_labels.add(lbl)

        # Default tag counting (rule 7).  We'll
        # check the total after the loop so we can
        # report "zero" and "multiple" with the
        # same message structure.
        if entry_dict["default"]:
            default_count += 1

        # Provenance fields
        require_provenance(entry_dict["provenance"],
            path, lbl)

        # Fingerprint sub-blocks (rules 8, 9, 10).
        # Each [[potential.fingerprint]] record
        # contributes one FingerprintRecord.  The
        # method/sub_spec pair is unique per entry
        # (rule 8); the method must be known if a
        # registry was supplied (rule 9); and the
        # preferred flag is counted PER ENTRY, per
        # method (rule 10, below the loop).
        fingerprints = []
        seen_method_subspec = set()
        methods_on_entry = set()      # rule 10
        preferred_on_entry = {}       # method -> count
        entry_preferred_subspec = {}  # method -> canon sub_spec
        for fp_dict in entry_dict.get(
                "fingerprint", []):
            require("method" in fp_dict, path, lbl,
                "fingerprint missing field: method")
            require("sub_spec" in fp_dict, path, lbl,
                "fingerprint missing field:"
                + " sub_spec")
            method = fp_dict["method"]
            sub_spec = fp_dict["sub_spec"]
            canon = canonicalize_sub_spec(sub_spec)

            # Rule 8: per-entry (method, sub_spec)
            # uniqueness.
            key = (method, canon)
            require(key not in seen_method_subspec,
                path, lbl,
                "duplicate fingerprint"
                + " (method=" + method
                + ", sub_spec=" + str(canon)
                + ")")
            seen_method_subspec.add(key)

            # Rule 9: method must be registered.
            # Skipped when known_methods is None
            # (test contexts without a registry).
            if known_methods is not None:
                require(method in known_methods,
                    path, lbl,
                    "fingerprint method '" + method
                    + "' not in matcher registry")

            # Rule 10 bookkeeping.  `preferred` is
            # optional and defaults to false: a record
            # nobody flagged is an alternate sub_spec
            # riding along, never the canonical one.
            # Both halves of the rule are checked below
            # the loop, per entry, in that order.
            preferred = fp_dict.get("preferred", False)
            methods_on_entry.add(method)
            if preferred:
                preferred_on_entry[method] = (
                    preferred_on_entry.get(method, 0) + 1)
                entry_preferred_subspec[method] = canon

            # Payload = all keys other than method,
            # sub_spec, and preferred.  Matchers validate
            # their own payload shape at lookup time.
            payload = {k: v for (k, v) in fp_dict
                       if k not in ("method", "sub_spec",
                                    "preferred")}
            fingerprints.append(FingerprintRecord(
                method    = method,
                sub_spec  = sub_spec,
                preferred = preferred,
                payload   = payload))

        # Rule 10, first half: PER ENTRY.  For each method
        # present on THIS entry, exactly one of its records is
        # preferred.  The flag marks this entry's canonical
        # record for that family: the consumer reads any one to
        # learn which sub_spec to query at, and the dedup
        # (5.2.3) asks EACH entry for its own canonical
        # bispectrum -- so every harvested entry flags its own.
        #
        # An entry with no fingerprints (the "isolated"
        # baseline) has no method present and is vacuously
        # exempt: the loop below does not run.
        #
        # This is checked BEFORE the file-wide half, and the
        # order is load-bearing.  Rule 8 already forbids two
        # records sharing a (method, sub_spec) on one entry, so
        # two FLAGGED records of one method necessarily differ
        # in sub_spec.  Were the file-wide agreement checked
        # first, it would fire on them and blame a disagreement
        # "across the file" for what is ambiguity within a
        # single entry.  Each failure gets its own accurate
        # message this way.
        for method in sorted(methods_on_entry):
            count = preferred_on_entry.get(method, 0)
            require(count == 1, path, lbl,
                "method '" + method + "' is present on this"
                + " entry with " + str(count) + " record(s)"
                + " flagged preferred = true; exactly one is"
                + " required so the entry has an unambiguous"
                + " canonical record for that family")

        # Rule 10, second half: FILE-WIDE.  Every preferred
        # record of a method must name the SAME sub_spec.  That
        # agreement is what the flag MEANS -- it names the
        # settings the consumer computes its query with (DESIGN
        # 5.6.5 step 2) -- and two entries flagging different
        # settings would leave no canonical answer.  The first
        # entry to flag a method fixes its sub_spec; every later
        # entry is compared against that.
        for method in sorted(entry_preferred_subspec):
            canon = entry_preferred_subspec[method]
            if method in preferred_subspec:
                require(preferred_subspec[method] == canon,
                    path, lbl,
                    "preferred '" + method + "' records"
                    + " disagree on sub_spec across the file;"
                    + " the flag names the canonical settings,"
                    + " so every preferred record of a method"
                    + " must share one sub_spec")
            else:
                preferred_subspec[method] = canon

        db.potentials.append(PotentialEntry(
            label         = lbl,
            default       = entry_dict["default"],
            description   = entry_dict["description"],
            num_gaussians = n,
            alpha_min     = entry_dict["alpha_min"],
            alpha_max     = entry_dict["alpha_max"],
            coefficients  = entry_dict["coefficients"],
            alphas        = entry_dict["alphas"],
            provenance    = entry_dict["provenance"],
            fingerprints  = fingerprints))

    # File-level rule 6
    require("isolated" in seen_labels, path,
        "missing required 'isolated' baseline entry")

    # File-level rule 7: exactly one default tag.
    require(default_count == 1, path,
        "expected exactly one entry with"
        + " default = true; found "
        + str(default_count))

    return db


function canonicalize_sub_spec(sub_spec):
    # Sub-spec equality for rule 8 is a deep dict
    # comparison after canonicalization: keys sorted,
    # numeric types normalized (int versus float
    # treated as equal when their value is equal),
    # nested dicts canonicalized recursively.  The
    # returned object must be hashable so it can
    # live in a set: a frozenset of (key, value)
    # pairs with values canonicalized to tuples for
    # nested structures.
    return freeze_dict(sub_spec)


function require_provenance(prov, path, lbl):
    for f in ("source", "commit", "generated_at"):
        require(f in prov, path, lbl,
            "provenance missing: " + f)
    require(prov["source"] in ("atomSCF", "Imago"),
        path, lbl,
        "provenance.source must be"
        + " 'atomSCF' or 'Imago'")
    if prov["source"] == "Imago":
        for f in ("reference_id", "atom_site",
                  "kpoint_spec",
                  "scf_threshold",
                  "scf_iterations"):
            require(f in prov, path, lbl,
                "Imago provenance missing: " + f)


function lookup(db, label):
    for entry in db.potentials:
        if entry.label == label:
            return entry
    raise KeyError(label)


function baseline(db):
    # The "isolated" entry, guaranteed by rule 6.
    # Used by the validation harness (11.5).
    return lookup(db, "isolated")


function default_entry(db):
    # The entry with default == true, guaranteed
    # unique by rule 7.  Used by the consumer
    # (11.3) on the no-scheme fallback branch.
    for entry in db.potentials:
        if entry.default:
            return entry
    error("internal: load() must enforce rule 7")


function find_fingerprint(entry, method, sub_spec):
    # Return the FingerprintRecord on `entry` whose
    # (method, sub_spec) matches; sub_spec
    # comparison uses the same canonicalization as
    # rule 8.  Raises KeyError on miss; callers
    # decide whether the miss is fatal (consumer
    # preflight, 11.3) or expected (producer
    # checking whether to overwrite, 11.4).
    target = canonicalize_sub_spec(sub_spec)
    for fp in entry.fingerprints:
        if (fp.method == method
                and canonicalize_sub_spec(fp.sub_spec)
                    == target):
            return fp
    raise KeyError((method, sub_spec))
```

---

### 11.2 TOML Emitter (DESIGN 5.5)

Deterministic hand-formatted writer: given an
`ElementDatabase`, produces byte-identical file
contents.  This is the bit-level guarantee --
formatting never introduces spurious diff churn.
Determinism is achieved by fixed key ordering, fixed
indentation, fixed float format (`%.16e`), and
per-block `=` alignment.  At the pipeline level
(11.4), file-level byte-identity across runs is not
promised: provenance timestamps refresh, and SCF /
fit numerical drift can perturb the numbers
themselves.  Any real diff between two builds
isolates such changes from formatting noise.

```
function save(db, path):
    out = []

    # Top-level block.  schema_version always writes
    # as 2 -- the emitter is paired with the schema
    # version it understands.  Use db.schema_version
    # rather than a literal so v1->v2 migration is a
    # single-place change.
    top_keys = ["schema_version", "element_symbol",
                "nuclear_z", "nuclear_alpha",
                "covalent_radius"]
    out.extend(format_block(db.__dict__, top_keys))
    out.append("")

    for entry in db.potentials:
        out.append("[[potential]]")

        # `default` slots between `label` and
        # `description` (matches DESIGN 5.3 sketch).
        body_keys = ["label", "default", "description",
                     "num_gaussians", "alpha_min",
                     "alpha_max"]
        # Width spans body keys plus the array keys
        # so the array openers align with the rest.
        align_keys = body_keys + ["coefficients",
                                  "alphas"]
        width = max(len(k) for k in align_keys)

        for k in body_keys:
            out.append(format_kv(
                k, entry.__dict__[k], width))
        out.append(format_array_open(
            "coefficients", width))
        for x in entry.coefficients:
            out.append("   " + fmt_float(x) + ",")
        out.append("]")
        out.append(format_array_open(
            "alphas", width))
        for x in entry.alphas:
            out.append("   " + fmt_float(x) + ",")
        out.append("]")
        out.append("")

        # Provenance block
        out.append("[potential.provenance]")
        prov_keys = ordered_provenance_keys(
            entry.provenance)
        out.extend(format_block(
            entry.provenance, prov_keys))
        out.append("")

        # Fingerprint sub-blocks (v2).  Emitted in
        # insertion order, which matches the reader's
        # parse order; this keeps round-trip
        # load(save(db)) byte-deterministic without
        # imposing a method-and-sub_spec ordering
        # the producer would otherwise have to
        # canonicalize.  Empty fingerprint list
        # produces no blocks and no extra blank
        # lines.
        for fp in entry.fingerprints:
            emit_fingerprint_block(out, fp)

    # Trim trailing blanks; ensure exactly one newline
    while out and out[-1] == "":
        out.pop()
    write_file(path, "\n".join(out) + "\n")


function emit_fingerprint_block(out, fp):
    out.append("[[potential.fingerprint]]")

    # method and sub_spec come first, in that order,
    # then `preferred` when the record carries it, then
    # the payload keys in the payload dict's iteration
    # order.  Width alignment spans method/sub_spec plus
    # the payload's scalar and multi-line keys, so all
    # `=` signs align within the block.
    #
    # `preferred` is emitted ONLY when true, and joins the
    # alignment key set only then: a non-preferred record
    # omits the line entirely (the flag defaults to false
    # on read, 11.1) and must not pad the block to a width
    # it never uses.  It must be emitted, though -- rule 10
    # is a statement about the FILE, so a flag the emitter
    # dropped would make every saved database fail its own
    # loader on the next read.
    fixed_keys   = ["method", "sub_spec"]
    if fp.preferred:
        fixed_keys.append("preferred")
    payload_keys = list(fp.payload.keys())
    align_keys   = fixed_keys + payload_keys
    width        = max(len(k) for k in align_keys)

    out.append(format_kv("method", fp.method, width))
    out.append(format_kv(
        "sub_spec",
        format_inline_table(fp.sub_spec),
        width))
    if fp.preferred:
        out.append(format_kv("preferred", "true", width))

    for k in payload_keys:
        v = fp.payload[k]
        if is_float_list(v):
            # Multi-line float array (matches the
            # coefficients/alphas layout).
            out.append(format_array_open(k, width))
            for x in v:
                out.append("   " + fmt_float(x) + ",")
            out.append("]")
        elif isinstance(v, dict):
            # Inline-table payload field (e.g.,
            # reduce shell_code).  Single line.
            out.append(format_kv(
                k, format_inline_table(v), width))
        else:
            out.append(format_kv(k, v, width))

    out.append("")


function format_inline_table(d):
    # Deterministic inline-table emission: keys in
    # alphabetical order, one space inside braces,
    # ` = ` between key and value, `, ` between
    # pairs.  Nested values use format_scalar
    # recursively; nested tables emit as inline
    # tables themselves.
    parts = []
    for k in sorted(d.keys()):
        v = d[k]
        if isinstance(v, dict):
            rhs = format_inline_table(v)
        else:
            rhs = format_scalar(v)
        parts.append(k + " = " + rhs)
    return "{ " + ", ".join(parts) + " }"


function format_block(d, keys):
    width = max(len(k) for k in keys)
    return [format_kv(k, d[k], width) for k in keys]


function format_kv(key, value, width):
    # `value` here is either a TOML-ready string
    # (from format_inline_table) or a Python scalar.
    if isinstance(value, str) and starts_with_brace(
            value):
        rhs = value          # already a TOML literal
    else:
        rhs = format_scalar(value)
    return pad_right(key, width) + " = " + rhs


function format_array_open(key, width):
    return pad_right(key, width) + " = ["


function format_scalar(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):   return str(v)
    if isinstance(v, float): return fmt_float(v)
    if isinstance(v, str):   return toml_quote(v)
    error("unsupported scalar type: " + type(v))


function fmt_float(x):
    return sprintf("%.16e", x)


function ordered_provenance_keys(prov):
    base = ["source", "commit", "generated_at"]
    extras = ["reference_id", "atom_site",
              "kpoint_spec", "scf_threshold",
              "scf_iterations"]
    if prov["source"] == "Imago":
        return base + extras
    return base


function is_float_list(v):
    return (isinstance(v, list)
            and len(v) > 0
            and all(isinstance(x, float) for x in v))
```

---

### 11.3 makeinput.py Lookup (DESIGN 5.6, 5.10)

The consumer side of the augmented database splits into
seven concerns, one per sub-section below.  The driver
(11.3.g) chains them together; the matcher protocol
(11.3.a) is the dispatch surface that lets the species
pass and the entry pick stay agnostic of which
descriptor family is in play.

Fingerprint matching runs by default (DESIGN 5.6.5, the
C93 decoupling): the entry pick applies to *every* species,
no matter how it was grouped.  A reduced subset of this flow
is still common, though -- sub-section 11.3.0 pins it: the
path active when fingerprint matching is turned off
(`-nofingerprint`) or no element's database carries a usable
(preferred) fingerprint, so the pick collapses to the `-pot`
override and the default tag.  It is also the path the first
consumer milestone (C47) implemented before C54 onward layered
in the matcher machinery; reading it first makes the seven
full-flow sub-sections easier to place.

The mapping from DESIGN to PSEUDOCODE here is one-to-
one:

  PSEUDOCODE   DESIGN
  -----------------------------------------------------
  11.3.a       8.9 + 5.10.5 (matcher protocol and
               LOEN parameter contract)
  11.3.b       5.6.3        (per-element preflight,
                             including the rule-4
                             coverage note)
  11.3.c       5.6.4        (species pass and scope
                             resolution)
  11.3.d       5.6.5        (manifest-entry pick per
                             species)
  11.3.e       5.6.6        (type pass and electronic-
                             state perturbation)
  11.3.f       5.10         (makegroups.py bispectrum
                             grouping)
  11.3.g       5.6.7        (driver and on-the-wire
                             emit)

---

#### 11.3.0 Reduced Flow (no fingerprint pick; DESIGN 5.6)

The seven sub-sections above specify the full Phase-2
selection flow.  A reduced path skips the fingerprint pick
entirely and collapses to the `-pot` override plus the
default tag.  It is taken when EITHER the user passed
`-nofingerprint` (an explicit opt-out, DESIGN 5.6.1) OR no
element in the structure carries a usable (preferred)
fingerprint, so there is nothing to match against.  This
sub-section names which branches are live in that path so the
reduced consumer has a self-contained spec, separate from the
matcher machinery that C54 and onward layer in.

In the reduced path:

  - The preflight (11.3.b) still loads each element's
    database and still marks missing ones for the legacy
    path.  `noteCoverage` may still fire (info-level) to
    report an element with no fingerprints, unless
    `-nofingerprint` suppressed it (DESIGN 5.6.3 step 4).
  - Grouping (11.3.c) is unaffected -- crystallographic,
    position-based (`-target`, `-block`), or an explicit
    environment scheme still partition the atoms; the reduced
    path is about the PICK, not the grouping.
  - The entry pick (11.3.d) skips precedence 2: with the
    fingerprint match disabled or unmatchable, only
    precedence 1 (`-pot LABEL`) and precedence 3
    (`default_entry`) survive.

An element whose augmented file is absent is handled the
same way as in the full flow: the preflight marks
`databases[elem] = None` and the driver (11.3.g, steps 6
and 8) emits it via the legacy `pot1`/`coeff1` path, with
no library entry consulted.  There is no schema-v1 case
to consider here -- the reader's version gate (11.1)
either brings an older file up to the current version or
refuses it outright, and the producer (11.4) writes every
on-disk file at the current version, so a loaded database
is always current and always carries a `default` tag.

The reduced entry pick is the fingerprint-disabled
restriction of 11.3.d:

```
function pickEntryReduced(db, pot_override):
    # Precedence 1: manual -pot override.  A KeyError
    # here is fatal, exactly as in 11.3.d -- a
    # deliberate user choice must never silently fall
    # back to a different potential.
    if pot_override is not None:
        try:
            return lookup(db, pot_override)
        except KeyError:
            error("-pot " + pot_override + " not found"
                + " in this element's database; a"
                + " manual override must match a label")

    # Precedence 3: the default-tagged entry, guaranteed
    # to exist and be unique by validation rule 7.  With
    # the fingerprint pick off (or nothing to match), there
    # is no precedence-2 step to attempt first.
    return default_entry(db)
```

**Carry-forward to the full flow.**  The full 11.3.d simply
inserts precedence 2 between the override and the default;
this reduced pick is its `-nofingerprint`-or-no-match
restriction.  No branch written for the reduced flow is
rewritten -- the full flow only adds the middle precedence.

---

#### 11.3.a Matcher Protocol (DESIGN 5.6, 5.10.5; ARCH 8.9)

Each matcher knows one descriptor family.  The species
pass calls `compute_query` and `distance` to bucket
atoms (11.3.c); the entry pick calls `representative`
and `distance` against per-entry fingerprints (11.3.d);
the producer (11.4) and the `makegroups` bispectrum flow
(11.3.f) both call `to_loen_input` and `parse_loen_output`
on matchers whose `needs_loen_run` is true.  The protocol
isolates Imago's Fortran side from manifest-schema
growth: a new descriptor family is a new class plus a
new `MATCHERS` registry entry.

The entry pick also needs a query for a `needs_loen_run`
matcher in its file-dictated branch (11.3.d): when the
database's preferred record for a crystalline/pre-assigned
species is a bispectrum one, the pick obtains the per-atom
descriptors through `loen_descriptors(structure, matcher,
sub_spec)` -- a thin reuse-or-run wrapper over the same
loen seam (`to_loen_input` -> run `imago.py -loen -scf no`
-> `parse_loen_output`).  It reuses a loen run already
performed for grouping (the makegroups `fort.21`, 11.3.f)
when one exists for this `(method, sub_spec)`, and
otherwise triggers one fast loen run for the pick.  Python-
side matchers (reduce) never need it -- `compute_query`
serves the pick in-process.

```
class Matcher:
    # Protocol surface; subclasses fill in everything.
    name                     = ""        # set below
    needs_loen_run           = False     # set below
    default_similarity_floor = 0.0       # set below
    active_sub_spec          = None      # bound by
                                         # argparse to
                                         # the user's
                                         # CLI sub_spec

    function compute_query(structure, sub_spec):
        # Return one fingerprint vector per atom of
        # the WHOLE structure, in site-index order.
        # The list length always equals the structure's
        # atom count; element filtering happens at
        # the call site (11.3.c) where atoms_in_scope
        # already encodes element and spatial scope.
        # Python-side matchers (reduce) compute
        # in-process.  Loen-side matchers (bispectrum) do
        # NOT implement this: their vectors come from the
        # makegroups sequential loen flow (11.3.f), read
        # off fort.21 by parse_loen_output, which produces
        # one row per potential site of the whole
        # structure.
        abstract

    function distance(vec_a, vec_b):
        # Symmetric, non-negative scalar distance in
        # this matcher's descriptor space.  Used for
        # both species bucketing (11.3.c) and the
        # manifest-entry similarity test (11.3.d).
        abstract

    function representative(members):
        # Reduce a list of member-atom fingerprint
        # vectors into one fingerprint that represents
        # the whole species (11.3.d step 2).  Each
        # subclass chooses semantics appropriate to
        # its descriptor space; the protocol pins
        # only the shape (members in, one vector out).
        abstract

    function extract_query_vector(payload):
        # Read the query vector out of a
        # FingerprintRecord payload (5.4).  Each
        # matcher knows its own field name -- DESIGN
        # 5.2 documents the per-matcher payload
        # shape (bispectrum uses `values`, reduce
        # uses `shell_code`).  Returned in whatever
        # form this matcher's distance() expects.
        abstract

    function build_payload(query_vector):
        # Inverse of extract_query_vector.  Wraps a
        # freshly-harvested vector in the payload
        # dict the matcher's records use, so the
        # producer (11.4) can attach it to a
        # FingerprintRecord and the consumer (11.3.d)
        # can read it back symmetrically.
        abstract

    function to_loen_input(sub_spec):
        # Translate the user's sub_spec into the
        # LOEN_INPUT_DATA parameter dict that
        # O_Input::readLoEnControl consumes.  Only
        # meaningful when needs_loen_run is true.
        abstract

    function parse_loen_output(path, sub_spec):
        # Read fort.21 written by a loen run; return
        # per-site fingerprint vectors in site-index
        # order, one per potential site of the whole
        # structure.  Only meaningful when
        # needs_loen_run is true.
        abstract


class ReduceMatcher extends Matcher:
    name                     = "reduce"
    needs_loen_run           = False
    default_similarity_floor = 0.05      # matches the
                                         # tolerance of
                                         # the existing
                                         # group_reduce
                                         # path

    function compute_query(structure, sub_spec):
        # Shells over a PERIODIC NEIGHBOUR LIST
        # (DESIGN 5.11), for EVERY atom in the
        # structure (not just one element).  Returned
        # in site-index order so 11.3.c can index by
        # full-structure atom index.  The species-pass
        # filter on method.element handles per-element
        # selection at the call site; computing all
        # atoms keeps the matcher contract uniform
        # across Python-side and loen-side families
        # (loen naturally writes one row per site of
        # the whole structure).
        fingerprints = [None] * (structure.num_atoms + 1)
        for atom in 1 .. structure.num_atoms:
            fingerprints[atom] = shellCode(
                structure, atom, sub_spec)
        return fingerprints


function shellCode(structure, atom, sub_spec):
    # One atom's concentric shells (DESIGN 5.11).

    # THE NEIGHBOUR LIST.  Every periodic IMAGE within
    # the cutoff is a neighbour, counted once per image
    # -- including images of the central atom itself,
    # which are ordinary neighbours in space (in an fcc
    # lattice the whole second shell of a site is images
    # of that site).  Only the atom at distance zero is
    # excluded: an atom is not its own neighbour.
    #
    # Counting IMAGES rather than cell atoms is what
    # makes the descriptor transferable, which is the
    # property 5.2 relies on when it matches a stored
    # shell code against another structure.  The
    # extended coordinates and the image -> central-atom
    # map are already built by createMinDistMatrix, so
    # no new geometry is computed here.
    neighbours = []          # (distance, central atom)
    for image in 1 .. structure.num_atoms_ext:
        distance = norm(structure.direct_xyz[atom]
                        - structure.ext_direct_xyz_list[image])
        if 0 < distance <= sub_spec.cutoff:
            neighbours.append((distance,
                structure.ext_to_central_item_map[image]))

    # THE WALK.  Build shells outward, seeding each level
    # at the closest neighbour not yet assigned and
    # sweeping the [seed, seed + thick] band into it.
    assigned       = [0] * len(neighbours)
    level_distance = [None] * (sub_spec.level + 1)
    levels         = [None] * (sub_spec.level + 1)

    for level in 1 .. sub_spec.level:
        seed = index of the unassigned neighbour with the
               smallest distance, or None if all assigned

        # EXHAUSTION.  A cutoff too small to reach the
        # requested levels leaves one with nothing to
        # seed it.  REFUSE, naming the level and the
        # cutoff: an empty shell is a value the walk did
        # not find, and inventing one would store a
        # descriptor no structure produced (5.11).
        if seed is None:
            error("reduce level " + level + " has no "
                  "neighbour to seed it within cutoff "
                  + sub_spec.cutoff)

        level_distance[level] = neighbours[seed].distance
        for i in 0 .. len(neighbours) - 1:
            d = neighbours[i].distance
            if (d >= level_distance[level] and
                    d <= level_distance[level]
                         + sub_spec.thick and
                    d <= sub_spec.cutoff):
                assigned[i] = level

    # Each shell records its seed distance and the
    # neighbours in it.  Within one structure the
    # multiset carries (element, species) -- species
    # distinguishes atoms here; the multiset STORED in
    # the database carries element symbols only, since
    # species numbering is local to a structure and
    # would not transfer (5.2).
    for level in 1 .. sub_spec.level:
        members = [(structure.atom_element_id[c],
                    structure.atom_species_id[c])
                   for (d, c) in neighbours
                   where assigned[that neighbour] == level]
        names   = [structure.atom_element_name[c] ...]
        levels[level] = ReduceShellLevel(
            level_distance[level], members, names)

    return ReduceShellCode(
        structure.atom_element_id[atom],
        structure.atom_element_name[atom],
        sub_spec.tolerance, levels)

    function distance(a, b):
        # Hamming-like comparison of two shell-code
        # vectors: count of slots that differ beyond
        # sub_spec["tolerance"].  Matches the
        # comparison group_reduce performs internally
        # so refactoring it behind this surface
        # preserves behavior exactly.
        return shell_code_distance(a, b,
            sub_spec.get("tolerance", 0.05))

    function representative(members):
        # All intra-species members of a reduce bucket
        # agree within tolerance by construction.
        # Returning the first member is correct;
        # which member never affects downstream
        # distance comparisons in the matcher's space.
        return members[0]

    function extract_query_vector(payload):
        # Reduce records carry the shell-code in the
        # `shell_code` field (DESIGN 5.2 / 5.4).
        return payload["shell_code"]

    function build_payload(shell_code):
        # Serialize the in-memory shell code into the
        # element-only, cross-structure form stored on
        # disk (DESIGN 5.2): the central atom's element
        # symbol plus one entry per level holding the
        # shell distance and the list of neighbor element
        # symbols.  The structure-local integer ids and
        # the neighbor species are dropped here -- species
        # numbering does not transfer across structures,
        # so only the transferable element symbols are
        # kept.  All symbols are lowercased.
        # shell_code.levels is 1-indexed with a None
        # placeholder at slot 0, so iterate from slot 1.
        return {"shell_code": {
            "element": lower(shell_code.element_name),
            "levels": [
                {"distance":  level.distance,
                 "neighbors": lower_each(
                     level.member_names)}
                for level in shell_code.levels[1:]]}}

    function to_loen_input(sub_spec):
        error("ReduceMatcher is Python-side; no LOEN"
            + " input is built")

    function parse_loen_output(path, sub_spec):
        error("ReduceMatcher is Python-side; no"
            + " fort.21 is parsed")


class BispecMatcher extends Matcher:
    name                     = "bispectrum"
    needs_loen_run           = True
    default_similarity_floor = 0.10      # heuristic;
                                         # overridable
                                         # per scheme
                                         # on the CLI

    # No compute_query: bispectrum vectors are not
    # produced in-process.  The makegroups sequential
    # loen flow (11.3.f) runs Imago and reads the
    # resulting fort.21 through parse_loen_output below;
    # the orchestrator, not this matcher, drives that
    # sequence.  (Element-aware mode is deferred to TODO
    # C62 / D10, where to_loen_input gains by_element.)

    function distance(a, b):
        # Euclidean distance between bispectrum
        # vectors of length twoj2 + 1.  Symmetric,
        # cheap to compute, and consistent with the
        # element-wise mean used by `representative`
        # below.
        return l2_norm(vector_subtract(a, b))

    function representative(members):
        # Element-wise arithmetic mean of the member
        # vectors.  All members share the same length
        # (twoj2 + 1) because they come from one loen
        # run under one sub_spec, so the mean is
        # well-defined slot by slot.
        n = len(members)
        return [sum(m[i] for m in members) / n
                for i in range(len(members[0]))]

    function to_loen_input(sub_spec):
        # Parameter contract per DESIGN 5.10.5.
        # Required keys: twoj1, twoj2.  Optional
        # keys carry the defaults that match the
        # currently-hardcoded LOEN_INPUT_DATA block
        # makeinput.py emits today.
        require("twoj1" in sub_spec,
            "BispecMatcher requires sub_spec[twoj1]")
        require("twoj2" in sub_spec,
            "BispecMatcher requires sub_spec[twoj2]")
        return {
            "loenCode"     : 1,
            "twoj1"        : sub_spec["twoj1"],
            "twoj2"        : sub_spec["twoj2"],
            # cutoff (Bohr) must enclose every atom's
            #   first shell or that atom gets an all-zero
            #   descriptor; max_neigh caps the per-site
            #   list and must fit that reach (DESIGN 5.10.5).
            "max_neigh"    : sub_spec.get(
                "max_neigh", 50),
            "cutoff"       : sub_spec.get(
                "cutoff", 9.0),
            "angleSqueeze" : sub_spec.get(
                "angle_squeeze", 0.85)}

    function parse_loen_output(path, sub_spec):
        # fort.21 (DESIGN 5.10.3): a HEADER line, then one
        # row per potential site of the whole structure in
        # site-index order.  Each row leads with identity
        # columns -- site#, element, species,
        # type_in_species, type_flat -- then twoj2 + 1
        # real bispectrum values, then a trailing sum the
        # matcher ignores.  Skip the header; from each data
        # row return the identity fields plus the
        # twoj2 + 1 components.  (The orchestrator,
        # 11.3.f, uses the identity fields to map a row to
        # its atom/type without a separate datSkl.map.)
        n_slots   = 2 * sub_spec["twoj2"] + 1
        data_rows = drop_header(read_text_rows(path))
        return [parse_identity_and_components(r, n_slots)
                for r in data_rows]

    function extract_query_vector(payload):
        # Bispectrum records carry the vector in the
        # `values` field (DESIGN 5.2 / 5.3 sketch).
        return payload["values"]

    function build_payload(query_vector):
        # Stored under `values` (DESIGN 5.2 / 5.4); copy
        # into a fresh list so the record never aliases a
        # vector the caller may still reuse.
        return {"values": list(query_vector)}


# Module-level registry (ARCHITECTURE 8.9).
# initial_potential_db.load() consults MATCHERS.keys()
# when enforcing per-element-database rule 9 ("method
# must be a known matcher").  Adding a new descriptor
# family is a new class plus a new entry here; no
# other code path needs to change.
MATCHERS = {
    "reduce"     : ReduceMatcher,
    "bispectrum" : BispecMatcher,
}
```

---

#### 11.3.b Per-Element Preflight (DESIGN 5.6.3)

Runs once before the species pass starts.  Loads the
augmented database for every element in the structure,
marks elements without a database for the legacy
fallback path, and -- when fingerprint matching is enabled
(the default; `-nofingerprint` turns it off) -- notes
(info-level, never fatal) any element whose database
carries no fingerprint records at all.  Such an element
still groups normally; its species simply fall through to
the default-tagged entry at the per-species pick (11.3.d
step 3).  We do not abort: the fingerprint pick is a bonus
layered on grouping that the default entry always backstops
(DESIGN 5.6.3 step 4).  (The bispectrum *grouping* path
reports its own loen-coverage condition in makegroups,
11.3.f; that is about grouping, not this pick coverage.)

```
function perElementPreflight(structure,
        fingerprinting_enabled):
    # `fingerprinting_enabled` is False under -nofingerprint.
    # Returns a mapping elem -> ElementDatabase | None; None
    # marks the legacy-fallback path that 11.3.g consumes.
    databases = {}
    elements = unique_element_symbols(structure)

    for elem in elements:
        path = ("share/atomicPDB/" + lower(elem)
                + "/s_gaussian_pot.toml")

        if not file_exists(path):
            info("augmented database not yet"
                + " populated for " + elem
                + "; using legacy pot1/coeff1 for"
                + " this element")
            databases[elem] = None    # legacy marker
            continue

        # Passing MATCHERS.keys() enables rule 9 (any
        # fingerprint method must be a registered
        # matcher).  Without it the loader skips that
        # rule -- desirable for unit tests but not
        # for a real consumer run.
        databases[elem] = load(path,
            known_methods = MATCHERS.keys())

        # Coverage note (5.6.3 step 4).  Independent of the
        # grouping scheme now (C93): the pick runs for every
        # species, so the only question is whether this
        # element has any fingerprint to match.  Suppressed
        # under -nofingerprint, where the default is the
        # deliberate choice.  Never fatal.
        if fingerprinting_enabled:
            noteCoverage(databases[elem], elem, path)

    return databases


function noteCoverage(db, elem, path):
    # Emit an info note when NO entry in `db` carries ANY
    # FingerprintRecord (of any registered matcher), so its
    # species can only take the default potential.  This does
    # not abort: the per-species pick (11.3.d step 3) falls
    # through to the default-tagged entry.
    for entry in db.potentials:
        if len(entry.fingerprints) > 0:
            return       # coverage exists; nothing to note
    info("element " + elem + " has no fingerprint records"
        + " in " + path + "; its species will use the"
        + " default potential.  To enable a fingerprint"
        + " match, add a fingerprint declaration to the"
        + " curation manifest and re-run the producer"
        + " (DESIGN 5.7).")
```

---

#### 11.3.c Species Pass (DESIGN 5.6.4)

Walks `settings.methods` in CLI order, exactly the
dispatch surface today's `assign_group` uses.  Position-
based flags carry a `name=NAME` keyword that registers
the spatial region for later `scope=NAME` references;
environment-based flags resolve their scope, request
per-atom fingerprints from the active matcher, and
bucket the in-scope atoms by descriptor distance.
Atoms outside the active scope keep whatever species ID
earlier flags produced.

With the C93 decoupling the entry pick (11.3.d) runs for
*every* species regardless of how it was grouped, so the
species pass no longer tracks an `env_species_ids` set: it
returns only the per-atom species assignment and the named
spatial regions.  The per-atom grouping descriptors stay
with the driver (11.3.g), which passes them to the pick so
the explicit-scheme regime can reuse them for its
representative.

```
function speciesPass(structure, settings, databases,
        atom_fingerprints):
    # `atom_fingerprints` is None when the user selected
    # no environment-based grouping scheme.  When non-None
    # it holds one vector per atom of the whole structure
    # (in site-index order) from the grouping matcher; the
    # bucketing step indexes into it by full-structure
    # index, and the driver later hands the same vectors
    # to the pick (11.3.d) for descriptor reuse.
    n_atoms          = len(structure.atoms)
    atom_species_id  = [1] * n_atoms
    named_regions    = {}     # name -> atom-index set

    for method in settings.methods:
        if method.op == "spatial":
            # Position-based (-target, -block).
            # Existing geometric grouping; the new
            # `name=` keyword is consumed here.
            in_region = compute_spatial_membership(
                structure, method)
            assign_new_species(atom_species_id,
                in_region)
            if method.name is not None:
                named_regions[method.name] = \
                    in_region

        elif method.op == "environment":
            # Environment-based (-reduce, -bispec).
            # Resolve scope, bucket the in-scope
            # atoms by matcher distance.  Mutual
            # exclusion (DESIGN 5.6.2) means at most
            # one environment method appears in this
            # loop.  The grouped species flow on to
            # the pick like any other -- no env-only
            # gate (C93).
            scope = resolve_scope(method.scope,
                named_regions, n_atoms)
            atoms_in_scope = \
                atoms_of_element_in_scope(structure,
                    method.element, scope)
            assign_species_by_bucketing(
                atom_species_id,
                atoms_in_scope,
                atom_fingerprints,
                method.matcher)

        elif method.op == "electronic":
            # -xanes etc. defer to the type pass
            # (11.3.e); no species-level effect.
            continue

    return (atom_species_id, named_regions)


function resolve_scope(scope_spec, named_regions,
        n_atoms):
    # `scope_spec`: None, "NAME", or "~NAME".
    #   None    -> every atom.
    #   "NAME"  -> atoms in named_regions[NAME].
    #   "~NAME" -> complement.
    if scope_spec is None:
        return set(range(n_atoms))
    if scope_spec.startswith("~"):
        name = scope_spec[1:]
        require(name in named_regions,
            "scope=~" + name + " references unknown"
            + " spatial region; declare it with"
            + " name=" + name + " on an earlier"
            + " -target or -block flag")
        return (set(range(n_atoms))
                - named_regions[name])
    require(scope_spec in named_regions,
        "scope=" + scope_spec + " references unknown"
        + " spatial region; declare it with name="
        + scope_spec + " on an earlier -target or"
        + " -block flag")
    return named_regions[scope_spec]


function assign_species_by_bucketing(atom_species_id,
        atoms_in_scope, atom_fingerprints, matcher):
    # Greedy single-pass bucketing.  Each in-scope
    # atom either joins an existing bucket whose
    # representative is within the matcher's
    # similarity floor, or starts a new bucket.
    # Matches the behavior of today's group_reduce.
    buckets = []     # list of Bucket(representative,
                     #                atom_indices)
    for atom_i in atoms_in_scope:
        vec = atom_fingerprints[atom_i]
        merged = False
        for b in buckets:
            if (matcher.distance(vec,
                    b.representative)
                <= matcher.default_similarity_floor):
                b.atom_indices.append(atom_i)
                # Refresh the representative so it
                # tracks the running set; cheap
                # enough at our atom counts.
                b.representative = \
                    matcher.representative([
                        atom_fingerprints[j]
                        for j in b.atom_indices])
                merged = True
                break
        if not merged:
            buckets.append(Bucket(
                representative = vec,
                atom_indices   = [atom_i]))

    # Assign a fresh species ID to each bucket.  Atoms
    # outside `atoms_in_scope` keep whatever species ID
    # earlier flags produced.  Mutates atom_species_id in
    # place; the caller needs no return value (the pick no
    # longer gates on which species were env-grouped, C93).
    next_id = max(atom_species_id) + 1
    for b in buckets:
        for i in b.atom_indices:
            atom_species_id[i] = next_id
        next_id += 1
```

---

#### 11.3.d Manifest-Entry Pick per Species (DESIGN 5.6.5)

For each `(element, species)` pair, chooses exactly
one `PotentialEntry` from the element's database.
Precedence: `-pot LABEL` manual override; then a single
best-effort fingerprint match (disabled by
`-nofingerprint`); then the default-tag fallback, the one
point that always succeeds (rule 7).  The match (DESIGN
5.6.5 step 2, the C93 model) fixes exactly one descriptor
family and one `sub_spec` -- the user's when they grouped
with `-reduce`, otherwise the database's `preferred` record
-- computes one query, and accepts a miss.  It never
searches across families or sub_specs, and it never aborts:
a database that lacks the chosen `(method, sub_spec)` is a
silent fall-through to the default, the database never
overruling the user.

```
function pickManifestEntry(species_atoms, element, db,
        pot_override, fingerprinting_enabled,
        building_loen_input,
        user_scheme, structure, grouping_descriptors):
    # species_atoms          -- atom indices in this
    #                           (element, species) bucket
    # db                     -- the element's ElementDatabase
    # pot_override           -- the -pot LABEL value, or None
    # fingerprinting_enabled -- False under -nofingerprint
    # building_loen_input    -- True when makeinput is building
    #                           the loen input itself (a
    #                           -loeninput run, DESIGN 5.10.2);
    #                           skips the match so the build
    #                           cannot invoke itself (below)
    # user_scheme            -- the active matcher object the
    #                           user grouped with (carries
    #                           active_sub_spec), or None.  In
    #                           makeinput this is the reduce
    #                           scheme; a -bispec run is
    #                           grouped upstream by makegroups
    #                           (11.3.f) and arrives as
    #                           pre-assigned species -> the
    #                           file-dictated branch below.
    # structure              -- for computing a query on demand
    # grouping_descriptors   -- per-atom vectors from the
    #                           grouping pass (reused in the
    #                           user-scheme regime), or None

    # Precedence 1: manual override.  KeyError is fatal;
    # -pot is a deliberate choice and a silent fallback
    # would mask the intent.
    if pot_override is not None:
        try:
            return lookup(db, pot_override)
        except KeyError:
            error("-pot " + pot_override + " not found in "
                + "share/atomicPDB/" + lower(element)
                + "/s_gaussian_pot.toml; manual override"
                + " must match an existing label")

    # -nofingerprint (and the reduced flow, 11.3.0): skip
    # the match entirely.
    if not fingerprinting_enabled:
        return default_entry(db)

    # A loen-descriptor build skips the match too (DESIGN
    # 5.6.5 step 2 / 5.10.2).  In the file-dictated regime the
    # match may run a loen descriptor computation, whose own
    # first step is a -loeninput build exactly like this one --
    # so matching here would invoke the build within itself,
    # without end.  Take the default entry: the bispectrum is
    # geometric, so the potential is irrelevant to the
    # descriptor this build feeds.
    if building_loen_input:
        return default_entry(db)

    # Precedence 2: a single best-effort fingerprint match.
    # Fix exactly one (matcher, sub_spec) and one query,
    # chosen by regime (DESIGN 5.6.5 step 2).
    if user_scheme is not None:
        # The user grouped with an environment scheme: honor
        # it.  Match that family at the user's sub_spec,
        # reusing the per-atom descriptors grouping computed.
        matcher  = user_scheme
        sub_spec = user_scheme.active_sub_spec
        per_atom = grouping_descriptors
    else:
        # File-dictated species (crystalline / pre-assigned):
        # the database decides via its preferred records --
        # bispectrum if it has a preferred bispectrum record,
        # else reduce.  One family only, no cascade.
        pref = find_preferred(db, "bispectrum")
        if pref is None:
            pref = find_preferred(db, "reduce")
        if pref is None:
            return default_entry(db)   # nothing to match
        matcher  = MATCHERS[pref.method]
        sub_spec = pref.sub_spec
        # Compute the one query this family needs: reduce
        # in-process, bispectrum via the loen seam (reuse a
        # grouping/loen run if one exists, else a fast loen
        # run for the pick; 11.3.a, 11.3.f).
        if matcher.needs_loen_run:
            per_atom = loen_descriptors(structure, matcher,
                sub_spec)
        else:
            per_atom = matcher.compute_query(structure,
                sub_spec)

    rep = matcher.representative(
        [per_atom[i] for i in species_atoms])

    # Shared match: nearest entry fingerprint at (method,
    # sub_spec), accepted only within the similarity floor.
    best_entry    = None
    best_distance = +infinity
    for entry in db.potentials:
        try:
            fp = find_fingerprint(entry, matcher.name,
                sub_spec)
        except KeyError:
            continue      # this entry has no record at the
                          # chosen (method, sub_spec); skip
        # extract_query_vector reads the matcher-specific
        # payload field (bispec `values`, reduce `shell_code`)
        # so this stays descriptor-agnostic.
        d = matcher.distance(rep,
            matcher.extract_query_vector(fp.payload))
        if d < best_distance:
            best_distance = d
            best_entry    = entry

    if (best_entry is not None
            and best_distance
                <= matcher.default_similarity_floor):
        return best_entry
    if best_entry is not None:
        # A near miss: records exist but none is close enough.
        warn("species in " + element + " best fingerprint"
            + " match " + best_entry.label + " at distance "
            + str(best_distance) + " (> floor "
            + str(matcher.default_similarity_floor)
            + "); using the default tag")
    # best_entry is None -> no comparable record at all (e.g.
    # the user ran at a sub_spec the database lacks): a silent
    # best-effort miss, the database never overruling the user.

    # Precedence 3: default tag.  Guaranteed by rule 7.
    return default_entry(db)


function find_preferred(db, method):
    # Return A FingerprintRecord flagged preferred = true for
    # `method` in this element's database, or None if the family
    # is absent from the file entirely.
    #
    # Several entries flag their own canonical record (rule 10 is
    # per entry), so there are as many hits as there are
    # harvested entries.  Any of them will do, and the first is
    # the cheapest: the caller reads only `method` and `sub_spec`
    # off the result -- never the payload -- to learn which
    # settings to compute its query with, and rule 10's file-wide
    # half guarantees every preferred record of a method names
    # the SAME sub_spec.  A None result therefore means "this
    # family is absent," never "present but unpreferred."
    for entry in db.potentials:
        for fp in entry.fingerprints:
            if fp.method == method and fp.preferred:
                return fp
    return None
```

---

#### 11.3.e Type Pass (DESIGN 5.6.6)

Types are subdivisions of a species made on electronic
grounds, not geometric grounds.  Every species starts
with one inherited type; electronic-state flags split
off new types whose potentials come from existing
machinery (the core-hole potential for `-xanes` today).
From Imago's perspective the type pass produces the
flattened per-type list emitted in 11.3.g.

```
function typePass(structure, atom_species_id,
        species_potentials, settings):
    # Start with one type per species: every atom in
    # species S becomes (S, 1) and inherits the
    # species' chosen PotentialEntry.
    n_atoms          = len(structure.atoms)
    atom_type_id     = [(s, 1)
                        for s in atom_species_id]
    type_potential   = {}    # (species, type)
                             #   -> PotentialEntry
    for s, entry in species_potentials.items():
        type_potential[(s, 1)] = entry

    # Apply electronic-state flags in CLI order.
    # Today only -xanes splits types; future flags
    # layer in the same way without touching the
    # matcher protocol or the species pass.
    for method in settings.methods:
        if method.op != "electronic":
            continue
        if method.name == "xanes":
            apply_xanes_type_split(structure,
                atom_species_id, atom_type_id,
                type_potential, method)
        else:
            error("unknown electronic-state flag: "
                + method.name)

    return atom_type_id, type_potential


function apply_xanes_type_split(structure,
        atom_species_id, atom_type_id,
        type_potential, method):
    # The XANES core-hole atom and its in-sphere
    # neighbors are split off into new types within
    # their parent species.  This function handles
    # only the species-to-type bookkeeping; the
    # potentials themselves come from the existing
    # XANES core-hole machinery, unchanged.
    affected = compute_xanes_affected_atoms(structure,
        method)
    species_to_next_type = {}    # species
                                 #   -> next type id

    for atom_i in affected.core_hole:
        s = atom_species_id[atom_i]
        t = next_type_id(species_to_next_type, s)
        atom_type_id[atom_i] = (s, t)
        type_potential[(s, t)] = \
            build_xanes_core_hole_potential(
                structure, atom_i, method)

    for atom_i in affected.in_sphere_neighbors:
        s = atom_species_id[atom_i]
        t = next_type_id(species_to_next_type, s)
        atom_type_id[atom_i] = (s, t)
        type_potential[(s, t)] = \
            build_xanes_neighbor_potential(
                structure, atom_i, method)


function next_type_id(species_to_next_type, s):
    # Type 1 is always the inherited type from
    # 11.3.d.  Each subsequent split takes the next
    # unused id within the parent species.
    current = species_to_next_type.get(s, 1)
    species_to_next_type[s] = current + 1
    return current + 1
```

---

#### 11.3.f makegroups.py: bispectrum grouping (DESIGN 5.10)

A Fortran-side descriptor can only come from a completed
Imago run, so bispectrum grouping is a *sequence* run from
*outside* makeinput by `makegroups.py` -- never by
makeinput re-invoking itself.  `makegroups` is dual-mode:
an importable `group_by_bispectrum` the producer
(`build_initial_potentials.py`) calls, plus a `__main__`
CLI for manual use.  It runs the loen flow and rewrites the
skeleton with explicit per-element species tags; makeinput
then reads those tags like any other explicit assignment.
Grouping applies only to non-crystalline (P1) systems; a
symmetry-bearing skeleton is refused up front, since
rewriting its types in P1 would drop the space group that
k-point folding depends on (DESIGN 5.10.1).

```
function group_by_bispectrum(skeleton_path, sub_spec,
        similarity_floor):
    matcher = MATCHERS["bispectrum"]()

    # 1. P1 guard.  Grouping rewrites every atom's type
    #    from its fingerprint, which only makes sense for a
    #    non-crystalline cell.  Read the skeleton and refuse
    #    unless its space group resolves to number 1 (the
    #    `space` line reads `1_a`) and its supercell is
    #    1 1 1.  Regrouping a real crystal would force it
    #    into P1 and discard the space group the
    #    Brillouin-zone k-point folding relies on, so a
    #    symmetry-bearing skeleton is rejected here rather
    #    than silently corrupted; a crystal is harvested on
    #    the witness path instead (DESIGN 5.10.1, 5.10.4).
    structure = read_skeleton(skeleton_path)
    require(structure.space_group_num == 1
            and structure.supercell == [1, 1, 1],
        skeleton_path + " is not P1 (space group "
        + structure.space_group + ", supercell "
        + str(structure.supercell) + "); bispectrum "
        + "grouping rewrites types in P1 and would drop "
        + "the space group k-point folding needs.  Group "
        + "only non-crystalline (P1, `1_a`) skeletons; "
        + "harvest a crystal on the witness path instead.")

    # 2. First makeinput: a provisional imago.dat with no
    #    grouping.  The LOEN_INPUT_DATA block carries the
    #    sub_spec via matcher.to_loen_input.  This is a
    #    -loeninput build, so the fingerprint match is skipped
    #    (building_loen_input, pickManifestEntry above) and each
    #    atom takes the default entry -- the potential is
    #    irrelevant (bispectrum is geometric), and the skip is
    #    what keeps this build from invoking itself.
    run_makeinput(skeleton_path,
        loen_params = matcher.to_loen_input(sub_spec))

    # 3. Run loen.  -scf no skips the SCF; loen needs only
    #    the structure and the LOEN block.  Produces a
    #    self-describing fort.21 (DESIGN 5.10.3).
    run_imago(flags = ["-loen", "-scf", "no"])

    # 4. Read fort.21.  Each row carries its own identity
    #    (site#, element, species, type_in_species,
    #    type_flat) and the bispectrum vector, so the
    #    row -> atom mapping is read off the file -- no
    #    separate datSkl.map lookup (DESIGN 5.10.3).
    rows = matcher.parse_loen_output("fort.21", sub_spec)

    # 5. Bucket atoms by fingerprint distance within the
    #    floor, per element, refreshing each bucket's
    #    representative as it grows (the same bucketing as
    #    11.3.c, but run here in the orchestrator rather
    #    than inside makeinput).
    species_of = bucketByFingerprint(rows, matcher,
        similarity_floor)

    # 6. Rewrite the skeleton with explicit per-element
    #    species tags -- Si1,Si2,...,O1,O2,... restarting
    #    at 1 for each element (DESIGN 5.10.4).  A
    #    round-trip test guards the numbering.
    write_skeleton_with_species(skeleton_path, species_of)
    return species_of
```

The producer then runs makeinput on the rewritten skeleton
(now explicitly typed) and proceeds to SCF and harvest.
There is no recursion to guard against: each step is an
ordinary process the orchestrator runs in order.

---

#### 11.3.g Driver (DESIGN 5.6.7)

Top-level orchestrator.  Chains preflight, species
pass, manifest-entry pick, type pass, and emit (no
bootstrap step -- bispectrum atoms arrive pre-grouped
from makegroups, 11.3.f).  The driver is
matcher-agnostic; all descriptor-family knowledge lives
in the matcher classes (11.3.a) and the `MATCHERS`
registry.

```
function emitInitialPotentials(structure, settings,
        imago_input):
    # 1. Identify the in-makeinput environment scheme
    #    the user grouped with (reduce), if any.  DESIGN
    #    5.6.2 mutual exclusion is enforced at argparse
    #    time, so at most one is active -- often none, when
    #    species are crystallographic, spatial, or
    #    pre-assigned (bispectrum, grouped upstream by
    #    makegroups, 11.3.f).  `user_scheme` is None in
    #    that file-dictated case.
    user_scheme = first_environment_matcher(
        settings.methods)

    # 2. Whether the fingerprint pick runs at all.  On by
    #    default (the C93 decoupling); off under
    #    -nofingerprint.
    fingerprinting_enabled = not settings.nofingerprint

    # 3. Per-element preflight.  Loads each element's
    #    database, emits the (info, never fatal) coverage
    #    note when fingerprinting is enabled, and marks
    #    elements without a database for the legacy fallback.
    databases = perElementPreflight(structure,
        fingerprinting_enabled)

    # 4. Compute per-atom grouping descriptors once when the
    #    user grouped with an environment scheme, so the
    #    species-pass bucketing and the pick's representative
    #    see the same vectors (the pick reuses them).  Only
    #    Python-side matchers (reduce) group here;
    #    bispectrum grouping is done ahead of makeinput by
    #    makegroups (11.3.f), so those atoms arrive typed and
    #    take the file-dictated branch in the pick.
    grouping_descriptors = None
    if user_scheme is not None:
        grouping_descriptors = \
            user_scheme.compute_query(structure,
                user_scheme.active_sub_spec)

    # 5. Species pass.  Position-based and environment-based
    #    flags compose in CLI order; output is a per-atom
    #    species ID array and the dict of named regions used
    #    in scope resolution.  No env-only set -- the pick
    #    runs for every species (C93).
    atom_species_id, named_regions = speciesPass(
        structure, settings, databases,
        grouping_descriptors)

    # 6. Manifest-entry pick per species.  Atoms in
    #    elements with no database file
    #    (databases[elem] is None) bypass the
    #    manifest machinery and emit via the legacy
    #    pot1/coeff1 path in step 8.
    species_potentials = {}
    for species in unique_species(atom_species_id):
        atoms   = atoms_of_species(species,
            atom_species_id)
        element = structure.atoms[atoms[0]].element
        if databases[element] is None:
            species_potentials[species] = \
                LegacyEntry(element)    # marker
                                        # consumed in
                                        # step 8
            continue
        species_potentials[species] = \
            pickManifestEntry(
                species_atoms        = atoms,
                element              = element,
                db                   = databases[element],
                pot_override         = settings
                                        .pot_override,
                fingerprinting_enabled =
                    fingerprinting_enabled,
                building_loen_input  =
                    (settings.loeninput is not None),
                user_scheme          = user_scheme,
                structure            = structure,
                grouping_descriptors =
                    grouping_descriptors)

    # 7. Type pass.  Inherit from the species pass
    #    and apply electronic-state flags (XANES
    #    today; future flags layer in unchanged).
    atom_type_id, type_potential = typePass(
        structure, atom_species_id,
        species_potentials, settings)

    # 8. Emit per-Imago-type blocks in today's on-
    #    the-wire format.  Imago is unaware of the
    #    manifest or the matcher; it sees only the
    #    resolved per-type numbers.
    for (species, type_id), entry in \
            sorted_type_iter(type_potential):
        element = element_of_species(species,
            atom_species_id, structure)
        if isinstance(entry, LegacyEntry):
            emitLegacyElementBlock(imago_input,
                entry.element)
        else:
            db = databases[element]
            emitElementBlock(imago_input, db, entry)


function emitElementBlock(out, db, entry):
    # Order matches today's on-the-wire Imago input
    # format.  Field names below are TOML-side; the
    # Imago input writer keeps its existing tags.
    write_pot_block(out,
        nuclear_z       = db.nuclear_z,
        nuclear_alpha   = db.nuclear_alpha,
        covalent_radius = db.covalent_radius,
        num_gaussians   = entry.num_gaussians,
        alpha_min       = entry.alpha_min,
        alpha_max       = entry.alpha_max)
    write_coeff_block(out,
        coefficients = entry.coefficients,
        alphas       = entry.alphas)


function first_environment_matcher(methods):
    # DESIGN 5.6.2: at most one environment-based
    # scheme per run; argparse rejects multiples.
    # The matcher object on each method record was
    # built at parse time with its active_sub_spec
    # already bound from the CLI.
    for m in methods:
        if m.op == "environment":
            return m.matcher
    return None
```

---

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

### 11.5 Validation Harness (DESIGN 5.8)

Compares iteration counts under "isolated" vs
"default_solid" across a benchmark set, computes the
mean reduction, and gates PASS/FAIL on the >=20%
threshold from VISION Principle 7.

```
function benchInitialPotential(benchmark_path):
    manifest = load_benchmark(benchmark_path)

    # Held-out sanity check
    curated_ids = curation_reference_ids()
    held_out = [t for t in manifest.tests
                if t.reference_id not in curated_ids]
    require(len(held_out) >= 1,
        "benchmark has no held-out systems"
        + " (would only measure training set)")

    results = []
    for test in manifest.tests:
        iter_iso = run_imago(
            test, label="isolated").iterations
        iter_def = run_imago(
            test, label="default_solid").iterations
        pct = ((iter_iso - iter_def)
               / iter_iso * 100.0)
        results.append({
            "test_id"       : test.id,
            "reference_id"  : test.reference_id,
            "iter_isolated" : iter_iso,
            "iter_default"  : iter_def,
            "pct_reduction" : pct,
            "held_out"      : (test in held_out)})

    mean_pct = mean(r["pct_reduction"]
        for r in results)
    held_out_mean_pct = mean(r["pct_reduction"]
        for r in results if r["held_out"])

    verdict = "PASS" if mean_pct >= 20.0 else "FAIL"

    write_report(
        "share/curation/bench_report.md",
        per_system        = results,
        mean_pct          = mean_pct,
        held_out_mean_pct = held_out_mean_pct,
        verdict           = verdict)

    exit(0 if verdict == "PASS" else 1)
```

### 11.6 Manifest authoring (DESIGN 5.7)

The *write* side of the schema library
(`curation_manifest.py`); `load_manifest_v2` (11.4) is the
*read* side.  `cod_fish` prints a complete manifest (or, with
`--sketch-only`, bare `[[reference_solid]]` stubs), the curator
collects them, and `expand_manifest` completes a sketch into a
manifest the writer serializes.  The writer emits human-readable
TOML -- shortest round-trippable floats, inline `sub_spec`
tables in their authored order, and every optional customization
field only when it is set.

**The round-trip is the writer's contract**: whatever
`load_manifest_v2` reads, `format_manifest` must write back, or a
curator's setting silently disappears on the next authoring pass
(DESIGN 5.7).  This is why the two *shared* blocks are emitted
whenever they are non-empty, and why the reader's four top-level
concerns -- `schema_version`, `[characterization]`, `[defaults]`,
`[harvest]` -- all have a writing counterpart below.

Two things the writer deliberately does NOT emit:

- **A run setting a solid did not name.**  A solid carries a run
  setting only to *override* `[defaults]`; an unset one is
  `None` and is left out, so the file stays sparse and the
  inheritance is visible rather than copied onto every solid.
- **The `preferred` flag, anywhere.**  Preference is
  *structural*, recovered from the block a fingerprint
  declaration lands in: `true` for a `[characterization]`
  record, `false` for a per-entry one (DESIGN 5.7, rule 11).
  Writing it as a key would let it contradict its own position.

```
function format_manifest(manifest):
    lines = ["schema_version = " + manifest.schema_version]

    # The database-wide preferred recipe: one sub_spec per method,
    # applied to every harvested environment (rule 11).  Each
    # method is its own sub-table; no preferred key is written.
    if manifest.characterization:
        emit "[characterization]"
        for fp in manifest.characterization:
            emit "[[characterization.fingerprint]]"
            emit method, sub_spec (inline table)

    # The shared RUN settings, inherited by every solid that does
    # not override them.  Emitted in RUN_SETTING_KEYS order (not
    # dict order) so the file is stable across authoring tools.
    if manifest.defaults:
        emit "[defaults]"
        for key in RUN_SETTING_KEYS:
            if key in manifest.defaults:
                emit key = manifest.defaults[key]

    # The shared HARVEST settings -- how finished runs are read
    # BACK, as opposed to how they are run (DESIGN 5.7).  Emitted
    # on the same when-non-empty rule as [defaults]: silent when
    # the manifest leans on the built-in default, faithful when a
    # curator wrote one down.  Omitting this block would drop an
    # authored kpoint_convergence_threshold on every rewrite.
    if manifest.harvest:
        emit "[harvest]"
        # The scalar settings first; the kpoint_climb sub-table is a
        #   dict, emitted as its own [harvest.kpoint_climb] block.
        for key in HARVEST_SETTING_KEYS:
            if key == "kpoint_climb":
                continue
            if key in manifest.harvest:
                emit key = manifest.harvest[key]
        climb = manifest.harvest.get("kpoint_climb", {})
        if climb:
            emit "[harvest.kpoint_climb]"
            for knob in KPOINT_CLIMB_KEYS:
                if knob in climb:
                    emit knob = climb[knob]

    for solid in manifest.reference_solids:
        emit "[[reference_solid]]"
        emit reference_id, system_type
        # Exactly one structure source is set (rule 4).
        if solid.cod_id is not None:
            emit cod_id, cod_revision
        else:
            emit structure_path
        # A table's scalars (and the inline kpoint_spec) precede
        # its sub-tables, as TOML requires.  Each run setting is
        # emitted ONLY as an override of [defaults].
        for key in RUN_SETTING_KEYS:
            if getattr(solid, key) is not None:
                emit key = getattr(solid, key)
        if solid.source_description is not None:
            emit source_description

        for entry in solid.entries:
            emit "[[reference_solid.entry]]"
            # Every customization field is optional (DESIGN 5.2.2):
            # emit each only when set, and `default` only when
            # true, since an absent flag reads as false.
            if entry.element     is not None: emit element
            if entry.atom_site   is not None: emit atom_site
            if entry.default:                 emit default
            if entry.description is not None: emit description
            if entry.label       is not None: emit label

            # A per-entry fingerprint is a RARE override: an extra,
            # NON-preferred sub_spec harvested for this environment
            # alongside the database-wide preferred recipe above.
            for fp in entry.fingerprints:
                emit "[[reference_solid.entry.fingerprint]]"
                emit method, sub_spec (inline table)

    return join(lines, "\n") + "\n"   # floats via shortest repr

function write_manifest(manifest, path):
    write_file(path, format_manifest(manifest))
```

The four run-setting values an authoring tool writes into a
fresh `[defaults]` block live here, in the schema library, so
that `cod_fish` and `expand_manifest` cannot drift apart.  Note
what these are NOT: the loader requires every run setting to
resolve from the solid or from `[defaults]` (11.4, rule 2), so
none of them is a resolve-time fallback.  They are the answer to
"what should a newly authored manifest say?", and a manifest
that says something else is honoured as written.

```
# The full basis.  These are reference-quality potentials that
#   every later calculation starts from, so the producer pays
#   for the larger basis once rather than have every consumer
#   inherit a minimal-basis starting guess.
DEFAULT_BASIS = "fb"

# The Wigner interpolation functional -- Imago's own default,
#   and a predictor sub-model selector, so a database built on
#   anything else cannot inform a run built on this.
DEFAULT_FUNCTIONAL = "wigner"

# Linear tetrahedral Brillouin-zone integration, with the
#   Bloechl correction (DESIGN 5.7, 1.6).  The default because
#   the producer must choose an integration scheme BEFORE it
#   knows whether the solid is a metal -- that is what the
#   k-point ladder discovers, often several rungs up -- and this
#   is the choice that is safe under both answers.  In a metal
#   the tetrahedron method varies the occupied volume
#   continuously as the mesh refines, where unsmeared Gaussian
#   integration moves whole states across the Fermi level and
#   rattles the energy by amounts that do not shrink with the
#   mesh spacing.  In a gapped system it costs nothing at all:
#   every tetrahedron is wholly occupied or wholly empty, the
#   Bloechl weights reduce to a quarter per corner, and the
#   result is the Gaussian answer exactly (measured on
#   si_fd-3m_227_2001 at mesh 6-6-6).
#
# This default is the GROUND STATE's.  A core-level
#   spectroscopy run names "gaussian" and gets it, because the
#   core-hole correction is not written against the tetrahedral
#   occupation array (DESIGN 5.7).
DEFAULT_KPOINT_INTEGRATION = "linear-tetrahedral"

# The SCF self-consistency threshold.  Distinct from the k-point
#   flatness tolerance in 11.4: this one governs a SINGLE run's
#   iteration to its own fixed point, and it IS part of the
#   cache key.
DEFAULT_SCF_THRESHOLD = 1.0e-6

function default_run_settings():
    # kpoint_spec is EMPTY on purpose: the producer predicts a
    #   starting density and verifies it by climbing the ladder,
    #   so a pinned density would only override
    #   predict-then-verify.  cell is emitted even though it is
    #   exempt from rule 2 -- an authoring tool writing a fresh
    #   file should say what it chose rather than leave a reader
    #   to know the built-in.
    return { "basis"              : DEFAULT_BASIS,
             "functional"         : DEFAULT_FUNCTIONAL,
             "kpoint_integration" : DEFAULT_KPOINT_INTEGRATION,
             "kpoint_spec"        : {},
             "scf_threshold"      : DEFAULT_SCF_THRESHOLD,
             "cell"               : DEFAULT_CELL }
```

`cod_fish` writes the common COD case straight through this
emitter: it pairs the shared-library `default_characterization()`
and `default_run_settings()` with one sparse solid per pinned
structure, so `cod_fish pin <ids> > manifest.toml` is the whole
authoring step.  Neither authoring tool populates `harvest`, so
neither emits a `[harvest]` block -- the harvest setting has a
built-in default and the resolved value is recorded on every
guidance entry (DESIGN 5.7), so leaving it unwritten loses
nothing.  A curator who wants the tolerance visible and editable
adds the block by hand, and the writer above preserves it.

`expand_manifest.py` -- the sketch-to-manifest authoring tool --
has two modes.  Both hoist the shared settings into `[defaults]`
ONCE and leave each solid sparse, rather than stamping five
settings onto every solid; the two helpers below are what make
that split explicit.

```
function shared_defaults(basis, functional,
                         kpoint_integration, scf_threshold):
    # The top-level [defaults] run settings, emitted once.
    # kpoint_spec is left EMPTY: the producer predicts a starting
    # density and verifies it by a convergence sweep, so pinning a
    # density here would only override predict-then-verify.
    # system_type is NOT among these -- it is an intrinsic property
    # of a structure, named per solid, never a shared run setting.
    return { "basis"              : basis,
             "functional"         : functional,
             "kpoint_integration" : kpoint_integration,
             "kpoint_spec"        : {},
             "scf_threshold"      : scf_threshold }

function sparse_solid(source, system_type, entries = []):
    # Copy the sketch stub's identity and structure source, resolve
    # its system_type, and leave EVERY run setting unset (None) so
    # it inherits [defaults].  The source_description cod_fish read
    # from the CIF rides along, so the harvest can compose each
    # environment's auto-description from it.
    return ReferenceSolid(
        reference_id       = source.reference_id,
        system_type        = system_type,
        cod_id             = source.cod_id,
        cod_revision       = source.cod_revision,
        structure_path     = source.structure_path,
        source_description = source.source_description,
        entries            = copy(entries))
        # basis / functional / kpoint_integration / kpoint_spec /
        #   scf_threshold all stay None -> inherited.

function build_mechanical(sources, **shared):
    # Carry every sketched structure through as a sparse solid,
    # leaving the customizations empty.  The CLI appends a
    # commented fill-in template.  The result is structurally
    # valid and loadable -- the recipe block is present and every
    # run setting resolves from [defaults] (rule 2) -- it simply
    # harvests every environment with auto-composed descriptions
    # until customizations are added by hand.
    solids = [sparse_solid(s, s.system_type or system_type_default)
              for s in sources]
    return CurationManifest(schema_version = 2,
        characterization = default_characterization(),
        defaults         = shared_defaults(**shared),
        reference_solids = solids)

function build_interactive(sources, ask, **shared):
    # Walk the curator through completing each structure.
    # ask(prompt, default) returns the reply or the default;
    # injecting it (rather than calling input) keeps the flow
    # testable with scripted answers.
    confirm the shared defaults once via ask
    default_elements = empty_set     # elements already given a
                                     #   default entry (rule 7)
    solids = []
    for source in sources:
        announce the structure (a printed header, not a prompt)
        system_type = ask(..., source.system_type or default)
        entries = []
        # The FIRST "add an entry?" defaults to yes; once one is
        # added, "add another" defaults to no, so pressing Enter
        # ends this structure rather than looping forever.
        while ask_yes_no("add an entry?", default = (entries == [])):
            # Default the element to the structure's composition
            # (the next not-yet-entered element, so a one-element
            # solid auto-fills) and the description to the
            # CIF-derived hint -- both from cod_fish.
            element, atom_site, description,
                label  <- ask(...)        # blank label -> None
            # Default to yes only until this element has its one
            # default entry, so accepting the defaults yields
            # exactly one default per element (rule 7).
            is_default = ask_yes_no("  default for this element?",
                default = element not in default_elements)
            if is_default: default_elements.add(element)
            # NO per-entry fingerprints are authored here: the
            # preferred recipe is the database-wide
            # [characterization] block, set once below, and a
            # per-entry declaration is a rare hand-edit override.
            entries.append(ReferenceEntry(element, atom_site,
                is_default, description, label, fingerprints = []))
        solids.append(sparse_solid(source, system_type, entries))
    return CurationManifest(schema_version = 2,
        characterization = default_characterization(),
        defaults         = shared_defaults(**shared),
        reference_solids = solids)
```

### 11.7 Keeping the CIFs `cod_fish pin` already fetched (DESIGN 5.7)

`pin` downloads every chosen structure's CIF and keeps none of
them.  It fetches each one to read four things -- the revision,
the derived `reference_id`, the composition hint and the
`source_description` -- and then lets the bytes go.  A curator
who wants the CIF files themselves has to fetch each one a
second time through `cod_fish get`, having already paid for the
download.  `--save-cif` writes out what is already in hand.

**Seam inventory.**  This attaches to a running program, so
every quantity it touches is named here before any of it is
written.

- **CIF bytes** come from `fetch_cif(cod_id)` in `pin`'s loop,
  once per chosen row.  They are held in a loop local that dies
  each iteration, which is the quantity this change preserves.
- **`revision`** comes from `cif_revision(bytes)` in the same
  iteration, and is held on the pinned record.
- **`reference_id`** comes from `_auto_reference_id(bytes)`, same
  iteration, held on the pinned record as the *base* name only.
- **The final solid name** comes from `_named_pins(pinned)`, and
  is held by the two manifest emitters rather than by `pin`.  It
  cannot exist until every row has been pinned.
- **The output directory** comes from the new CLI option and is
  read in `_run_pin`, at write time.

**The one fact that decides the structure.**  The name a
structure carries in the manifest is NOT `entry.reference_id`.
It is the name `_named_pins` assigns, which appends a counter
when two pinned structures reduce to the same base -- two
polymorphs from the same paper in the same space group do
exactly that.  So `_named_pins` cannot know its answer until
every row is pinned, and a file named inside `pin`'s own loop
would use the base name instead.  Two such structures would
then write the same path: one CIF silently overwriting the
other, and the surviving file matching only one of the two
`[[reference_solid]]` blocks that claim it.  A curator would
find a manifest naming a structure whose CIF held a different
one.

That rules out writing from inside the fetch loop.  The bytes
must survive until the names are settled, so `pin` carries them
on the record it already returns, and the write happens where
`_named_pins` is already being walked.  Holding them costs
nothing at this scale: `pin` is for a handful of chosen rows,
not a search result set, and that is a property of the verb
rather than a limit being imposed here.

```
function pin(tokens, session_rows):
    # UNCHANGED except for the added "cif" field.  Every other
    # consumer reads the record by key, so carrying one more
    # key is invisible to them.
    pinned = []
    for cod_id in resolve_ids(tokens, session_rows):
        data = fetch_cif(cod_id)
        pinned.append({
            "id"           : cod_id,
            "revision"     : cif_revision(data),
            "reference_id" : auto_reference_id(data),
            "elements"     : composition(data),
            "description"  : source_description(data),
            "cif"          : data })       # the bytes, kept
    return pinned

function save_pinned_cifs(pinned, directory):
    # Walk the SAME iterator the emitters walk, so a file's name
    # and its [[reference_solid]] name come from one place and
    # cannot disagree.  Returns the paths written, for the report.
    make_directory(directory, ok_if_exists = True)
    written = []
    for (name, entry) in named_pins(pinned):
        path = join(directory, name + ".cif")
        write_bytes(path, entry["cif"])
        written.append(path)
    return written

function run_pin(args):
    pinned = pin(args.targets, load_session())
    # The manifest goes to standard output, so the CIF report
    # must NOT: a redirected `pin > manifest.toml` would
    # otherwise take the report into the manifest.  It goes to
    # standard error, which stays on the terminal.
    if args.save_cif is not None:
        for path in save_pinned_cifs(pinned, args.save_cif):
            print_err("Wrote " + path)
    if args.sketch_only: print(manifest_fragment(pinned))
    else:                print(complete_manifest(pinned))
```

**Why the option takes an optional directory.**  `pin` writes
one file per chosen row, so it needs a place rather than a
path -- `get`'s `-o` names a single output and does not
generalize.  Bare `--save-cif` writes into the current
directory, which is where `pin > manifest.toml` puts the
manifest, so the common case needs no argument.  A named
directory is created when absent, because requiring the curator
to `mkdir` first would fail a pin AFTER its downloads.

**What is deliberately not done.**  An existing file of the same
name is overwritten rather than refused.  Re-pinning the same
rows is the ordinary way to refresh a manifest whose revisions
have moved, and a refusal would make the second pin fail
halfway with some files written.  The report names every path
written, so an overwrite is visible rather than silent.

