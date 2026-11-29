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

