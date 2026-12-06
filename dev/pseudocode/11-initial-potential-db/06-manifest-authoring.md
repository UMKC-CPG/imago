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

**A sketch that is refused.** The sketch is written or edited by
hand, so a fault in it is an ordinary event and not a failure of
the program. The command line reports it as one line and stops
(added 2026-12-06; before this the reader's refusal reached the
person as a Python traceback).

```
function main(argv):
    ...
    try:
        read the sketch; build the manifest; write it
    except ValueError or OSError as refusal:
        # ValueError is what the shared manifest reader raises for
        #   every rule it checks, with the file and the rule named;
        #   OSError covers a sketch or an output that cannot be
        #   opened.
        print "expand_manifest: <refusal>" to standard error
        return 1
    return 0
```

Nothing is written to the output when the sketch is refused:
the refusal comes from reading, which is finished before the
output is opened.

