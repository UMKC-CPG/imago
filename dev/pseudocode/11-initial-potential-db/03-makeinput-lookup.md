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

