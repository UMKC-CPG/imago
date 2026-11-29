### 5.6 Selection Algorithm

The Phase-2 selection algorithm unifies *species grouping*
and *manifest-entry pick* under one CLI: each
environment-based grouping flag drives both, with the
same parameters.  Position-based flags assign groupings
spatially; the manifest pick for those atoms falls
through to a manual `-pot LABEL` override or to the
default-tagged entry.  Types inherit potentials from
their parent species and are perturbed only by
electronic-state flags (XANES today).

#### 5.6.1 CLI surface

```
-pot LABEL   scope=SPEC (optional)
             scope=~SPEC (optional)
                        Manual override for the augmented
                        potential database.  Apply the
                        entry named LABEL to the atoms
                        selected by SPEC.  Without scope=,
                        LABEL applies across the whole
                        structure (the global form).  SPEC
                        is an element (scope=si -> all
                        silicon) or a species (scope=si1
                        -> species si1 only); scope=~SPEC
                        excludes that element or species.
                        Repeatable: different scopes may
                        carry different labels.  Optional.
                        See precedence in 5.6.3.

-nofingerprint          Disable the environment fingerprint
                        pick.  Force every species to its
                        default-tagged (isolated-atom) entry,
                        skipping the fingerprint match in
                        5.6.5.  A manual `-pot` override still
                        applies.  This is the opt-out for a
                        run that wants the plain isolated-atom
                        potential regardless of what
                        fingerprints the database carries --
                        the way `-reduce` ran before Phase 2.
                        Optional; the default is fingerprint
                        matching ON whenever the database
                        carries comparable records.

-target name=NAME ...   Position-based species/type
-block  name=NAME ...   grouping.  Existing flag
                        families gain a `name=NAME`
                        keyword (NAME matches
                        `[A-Za-z0-9_-]+` and is unique
                        across all spatial flags in
                        the run).  The name is the
                        handle environment-based
                        flags refer to via `scope=`.

-reduce ...  scope=NAME (optional)
             scope=~NAME (optional)
-bispec ...  scope=NAME (optional)
             scope=~NAME (optional)
                        Environment-based species
                        grouping AND manifest-entry
                        pick.  The same parameters
                        drive both: shell-code
                        comparison for `-reduce`,
                        bispectrum-vector comparison
                        for `-bispec`.  Optional
                        `scope=NAME` restricts the
                        scheme to atoms inside the
                        named spatial region;
                        `scope=~NAME` restricts to
                        atoms outside.  Without
                        `scope=`, the scheme applies
                        to the whole structure.

-xanes ...              Electronic-state flag.
                        Creates new types within
                        affected species (the
                        core-hole atom and its
                        in-sphere neighbors).
                        Unchanged from current
                        behavior; layered on top of
                        the species pass.
```

A note on `scope=`: the keyword is deliberately reused
across two option families, but its argument differs by
the pipeline stage the option acts in.  For the *grouping*
ops (`-reduce`, `-bispec`) `scope=` names a spatial region
declared by a `-target`/`-block name=NAME` (5.6.4) -- it
selects *which atoms to group*.  For the *assignment* op
(`-pot`) `scope=` names an already-resolved element or
species -- it selects *which assigned atoms receive the
label*.  Grouping precedes assignment, so by the time
`-pot` runs every atom already has an `(element, species)`,
which is exactly what its `scope=` refers to.  A future
relaxation may let `-pot scope=` also accept a named
spatial region for symmetry with the grouping ops; until a
concrete need appears it is element/species only (TODO).

**Retirement of legacy potential/basis substitution.**
The historical `-subpot` / `-subbasis` options substituted
an alternate *numbered* legacy file (`pot<N>` / `coeff<N>`,
`contract<N>.dat`) for a targeted element or species.  The
potential half is being removed: an audit of the installed
database (all 103 element directories) found only `pot1` /
`coeff1` present -- no element ever shipped a `pot2` or
higher, so `-subpot` had nothing to substitute and was
never exercised in practice.  Its capability is fully
subsumed by the augmented database plus the now-scoped
`-pot`: an alternate potential is a *labeled entry* the
curator harvests (5.7), selected per element or species by
`-pot LABEL scope=SPEC` rather than by a magic file index.
The basis half (`-subbasis`) follows the same trajectory
once the basis-set database gains an augmented, labeled
form analogous to the potential database; the two
deprecate together, preserving their long-standing
symmetry.

#### 5.6.2 Mutual exclusion

`-reduce` and `-bispec` are mutually exclusive: at most
one environment-based scheme per run, regardless of
scoping.  Both present is a hard error at CLI parse
time.  (A future relaxation may permit disjoint scopes
to host different environment schemes; for now the rule
is global.)

Multiple `-target` and `-block` flags compose freely
in their existing order-dependent way, with `name=` as
a new but additive field.  Multiple environment-scheme
flags of the same type are also disallowed: at most one
`-reduce` *or* one `-bispec`.  Multiple invocations
would compete for the same species partition.

#### 5.6.3 Per-element preflight

Before the per-atom work, for each unique element symbol
in the parsed structure:

1. Construct the path
   `share/atomicPDB/<elem>/s_gaussian_pot.toml`.
2. If the file exists, call
   `initial_potential_db.load(path)`.  On any validation
   error, abort with a message naming the file and the
   failing rule.
3. If the file does not exist, fall back to the legacy
   `pot1` / `coeff1` reader path for this element.
   Emit an info-level message that the augmented
   database is not yet populated for this element.  The
   element's atoms will participate in species grouping
   normally but cannot match any fingerprint scheme;
   they receive the legacy isolated-atom potential.
4. **Coverage note** (whenever fingerprint matching is
   enabled -- the default; `-nofingerprint` turns it off).
   Check whether the loaded database carries at least one
   fingerprint record for *any* registered matcher.  If none
   does, do **not** abort: emit an info-level message naming
   the element, and let its atoms fall through to the
   default-tagged entry (the isolated-atom potential) at the
   per-species pick (5.6.5 step 3).  The fingerprint pick is
   *decoupled* from how species are grouped (5.6.4, 5.6.5):
   it runs for every species regardless of the grouping
   scheme, but it is still a bonus layered on top of grouping
   that the default entry always backstops, so an element
   with no stored fingerprints simply takes the default
   potential -- exactly as a run did before Phase 2.  Aborting
   here would be wrong: it would break an otherwise-valid run
   merely because the database is not yet populated for that
   element, which is the *current* state of every shipped
   element (none carries fingerprint records yet -- see the
   producer side-quest in TODO C91), and which is never the
   user's error.  The info note keeps the fall-through visible
   -- a user who expected a fingerprint match is told why
   every species received the same default potential -- without
   making it fatal.  The note is suppressed under
   `-nofingerprint`, where the default is the deliberate
   choice.  (The bispectrum *grouping* path still reports its
   own loen-coverage condition inside `makegroups.py` (5.10);
   that is a separate report about grouping, not about this
   potential-pick coverage.)

#### 5.6.4 Species pass

Walk `settings.methods` in CLI order (same dispatch as
today's `assign_group`).  For each flag whose `op` is
`"species"`:

- **Position-based** (`-target name=N`, `-block name=N`).
  Apply spatial grouping as today: atoms passing the
  spatial test receive new species IDs; atoms outside
  keep their current assignment.  The named region is
  remembered for any subsequent environment-scheme
  scope reference.
- **Environment-based, reduce only** (`-reduce
  scope=N`).  Determine the atom set:
    - No `scope=`: all atoms of the active element.
    - `scope=N`: only atoms inside the spatial region
      named `N`.
    - `scope=~N`: only atoms outside the named region.
  Compute the per-atom reduce fingerprints over that set
  in-Python, then bucket atoms whose vectors agree within
  tolerance into species (the matcher's `distance` and
  `default_similarity_floor`, ARCHITECTURE 8.9).  Atoms
  outside the scope keep whatever assignment earlier flags
  produced.

  **Bispectrum is not grouped here.**  A Fortran-side
  descriptor can only come from a completed Imago run, so
  bispectrum grouping happens *before* makeinput, in
  `makegroups.py` (5.10): it runs the loen sequence and
  rewrites the skeleton with explicit per-element species
  tags.  By the time this species pass runs, those atoms
  already carry their bispectrum-derived species (read from
  the skeleton, structure_control `use_file_species=True`),
  so makeinput does nothing special for them -- it is a
  plain input-writer.

After the species pass, every atom has a final
`atom_species_id[atom]`.

**Grouping and the potential pick are independent.**  The
species pass decides only *how atoms are partitioned* into
species.  Which database entry each species then receives is a
separate step (5.6.5) that runs for *every* species, no matter
how it was grouped -- crystallographic default, position-based
(`-target`/`-block`), or environment-based (`-reduce`,
`-bispec`).  In particular, the per-atom reduce descriptors
computed here for *bucketing* are not the only road to a
fingerprint match: a crystallographically grouped species,
which the species pass never touched with a matcher, is still
eligible for the fingerprint pick, because 5.6.5 computes
whatever query descriptor it needs at pick time from the
species' own atoms.  Phase 2's first cut wired the pick to the
reduce grouping's descriptors and so matched only when
`-reduce` was active; C93 decoupled the two, making the pick
the default for any grouping (with `-nofingerprint` the
opt-out).

**Where the representative comes from depends on the system.**
The order of operations is always the same -- *group first,
then summarize each group into one representative, then match
the representative against the database* (5.6.5 step 2) -- but
what performs the grouping differs by system, and that decides
whether the representative is fresh work or reused:

- *Crystalline or position-grouped systems.*  Crystallography
  (or a `-target`/`-block` flag) defines the species without
  any environment matcher.  No per-atom environment descriptor
  was computed during grouping, so the pick computes a fresh
  representative for each species from its member atoms -- one
  query per matcher family it tries.

- *Amorphous and other non-crystalline systems.*  There is no
  symmetry to define the species, so an environment scheme
  (`-reduce` or `-bispec`) must run *first*, precisely to do
  the grouping.  Only after that grouping exists can a
  representative be formed for each group.  The per-atom
  descriptors the scheme computed for bucketing are exactly
  what that representative is built from, so for the family
  that did the grouping the descriptors are computed once and
  reused -- the grouping pass and the database match share one
  descriptor computation rather than repeating it.  When the
  user invoked the scheme explicitly, that choice is *honored*:
  the user's `sub_spec` drives both the grouping and the match,
  and if the database happens to carry no fingerprint at that
  `sub_spec` the species simply misses and takes the default
  entry (5.6.5 step 3).  This is best-effort, never an error --
  the database does not overrule the user's choice, and a user
  who deviates from the curation convention (5.7) accepts that
  the stored fingerprints may not match.  In normal use the
  user runs at the convention `sub_spec`, so the reuse is exact
  and matches are dense.

Which descriptor family the match uses depends on the regime,
and the bispectrum-then-reduce priority applies only to the
file-dictated case -- it never overrules an explicit user
choice:

- *User chose a scheme* (`-reduce` or `-bispec`).  The match
  uses *that* family at the user's `sub_spec`; the other family
  is never run behind the user's back.  So `-reduce` on an
  amorphous model matches against reduce fingerprints only,
  even when the database also carries bispectrum ones.

- *Species are file-dictated* (crystalline or pre-assigned, no
  environment flag).  The consumer has no user `sub_spec`, so
  the *database* decides: it reads the `preferred` record per
  family (the 5.7 convention -- one preferred `sub_spec` per
  family, uniform database-wide) and uses bispectrum when the
  database carries a preferred bispectrum record, otherwise
  reduce.  Exactly one family, one `sub_spec`, one query -- the
  match is a simple best-effort lookup, never a search across
  multiple sub_specs or a per-element tuning exercise.

#### 5.6.5 Manifest-entry pick per species

For each `(element, species)` pair appearing in the
final assignment, pick exactly one `PotentialEntry`
from that element's database.  The pick runs for *every*
species, independent of how the species was grouped
(5.6.4) -- the C93 decoupling, so a crystallographically
grouped species is as eligible for a fingerprint match as
a `-reduce`-grouped one.  Precedence, top to bottom:

1. **`-pot` (manual override).**  Each `-pot LABEL`
   applies its label to the species in its `scope=`
   (an unscoped `-pot LABEL` applies to every species in
   every element; a `scope=SPEC` form applies only to the
   named element or species).  When several `-pot` flags
   are given, a more specific scope wins over a broader one
   for the species they share (species beats element beats
   global); two equally-specific scopes naming the same
   species are a hard error at parse time.  `KeyError` for
   any in-scope element that lacks the label is fatal --
   `-pot` is a deliberate override and a silent fallback
   would mask user intent.
2. **Fingerprint match** (enabled by default; disabled for
   the whole run by `-nofingerprint`, and skipped for a
   loen-descriptor build -- both send every species straight to
   step 3, the loen-build case for the reason below).  Match is
   a single best-effort lookup,
   not a search: it picks exactly one descriptor family and one
   `sub_spec`, computes one query, and accepts a miss.  Which
   family and `sub_spec` are used depends on the regime (5.6.4):

   - **User chose a scheme** (`-reduce` or `-bispec`).  Match
     uses *that* family at the user's `sub_spec`.  The per-atom
     descriptors already computed for grouping are reused for
     the representative.  The database is not allowed to
     overrule the choice: if it carries no fingerprint at that
     `(method, sub_spec)`, the species misses and falls to step
     3 -- silently, since a deviation from the convention (5.7)
     is the user's call, not an error.

   - **Species are file-dictated** (crystalline or
     pre-assigned).  There is no user `sub_spec`, so the
     database decides: read the `preferred` record per family
     (the 5.7 convention -- one preferred `sub_spec` per family,
     uniform database-wide), and use bispectrum when the
     element's database carries a preferred bispectrum record,
     otherwise reduce.  Compute that one query -- the bispectrum
     query Fortran-side via the loen path (fast), the reduce
     query in-process from geometry.  No loen run is triggered
     for an element whose database carries no preferred
     bispectrum record.

   A **loen-descriptor build skips this match entirely.**
   makeinput builds the loen input itself -- the provisional
   `imago.dat` a loen run reads to compute a bispectrum
   descriptor (5.10.2) -- by running makeinput with `-loeninput`.
   That build must not perform the match: in the file-dictated
   regime the match may need a bispectrum descriptor, which is
   computed by a loen run, whose own first step is exactly this
   build.  A match here would therefore invoke the build within
   itself, without end.  So a `-loeninput` build always takes the
   default-tagged entry (step 3).  This is not a compromise --
   the bispectrum is geometric, so the potential the loen run
   sees is irrelevant to the descriptor it produces (5.10.2) --
   and it closes the one path by which potential resolution could
   reach back into itself.  This skip is the third condition that
   sends a species to step 3, beside `-nofingerprint` and a
   `-pot` override.

   In both regimes, once the family and `sub_spec` are fixed:
   ask the matcher to summarize the species' atoms into one
   representative fingerprint via its `representative` method
   (8.9); among the element's entries carrying a comparable
   `(method, sub_spec)` fingerprint, pick the one minimizing
   `distance(representative, entry_fingerprint)`; accept it
   only if that distance is within the matcher's
   `default_similarity_floor`, otherwise warn (naming the
   species and the best-but-rejected entry) and fall to step 3.
   The matcher chooses representative semantics appropriate to
   its descriptor space: `BispecMatcher.representative` returns
   the element-wise mean of the member vectors, `ReduceMatcher`
   returns the first member's shell-code (symmetry-equivalent
   or reduce-grouped atoms carry identical shell-codes by
   construction, so any member is exact); future matchers may
   use a medoid or another scheme -- the protocol does not pin
   the choice.

   Each matcher carries a heuristic default for its similarity
   floor; the concrete numbers (e.g., 0.05 for `ReduceMatcher`,
   0.10 for `BispecMatcher`) are starting values intended to be
   tuned during the Phase-2 validation pass (TODO C61) against
   the benchmark systems' actual fingerprint-distance
   distributions, and users may override them per scheme on the
   CLI when a particular system warrants a tighter or looser
   tolerance.
3. **Default tag.**  For any species not assigned by steps
   1-2 — `-nofingerprint` in force, no fingerprint family
   matched within its floor, or the database carried no
   comparable fingerprints — use `default_entry(db)` for that
   element.  Guaranteed to succeed by rule 7.

**Why one representative, not a per-atom pick.**  A species
groups atoms whose environments are interchangeable to within the
matcher's tolerance, yet every atom of the species must receive
the *same* initial potential.  The tempting question -- "matched
against *which* atom?" -- is a trap.  Singling out the first atom
(or any fixed atom) makes the chosen potential depend on the order
the atoms happen to appear in, which for a non-crystalline cell is
arbitrary; renumbering the atoms would then change the result,
which is unacceptable.  Collapsing the whole group into one
order-independent representative removes the question entirely --
no atom is privileged, and the answer is stable under renumbering.

The two descriptor families sit in genuinely different positions
here.  Reduce fingerprints match as a hard yes/no, so every atom
in a reduce species carries an *identical* shell-code by
construction; "which member speaks for the group" is moot and the
first member is exact.  Bispectrum fingerprints match by
closeness, so the members of a bispectrum species scatter around a
centroid; the element-wise mean is the order-independent summary
that speaks for all of them.  Should that scatter ever grow wide
enough that the choice of representative changes which database
entry is matched, the correct response is to tighten the scheme's
similarity tolerance and split the species -- not to smooth over a
loose cluster.

We deliberately do *not* search for the single database entry that
best fits *all* of a species' atoms at once (an all-to-all
comparison).  Such a search is affordable -- a species holds tens
of atoms, not the whole system -- but it is the wrong tool on two
counts.  First, it hides exactly the loose-cluster signal above,
quietly returning a least-bad compromise where a split was called
for.  Second, the initial potential is only a *starting guess*:
the self-consistent iteration relaxes it to the true potential
regardless of where it began, so optimizing a launch point the
calculation is about to iterate away is poor return on complexity.
A representative of a tight cluster is good enough by the only
standard that matters here -- fast, reliable convergence.  The
medoid (the member collectively closest to the others) is the
robustness fallback should a family's clusters ever prove skewed
by an outlier; the protocol leaves the choice to each matcher
(8.9) rather than pinning it in this section.

The chosen entry is attached to the species and
flows through to every type born from it (5.6.6).

#### 5.6.6 Type pass and electronic-state perturbation

Types are subdivisions of a species made on electronic
grounds, not geometric grounds.  They are not driven by
the matcher.  Algorithm:

1. Start the type pass with one type per species: every
   species' single child type is type 1.  Each type
   inherits its parent species' chosen
   `PotentialEntry`.
2. Apply each electronic-state flag in CLI order.
   Today this is just `-xanes`, which:
   - Splits affected species into a new type for the
     core-hole atom plus a new type for its
     in-sphere neighbors.
   - Assigns those new types a XANES-specific
     potential (the existing core-hole machinery,
     unchanged in Phase 2).
3. Atoms unaffected by any electronic-state flag keep
   their species' inherited potential.

From Imago's perspective only the total type count
matters: the per-type potential list emitted into the
Imago input file is the flattened
`(element, species, type) -> chosen_potential` mapping.

#### 5.6.7 Emit

For each Imago-level type, format and write into the
Imago input file, in today's on-the-wire format: the
element file's top-level `nuclear_z`, `nuclear_alpha`,
`covalent_radius`, plus the chosen entry's
`num_gaussians`, `alpha_min`, `alpha_max`,
`coefficients`, and `alphas`.  Imago itself is unaware
of the manifest, the fingerprint records, or the
matcher — it sees only the resolved per-type numbers.

