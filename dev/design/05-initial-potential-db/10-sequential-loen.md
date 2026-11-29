### 5.10 Sequential loen for Fortran-side matchers

Matchers split into two families by where the descriptor
computation lives:

- **Python-side** (`reduce`).  Computes from
  `StructureControl` in-process during the species pass
  of 5.6.4.  No external program; no intermediate files.
- **Fortran-side** (`bispectrum`).  Computes inside the
  Imago engine's loen path, which needs a populated
  `imago.dat` to read the structure, the k-points, and
  the `(twoj1, twoj2)` parameters.  The run writes
  `fort.21`: one row per potential site (the columns are
  given in 5.10.3).

Because a Fortran-side descriptor can only come from a
*completed* engine run, it is obtained by a short,
explicit **sequence** of ordinary program runs
orchestrated from *outside* `makeinput.py` -- never by
`makeinput.py` launching a copy of itself.  `makeinput.py`
stays a plain input-writer: it reads whatever type
assignment the skeleton (`imago.skl`) already gives it
(the per-element species tags `si1`, `si2`, ... that
`structure_control` honours under `use_file_species=True`)
and writes the matching `imago.dat`.  All bispectrum
reasoning lives in the orchestrator and reuses the
`BispecMatcher` methods of 8.9 (`parse_loen_output`,
`distance`, `representative`).

The orchestrator is `build_initial_potentials.py` for the
producer (5.7), and an outside script or a human for any
other caller.  The producer already runs full Imago jobs
through kaleidoscope (DESIGN 6), so each loen run is just
one more dispatched unit -- and kaleidoscope's run-reuse
cache (6.2.5) already avoids recomputing it.  No special
machinery in `makeinput.py` is required.

#### 5.10.1 The two situations

A Fortran-side descriptor is needed in exactly two cases,
and only one of them rewrites the skeleton:

1. **Assign types by bispectrum** -- defect structures,
   amorphous materials, nanostructures, and the like.
   These are non-crystalline: the `imago.skl` is already
   in space group P1, or `makeinput.py` effectively makes
   it so, so every atom is explicit.  The bispectrum
   fingerprints decide which atoms share a type.
2. **Witness fingerprint for an already-typed crystal**
   -- a crystalline reference whose types come from
   symmetry.  Here the bispectrum is purely
   *informational* (a witness record for the database,
   5.2.2); the types are not derived from it.
   **Crystalline systems are never grouped by
   bispectrum.**  The reason is sharper than "the types
   are already known."  Grouping works in P1: it
   reassigns every atom a type from its fingerprint,
   which means it must first drop the space group and
   treat the cell as having no symmetry.  But the
   k-point machinery folds the full Brillouin-zone mesh
   onto the irreducible wedge *using that space group*,
   so regrouping a crystal in P1 would silently discard
   the symmetry the k-point sampling depends on and
   corrupt the band structure.  The witness path
   therefore leaves both the symmetry and the skeleton
   untouched.

Case 1 is the only one that writes a new skeleton; case 2
harvests one fingerprint per existing type and leaves the
skeleton untouched.

#### 5.10.2 The sequence

1. **First makeinput.**  Run `makeinput.py` on the
   skeleton with no environment grouping; the types are
   whatever the skeleton already declares (for case 1,
   typically every atom its own type in P1).  This writes
   a provisional `imago.dat`.  Because this is a
   `-loeninput` build, the fingerprint match is skipped and
   each atom takes the per-element default-tagged entry
   (5.6.5 step 2's loen-build skip -> step 3); the potential
   is irrelevant anyway, the bispectrum being geometric.
   The skip is what makes no `-pot` necessary -- and, more
   than a convenience, is what keeps this build from
   invoking itself (below).  The `LOEN_INPUT_DATA` block of
   this `imago.dat` carries the matcher's
   `(twoj1, twoj2, ...)` parameters via
   `BispecMatcher.to_loen_input` (5.10.5).
2. **Run loen.**  Invoke `imago.py -loen` against that
   `imago.dat`, producing `fort.21` (5.10.3).  **loen is a
   standalone, geometry-only job**: it reads the structure
   and the `LOEN_INPUT_DATA` parameters, needs no basis and
   no potential, and never shares a run with an SCF or
   post-SCF pass.  `imago.py`'s job table therefore defaults
   BOTH bases to `no` for `-loen` (so the explicit `-scf no`
   the producer passes is redundant but harmless), and both
   `imago.py` and imago's command-line parser (before any pass
   runs) refuse a run that combines loen with any basis,
   naming the reason.  The
   refusal is not mere tidiness: imago's input readers index
   per-type arrays by the basis code of the pass being
   parsed, and `loen` parses as a post-SCF pass, so an SCF
   basis with no post-SCF basis hands the reader an index of
   zero; and a post-SCF basis after an SCF pass parses the
   input a second time onto arrays the SCF pass left
   allocated.  A standalone run has neither problem: with
   both codes zero the command-line reader substitutes a
   valid slot index for parsing only, and neither pass runs.
3. **Orchestrate on `fort.21`.**
   - *Case 1 (grouping).*  Requires a P1 skeleton --
     space group 1 (the mandatory `space` line reads
     `1_a`) and a unit (`1 1 1`) supercell; the
     orchestrator refuses a symmetry-bearing skeleton
     here rather than silently drop its space group
     (5.10.1, 5.10.4).  Bucket the atoms by
     `BispecMatcher` fingerprint distance (the species
     logic of 5.6.4, run in the orchestrator rather than
     inside makeinput), then **rewrite the skeleton** with
     explicit per-element species tags (5.10.4).
   - *Case 2 (witness).*  Take one fingerprint per
     existing type (any member -- symmetry makes them
     identical) and attach it as a witness record (5.2.2).
     No skeleton rewrite.
4. **Second makeinput (case 1 only).**  Run `makeinput.py`
   again on the rewritten skeleton; it reads the new
   per-element species tags and writes the final, grouped
   `imago.dat`.  The run then proceeds (SCF and harvest,
   for the producer).

The two makeinput runs the orchestrator sequences (steps 1
and 4) are separate, ordinary processes passing only the
skeleton between them, so the *orchestration* does not
recurse.  There is a subtler self-invocation to guard,
though, and step 1's loen-build skip (5.6.5, above) is the
guard.  Step 1's build could otherwise reach the fingerprint
match of 5.6.5, and in the file-dictated regime that match
runs a loen descriptor computation whose own first step is a
makeinput build exactly like step 1 -- a genuine self-call.
The skip closes it at the source: a `-loeninput` build never
performs the match, so it cannot reach back into itself.
Without the skip the build recurses without end the moment
the database carries a preferred bispectrum record for the
element -- each level nesting a scratch directory inside the
last until the path length overflows.

#### 5.10.3 fort.21 carries its own identity

So that the orchestrator can map a `fort.21` row to the
atom and type it describes without a separate
cross-reference file, `fort.21` is **self-describing**:
each row leads with the site's identity and then the
descriptor.  The columns are:

  Column           Meaning
  -----------------------------------------------------
  site#            Engine potential-site index
                   (element-sorted "dat" order).
  element          Element symbol of the site.
  species          Per-element species index (the
                   `si1` / `si2` number).
  type_in_species  Per-element-species type index.
  type_flat        The single global type index
                   (1, 2, 3, ...) the engine derives by
                   element-sorted expansion.
  components       The `twoj2 + 1` real bispectrum values
                   (coupling channels j in the triangle
                   range; twoj1 >= twoj2).
  sum              Trailing sum column (ignored by the
                   matcher).

With these columns the mapping the orchestrator needs --
row -> (element, species, type) -- is read straight off
the file, which is more robust than re-deriving it through
`datSkl.map`; this codebase has a history of cross-file
numbering bugs, and a self-describing output removes that
class of error here.

*Implementation note.*  Today's `fort.21` carries only
`site#`, the `components`, and `sum` (loen.f90, the
write block opening `open(unit=21,...)`); it also writes
a header line.  Adding the `element` / `species` /
`type_in_species` / `type_flat` columns is a Fortran
change to the loen writer, which already has each site's
identity in hand.  `BispecMatcher.parse_loen_output` (8.9)
must then skip the header line and read the identity
columns -- the C55 first cut assumed a bare
components-plus-sum row with no header and must be revised
to the real format before any live use.

#### 5.10.4 Writing the new skeleton (case 1)

This rewrite runs only for a P1 skeleton -- no space
group line and a unit (`1 1 1`) supercell -- because case
1 is by construction non-crystalline (5.10.1).  The
orchestrator enforces this as a hard precondition: handed
a symmetry-bearing skeleton it refuses to rewrite rather
than discard the space group, which would corrupt
Brillouin-zone k-point folding.  A crystalline reference
belongs on the witness path (case 2), which leaves the
skeleton untouched.

When the orchestrator rewrites the skeleton with its
bispectrum grouping, it must follow the **per-element
species numbering** convention the engine expects: each
element's species restart at 1 -- e.g. `Si1, Si2, Si3`
then `O1, O2, O3` -- *not* a single run-on sequence like
`O4, O5, O6`.  The engine builds its flat type list
(1, 2, 3, ...) by element-sorted expansion of these
per-element species, so a run-on numbering would corrupt
the derived types.  A round-trip test -- group, write the
skeleton, reread it, and recover the same per-element
grouping -- guards this.

#### 5.10.5 Producer vs consumer parameter mapping

Both the producer and the consumer must map a
`(method, sub_spec)` pair into the loen-side input
parameters that `O_Input::readLoEnControl` reads.  The
mapping table lives in the matcher protocol (8.9):
each matcher exposes a `to_loen_input(sub_spec)`
method returning the parameter dict the
`LOEN_INPUT_DATA` block of `imago.dat` expects.

**Bispectrum parameter contract.**  The
`LOEN_INPUT_DATA` block as read by `O_Input` carries
the following parameters; `BispecMatcher.to_loen_input`
must populate all of them:

  Parameter      Source                Notes
  -----------------------------------------------------
  loenCode       Matcher constant      Selects the
                                       descriptor
                                       algorithm.
                                       `BispecMatcher`
                                       returns `1`
                                       (bispectrum
                                       component path
                                       in `loen.f90`).
  twoj1          `sub_spec["twoj1"]`   Integer; the
                                       larger of the
                                       two angular-
                                       momentum
                                       parameters.
                                       `O_Input` swaps
                                       internally to
                                       ensure twoj1 >=
                                       twoj2.
  twoj2          `sub_spec["twoj2"]`   Integer.  The
                                       output vector
                                       length is
                                       `twoj2 + 1` (the
                                       coupling channels
                                       j in the triangle
                                       range).
  max_neigh      `sub_spec.get(        Integer cap on
                  "max_neigh", 50)`    the per-site
                                       neighbor list
                                       length; sized
                                       for the cutoff
                                       reach below.
  cutoff         `sub_spec.get(        Real radial
                  "cutoff", 9.0)`      cutoff in Bohr
                                       on the neighbor
                                       list; wide
                                       enough to
                                       enclose every
                                       atom's first
                                       shell (see
                                       below).
  angleSqueeze   `sub_spec.get(        Real angular
                  "angle_squeeze",     compression
                  0.85)`               factor (see
                                       `loen.f90`
                                       notes on
                                       `angleSqueeze`).

The required `sub_spec` keys are `twoj1` and `twoj2`.
The remaining three are optional, with the defaults
shown -- the database-wide values `makeinput.py`
emits today.  The `cutoff` default of 9.0 Bohr (about
4.76 Angstrom) is chosen to enclose the first
coordination shell of *every* atom, including large,
loosely bonded cations whose first shell sits farther
out.  A cutoff too small to reach an atom's first
shell leaves that atom with an empty neighbor list and
an all-zero descriptor that carries no information and
cannot match anything in the database; 9.0 Bohr avoids
that failure mode across atom sizes.  The `max_neigh`
default of 50 caps the per-site neighbor list and must
be large enough for that reach -- a dense first shell
within 9.0 Bohr can hold a few dozen neighbors, and
the loen neighbor list has no internal bound check, so
an undersized cap would overrun its arrays.  (The
principled long-term answer to the single-global-cutoff
limitation is the element-aware cutoff, TODO C62 / D10.)
Two fingerprints whose `sub_spec` differs in *any* of
these five values produce different bispectrum vectors
and must coexist as separate fingerprint records per
DESIGN 5.2 rule 8.
When comparing `sub_spec`s for rule-8 uniqueness, the
canonical form is the post-default-resolution dict
(omitting a key is equivalent to specifying the
matcher's documented default for that key).

When element-aware bispectrum lands (TODO D10 / C62),
`BispecMatcher.to_loen_input` gains a `bispecByElement`
flag from `sub_spec.get("by_element", False)`.

Centralizing the mapping in the matcher keeps producer
and consumer aligned by construction.

#### 5.10.6 One declaration set, checked before dispatch

The producer touches the fingerprint declarations twice,
at opposite ends of a run.  Early, the **build** side asks
which Fortran-side declarations exist, because each one
needs its own dispatched `-loen -scf no` unit (5.10).
Late, the **harvest** side asks the same question again,
because each declaration becomes a stored fingerprint
record and a Fortran-side one is read from that unit's
descriptor.  The two answers must be the same answer.  If
the build's set is ever smaller than the harvest's, the
harvest reads a descriptor no run produced.

That failure has happened, and its shape is worth keeping
on record because it is the shape any future divergence
will take.  The harvest read its set as the database-wide
`[characterization]` recipe plus the environment's own
overrides; the build read only the entries' overrides.
While every manifest carried its bispectrum as a per-entry
declaration the two agreed by accident.  When the
characterization block became the normal home for the
recipe (5.7), a manifest with a recipe and no overrides
left the build with nothing to dispatch, and the producer
ran every solid's full convergence sweep before dying at
harvest on a descriptor that was never computed.

**One rule, two consumers.**  The composition of a
declaration set -- the recipe, then that environment's
overrides -- is defined once and used by both sides.  The
harvest applies it to one environment.  The build cannot
know the environments yet, since they are discovered from
the converged run (5.7), so it applies the same rule to
every entry the manifest declares *and* to the
override-less case, and takes the union.  The build's set
is therefore a superset of any set the harvest can later
present, by construction rather than by inspection.  This
is what makes the agreement structural: a future third
source, or a change in precedence, is written in one place
and both sides move together.

Two consequences are worth naming.  The union may build a
unit for a declaration no environment turns out to claim
-- a site-less customization, for instance, which the
harvest's environment discovery cannot yet match (5.7).
That is a wasted geometry-only run, which is cheap, and it
is the right direction to err: an extra descriptor costs
one short run, a missing one costs the whole flight.  And
the union deduplicates by calc tag, so one run still
serves every environment sharing a `(method, sub_spec)`.

**Checked before anything is dispatched.**  Structural
agreement is an argument, and an argument can be wrong.
The producer therefore also asserts the invariant directly:
once the units are assembled and before any is sent, every
Fortran-side declaration the harvest could read must have a
matching loen unit in the flight.  The check is a
set comparison over calc tags, costing nothing, and it
converts the entire class of build/harvest drift from a
failure discovered after minutes of cluster SCF time into
one raised before a single job is submitted, naming the
solid and the `sub_spec` that has no run.

This backstop keeps its value even though the single rule
above should make it unreachable.  It guards what the rule
does not: a unit that was composed correctly and then
dropped during flight assembly, or a filter that removes
units for reasons of its own.  A cheap invariant that can
only fire when something else is already broken is exactly
the invariant worth asserting -- it costs nothing when the
code is right and saves a whole run when it is not.

