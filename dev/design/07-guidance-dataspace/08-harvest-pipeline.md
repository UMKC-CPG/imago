### 7.8 Harvest Pipeline (Staging and Promotion)

The harvest hook turns a finished flight into a staged
guidance entry rich enough to feed the predictor.  It
runs after the verification grid has finished (or as a
separate post-step the user invokes).

This is the *guidance* harvest specifically, and it is
distinct from the producer's own potential harvest (5.7).
A guidance entry's whole content is the claim "for a
structure like this, this k-density is converged," and the
predictor's training target *is* that converged k-density.
Convergence is a statement about a neighborhood -- the
total energy has stopped moving as the mesh is refined --
so it is only established by a grid (the two-sided rule of
step 3c needs at least three points).  This is why the
harvest needs a flight that declared a sweep with a varied
k-density axis.

A single one-off calculation -- a curator who does not want
to sweep variants -- is *not* blocked by this.  Such a run
is built as a length-1 sweep (trust mode, or a pinned
`kpoint_spec` override; 6.2.1 / 5.7); the producer's own
harvest (5.7) still extracts its converged potential for
the initial-potential database, and the guidance harvest
simply does not auto-stage a guidance entry from it (step
3a) -- one point is weaker evidence than a grid.  When the
curator already knows a good k-density and wants it in the
guidance dataspace from a one-off, the manual seed path
(7.9, `source = "manual"`) records it directly, with a
human vouching for the convergence claim the automation
could not establish.

**Inputs:**

- A finished flight's workspace directory.
- The flight's `[flight.predictions.<id>]` tables recovered
  from `flight.toml` (7.7), one per structure.

**The three-source rule (Model 1).**  Every entry field is
filled from exactly one of three on-disk inputs, so the
information flow stays simple and homogeneous:

- **`flight.toml`** -- the *plan*: the unit list, the
  `[flight.sweep]` block (the varied axis the swept value is
  read along), and the `[flight.predictions.<id>]` tables
  (one per structure, each carrying that structure's
  prediction *and* the (basis, functional,
  kpoint_integration) sub-model it ran under; 6.2.9).
  Each grid point's swept k-density is read out of its calc
  tag (`kpt-density-<int>`) via the sweep's ordered
  `varied_axes`; the makeinput `options` are not persisted
  in `flight.toml`, so the calc tag is the on-disk source of
  the swept value.
- **each converged run's `result.toml`** -- the *per-run
  facts* the imago callable API (DESIGN 6.1) exposes:
  - `gap_ev`, `gap_kind` (read off the eigenvalue spectrum;
    TODO C76 for the imago-side wire-up).
  - `total_magnetization` (always written; closed-shell runs
    report 0.0).  `spin_polarization` is NOT surfaced -- the
    iteration file carries the magnetic *moment*, not a
    polarization -- so the entry records `spin_polarization =
    0.0` and the predictor keys its spin character on
    `total_magnetization` (DESIGN 7.6).
  - the SCF total energy (used to pick the converged grid
    point).
  - `scf_threshold` -- the SCF criterion the run converged
    to, recorded in the entry's context.  It is a distinct
    criterion from the grid-flatness `metric_threshold`
    (below): one governs a single SCF run, the other judges
    energy versus k-density.
- **the structure `.skl`** -- the *structural facts*: the
  harvest loads it anyway for `compute_signature`, and the
  same load yields `cell_atom_count` (`num_atoms`) and
  `cell_volume_per_formula_unit` (the cell volume in Bohr^3,
  formula-unit count Z = 1 in v1; curator-facing metadata
  the predictor never reads).

When a per-run quantity is absent (a closed-shell run, an
older imago version), the harvest records 0.0 for the
measured value and falls back to `"unknown"` for an absent
`imago_commit` (non-empty, so the schema's rule-11 check
still passes and the curator can spot it on review).

*Where `imago_commit` comes from.*  It is a recorded fact, not a
measured one, and it reaches `result.toml` because the wingbeat
echoes it there out of the unit's `record` mapping (6.2.2 /
6.2.4).  Reading it beside the measured quantities is what keeps
this harvest on three sources rather than four -- it never opens
the dispatch core's `status.toml`.  The build is deliberately not
part of the cache key (6.2.5) and not part of the claim key
(below); recording it and partitioning on it are different acts,
and only the first is wanted.  Until TODO C84 has the binary
report its own build, the value is what the *producer believed*
it launched, which is worth strictly more than `"unknown"` and
strictly less than the engine's own word; C84 replaces it in
place, in this same field.

**Algorithm** (`guidance_harvest.py`):

```
1.  Load the flight report (DESIGN 6.2.6) and the
    [flight.predictions.<id>] tables from flight.toml
    (one per structure).

2.  Keep only the convergence-sweep runs
    (`kind == "convergence"`, 6.2.9) -- other kinds (e.g.
    "fingerprint" loen runs) share a structure id but
    belong to a different harvester -- then group those
    CalcUnits by id (one group per structure).

3.  For each structure group (let `prediction` be its
    entry in the predictions mapping).  If the structure
    has no `prediction` record, SKIP it: the record is now
    the sole source of both `system_type` (step e) and the
    (basis, functional, kpoint_integration) sub-model (step
    f), so a record-less structure cannot be staged.  A
    flight built by the helper (6.2.8) always carries a
    record per structure; a record-less convergence sweep is
    a hand-built flight outside the predict-then-verify path,
    and guidance entries are earned only along that path
    (7.9 covers the by-hand seed route instead).  Otherwise:
      a. Sort the grid by k-density ascending.  A
         single-point grid (trust mode, or a single-point
         curator override) harvests deliverables but is
         NOT staged as a guidance entry -- one converged
         calc is weaker evidence than a grid (6.2.1) --
         and is skipped here before the convergence test.
      b. For each CalcUnit's run, parse result.toml for
         total_energy, gap_ev, gap_kind,
         total_magnetization, scf_threshold, and
         kpoint_mesh (the resolved axial counts, 6.1.2 /
         PSEUDOCODE 4c.6); read the swept k-density out of
         the CalcUnit's calc tag.

         **DROP a point whose SCF did not converge.**  A run
         that finished is not the same as a run that
         converged, and the two questions are answered in
         different places: the flight entry's status says
         whether the job completed, while `converged` in
         result.toml says whether the SCF reached its own
         fixed point.  A non-converged run finishes normally
         and writes a total energy, so nothing distinguishes
         it downstream -- its energy is simply wherever the
         iteration happened to stop.  Feeding that into a
         flatness test is worse than useless: the test asks
         whether the energy has stopped moving with the mesh,
         and this energy was not finished moving for reasons
         that have nothing to do with the mesh.  It can read
         flat by accident and it can break a genuine plateau.
         Only an EXPLICIT `converged = false` drops a point.
         A result.toml carrying no such field cannot be
         judged, and is kept -- the same side this design
         takes on a missing `gap_ev` (3.12.3), and for the
         same reason: a missing reading must never silently
         discard evidence a real run earned.  Dropping is
         reported, never silent.
      c. Collapse duplicate-mesh rungs, then pick the
         converged grid point.  A requested k-density does
         not map one-to-one onto the mesh imago integrates:
         the density-to-mesh map (3.7) is a step function,
         so a finer density can resolve to a mesh already
         seen.  Two rungs with an equal `kpoint_mesh` are
         the same calculation run twice; their energy delta
         is exactly zero, and the two-sided test below would
         read that manufactured zero as convergence
         (DESIGN 3.11).  So first reduce the density-sorted
         grid to one rung per distinct `kpoint_mesh`,
         keeping the lowest-density member -- the cheapest
         request that reaches that mesh, and the right
         convergence density to record.  Because the mesh is
         monotone in density (3.7), equal meshes occupy a
         contiguous density range, so this simply merges
         neighbours.  Equal meshes give equal energies, so
         nothing is lost; a total-energy disagreement
         between two runs of the same `kpoint_mesh` is not
         averaged away but surfaced as an error, since it
         means the runs were not in fact identical.
         Then pick the converged grid point on the collapsed
         grid: the smallest k-density at which the PER-ATOM
         energy change to both neighbours is below the
         k-point threshold -- |E_i - E_{i+1}| /
         cell_atom_count < metric_threshold AND
         |E_i - E_{i-1}| / cell_atom_count < metric_threshold
         for i in (1, len(collapsed_grid)-1), the deltas
         taken in eV.  Requiring both consecutive-pair
         deltas to be small mitigates a single-grid-point
         numerical fluke, and collapsing first guarantees
         those deltas compare genuinely distinct meshes
         rather than a mesh with itself.  Collapsing can
         shrink the grid below the three points the interior
         test needs; when it does, there is no interior
         point and step (d) applies.  `metric_threshold` is
         the k-point convergence threshold in eV/atom,
         resolved from the solid's
         `kpoint_convergence_threshold` (its own value, else
         the manifest `[harvest]` block, else the built-in
         1 meV/atom = 1e-3 eV/atom default; 5.7) --
         separate from `scf_threshold`, which governs one SCF
         run, not the flatness of energy versus k-density.
      d. If no point satisfies the criterion (energy
         still moving at the top of the grid), log a
         warning, tag the flight with
         `prediction_mismatch = true`, and SKIP this
         structure.  Non-converged sweeps do not earn
         an entry.  The user must widen the grid and
         re-run.
      d'. If the structure reads as a metal, log it and
         SKIP: a metal stages no guidance entry.  See
         below.  TWO independent readings can say so, and
         EITHER is sufficient.  The first is the chosen
         run's own gap (`gap_ev` at or below
         `metal_gap_threshold`, the same test the climb's
         metal short-circuit applies, 3.12.3).  The second
         is the caller's LADDER reading: whether any rung
         it computed came back gapless, which this step
         receives as an argument rather than re-deriving.
         Each caller supplies it from the multi-rung
         evidence it has -- the producer from the climb's
         verdict (3.12.3), this standalone harvest from the
         gaps of every point in its own grid.
         **Why one reading is not enough.**  A metal on a
         discrete mesh shows a small artificial gap whose
         size depends on where the mesh points fall (1.6),
         so a SINGLE rung's reading is close to a coin
         toss: fcc Al reads zero at several meshes and
         0.124 eV at another.  The chosen rung alone is
         therefore weak evidence, and the ladder taken
         whole is strong.  Taking either as sufficient
         means neither reading can be outvoted by a worse
         one, and nothing currently caught stops being
         caught.  The threshold
         rides on this structure's `prediction` record,
         the same channel `kpoint_convergence_threshold`
         uses and for the same reason: it is a manifest
         knob (`[kpoint_climb]`, 5.7) and this harvest is
         a standalone tool pointed at a finished
         workspace, so it never sees a manifest.  The
         producer stamps the resolved value onto the
         record when it builds the flight.  An ABSENT
         `gap_ev` is not metallic: a missing reading must
         not silently suppress an entry a real insulator
         earned (3.12.3 takes the same side).
      e. Compute the structure's signature: system_type
         from this structure's `prediction` record
         (which carries it from 7.7); composition_vector
         and lattice_family via compute_signature().
      f. Build a GuidanceEntry (per the three-source rule):
            - signature: from step (e)
            - measured: gap/magnetization from the chosen
              run's result.toml; kpoint_density = the
              chosen calc tag's k-density
            - context: basis/functional/kpoint_integration
              from this structure's `prediction` record
              (which carries the sub-model it ran under;
              7.7 / 6.2.9), NOT from the flight-level
              fixed_axes, so a combined mixed-sub-model
              flight harvests each structure correctly;
              scf_threshold from result.toml; cell_atom_count
              and cell_volume_per_formula_unit from the
              loaded structure (step e)
            - verification: grid_values,
              grid_energies (the parallel total-energy
              array over the COLLAPSED distinct-mesh grid
              of step c, so the auto-promote rule judges
              flatness on genuinely distinct calculations
              and never re-encounters the duplicate-mesh
              zero the harvest already removed),
              converged_at = chosen k-density,
              metric, and metric_threshold -- the
              resolved kpoint_convergence_threshold,
              read from this structure's `prediction`
              record.  That record is the channel: the
              harvest is a standalone tool pointed at a
              finished workspace (7.8) and never sees the
              manifest, so the producer stamps the
              resolved value onto the record when it
              builds the flight, exactly as it does
              system_type, the sub-model, and the
              `metal_gap_threshold` step 3d' applies;
              predictor_confidence and
              predictor_neighbor_ids from this
              structure's `prediction` record.
            - provenance: flight_id, source_structure,
              imago_commit, curator = "guidance_harvest.py".
      g. Write the entry to
         share/historicalGuidanceDB/staging/<system_type>/
         via save_entry().

4.  Print a one-line summary per structure
    (converged / skipped / staged path).
```

**Two thresholds, not one.**  The grid-flatness
`metric_threshold` is deliberately separate from the SCF's
`scf_threshold`.  A single SCF converges its own iteration
residual to `scf_threshold`; a total energy of order tens of
hartree, though, cannot flatten to that same figure versus
k-density -- 1e-6 hartree is ~1e-8 relative, far below real
k-point sampling noise -- so binding the two lets only
accidentally-flat structures harvest while genuinely slow
ones (their energy still moving at the 1e-4 hartree level)
are reported non-converged even though every SCF converged
cleanly.  The threshold is *per atom* because the database
mixes cells of very different size (2 to 16+ atoms), and a
fixed absolute total-energy tolerance would demand
ever-tighter relative convergence as the cell grows.

The 1 meV/atom default is the textbook bar, arrived at from
below rather than chosen for its familiarity: 3.12.3 sets it as
a floor above the scatter of the ladders the test actually
judges.  A purely local flatness test cannot both reject a
low-density false plateau and converge a genuinely slow
structure with a single threshold: a small high-symmetry cell
can sit on a plateau flat to a few hundredths of a meV/atom yet
a few tenths of a meV/atom above its true asymptote, while a
larger cell only truly flattens at a few tenths of a meV/atom.
Since a seed potential is a starting point that every
downstream run re-converges, the choice is to accept a
modestly loose plateau rather than complicate the detector --
a threshold near 1 meV/atom converges the well-behaved and
the slow structures alike, while a genuinely pathological
sweep (an energy swinging by tens of meV/atom across the
grid) is still correctly left unharvested for the curator.
Sharpening the detector to tell a false plateau from a true
asymptote is a deferred refinement, not a v1 concern.

**Metals stage no guidance entry (a held decision).**  A guidance
entry's entire content is the claim "for a structure like this,
this k-density is converged."  A metal cannot make that claim: its
energy does not converge in k-points at any mesh worth paying for,
which is the whole difficulty, and the climb acknowledges this by
short-circuiting at the first gapless rung and settling there as a
deliberately rough potential (3.12.3).  The rung it settles on is
a stopping point, not a converged density, and an entry recording
it as one would be read by the predictor as evidence -- worse,
disproportionate evidence, since a metal is often the only member
of its lattice family in a young collection and would then
dominate every prediction for that family through the distance
weighting of 7.6.  So the harvest skips it.  The producer's own
potential harvest (5.7) is unaffected: the rough potential is
still extracted, because a rough starting potential is exactly
what that database is for.

This is deliberately the small version of the fix.  The richer
one -- record the metal's gap and its lack of a density claim, and
let the predictor's first stage learn to expect a metal -- is the
natural upgrade once metals are more than an occasional member of
a seed collection, and is held until then (7.10).

**Promotion** (`guidance_promote.py`):

A curator helper.  Four modes of operation:

- *Interactive review* (default).  Lists all files
  under `staging/<system_type>/`; for each, prints the
  signature, measured quantities, verification grid,
  and provenance, and asks the curator to PROMOTE,
  SKIP, or DELETE.  Promoted files move to
  `entries/<system_type>/`.  Skipped files stay in
  staging for later review.  Deleted files are
  removed.  On a claim the collection already holds,
  REPLACE joins that list -- the one way an entry ever
  leaves `entries/`, and only by hand (below).
- *Auto-promote rule* (`--auto-promote`).  Promotes
  every staging file that satisfies an objective
  acceptance test:
  - The converged k-density landed in the middle 60%
    of the verification grid (not at either endpoint).
    A converged-at-endpoint result is suspicious: the
    grid may not have been wide enough.
  - The total-energy spread over the top three grid
    points -- their maximum minus their minimum, read
    from the entry's `grid_energies` array (7.2), which
    is why harvest records it -- is below
    `metric_threshold * 10` (the converged region is
    convincingly flat, not just one delta below
    threshold).  The spread is taken per atom and in
    eV, the basis `metric_threshold` is expressed in;
    because `grid_energies` are stored as raw
    total-cell hartree, the test divides by the cell's
    atom count and converts, the same normalization
    `pick_converged` applies (7.8 step c).  A spread --
    a like-for-like linear quantity -- is used rather
    than a variance, whose energy-squared units would
    not match the linear threshold.  A staging entry
    that lacks `grid_energies` (a hand-written manual
    entry) is never auto-promoted on this criterion; it
    falls to interactive review.
  - `gap_ev` and `gap_kind` are consistent
    (`gap_kind == "none"` iff `gap_ev == 0.0`).
  Files failing the rule stay in staging for the
  curator's review.  In practice this auto-promotes
  ~80% of seed-flight entries with the curator
  reviewing only the ~20% outliers.
- *Batch promote all* (`--all`).  Promotes every
  staging file without checking the rule.  Intended
  for one-off cases where the curator has manually
  reviewed the staging directory and decided the lot
  is good.
- *Dry run* (`--dry-run`).  Lists what would happen
  without moving files.

Promotion is a `mv` operation -- the file's contents
do not change.  This keeps provenance intact across
the staging boundary.

**One record per structure per settings.**  This is the whole
uniqueness rule the collection enforces, and promotion is where it
is applied, because promotion is the only stage that sees both the
incoming entry and the promoted corpus.  The harvest cannot: it
writes one entry per converged non-metal solid (metals stage none,
above) and has no view of what a curator accepted months ago.  Nor
does any existing guard
fire -- a re-run mints a fresh `entry_id` by construction,
since the slug hashes the flight id, structure, and
timestamp (7.5), so the collision refusal in `save_entry`
and `move_to_entries` never sees a collision at all.

Without this check a solid run ten times contributes ten
entries the predictor counts as ten independent
observations.  That is worse than untidy.  With
`neighbor_count = 5` (7.6), five copies of one calculation
fill the entire neighbor set; the weighted variance
collapses to zero and the confidence comes out near 1.0.
A single observation is then delivered as certainty, and
that certainty drives the flight builder into its
narrowest, least skeptical search (3.12.4) -- including
past the crystalline opening floor, which the confident
mode skips on the assumption that a real prediction sits
above it.

*What counts as the same claim.*  Two entries are re-runs
of one another when they agree on

    (system_type, basis, functional, kpoint_integration,
     basename(provenance.source_structure))

Each part earns its place.  The three settings fields are
already the predictor's sub-model partition (7.6): a
`gaussian` and a `gaussian-0.1` run of one solid are
different physics and must both survive.  The structure's
*basename* is used rather than its full path, because the
path records only where the structure cache happened to
sit and that location has moved (ARCHITECTURE 8.1); the
basename is `<reference_id>-<cell>.skl` (5.7), which is
the identity actually wanted, since a `full` and a `prim`
run of one COD entry are genuinely different structures.
The engine build is deliberately *not* in the key.  It is a fact
the report prints so a person can weigh it, not a dimension the
collection is partitioned along -- the same stance the run-reuse
cache takes (6.2.5): recorded, never compared.

*The check is an existence test, not a comparison.*  Either the
collection already holds a record for that claim or it does not.
That is the whole question, and it has two answers:

- **Occupied.**  The promoted entry stands untouched, the staged
  one is retired to `superseded/<system_type>/`, and both are
  printed side by side with their converged meshes, their dates,
  and the builds behind them.  Promotion therefore only ever
  *adds* to `entries/` on its own initiative; an entry a curator
  reviewed stays byte-identical for as long as it lives there.
- **Free.**  The ordinary path; the acceptance rule above decides
  it.

The `converged_mesh` (7.2) appears in that report and is never
tested by a branch.  An earlier draft compared the two meshes and
split the occupied case in three -- agreement retired the
newcomer, disagreement refused to act in any mode, and an absent
mesh (a manual entry, 7.9, carries no verification block and so no
mesh) counted as disagreement.  The split bought nothing.  The
tool's action was the same either way, because it has no verb for
retracting a reviewed entry; all the comparison decided was
whether the newcomer was archived or left in `staging/` to be
re-examined and re-reported by every later pass.  Archiving it
always is simpler and kinder to `staging/`, and the report still
shows the person both meshes -- which is where a disagreement was
going to be resolved in any case (VISION 16).

*The curator gets a verb.*  Interactive review therefore offers
**REPLACE** on an occupied claim, alongside PROMOTE / SKIP /
DELETE: retire the promoted entry to `superseded/` and promote the
newcomer in its place.  This is the only route by which anything
leaves `entries/`, and it exists solely behind a per-record prompt
a person answers by hand.  The standing objection -- a tool that
can retract a reviewed entry can do so by accident -- is an
argument against an *automatic* retraction and does not reach an
explicit one.  Without the verb, the report names a situation the
curator can act on only by moving files themselves, which is a
worse place to leave them than a prompt.

*Every mode applies the existence test, `--all` included.*
Refusing to store one claim twice is a correctness guard, not a
quality judgment, and `--all` waives only the latter -- it means
"I have reviewed these," not "store them however many times they
appear."  What the unattended modes do not offer is REPLACE:
`--all` and `--auto-promote` never retract.

*Within one staging batch nothing special happens*, which is the
point.  Two staged files can share a claim before either is
promoted -- the ordinary shape of a re-run harvested twice.
Promotion adds each entry to its in-memory index of the promoted
corpus as it promotes it, so the second file finds the claim
occupied and takes the branch above.  There is no separate
batch-resolution pass and no tie-break on `generated_at`; an
earlier draft carried both, and both were machinery for saving one
rule from having to apply twice in a row.  One consequence is
worth stating because it reverses an older contract: promotion no
longer judges each staged file in isolation, and `staging/` *is* a
uniqueness namespace.

*One documented property is amended.*  The acceptance rule
is specified above as reading the staged file alone, which
is why harvest records `grid_energies` at all.  The existence
test needs the promoted corpus as well.  The intent of
the original rule survives: what it avoided was depending
on the *flight workspace*, which is large, remote, and
reclaimable (6.2.12).  `entries/` is small, local, and
already the thing being written into.

**Why staging exists.**  An automated harvest is not
the same as scientific endorsement.  Bugs in the
harvest script, a verification grid that converged at
an unphysical artifact (e.g., near a numerical
instability), or a structure that was wrongly
classified by the curator could all produce entries
that should not propagate.  Staging gives the curator
a checkpoint to catch these before they influence
future predictions.  The friction is the point; the
`--auto-promote` rule lets the friction scale to a
500-entry seed flight without overwhelming the
curator.

