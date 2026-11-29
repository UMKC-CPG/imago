## 4e. Adaptive Mesh Climb (DESIGN 3.12)

The convergence search, in mesh space.  It reuses the mesh
selection of 4c.2 as its rung primitive and replaces the fixed
verify grid the producer built for predict-then-verify (11.4 /
7.7).  The producer predicts and records in density, but
searches by climbing meshes: each rung is a distinct symmetry-
compatible mesh, and the climb stops when the energy is flat.
Two dispatch modes, gated by the prediction's confidence, share
one rung rule and one stop test.

Everything below is producer-side (Python).  The mesh primitives
`selectAxialCounts` and `spacingSpread` are the 4c.2 functions,
re-expressed here on an explicit counts vector rather than the
imago module state, since the producer reasons about meshes for
many materials at once.  `recipMag`, `recipCellVolume`, and the
axis `classes` for a material are computed once from its cell
(4c.1) and carried in its `config`.

### 4e.1 Rung mechanics

```
function climbOneRung(counts, classes, recipMag):
    # The next distinct mesh up the climb: one step of the 4c.2
    # floor loop -- increment the axis class that most evens the
    # three inter-point spacings (DESIGN 3.12.2).
    bestClass = None
    bestSpread = +infinity
    for c in distinct(classes):
        trial = bump(counts, classes, c, +1)
        s = spacingSpread(trial, recipMag)          # 4c.2
        if s < bestSpread:
            bestSpread = s
            bestClass = c
    return bump(counts, classes, bestClass, +1)

function climbNRungs(counts, n, classes, recipMag):
    # Advance `n` rungs up the ladder: the rung rule applied n times
    # (DESIGN 3.12.2, the stride).  n = 1 is climbOneRung.  A stride
    # crosses n ladder positions for the cost of one calculation --
    # the bracket phase (4e.3) uses geometric strides so an unknown
    # convergence distance is bracketed in log steps.
    mesh = counts
    repeat n times:
        mesh = climbOneRung(mesh, classes, recipMag)
    return mesh

function descendOneRung(counts, classes, recipMag):
    # A lower mesh that climbOneRung steps back up to `counts`
    # (DESIGN 3.12.4).  A mesh can have more than one such lower
    # neighbour (e.g. hexagonal [4,4,2] is reached from both
    # [4,4,1] and [3,3,2]); the loop returns the first in class
    # order, so climbOneRung(descendOneRung(counts)) == counts
    # always holds, but descendOneRung need not undo a particular
    # climb path.  Returns `counts` unchanged when it is already
    # minimal for the cell.
    for c in distinct(classes):
        if any axis of class c in `counts` equals 1:
            continue                       # cannot go below 1
        trial = bump(counts, classes, c, -1)
        if climbOneRung(trial, classes, recipMag) == counts:
            return trial
    return counts

function bump(counts, classes, c, step):
    # Add `step` to every axis whose class is c (keeps a class
    # equal, so the mesh stays symmetry-compatible, DESIGN 3.8).
    return [n + step if classes[i] == c else n
            for i, n in enumerate(counts)]
```

### 4e.2 The stop test and the ceiling

```
function pick_converged_climb(rungs, cell_atom_count, threshold,
                              flat_needed):
    # rungs: the distinct meshes run so far, sorted ascending, each
    # a {mesh, energy}.  Return the index of the converged rung, or
    # None to keep climbing.  A rung converges when its per-atom
    # energy is within `threshold` of BOTH neighbours (the 7.8 step
    # 3c two-sided test), and that flatness PERSISTS over
    # `flat_needed` consecutive interior rungs (DESIGN 3.12.3):
    # flat_needed is 1 for a confident search, 2 for cold/bootstrap
    # (Q1).  With flat_needed = 1 this is exactly pick_converged.
    e = [per_atom_ev(r.energy, cell_atom_count) for r in rungs]

    def two_sided_flat(j):
        return (abs(e[j] - e[j - 1]) < threshold and
                abs(e[j] - e[j + 1]) < threshold)

    for i in range(1, len(e) - 1):
        top = i + flat_needed - 1          # last interior to check
        if top > len(e) - 2:               # not enough rungs above
            break                          #   to confirm i yet
        if all(two_sided_flat(j) for j in range(i, top + 1)):
            return i
    return None


function stride_is_flat(lo_rung, hi_rung, cell_atom_count, threshold):
    # The bracket flatness test (DESIGN 3.12.3): a stride is flat when
    # its two endpoints' per-atom energies are within `threshold`.  The
    # caller passes the LOOSER bracket threshold here, not the strict
    # convergence threshold (config.stride_threshold, 4e.3): a stride
    # that has nearly settled brackets one geometric step sooner,
    # shaving the far larger endpoint the strict threshold would demand.
    # Because a stride adds many k-points, a small change across it is
    # strong evidence the energy has settled -- but only evidence: the
    # refine phase VERIFIES with the full two-sided test at the strict
    # threshold, so a stride that reads loosely flat but has not truly
    # converged (an oscillating near-metal, or a nearly-settled stride
    # above the real convergence) is caught there, not trusted here.
    lo = per_atom_ev(lo_rung.energy, cell_atom_count)
    hi = per_atom_ev(hi_rung.energy, cell_atom_count)
    return abs(hi - lo) < threshold


function is_gapless(rung, gap_threshold):
    # The metal test (DESIGN 3.12.3): true when a rung's computed
    # band gap is essentially zero -- at or below `gap_threshold`
    # (config.metal_gap_threshold, 4e.3), an eV value low enough that
    # no real insulator crosses it yet high enough to catch a true
    # metal's near-zero reading.  A metal has no gap: its energy
    # oscillates as the mesh crosses the Fermi surface and never
    # settles, so chasing k-point convergence on it is futile.  The
    # gap is read straight from the rung's result -- a DIRECT metal
    # signal, unlike the retired proxy that inferred metallicity from
    # a finer mesh raising the energy and so missed the common
    # small-amplitude oscillator.  This judges ONE rung, not a stride.
    #
    # A thin wrapper over the scalar rule (is_gapless_value, 15.7):
    # this side knows how to find a gap on a RUNG, that side holds
    # what the gap means -- including that an unknown gap (None) is
    # NOT metallic, so a missing reading never stops a climb that was
    # converging.  The guidance harvest calls the same core on a
    # result dict, so the climb's metal short-circuit and the
    # harvest's metal skip cannot drift apart (DESIGN 7.8).
    return is_gapless_value(rung.gap, gap_threshold)


function at_ceiling(mesh, max_count):
    # The fixed per-axis backstop (DESIGN 3.12.3): the LARGEST axial
    # count reaching max_count, not the product or the stride.  A cost
    # ceiling from the resource dataspace (16) layers on later; the
    # climb stops at whichever bites first.
    return max(mesh) >= max_count
```

### 4e.3 One material's next action

Three search shapes (DESIGN 3.12.3 / 3.12.5) share the two-sided
stop test (4e.2), the metal test (4e.2) and the rung rule (4e.1);
they differ only in which rungs they compute.  `climb_next`
dispatches on the mode, threading a per-material search `state`
for the stateful bracket-refine shape; the grid and the unit-step
climb ignore it.

The metal test sits in `climb_next` itself, ABOVE the dispatch,
which is what makes it shared rather than replicated (DESIGN
3.12.3).  Recognising a metal is a classification, and a
classification cannot belong to a search shape: the shapes exist
to disagree about which rungs are worth computing, not about what
a computed rung means.  Placing it here also means there is
exactly one copy of the rule, so no shape can grow its own
variant of it.
Every shape returns one of: `RUN(mesh)` -- run one more mesh;
`CONVERGED(rung)` -- done, an insulator settled at that rung;
`METAL(rung)` -- stop, a metal recognised by its vanishing gap
(4e.2) and settled at that rung as a deliberately rough starting
potential; `CEILING` -- stop, non-converged (a hard insulator that
hit the count ceiling still steep).  `CONVERGED` and `METAL` both
RECORD a result rung -- the metal's is rough by intent, not a
k-converged energy -- and differ only in the reason tag; `CEILING`
alone is the non-converged verdict the producer (4e.5) retires.

```
function climb_next(rungs, state, config):
    # rungs: the material's computed {mesh, energy, gap}, sorted
    #   ascending; gap is the rung's band gap (eV), read for the
    #   metal test (4e.2), alongside the energy the stop test reads.
    # state: the per-material search state (bracket-refine only).
    # Returns (action, state').
    #
    # The metal test, ahead of every shape's own logic and ahead of
    #   any convergence work (DESIGN 3.12.3): if any computed rung
    #   reads gapless, stop and settle ON THAT RUNG -- a rough metal
    #   potential, not a k-converged energy.  A metal reads gap ~ 0
    #   from the floor up, so this usually fires on the opening rung;
    #   a near-metal that shows a small gap coarse and closes it
    #   finer fires on the rung where the gap first vanishes.
    #
    # rungs is sorted ascending by mesh, so scanning it in order and
    #   taking the FIRST match settles on the COARSEST gapless rung.
    #   That is the rule DESIGN 3.12.3 states, and it is not the same
    #   as the densest rung on the ladder: a confident opening grid
    #   resolves several rungs at once and a refine fill lands below
    #   rungs already computed, so the gapless rung need not be the
    #   last one.  Settling on the densest instead could settle on a
    #   rung that read a GAP, and the harvest re-reads that single
    #   rung (7.8 / 15.7) -- it would then see an insulator where
    #   this test saw a metal.  Taking the gapless rung makes the two
    #   agree by construction rather than by coincidence.
    #
    # A NEGATIVE metal_gap_threshold can never fire, since no band
    #   gap is negative -- that is how a curator asks for a known
    #   metal's every rung to be computed (DESIGN 3.12.3 / 3.12.6).
    #   No special case is needed for it here; it falls out of the
    #   comparison.
    metal_rung = first r in rungs with
        is_gapless(r, config.metal_gap_threshold)
    if metal_rung is not None:
        return METAL(metal_rung), state
    if config.mode == BRACKET_REFINE:
        return bracketRefineNext(rungs, state, config)
    # UNIT_STEP, or a GRID opening that did not converge and now
    #   continues as a unit-step climb (4e.4): stateless in rungs.
    return climbAction(rungs, config), state
```

```
function climbAction(rungs, config):
    # The unit-step climb (DESIGN 3.12.3): walk one rung at a time,
    # testing the whole accumulated ladder.  RUN one more, CONVERGED
    # at the flat interior rung, or CEILING.  It returns no METAL of
    # its own -- climb_next tests the gap before dispatching here, so
    # a metal never reaches this function.
    idx = pick_converged_climb(
        rungs, config.cell_atom_count, config.threshold,
        config.flat_needed)
    if idx is not None:
        return CONVERGED(rungs[idx])
    if at_ceiling(rungs[-1].mesh, config.max_count):
        return CEILING
    return RUN(climbOneRung(rungs[-1].mesh, config.classes,
                            config.recipMag))
```

The **bracket-refine** search (DESIGN 3.12.3) is a two-phase state
machine.  Its per-material `state`:

```
# newBracketRefineState(seed) = {
#   phase:     BRACKET,     # BRACKET | REFINE
#   stride:    1,           # current geometric stride (BRACKET)
#   endpoints: [seed],      # bracket endpoint meshes so far,
#                           #   ascending; endpoints[0] is the seed,
#                           #   endpoints[-1] the newest
#   lo: None, hi: None,     # the interval REFINE fills, as meshes
#   from_cap:  False }      # True iff this bracket runs up to the
#                           #   ceiling, so an empty refine is a
#                           #   CEILING stop, not a false bracket
```

```
function bracketRefineNext(rungs, state, config):
    # No metal test here: climb_next above applies it to every shape
    #   before dispatching, so by the time this runs no rung on the
    #   ladder is gapless.  The recursive resume at the foot of this
    #   function may therefore skip it too -- the rungs it re-judges
    #   are the same ones climb_next already read.
    if state.phase == BRACKET:
        top = state.endpoints[-1]
        if length(state.endpoints) == 1:
            # Only the seed is computed; launch the first stride
            #   (stride 1).  No flatness to test yet.
            return strideUp(state, 1, config)
        # Two or more endpoints.  The bracket test uses the LOOSER
        #   stride_threshold (4e.2); the refine below keeps the strict
        #   convergence threshold.  (No near-metal check here: a metal
        #   is caught by climb_next's gap test before this shape is
        #   dispatched at all, so before any stride is judged.)
        prev = state.endpoints[-2]
        if stride_is_flat(rung_at(rungs, prev), rung_at(rungs, top),
                          config.cell_atom_count,
                          config.stride_threshold):
            # First flat stride.  The converged rung lies at or just
            #   above the bottom of the flat stride, prev.  Fill
            #   flat_needed + 1 rungs above prev, so the persistence
            #   test has flat_needed interior candidates each with a
            #   computed neighbour on both sides (the two-sided test
            #   excludes a block's endpoints).  The + 1 matters because
            #   prev itself need not be settled: its own lower
            #   neighbour may still be moving, so the first rung the
            #   test can confirm is often prev + 1, and confirming
            #   flat_needed rungs from there needs a computed neighbour
            #   up through prev + flat_needed + 1.  Filling fewer would
            #   expose too few interior candidates, which a two-
            #   consecutive-flat search could never confirm.  If prev
            #   is the seed (the very first stride was flat) there is
            #   no lower endpoint either, so lo extends one rung below
            #   prev.
            hi = climbNRungs(prev, config.flat_needed + 1,
                             config.classes, config.recipMag)
            if length(state.endpoints) >= 3:
                lo = state.endpoints[-3]
            else:
                lo = descendOneRung(prev, config.classes,
                                    config.recipMag)
            return enterRefine(rungs, state, lo, hi, False, config)
        # Not flat: grow the stride geometrically and step up, unless
        #   the next endpoint would pass the ceiling -- then refine
        #   from the top endpoint up to the ceiling (DESIGN 3.12.3),
        #   so a convergence a stride jumped over just below the cap
        #   is still found.
        nextStride = min(2 * state.stride, config.max_stride)
        nxt = climbNRungs(top, nextStride, config.classes,
                          config.recipMag)
        if at_ceiling(nxt, config.max_count):
            return enterRefine(rungs, state, top,
                               ceilingMesh(top, config), True, config)
        return strideUp(state, nextStride, config)

    else:  # REFINE -- fill [lo, hi] lowest-first, TESTING as we go
        # Judge after each fill so a convergence low in the bracket
        #   stops the fill before the wide rungs above it are computed
        #   (DESIGN 3.12.3).  Test only the CONSECUTIVE block anchored
        #   at lo -- the run of computed rungs each one step up from
        #   the last -- not the whole [lo, hi] range: mid-fill the
        #   range still has gaps (a sparse bracket endpoint sitting
        #   above an unfilled rung), and the two-sided test would
        #   compare non-neighbours across such a gap and could read a
        #   false convergence.  lo is always computed by the time the
        #   first fill lands (nextFillMesh fills it first), so the
        #   anchor is safe.  Because the fill climbs from the bottom
        #   and this returns the SMALLEST passing rung, the mesh it
        #   converges on is exactly the one a full fill would have --
        #   only the rungs above it go uncomputed.
        block = consecutive_block(rungs, rung_at(rungs, state.lo),
                                  config.classes, config.recipMag)
        idx = pick_converged_climb(block, config.cell_atom_count,
                                   config.threshold, config.flat_needed)
        if idx is not None:
            return CONVERGED(block[idx]), state
        # Not verified yet: fill the next-lowest gap if any remains.
        gap = nextFillMesh(rungs, state.lo, state.hi,
                           config.classes, config.recipMag)
        if gap is not None:
            return RUN(gap), state              # keep filling
        # Interval fully filled and still nothing verified.
        if state.from_cap:
            return CEILING, state               # steep even at the cap
        # A coincidentally flat stride (an oscillating energy): no
        #   rung verified.  Resume striding from hi (DESIGN 3.12.3).
        return bracketRefineNext(
            rungs, newBracketRefineState(state.hi), config)
```

```
function strideUp(state, stride, config):
    # Launch the next bracket endpoint `stride` rungs above the top,
    # recording it on the endpoint list (DESIGN 3.12.2 / 3.12.3).
    nxt = climbNRungs(state.endpoints[-1], stride, config.classes,
                      config.recipMag)
    state' = state with endpoints = state.endpoints + [nxt],
             stride = stride
    return RUN(nxt), state'

function enterRefine(rungs, state, lo, hi, from_cap, config):
    # Switch to REFINE on [lo, hi] and launch the first fill mesh; if
    # the interval is already fully computed (its endpoints and
    # nothing between), judge it at once (DESIGN 3.12.3).
    state' = state with phase = REFINE, lo = lo, hi = hi,
             from_cap = from_cap
    gap = nextFillMesh(rungs, lo, hi, config.classes, config.recipMag)
    if gap is None:
        return bracketRefineNext(rungs, state', config)
    return RUN(gap), state'

function nextFillMesh(rungs, lo, hi, classes, recipMag):
    # The lowest ladder position in [lo, hi] not yet computed, or None
    # when the interval is fully filled (DESIGN 3.12.3, the fill).
    mesh = lo
    loop:
        if mesh not among [r.mesh for r in rungs]:
            return mesh
        if mesh == hi:
            return None
        mesh = climbOneRung(mesh, classes, recipMag)

function ceilingMesh(fromMesh, config):
    # The first mesh at or above the per-axis ceiling, climbing from
    # `fromMesh` -- the upper bound of an up-to-ceiling refine (3.12.3).
    mesh = fromMesh
    while not at_ceiling(mesh, config.max_count):
        mesh = climbOneRung(mesh, config.classes, config.recipMag)
    return mesh

function rung_at(rungs, mesh):
    # The computed {mesh, energy} at `mesh` (a bracket endpoint is
    # always already computed when its stride is tested).
    return the r in rungs with r.mesh == mesh
```

`meshSize(mesh)` is the full-mesh point count (product of the axial
counts), the same monotone key the ladder is sorted by (4e.6), so a
point-count range selects exactly the consecutive block the fill
produced.

### 4e.4 Seeding, and the three search modes

```
function initial_meshes(density, config):
    # The mesh(es) to run in the first round (DESIGN 3.12.4/3.12.5).
    # The seed DENSITY -- the prediction, or the wide-grid floor when
    # under-trained (7.9) -- picks a mesh via 4c.2; the mode decides
    # whether the first round is a parallel grid or a single rung.
    # (The producer resolves the confidence policy into `config`
    # first, so seeding takes only the density, not the prediction.)
    seed = selectAxialCounts(density, config.recipMag,
                             config.recipCellVolume, config.classes)

    if config.mode == PARALLEL_GRID:        # confident (Q3)
        # The seed plus grid_width rungs on each side, all laid
        # down in the first round and judged as one grid.
        meshes = [seed]
        lo = seed
        hi = seed
        repeat config.grid_width times:
            lo = descendOneRung(lo, config.classes, config.recipMag)
            hi = climbOneRung(hi, config.classes, config.recipMag)
            meshes = [lo] + meshes + [hi]
        return distinct(meshes)

    else:                     # BRACKET_REFINE or UNIT_STEP: a climb
        # Begin below the prediction so the seed acquires a lower
        # neighbour, then climb upward.  start_offset grows as
        # confidence falls (a weaker prediction starts lower).  Both
        # climbs open on this single rung; they differ only in the
        # action (4e.3) -- bracket-refine strides, unit-step walks.
        start = seed
        repeat config.start_offset times:
            start = descendOneRung(start, config.classes,
                                   config.recipMag)
        # Crystalline floor (DESIGN 3.12.4): no crystalline material
        # converges on a mesh coarser than the floor rung, so a cold
        # bootstrap that would open below it is lifted up to it -- out
        # of the unreliable coarse regime the near-metal bail (4e.3)
        # must otherwise guard against.  config.opening_floor is the
        # floor mesh for a crystalline solid (built once in the config,
        # 11.4) or None for a non-crystalline one, which seeds at or
        # near Gamma by convention (7.9) and must not be floored up.  A
        # warm seed already above the floor is untouched.
        if config.opening_floor is not None
           and meshSize(config.opening_floor) > meshSize(start):
            start = config.opening_floor
        return [start]


function newSearchState(config, opening_meshes):
    # The per-material search state converge_by_climb (4e.5) threads.
    # Only the bracket-refine climb is stateful (4e.3); the grid and
    # the unit-step climb carry an empty state they never read.  A
    # climb's seed is its single opening mesh; a grid seeds no state.
    if config.mode == BRACKET_REFINE:
        return newBracketRefineState(opening_meshes[0])
    return EMPTY_STATE
```

`config.mode`, `config.flat_needed`, `config.grid_width`,
`config.start_offset`, and -- for the bracket-refine climb --
`config.max_stride` are set from `prediction.confidence` and the
curator's chosen climb shape by a small policy the implementation
tunes (DESIGN 3.12.6): high confidence selects `PARALLEL_GRID`,
`flat_needed = 1`, a narrow grid; low or under-trained confidence
selects a climb -- `BRACKET_REFINE` by default, or `UNIT_STEP`
when the curator pins the fine shape -- with `flat_needed = 2`
and a lower start.  An under-trained prediction (7.6) starts the
climb from the wide-grid floor rather than a predicted seed (7.9).
`max_stride` caps the geometric stride, which keeps the bracket a
refine has to fill small (4e.3 / DESIGN 3.12.3).

`config.stride_threshold` -- the LOOSER threshold the bracket test
uses (4e.2 / 4e.3) -- is assembled where the producer builds the
config (11.4 / build_climb_config): it is the solid's strict
`kpoint_convergence_threshold` multiplied by the database-wide
`stride_flatness_multiple` knob (>= 1, default a small multiple to
be fixed by experiment, DESIGN 3.12.6).  The strict threshold
stays on `config.threshold` for the refine; only the bracket
stride test reads the looser one.  `config.metal_gap_threshold` --
the eV band gap at or below which a rung reads as gapless (4e.2 /
4e.3) -- is the database-wide `metal_gap_threshold` knob taken
directly: an absolute gap in eV, not a multiple of the convergence
threshold (DESIGN 3.12.3 / 3.12.6).  `config.opening_floor` -- the
crystalline
climb's floor rung (4e.4 / DESIGN 3.12.4) -- is built once where the
producer builds the config (11.4 / build_climb_config): for a
crystalline solid it is `crystallineFloorMesh`, whose densest axis
holds `crystalline_floor_axis_count` points and whose other axes
scale down by their `|b_i|` ratios, so it is `[4,4,4]` on a cubic
cell and never exceeds the cap on any axis of an anisotropic one;
for a non-crystalline solid it is None.  Because the climb never
opens below that rung, the gap test reads a trustworthy gap at
every rung and needs no coarse-mesh guard of its own (4e.3).

The numeric knobs that policy reads -- the `confidence_high`
threshold, the two `flat_needed` counts, `grid_width`, the two
`start_offset` values, `max_stride`, the climb-shape choice, the
`stride_flatness_multiple`, the `metal_gap_threshold`, the
`crystalline_floor_axis_count`, and the per-axis `max_count`
ceiling -- are config, not constants (Principle 11).  They are sourced from the
manifest `[harvest.kpoint_climb]` sub-table (DESIGN 5.7 / 3.12.6),
each knob falling back to a documented provisional default when the
sub-table or that knob is omitted.  The producer resolves them once
per run by merging the sub-table over the provisional defaults into
a `PolicyThresholds` bundle plus `max_count`; the manifest reader
validates the sub-table's keys against the known knob names
(`KPOINT_CLIMB_KEYS`), so a mistyped knob fails loudly at load
rather than silently taking a default.  The one knob with a
restricted VALUE, `climb_shape`, is checked too: the merge rejects
any value that is not one of the known climb shapes (`BRACKET_REFINE`
or `UNIT_STEP`), so a typo like `"unit-step"` fails loudly rather
than falling through to a default shape.  The
`stride_flatness_multiple` is likewise checked to be `>= 1`, since
a value below one would invert its meaning (a stricter-than-
convergence bracket); and `crystalline_floor_axis_count` is
checked `>= 1` as a per-axis count.  `metal_gap_threshold` is
NOT range-checked: any real value is meaningful.  It is an
absolute band gap in eV, and a negative one is the documented way
to disable the metal test for a diagnostic ladder, since no band
gap is negative (DESIGN 3.12.3 / 3.12.6).  A `> 0` check here
would reject exactly the setting the design tells a curator to
use.  The provisional default
values themselves are still to be fixed by the seed experiment
(3.12.6).

### 4e.5 Concurrent orchestration across materials

```
function converge_by_climb(materials, configs, seed_densities,
                           dispatcher, on_non_converged):
    # Drive every material through the climb to a verdict -- one of
    # CONVERGED (the energy went flat), METAL (a rung read gapless,
    # 3.12.3) or NOT_CONVERGED (a ceiling, or a rung that failed to
    # run).  Returns (outcomes, rungs, verdicts): outcomes[m] is the
    # settled Rung or the NON_CONVERGED sentinel, verdicts[m] is the
    # REASON, kept because CONVERGED and METAL both produce a settled
    # rung and are NOT interchangeable downstream (DESIGN 5.7).
    # Discarding the reason here is what forced every later stage to
    # re-derive the classification from whatever evidence it happened
    # to hold -- and the harvest holds only ONE rung, whose apparent
    # gap on a discrete mesh is close to a coin toss (DESIGN 1.6).
    # Serial within a material, concurrent across, and NO
    # material waits on another: a chain climbs on the instant its
    # own rung lands (DESIGN 3.12.5).  The injected `dispatcher`
    # owns the in-flight set so this loop tracks only its per-
    # material ladders (Principle 12); it exposes two calls (4e.7):
    #   dispatcher.send(mesh_lists) -- launch one calc per (material,
    #     mesh) WITHOUT waiting (send_off, 13.5).
    #   dispatcher.next_rung() -- block until the next rung lands and
    #     return (material, result), where result is a {mesh, energy,
    #     gap}
    #     Rung or the FAILED marker for a rung that did not complete
    #     (7.7).
    # seed_densities[m] is m's round-0 seed density (the prediction,
    # or the wide-grid floor when under-trained, 3.12.4 / 7.9); the
    # confidence policy is already resolved into configs[m].
    # on_non_converged(m) tags a prediction mismatch (7.8 3d); it is
    # injected so this loop stays free of the workspace.

    rungs    = { m: [] for m in materials }
    search   = {}                  # per-material search state (4e.4)
    outcomes = {}
    verdicts = {}                  # m -> CONVERGED | METAL |
                                   #      NOT_CONVERGED
    active   = set(materials)
    in_air   = {}                  # rungs still in flight, per m
    opening  = set(materials)      # still in the opening (grid) phase

    # retire m with a settled rung (or the NON_CONVERGED sentinel)
    #   AND its reason, then drop it from the active set.  One place
    #   writes both, so an outcome can never be recorded without the
    #   reason that produced it.  A non-converged stop also tags the
    #   prediction mismatch (7.8 3d).
    function retire(m, outcome, verdict):
        outcomes[m] = outcome
        verdicts[m] = verdict
        if verdict is NOT_CONVERGED:
            on_non_converged(m)
        active.discard(m)

    # judge m's ladder (climb_next, 4e.3) and either retire it or
    #   launch its single next rung.  climb_next threads the per-
    #   material search state, so the bracket-refine phase persists
    #   across landings; the grid and unit-step climbs ignore it.
    function judge(m):
        (action, search[m]) = climb_next(rungs[m], search[m],
                                          configs[m])
        if action is CONVERGED or action is METAL:
            # Both record a settled rung -- a METAL's is a rough metal
            #   potential (DESIGN 3.12.3), a CONVERGED's a k-converged
            #   insulator energy -- and both leave active with no
            #   mismatch tag.  They are told apart by the verdict, and
            #   ONLY by it: nothing about the rung itself says which
            #   kind of stop produced it.
            retire(m, action.rung,
                   METAL if action is METAL else CONVERGED)
        elif action is CEILING:
            retire(m, NON_CONVERGED, NOT_CONVERGED)  # 7.8 3d; a hard
            #   insulator still steep at the count ceiling, dropped.
        else:                                        # RUN(mesh)
            dispatcher.send({ m: [action.mesh] })
            in_air[m] += 1

    # Seed every material's opening rung or grid at once
    #   (initial_meshes, 4e.4): one rung for a climb, a small grid
    #   for the confident mode (3.12.6).
    first = { m: initial_meshes(seed_densities[m], configs[m])
              for m in materials }
    for m in materials:
        # The search state (4e.4) is stateful only for the bracket-
        #   refine climb, seeded from its opening rung.
        search[m] = newSearchState(configs[m], first[m])
        in_air[m] = length(first[m])
    dispatcher.send(first)

    # Collect rungs as they land, in landing order, until nothing is
    #   in flight.  Each landing advances exactly the one material it
    #   belongs to; the others are untouched, so no chain is paced by
    #   another.
    while sum(in_air) > 0:
        (m, result) = dispatcher.next_rung()
        in_air[m] -= 1
        if result is not FAILED:
            rungs[m] = merge_distinct(rungs[m], [result])

        if m in opening:
            # The confident mode's opening grid is judged as a group,
            #   so wait until the WHOLE grid has resolved, then judge
            #   on whatever landed.  A material whose entire opening
            #   failed has no rung to stand on (run failure, 7.7).  A
            #   climb's opening is a single rung, so it is judged at
            #   once.
            if in_air[m] > 0:
                continue
            opening.discard(m)
            if rungs[m] is empty:
                retire(m, NON_CONVERGED,
                       NOT_CONVERGED)                # run failure
            else:
                judge(m)
        else:
            # A continuation is exactly one rung.  If it failed to
            #   run the climb cannot advance, so stop the material
            #   rather than re-dispatch it forever (7.7); otherwise
            #   judge the extended ladder.
            if result is FAILED:
                retire(m, NON_CONVERGED,
                       NOT_CONVERGED)                # run failure
            else:
                judge(m)

    return outcomes, rungs, verdicts
```

No chain ever waits on another: a material advances the instant
its own rung lands and drops out of `active` the moment it
converges or hits its ceiling, so a late, expensive chain never
holds back the ones already done (DESIGN 3.12.5).  A material has
at most its opening grid in flight and, after that, exactly one
rung, so once a material is judged nothing further lands for it.
The dispatch core (13) stays domain-ignorant: it launches the
meshes handed to it and reports energies as they finish; the
choice of the next mesh lives entirely here.

### 4e.6 Recording the converged rung

```
function record_converged(rung, rungs, config):
    # Build the DENSITY / MESH / GRID harvest inputs for a converged
    # CLIMB material; build_entry (15.7) adds the gap, magnetization,
    # sub-model, and provenance around them.  `rung` is the converged
    # rung, `rungs` its ascending distinct-mesh ladder.  The dataspace
    # key is a DENSITY; the mesh is stored exact alongside it (DESIGN
    # 3.12.4 / Q4).  The density a mesh represents is its full-mesh
    # volume density, product(mesh) / recipCellVolume -- self-
    # consistent with 4c.2, so a future prediction of this density
    # reproduces this mesh in this cell.  (m and prediction are the
    # caller's to thread into build_entry; record_converged needs
    # only the rungs and the cell's reciprocal volume.)
    converged_density = product(rung.mesh) / config.recipCellVolume
    # The stored flatness trace is the CONSECUTIVE block of the ladder
    # around the converged rung -- the rungs the two-sided test
    # actually compared.  For the unit-step climb and the grid that is
    # the whole of `rungs`; for the bracket-refine climb it is the
    # filled bracket, dropping the sparse bracket endpoints below it
    # (search scaffolding, DESIGN 3.12.3).  Recording only the
    # consecutive block is what lets auto_promote_ok (15.7 / 7.8)
    # re-judge on adjacent meshes -- a sparse endpoint left in could
    # make the two-sided test read a false early convergence.
    trace = consecutive_block(rungs, rung, config.classes,
                              config.recipMag)
    return {
        converged_kpoint_density = converged_density,
        converged_mesh           = rung.mesh,       # 7.2 (Q4)
        # Ascending because `trace` is, and product(mesh) rises along
        # the ladder.
        grid_values   = [product(r.mesh) / config.recipCellVolume
                         for r in trace],
        grid_energies = [r.energy for r in trace],
    }


function consecutive_block(rungs, rung, classes, recipMag):
    # The maximal run of `rungs` whose meshes are consecutive ladder
    # positions (each one climbOneRung from the last) and that contains
    # `rung` (DESIGN 3.12.3).  Walks down then up from `rung` while the
    # immediate neighbour is present; climbOneRung(descendOneRung(m)) ==
    # m makes descendOneRung the exact one-below step (4e.1).
    by_mesh = { r.mesh : r for r in rungs }
    block   = [rung]
    m = rung.mesh                               # walk down
    loop:
        below = descendOneRung(m, classes, recipMag)
        if below == m or below not in by_mesh:
            break
        prepend by_mesh[below] to block
        m = below
    m = rung.mesh                               # walk up
    loop:
        above = climbOneRung(m, classes, recipMag)
        if above not in by_mesh:
            break
        append by_mesh[above] to block
        m = above
    return block
```

`build_entry` (15.7) gains the `converged_mesh` field on the
verification block; it reads the exact mesh from the chosen rung's
`result.toml` -- the same source in both harvests, since both hand
`build_entry` that rung's result -- and the emitter (15.4) writes
it when present.  `record_converged` therefore need not surface a
mesh into the entry; it supplies only the density and the flatness
ladder, and build_entry recovers the exact mesh from the result.
Everything else in the guidance schema and predictor is unchanged
(DESIGN 3.12.6).

### 4e.7 Dispatching a mesh (DESIGN 7.7)

The climb searches in mesh space, so a rung is dispatched as an
EXPLICIT mesh, not a density.  Three small pieces bridge a mesh to
a run and back: the calc-tag encoding, the predict-only builder that
seeds the climb, and the climb dispatcher `converge_by_climb` (4e.5)
drives.  All three are specified in DESIGN 7.7.

```
function encodeMeshValue(mesh):        # DESIGN 6.2.4 / 7.7
    # A mesh's calc-tag value token: the three axial counts joined
    # by hyphens.  Counts are positive integers, so the token stays
    # slug-safe ([a-z0-9-]).
    return str(mesh[0]) + "-" + str(mesh[1]) + "-" + str(mesh[2])

function decodeMeshValue(token):
    # Invert encodeMeshValue: "4-4-4" -> [4, 4, 4].
    return [int(part) for part in split(token, "-")]


function build_mesh_unit(structure, options, mesh, id, record):
    # One explicit-mesh convergence unit (DESIGN 7.7 / 6.2.1).
    # `scfkp` is the makeinput key for an explicit axial-count mesh
    # (a style-code-1 k-point file); `kpt-mesh` is its calc-tag axis.
    # The cache identity is the same one the density units used
    # (6.2.1), so a mesh re-run in a later round is a cache hit and
    # costs nothing.
    #
    # `record` is where the build identity travels (DESIGN 6.2.4 /
    # 6.2.10): a fact ABOUT the run, not an input TO it, so it must
    # not ride in `options` -- every key there is a real tool input,
    # which is what keeps makeinput's strict unknown-key check a
    # pure typo backstop.  The driver stamps it into status.toml at
    # launch (13.5) and the wingbeat echoes it into result.toml
    # (13.2).  Without it set HERE the whole recorded-not-compared
    # path is empty: the reuse plan would name no build and a
    # guidance entry's provenance would read "unknown" forever.
    unit_options = copy(options)
    unit_options["scfkp"] = mesh                 # [a, b, c]
    calc = buildCalcTag({ "kpt-mesh": encodeMeshValue(mesh) })
    return CalcUnit(id=id, calc=calc, structure=structure,
                    options=unit_options, wingbeat="imago",
                    record=record,
                    key_fields=standardKeyFields(structure, options))


function predict_kpoint_density(structure, dataspace, system_type,
                                submodel, center,
                                harvest_thresholds):
    # The prediction HALF of the former grid builder (7.7 steps 1-2
    # and 5): signature -> predict -> PredictionRecord.  It lays NO
    # grid -- the climb seeds from the density and picks its mode and
    # persistence from the confidence (3.12.4 / 3.12.6).  A curator-
    # pinned `center` bypasses the predictor exactly as before
    # (5.7 / 6.2.9).  Returns the seed density, the confidence and
    # under-trained flag the policy reads, and the record the harvest
    # recovers (7.8).
    sig = computeSignature(load(structure), system_type,
                           dataspace.group_table)
    if center is not None:
        result = None                            # curator override
        density = center
        confidence = 1.0
        under_trained = false
        policy = "curator_override"
    else:
        result = predict(dataspace, sig, submodel.basis,
                         submodel.functional,
                         submodel.kpoint_integration)
        density = result.predicted_kpoint_density
        confidence = result.confidence
        under_trained = result.is_under_trained
        policy = "predict_then_climb"
    # Named `prediction`, not `record`: `record` is the unit's
    #   build-identity bookkeeping in the neighbouring builders
    #   (4e.7 / DESIGN 6.2.4), and the two are unrelated.
    #   `harvest_thresholds` carries the two resolved manifest knobs
    #   the harvest cannot look up for itself -- the grid-flatness
    #   tolerance and the metal gap cut (15.6) -- so they are stamped
    #   here, on the one per-structure record the harvest recovers.
    prediction = buildPredictionRecord(policy, density, confidence,
                                       under_trained, result, sig,
                                       system_type, submodel,
                                       harvest_thresholds)
    return density, confidence, under_trained, prediction


function make_climb_dispatcher(structures, options_by_material,
                               workspace, parsl_config, executor,
                               force, record, tidy_run = False,
                               scratch_root = "",
                               prune_problems = None):
    # Build the dispatcher converge_by_climb (4e.5) drives, closing
    # over each material's structure and options, the workspace root,
    # the resolved Config (13.7), and the ONE shared executor every
    # send runs under (make_executor, 13.5): the pre-flight loen batch
    # and every climb rung run beneath the SAME executor, so the whole
    # run rides one warm pool (DESIGN 6.2.11) and lands in one tree.
    # `force` bypasses the run-reuse cache exactly as the pre-flight
    # dispatch does.  The material key doubles as the unit id
    # (materials ARE the reference ids the producer already uses).
    # `record` is the producer's per-run bookkeeping, in practice
    # `{imago_commit: <sha>}`, handed to every unit this dispatcher
    # builds; ONE value for the whole build, since it describes the
    # producer's run and not any one material (DESIGN 6.2.4).
    #
    # ONE flight spans the whole climb -- its root is the workspace --
    #   and its unit list ACCRETES as rungs are decided.  Each send
    #   re-serializes the flight, so flight.toml records every rung
    #   asked for (13.1), and any mesh already run is a cache hit
    #   (6.2.5).  The dispatcher owns the in-flight set and a small
    #   map from each launched unit to its (material, mesh), so an
    #   energy routes back without re-decoding the calc tag.
    flight = Flight(units = [], root = workspace,
                    parsl_config = parsl_config,
                    sweep = Sweep(varied = ("kpt-mesh",), fixed = {}))
    outstanding = []          # (unit, future) -- the in-flight rungs
    origin = {}               # unit identity -> (material, mesh)

    # Layer (b) (DESIGN 6.2.12).  With --tidy-run the flight carries
    #   the producer's prune callback (11.4), so each rung's scratch
    #   goes as that rung lands rather than after the climb ends.
    #   This is the flight that matters for it: the climb dispatches
    #   many rungs per solid, and is the phase long enough to fill
    #   scratch before it finishes.  The callback reads flight.units
    #   at call time, which is why the accreting list above is safe
    #   to hand it now.
    if tidy_run:
        flight.on_outcome = make_prune_callback(
            flight, workspace, scratch_root, prune_problems)

    # send: build one unit per requested mesh, remember its origin,
    #   append it to the flight's growing list, prepare ONLY the new
    #   units (6.2.5), and launch just them (send_off re-serializes
    #   the whole flight, 13.5).
    function send(mesh_lists):
        new_units = []
        for m in mesh_lists:
            for mesh in mesh_lists[m]:
                unit = build_mesh_unit(structures[m],
                                       options_by_material[m], mesh,
                                       id = m, record = record)
                origin[identity(unit)] = (m, mesh)
                append(new_units, unit)
                append(flight.units, unit)
        prepareUnits(flight, new_units)          # driver-side (6.2.5)
        launched = send_off(flight, new_units,   # phase 1, 13.5
                            executor, force)
        outstanding.extend(launched)

    # next_rung: block until the next rung lands (collect_next, 13.5),
    #   translate it to (material, Rung-or-FAILED), and return.  A
    #   unit that did not complete is a run failure the climb stops on
    #   (7.7); a landed mesh must equal the one requested (7.7), or
    #   makeinput/imago silently changed it -- fail loudly.
    function next_rung():
        (unit, entry, remaining) = collect_next(flight, outstanding)
        outstanding = remaining
        (m, mesh) = origin[identity(unit)]
        # TWO different questions, answered in two places.  The
        #   flight entry says whether the JOB completed; res.converged
        #   says whether the SCF reached its own fixed point.  A
        #   NOT_CONVERGED run does both -- exits cleanly AND writes a
        #   total energy -- so it passes the first test and its energy
        #   is indistinguishable from a real one once it is a number
        #   on a ladder (DESIGN 5.7).
        if entry.status != "done":
            return (m, FAILED)
        res = readResult(unit)                   # result.toml (6.1.2)
        assert res.kpoint_mesh == mesh           # honoured exactly
        # An unconverged energy is wherever the iteration happened to
        #   stop, so a flatness test over it asks the wrong question:
        #   it wants energy that has stopped moving with the MESH.
        #   Such a rung is treated as one that did not run, which
        #   stops the material.  Dropping it and climbing on was
        #   rejected -- the next mesh is chosen FROM the ladder, so a
        #   ladder that does not grow re-requests the same mesh
        #   forever.  Only an EXPLICIT false drops it: a result.toml
        #   with no such field cannot be judged and is kept, the same
        #   side taken on a missing gap (4e.2).
        if res.converged is false:
            return (m, FAILED)
        return (m, Rung(mesh, res.total_energy))

    return dispatcher(send = send, next_rung = next_rung)
```

The producer builds each rung's mesh with `build_mesh_unit`
(4e.7) as the climb chooses it, so the convergence search needs
no single up-front flight of grid points: `predict_kpoint_density`
(4e.7) supplies the seed, and the dispatcher above launches and
collects the rungs one at a time.

---

