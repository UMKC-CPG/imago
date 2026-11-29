#### 6.2.12 Scratch reclamation

A finished run directory holds two very different kinds of
file, and the difference is almost entirely one of size.
The **kept** tier lives in the run directory itself: the
staged inputs, `result.toml`, `status.toml`,
`cache_key.toml`, the SCF potential, the descriptor, the
log.  The **scratch** tier lives behind the `intermediate`
symlink, which `imago.py` creates pointing at a temporary
area (typically a fast local or scratch filesystem), and
holds the engine's working files -- above all the HDF5 that
carries the wavefunctions.

Measured on a seed-scale producer run, the split is stark:
scratch was **99.7%** of the bytes (3.17 GB of 3.2 GB, about
25 MB per calculation, essentially all HDF5), against 222 KB
of kept files per calculation.  Everything else in scratch
was numbered copies of files the run had already written
home.  So reclaiming scratch is nearly all of the available
saving, and reclaiming anything else is nearly none of it.

**Why this is safe, and how we know.**  Two consumers could
in principle be broken by removing scratch, and neither is:

- The **harvest** reads only paths recorded in
  `result.toml`'s `outputs` table, and every one of them
  -- the energy, the iteration count, the SCF potential,
  the expanded structure, the `datSkl.map`, the log --
  resolves inside the run directory.  None points through
  `intermediate`.
- The **run-reuse cache** (6.2.5) decides a hit from
  `status.toml` and `cache_key.toml` alone.  Scratch is
  never consulted, so a pruned run still hits.

Those two facts are what make reclamation a tidying
operation rather than a destructive one: a pruned run
directory answers every question the producer ever asks of
it.  They are properties of the current design, though, not
laws, so a client that starts reading through
`intermediate` must say so (below) rather than discover the
loss later.

**Mechanism and policy, split as the cache is.**  Section
6.2.5 already divides the cache into a kaleidoscope
mechanism and a client-supplied key, because only the
client knows what defines identity for its calculations.
Reclamation divides the same way, and for the same reason:

- *Mechanism (the reclamation tool).*  Walk a root,
  resolve each run directory's `intermediate` target, and
  remove what a policy marks reclaimable -- with the
  dry-run preview, the reporting, and the refusal rules
  below.
- *Policy (client).*  Decide **when** a unit's scratch is
  reclaimable.  Only the client knows whether a finished
  run is finished *with*: the k-point producer is done
  with a rung the moment its `result.toml` lands, while a
  client that post-processes wavefunctions into a density
  of states needs the HDF5 until that step has run.

**Where the mechanism lives, and why not in the
dispatcher.**  The *split* above is the cache's, but the
*placement* is not: the cache mechanism sits inside
kaleidoscope, while this one sits beside it, in a tool of
its own (layer (c) below).  The reason is what reclamation
has to know.  It reads imago's own names -- the
`intermediate` link, the lock file, the wording of the
completion line -- out of `imago.py` rather than
re-spelling them, so that a rename in the engine cannot
silently desync the recognizer.  That is engine knowledge,
and within kaleidoscope there is exactly one place engine
knowledge is allowed: the **wingbeat**, the pluggable piece
that knows how to run one unit.  The dispatch core beneath
it -- the driver and the data model -- names no imago file
at all, which is what would let a different engine be flown
by the same dispatcher.  This is Principle 9 exactly:
domain-specific machinery lives at the adapter layer, and
the flight layer is ordinary scientific Python.  Principle
12 says the matching thing from the other side, naming the
wingbeat as where per-unit domain iteration belongs.
Reclamation is not
a way of running a unit, so it is not a wingbeat; and
putting it in the core would place engine knowledge in the
one layer that must not carry any.  It therefore lives
outside kaleidoscope altogether, and each of the three
layers below reaches it from the *client* side rather than
from within a flight.

A policy is handed `(run_dir, target)`: the run directory
and its already-resolved scratch.  The second argument is
part of the contract because one of the built-in policies
must look *inside* the scratch to decide (the job tree's,
below), and a client is no worse off for being given the
path it is judging.

Each kind of root supplies the default that fits it, and a
client overrides by passing its own.  For a workspace the
default is the conservative one -- reclaimable when the
status is `done` and `result.toml` exists.

**Two kinds of root, one contract per call.**  A
kaleidoscope workspace is not the only place imago scratch
accumulates, and it is not even the common one.  Every
ordinary `imago.py` run -- a student's job directory, a
hand-driven convergence test -- plants the same
`intermediate` link and leaves the same tens of megabytes
behind it.  Those runs sit in a **job tree**: run
directories with no `wingbeats/` and no flight above them.
Reclamation recognizes both roots and decides which it has
by looking rather than by being told:

- a root holding `wingbeats/` is a **workspace**;
- a root with no `wingbeats/` but `intermediate` links
  somewhere below it is a **job tree**;
- a root with neither is not a reclamation target, and is
  refused.

One call handles exactly one kind.  Mixing them in a single
report would gather two different safety contracts under
one set of totals, and the contracts really do differ --
which is the next point.

**The job tree has no `status.toml`, but it is not without
evidence.**  Workspace reclamation rests on a unit
declaring itself `done`.  A hand run writes no
`status.toml` and no `result.toml`, so that authority is
absent -- but the run is not silent, because a hand run is
not a separate code path.  The CLI is a thin wrapper over
the same callable core (6.1.3), so an `imago.py` run in a
job directory leaves the same two traces every kaleidoscope
unit does:

- **`imagoLock`, inside the scratch itself.**  It is
  created before any work begins and removed in the
  cleanup that always runs, so its presence means the run
  either owns the directory now or died without releasing
  it.  Either way the scratch is not ours to take.
- **`Program Sequence Complete.` in `runtime`.**  The
  driver appends it as it closes the log.

Both traces are `imago.py`'s to define, not the cleanup
tool's to guess.  The lock name, the log name, and the
completion marker are read from `imago.py` directly rather
than re-spelled as literals here, so that a change to how
the engine names or marks a run cannot silently desync the
recognizer.  The failure would be in the safe direction --
"absence of evidence is refusal" means an unrecognized
marker refuses rather than deletes -- but it would be
silent, and a silent refusal of everything is harder to
diagnose than a mismatch that fails loudly.

Requiring *both* is what makes the test sound.  The lock is
released a moment before the marker is written, so each
covers the other's blind spot, and together they close the
window a bare staleness test would leave open: a run
starting *now* takes the lock before it writes anything, so
a reclamation racing it is refused rather than mis-timed.
No arbitrary "old enough" threshold is needed anywhere.

Two details decide whether this works in practice.  The
`runtime` log is opened in **append** mode, so a directory
run four times holds four markers, and only the *last*
non-blank line describes the *current* state -- a run
interrupted after three good ones ends in something else
entirely.  The test therefore reads the tail, never
`grep`.  And the marker is written from a `finally`, so it
records that the driver reached cleanup, not that the
calculation succeeded: a run that failed but exited tidily
is reclaimable here, where the workspace contract would
have preserved it for the curator by finding no
`result.toml`.  That is the one place the two contracts
genuinely disagree, and a job tree has no success signal
with which to close the gap.  `--older-than` is the lever
for anyone who wants recent failures kept.

That age filter must be measured correctly, which is
subtler than it looks: the mtime of the scratch *directory*
moves only when entries are added to or removed from it, so
a job that has spent a week writing into an
already-created HDF5 still presents a week-old directory.
Age is therefore the newest mtime anywhere in the tree,
never the top directory's.  The size walk already visits
every file, so one pass yields both.

**Five refusals that hold for every root.**  Reclamation
deletes, so it is defined by what it will not do.  These
five apply to a workspace and a job tree alike; the job
tree then adds two more of its own:

1. **Never delete the run directory, only scratch.**  The
   kept tier is the record of the calculation and is two
   orders of magnitude smaller than the saving; there is
   no case for touching it.  The `intermediate` symlink
   itself is left in place, dangling, so the run directory
   still shows where its scratch was.
2. **Never delete a unit that is not finished.**  A
   `running` or `queued` status means the engine may still
   be writing, and a missing `result.toml` means the run
   produced nothing to keep.  Both are skipped and
   reported rather than pruned, since the second is
   usually the state a curator most wants to investigate.
3. **Never follow a link out of the scratch area.**  The
   target is resolved and checked to be under the scratch
   root before anything is removed.  An `intermediate`
   pointing somewhere unexpected -- the `FIXME` rename
   `imago.py` performs when a link is stale is one way it
   happens -- is reported and skipped.  A cleanup tool
   that can be redirected by a symlink is a hazard, not a
   convenience.
4. **Never descend through a symlink while walking.**  The
   third refusal guards where scratch may *be*; this one
   guards what is even *considered*.  `intermediate` is
   itself a symlink into the scratch area, so a walk that
   followed links would leave the root, find whatever lives
   over there, and could plan a removal outside the tree
   it was pointed at.  The walk therefore skips every
   symlinked subdirectory, which keeps the set of
   candidate run directories inside the root it was given
   by construction rather than by later checking.
5. **Never remove a scratch tree holding another run's
   scratch.**  Scratch mirrors the run directory's path,
   so a run nested inside another -- a `debug/`
   subdirectory of a job that was itself run in place --
   has its scratch nested inside the outer run's scratch
   too.  Removing the outer tree would take the inner one
   with it: at best double-counting the saving, at worst
   deleting the working files of a run the refusals above
   had just declined to touch, which turns refusal 2 into
   a formality.  The outer tree is skipped while any other
   run's scratch lies within it, and named as such.  Once
   the inner ones are reclaimed a second pass takes the
   outer, so nothing is lost -- only deferred.

   The containment test looks at *every* run directory the
   walk found, not merely the ones this call selected: a
   filter that excluded the inner run would otherwise let
   the outer removal delete it as collateral, which is
   precisely the case the refusal exists to stop.

**Two further refusals, for the job-tree contract.**

6. **Never reclaim a run that has not declared it
   finished.**  A hand run is reclaimable only when its
   scratch holds no `imagoLock` *and* the last non-blank
   line of its `runtime` log is the completion marker.
   Absence of evidence is refusal, not permission: a run
   directory with no `runtime` at all, or one whose log
   ends mid-stream, is reported and left alone.
7. **Never descend into a workspace from a job tree.**  A
   job tree may hold a workspace far below it, and walking
   in would apply the presumption-based contract to units
   that have a provable one.  Such directories are not
   descended, and every one is named in the report, so the
   bytes deliberately left behind stay visible instead of
   vanishing from the accounting.

**Dry run is the default.**  The tool previews what it
would remove, with sizes, and removes nothing until asked.
An operation whose entire purpose is deletion should make
the destructive path the one the user typed deliberately.

**Three layers, one code path.**  The logic lives in one
place and is reached three ways:

- (c) A **standalone tool**, the home of the logic:
  selective over a workspace by unit and by calc kind,
  over a job tree by path, and over either by age, with
  the preview and the refusals above.  This is what a user
  runs to reclaim a finished campaign, or to sweep up
  after a season of hand runs.
- (a) The producer's **`--clean-after`**, which calls that
  same logic once its harvest completes.  It supplies only
  the workspace and leans on the default policy to gate
  each unit, rather than naming the harvested units: the
  policy is the same "spent once `done` with a
  `result.toml`" rule the producer would apply anyway, so
  the two cannot diverge, and a unit the flight left
  unfinished is preserved rather than swept up as a side
  effect of the harvest.
- (b) **Prune-as-you-go**, which applies the client policy
  as the flight advances rather than after it ends,
  discarding a unit's superseded scratch while later units
  are still running.  It matters for a campaign large
  enough to exhaust scratch mid-flight.  There is no fixed
  headroom to name here: `$IMAGO_TEMP` has no per-user
  quota, so the ceiling is whatever a *shared* filesystem
  happens to have free -- unguaranteed, not the user's to
  count on, and reduced by everyone else's jobs at the
  same time.  That is a stronger reason to prune in flight
  than a generous private allowance would be, not a weaker
  one: a campaign cannot know in advance how much room it
  will actually get.  As in (a), the producer names no
  policy of its own and leans on the default -- a unit is
  spent once it is `done` with a `result.toml` -- so the
  in-flight prune, the post-harvest sweep, and the
  standalone tool all judge a workspace by one rule.  A
  client whose units are not spent that early passes its
  own, which is the whole reason the policy is an argument.
  (b) is also the layer that deletes while runs are still
  in progress, so it is the one whose policy and refusals
  have to be right; the two paragraphs after this list say
  where it hooks and what the mechanism had to grow to
  support it.

**How prune-as-you-go hooks.**  It adds nothing to
kaleidoscope, for the reason given above, and it does not
need to: a flight already tells its client when a unit
reaches a terminal state.  The `on_outcome` callback fires
once per unit, in landing order, carrying that unit's run
directory -- exactly the moment, and exactly the fact, a
prune needs.  So (b) is a *client* wiring: the client hands
the flight one callback that reports the landing and prunes
it.  The alternative considered was a reclamation policy
recorded on the flight itself, which the dispatcher would
act on; it was rejected because it buys uniformity across
clients at the price of teaching the dispatch core an
engine's file names.  A client wanting both progress
reporting and pruning composes them in its own callback,
which is a few lines it can read, rather than inheriting a
deletion it never asked for.

**A prune that fails is contained, but never hidden.**  This
is Principle 10 applied to housekeeping -- one failure never
fails the flight, and failures are recorded and surfaced --
so what follows is that principle worked out, not a new
rule invented here.  The
callback runs inside the dispatcher's collect step, which
does not guard it, so an exception escaping it would
propagate out through the climb and abandon the campaign --
trading hours of cluster time for a piece of housekeeping.
Nothing may escape, therefore.  But *contained* must not
become *ignored*, and the distinction that makes both
possible is between a refusal and a failure.  A refusal --
unfinished, nested, too recent -- is the mechanism working
exactly as the rules above say it should, and is reported
at the same quiet level the standalone tool uses.  A
failure -- a removal attempted and declined by the
filesystem, or the mechanism itself raising -- means an
assumption behind this whole section has stopped holding:
a permission changed, a mount went read-only, something is
holding files open.  The next campaign will meet it too.
So a failure is printed when it happens *and* carried to
the end of the run and printed again, because a single line
an hour deep in a log is lost, and this is the class of
thing that must not be.  It is deliberately not made fatal:
the databases and the run log are complete and correct, and
a housekeeping fault is a thing to go and look at, not a
reason to call a good campaign failed.

**What the mechanism had to grow.**  The standalone tool
judges a whole tree at once; (b) judges one directory at a
time.  That is a separation, not a second rule: the
per-directory decision -- resolve the link, refuse what
must be refused, apply the policy, measure -- becomes a
function that the whole-tree planner calls in a loop and
the in-flight prune calls once.  A campaign pruned in
flight and one swept afterwards are then governed by the
same code, which is the same argument that made layer (a)
call the tool's planner instead of reimplementing it.

The one refusal that does not survive being narrowed to a
single directory is the nested-scratch rule, which by its
nature compares one tree against others.  The
per-directory function therefore receives the set to
compare against as an argument: the whole-tree planner
passes every run its walk found, and the in-flight caller
passes the flight's other units.  A unit that has not
started yet contributes nothing to that set, which is
right -- it has no scratch to lose, and it will create its
own when it runs, inside a parent that by then is gone.

