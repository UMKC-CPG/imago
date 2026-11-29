#### 6.2.11 Cluster dispatch configuration

Section 6.2.3 establishes that a flight reaches SLURM purely
through its Parsl `Config`, and that *only the `Config`
changes* between a laptop, an interactive node, and a batch
allocation.  This subsection settles how a client -- the
producer first, other flights later -- actually obtains that
`Config`, so the hardcoded local executor of ARCHITECTURE 9.7
gives way to scheduler dispatch by default, with an in-process
local run kept as a deliberate opt-out.  It resolves the four
questions ARCHITECTURE 9.8 left open.

**The three configuration layers.**  A cluster submission is
assembled from three sources, each owned by whoever knows it
best (ARCHITECTURE 9.4):

1. *Site facts* -- the cluster and account, which do not
   change between runs and differ between users: queue names,
   the account string, cores (and accelerators) per node, and
   the commands a worker runs to bring up the imago
   environment.  These live in a dedicated settings file
   (decision 1).
2. *Per-run choices* -- what this particular flight wants: the
   dispatch shape, which queue, how many nodes, the time
   limit (decision 2).
3. *Per-unit size* -- how much one calculation needs.  For now
   a single uniform value; predicting it per calculation is
   deferred (decision 3).

**Decision 1 -- site facts live in a dedicated, tiered
settings file.**  Following the established `*rc.py`
convention (a module returning a `parameters_and_defaults()`
dictionary), cluster facts live in their own file rather than
mixed into `imagorc`.  The file is *tiered*: a newcomer fills
a small core and everything else takes a built-in default,
while a power user may supply as much detail as they wish.
Only the core is required; any omitted key uses its default.

*Getting-started core (enough to dispatch at all).*

- `partitions` -- the queue(s) available; the first is the
  default queue.
- `worker_init` -- the shell commands a worker runs before
  imago (activate the environment, load modules, set paths),
  so a worker can find imago.
- `account` -- the scheduler account string; required only
  where the cluster demands one, omitted otherwise.

*Performance tuning (optional; improves throughput).*

- `cores_per_node` -- lets the generator pack workers onto a
  node; defaults to one worker per node when absent.
- `workers_per_node` / `cores_per_worker` -- how many
  calculations run at once on a node and how many cores each
  gets (today, with serial imago, one core each and as many
  workers as cores).
- default `nodes`, `walltime`, and `default_topology`, so a
  common run needs no per-run options at all.
- `max_blocks` -- how many allocations the pooled shape may
  grow to when work backs up.
- `memory_per_node` / `memory_per_worker` -- two *distinct*
  memory concepts, deliberately not conflated.  A worker is one
  calculation, so `memory_per_worker` is the memory ONE
  calculation needs: it is the *request*, expressed in
  gigabytes, and it is what the generator spends.
  `memory_per_node` is a node's *physical capacity*, in
  megabytes -- what the hardware has, which is what
  `cluster_probe` can discover from the scheduler.  It is a
  *ceiling*, never a request: the generator does not spend it.
  Keeping them apart resolves a naming trap the single-field
  form fell into -- a field named for node capacity but spent
  as a per-job request, forcing every block to reserve a whole
  node's memory.  The `--mem` the generator writes is
  *derived*, not copied: SLURM's `--mem` is a per-node figure,
  and a node runs as many calculations at once as it packs
  workers, so the per-node request is
  `memory_per_worker x workers_on_the_node` -- one worker's
  worth under the per-job shape (one calculation per node),
  the packed worker count under the pooled shape.  This split
  also opens the forward path: a later automatic
  memory-estimator will predict a calculation's need per
  structure and feed `memory_per_worker` directly, while
  `memory_per_node` stands ready as the capacity ceiling to
  check that estimate against -- a limit, a warning threshold,
  or a packing constraint, as the estimator's design settles.

*Advanced and forward-looking (power users; future imago).*

- `launcher` -- how a single calculation is started across
  cores or ranks; trivial today (serial), the seam for MPI /
  GPU runs later.
- `ranks_per_worker` / `threads_per_rank` -- the hybrid
  parallel split once imago runs in parallel: how many MPI
  ranks one calculation spawns and how many OpenMP threads
  each rank drives.  Their product is the cores the
  calculation occupies, so the two together let a user trade
  message-passing breadth against shared-memory threading to
  match the machine and the problem.
- `binding` -- how ranks and threads are pinned to the
  hardware: to cores, to sockets, or to NUMA memory domains.
  Pinning keeps a rank's threads on cores that share a cache
  and a memory controller, which on a multi-socket node is
  often the difference between scaling and stalling on remote
  memory traffic.  Defaults to the scheduler's own placement
  when absent.
- `omp_places` / `omp_proc_bind` -- the finer OpenMP thread-
  placement controls (spread across sockets versus packed
  onto neighbouring cores), for a user who wants to tune
  thread locality beyond the coarse `binding` choice.
- accelerator facts (`gpus_per_node` and how to request them)
  for the future GPU path.
- per-queue overrides, so a setting may differ by queue.
- named profiles, so a user with access to several clusters
  selects one by name.
- `extra_scheduler_options` -- a raw passthrough of arbitrary
  scheduler directives, and a final escape hatch for settings
  the schema does not name, so a power user is never blocked.

The principle is that the *core is tiny and the rest is
invited*: approachable for someone bringing up their first
cluster, rewarding for someone who wants to tune it.

**How the layers resolve.**  Three of the settings above are
not values but *overlays* on the others, so the order they
apply in is part of the contract.  Most general first:

1. the built-in defaults of `parameters_and_defaults()`;
2. the named **profile**, when `--profile` selects one --
   a user with access to several clusters keeps one file;
3. the **per-queue override** for the queue this run will
   actually use, because a setting may legitimately differ
   by queue (a debug queue with a short walltime cap, a
   large-memory queue with a different per-node capacity);
4. the **per-run command-line flags** (decision 2), which
   are the most specific statement there is.

The queue overlay needs to know the queue, and the queue is
itself a per-run choice (`--partition`, defaulting to the
first entry of `partitions`).  So the queue is resolved
first, *from the profile-overlaid file*, then its override
is applied, and only then do the remaining per-run choices
take their defaults from the site the overlays produced.  An
override for a queue this run does not use is simply not
applied; a file may carry overrides for every queue on the
cluster.

**The loader owns every overlay.**  Reading the settings file
and overlaying it are one operation, not two, and the reader
takes the queue as an argument in order to perform both.  This
is a deliberate constraint rather than a convenience.  Were the
overlay a separate step, every piece of code that reads the
file would have to remember to take it, and a reader that
forgot would get settings that look complete and are quietly
wrong -- the cluster-wide walltime where the queue's cap
belongs, which a scheduler answers with a rejected or truncated
job rather than an error naming the cause.  There is more than
one such reader (the per-unit dispatch, and the driver's own
batch submission), and there will be more as the resource-cost
dataspace of section 8 grows its own.  Making un-overlaid
settings *unobtainable* is what keeps them honest: the mistake
is not merely avoided, it cannot be written.

**Every overlay merges per key, at every layer.**  Most
settings are a single value, and overlaying one simply
replaces it.  But a setting may itself be a *block* of
settings -- `orchestrator` and `md` are the two, holding
respectively the driver's cores, memory and walltime, and the
MD job's ranks, memory, walltime and bring-up -- and there an
overlay names only the keys it means to change.  The others
keep the value the layer beneath them gave.  A curator who
writes, of the debug queue, "the driver needs only two
gigabytes there" must not thereby lose the driver's core
count and time limit: they never mentioned those, and would
receive not an error but two plausible-looking fallbacks in
their place.

This is the same rule already stated for the per-run
`--orchestrator-*` flags below, and it is stated once here
because it governs all three overlays -- profile, queue, and
flags alike.  Whole-block replacement silently discards
facts the curator never meant to touch, and it does so at
whichever layer is allowed to do it; there is no layer at
which that is the desirable reading.

The merge goes exactly one level down.  A block of settings
holds plain values, not further blocks, so a deeper merge
would have nothing to descend into and would only obscure
what a given overlay can reach.

Two guards, in keeping with the strict-contract discipline
the rest of the settings file follows.  A key inside an
override that names no known setting is a configuration
error, not a silent no-op -- it is almost always a typo, and
a silently ignored typo in a resource request is exactly the
failure this file exists to prevent.  And an override may
not set `partitions` or `profiles`: those choose *which*
overlay applies, so letting an overlay rewrite them invites
a rule that refers to itself.

The typo guard descends exactly as far as the merge does --
one level, into a block.  The two must agree, and the reason
is that a block is where an unnoticed typo does its quietest
damage.  A misspelling at the top level leaves a stray
setting that nothing reads, which is bad enough; a
misspelling *inside* a block leaves the real key standing at
its old value beside the stray one, so the run proceeds with
the number the curator meant to change and no sign that
anything was ignored.  A queue override reading `rank` for
`ranks` would let a job run at the site's width while its
author believed they had widened it.  Checking only the
outer keys would leave the merge able to reach a place the
guard cannot see.

**Discovering site facts -- the `cluster_probe.py` tool.**
The settings file itself stays *pure data* -- like every other
`*rc.py`, it is just `parameters_and_defaults()`, with the two
required fields shipped as `None` and a `REQUIRED` comment.
The discovery logic is a *separate* program, `cluster_probe.py`,
because reading the machine is real work (subprocess queries,
parsing) that does not belong in a data file.  Much of the
settings file can be read straight off the machine, which makes
first-cluster bring-up far less daunting: `cluster_probe.py`
queries the scheduler and writes a *starter* copy of the
settings file with everything it can learn already filled in
and a brief plain-language note on every setting.  The tool is
*self-contained*: it carries its own copy of the schema and
only ever *writes* a `clusterrc.py`, never reads one, so it
needs no settings file to exist and does no directory lookup at
all -- a clean split where `cluster_config` reads the file and
`cluster_probe` creates it.  The cost is that the key list
lives in two places; a test keeps the tool's copy identical to
`clusterrc.parameters_and_defaults()` so they cannot drift.

Two honesty rules govern what it writes:

- *Only the scheduler is trusted, never the login node.*
  `sinfo` reports the *compute* nodes' queues, cores, memory,
  and accelerators (generic resources), and `sacctmgr` lists
  the accounts the user may charge.  The tool does **not** read
  the login node's own CPU layout (`lscpu` / `numactl`): that
  would describe the wrong machine, so no login-node fact --
  no socket/NUMA topology -- ever reaches the file.  (The
  `binding` / `omp_*` knobs those facts would inform are the
  deferred parallel seam anyway.)
- *A heterogeneous cluster is not guessed at.*  When the nodes
  disagree on a per-node number -- cores, memory, or GPUs --
  the tool does not silently pick one.  It leaves that setting
  blank, flags it `FILL IN`, and lists the distinct values it
  saw ("nodes vary -- core counts seen: 36, 48, 64, ...") so
  the user chooses deliberately.  Only when every node agrees
  is the value filled in.

What a query *cannot* supply is convention and policy:
`worker_init` -- the module loads and environment setup that
let a worker find imago -- is pure site convention, while the
*correct* `account` to charge and *which* of the listed queues
to prefer are policy.  Those stay blank.  The dividing line is
fact versus policy: the scheduler-known facts are filled (or,
when nodes disagree, offered as options), and the human
choices are left marked.  The tool is best-effort and
scheduler-specific (SLURM today); its output is a draft the
user reviews and edits, never an authority.

*Install relationship.*  The settings file ships as a
*template*: the install places `clusterrc.py` in `$IMAGO_RC`
(non-clobbering, so later edits survive reinstalls) with the
required core left as `None`.  It is deliberately *not* a
working configuration -- there are no universal defaults for a
site's queues, account, or worker bring-up -- so it fails loud
until populated.  Populating it (run `cluster_probe.py`, then
complete `worker_init` and `account`) is therefore a required
setup step for any user running on a cluster, exactly
analogous to `unpackImagoDB.py` for the databases.  A
local-only user never touches it: `--dispatch local`
(decision 2) short-circuits before any settings file is read.
Because `cluster_probe.py` only *writes* a `clusterrc.py` and
never reads one, it has no bootstrap dependency at all: it runs
before any settings file exists and needs neither `$IMAGO_RC`
nor a working-directory copy.

*Resolution precedence (the dispatch read).*  Only
`cluster_config` -- the dispatch read -- locates an existing
`clusterrc.py`, and the search order is deliberate: the working
directory first, then `$IMAGO_RC`.  So the convenient default
is the global copy in `$IMAGO_RC` -- populated once, picked up
by every run -- while a `clusterrc.py` dropped beside a
particular campaign overrides it for that run only, letting a
sweep pin different queues or walltime without disturbing the
global settings.

**Decision 2 -- per-run choices are command-line options,
optionally saved.**  The client exposes options --
`--dispatch local|slurm-pooled|slurm-per-job`, `--partition`,
`--nodes`, `--walltime` -- each defaulting from the site file
(the dispatch shape from `default_topology`, covered just
below), so a fully configured site needs no per-run options at
all.  These four size the *worker* job class.  A client that
submits its driver as a batch job exposes three more --
`--orchestrator-cores`, `--orchestrator-memory`,
`--orchestrator-walltime` -- which size the *orchestrator*
class and default from that block of the site file (the
override rule is set out with the block, below).

The everyday path is a single command (captured in the
`command` log the scripts already keep); for a reproducible
record, the client may also write the resolved *dispatch
choices* -- the shape, queue, node count, time limit, and
the profile that fed them -- as a human-readable file in the
run directory, beside the manifest.  The orchestrator's own
shape is not among them: the driver's `sbatch` script is
itself written to the data root, and it records that shape
exactly, in the form the scheduler received it.

The command-line default is `slurm-pooled`, because the whole
point of this work is that the producer and the database seed
*should* reach the scheduler rather than run on a login node
(ARCHITECTURE 9.7), and the seed and the convergence sweeps
are the many-small-similar-units workload one warm allocation
serves best: its packed workers stream the units with no
per-unit queue wait, and one allocation is simpler to reason
about and to release than many.  `slurm-per-job` stays one
flag -- or one site default -- away for large or heterogeneous
units.  The default is not hardcoded on the flag: `--dispatch`
takes its value from the site file's `default_topology` when
unset, exactly as `--partition`, `--nodes`, and `--walltime`
take theirs, so a site chooses its own default rather than
inheriting one the client baked in.  A run launched where no
site settings file is present is therefore a configuration
error, surfaced up front, rather than a quiet fall-back to a
serial local run -- the cluster behaviour is the default, and
a local run is the deliberate opt-out.  That opt-out is
`--dispatch local`, which needs no site facts and builds no
`Config` at all; the test suite, a
laptop session, and the materialize pre-flight all request it
explicitly, so they neither read a settings file nor touch the
scheduler.  The library entry point mirrors this: its
programmatic default is `local`, so in-process callers (tests
above all) opt *in* to a cluster, never out of one by
accident.

**Decision 3 -- one uniform per-unit size for now;
right-sizing deferred.**  Both cluster shapes (below) give
every calculation the *same* resource slice in this round.
Giving each calculation a slice matched to its own size
(right-sizing) needs both a parallel imago and a predictor of
per-calculation cost, neither of which exists yet, so it is
deferred.  The hook is already named: the per-unit size is
exactly what the resource-and-cost dataspace (section 8,
VISION Goal 6) predicts, and the provisioning consumer that
fills it in is TODO C81 -- a later layer that drops onto this
one without disturbing it.

**The two cluster shapes are two `Config` shapes.**  Both are
expressed entirely in the `Config` the generator builds; the
dispatch core (6.2.3) is unchanged.

- *Pooled* -- one allocation (optionally allowed to grow to
  `max_blocks`) whose workers stream many units.  The
  generator builds a high-throughput executor over a SLURM
  provider sized by the per-run nodes/walltime and the site's
  per-node packing.  Best for many small, similar units --
  the convergence sweeps and the database seed.
- *Per-job* -- one scheduler submission per unit.  The
  generator builds an executor in which each unit maps to its
  own one-worker block, so each calculation queues and runs
  independently.  Best for large or heterogeneous units.

**A block asks for its slice, not for the node.**  Under
either shape, a block's request names exactly what its own
workers need -- their cores and their memory -- and claims the
node no more broadly than that.  This follows from Decision 3
rather than adding to it: if every calculation is given one
uniform slice, then a block holding `w` workers is asking for
`w` slices, and the node's remaining cores are not its to
hold.  They belong to whoever asks next, be that another block
of the same run or another user entirely.

The reasoning bites hardest on the per-job shape, whose whole
promise -- each calculation queues and runs independently --
holds only if the calculations can be *scheduled*
independently.  A one-core calculation that claims a whole
node has not queued independently: it has queued for a node,
and each sibling behind it waits for a node of its own however
few cores it would use.  On a cluster that permits sharing,
one gets in and the rest stay pending while the cores they
asked for sit idle beside the one that ran.

The cores must be named explicitly, and this is the trap worth
recording.  A block that merely declines to claim the node,
without stating a core count, receives the scheduler's default
of a single core -- correct for a one-worker block by accident
and wrong for a packed one, whose workers would then contend
for one core between them.  So the cores are derived exactly
as the memory is, as `cores_per_worker x
workers_on_the_node`, and the two directives are written
together or not at all.

A site whose queue policy genuinely requires whole nodes is
served by `extra_scheduler_options`, which exists for exactly
this kind of local rule and costs the schema no new setting.

**Reclaiming a retired chain's workers (a forward note).**
This extension is designed here but *not built*; it waits on a
parallel imago, and (a)'s job now is only to keep the door to it
open (the three disciplines at the end).  The climb (3.12.5)
retires a chain the moment it converges or hits its ceiling, and
retirement is final -- a retired chain never climbs again.  Under
the pooled shape the run holds one allocation for its whole life,
so as chains retire the block goes on holding every core it asked
for while fewer and fewer of them have work to do.  Handing those
freed cores to the chains still climbing -- so one late,
expensive chain (the seed run's `si_cmce`, 28 rungs against the
others' eight or nine) can finish on several cores instead of
one -- is reclamation.  It is a *distinct* idea from the
right-sizing Decision 3 defers, and a cheaper one: right-sizing
predicts how much a given calculation will need, whereas
reclamation predicts nothing and merely hands out what is
demonstrably idle.

What makes it tractable is the same finality that 3.12.5 relies
on.  The hard half of dynamic resource-sharing is that resources
come *and go*: a general scheme must preempt, rebalance, and
guard against two jobs each holding half of what the other needs.
None of that arises here, because a retired chain never returns,
so the count of idle cores only ever grows over a climb's life.
An allocation of freed cores made now can never need to be taken
back, because nothing will arrive to reclaim it.  No preemption,
no rebalancing, no fairness policy, no deadlock -- the climb's
own shape deletes the whole difficult half of the problem.

The one part that repays a careful reading is the difference
between a *worker* and a *core*, because reclamation turns on it.
A core is one physical processor: real, finite, the thing a
calculation actually consumes.  A Parsl *worker* is a process
that runs one task at a time and then asks for another; it is a
consumer of work, not a slice of hardware.  Parsl's bookkeeping
counts *busy workers* -- worker 7 has a task, so give it no
other; worker 8 is idle, so it may take the next one -- and it
never counts cores at all.  The site's `cores_per_worker` is
arithmetic that *sizes the request* (a block of `w` workers asks
the scheduler for `w x cores_per_worker` cores, exactly as it
asks for `w x memory_per_worker` of memory); it is not a limit
Parsl imposes on a running task, and nothing stops a task from
using more cores than one.  Today every task runs imago on a
single core, so Parsl's count of idle workers *happens* to equal
the count of idle cores.  That equality is a coincidence of the
one-core-per-task regime, not a fact Parsl maintains.

Reclamation ends the coincidence deliberately.  When two chains
have retired, the producer sends a surviving chain's next rung as
one ordinary task whose wingbeat runs imago across, say, three
cores.  Parsl still sees one busy worker and reports the other
two idle -- and that report is *true*: those two worker processes
have no task.  What is no longer true is that idle workers imply
idle cores, because the three cores those workers would have used
are the ones the wide rung is running on.  Nothing has been
deceived; Parsl's number still means exactly what it always meant
(idle worker processes), it has simply stopped doubling as a core
count, which was never what it measured.  This is safe because
Parsl acts on its idle-worker count *only when something submits
a task*, and during a climb the sole submitter is the producer --
the very party that did the core arithmetic and knows those cores
are spoken for.  It will not submit against them.

That safety rests on one condition, and because breaking it fails
silently the condition must be stated: **during a climb the
producer must be the only submitter into its pool.**  If anything
else were to submit, Parsl would place that task on an
"idle" worker whose cores are in use, two imago processes would
contend for the same core, and the symptom would be a slowdown
with no error and no log line naming its cause.  Nothing today
submits into the climb's pool (the pre-flight is a separate
phase), so the condition holds; it is written down because a
future concurrent submitter would break it invisibly.

There is no way to have Parsl keep the core count honestly on our
behalf.  Its one mechanism for tasks of differing size,
`MPIExecutor`, partitions an allocation by *whole nodes* -- it is
built for a task that spans several machines -- whereas our pool
is many one-core workers packed onto a *single* node, a
granularity it cannot express.  So the core count has nowhere to
live but the producer, which is why reclamation is a producer
concern and not a Parsl configuration.

Three disciplines, cost-free today, keep (a) able to grow this
later; skipping them would force a retrofit:

- *A unit may carry a resource request the core round-trips but
  never interprets*, exactly as `kind` (6.2.9) is carried and not
  read.  The width a rung wants rides on the unit; kaleidoscope
  honours it and stays ignorant of what it means (Principle 12).
- *The producer tracks the set of outstanding chains, not a fixed
  worker-per-chain correspondence.*  What to send next, and how
  wide, is computed from what has retired at the moment of
  sending -- so the loop must not bake in "one chain, one
  worker."
- *The width is recorded but is never part of the cache key.*  A
  rung run on one core and the same rung run on three are the
  same physics and must remain one cache entry (6.2.5), or every
  change of width would silently re-run a ladder.  The width is a
  property of a *cost observation* (section 8), so it belongs in
  `status.toml`, never in `cache_key.toml`.

**Decision 4 -- the generator lives in the dispatcher
package.**  The helper that turns (site facts + per-run
choices) into a `Config` belongs in `kaleidoscope`, which
already owns dispatch and is imported by every flight client,
so the producer and future flights share one copy.  It reads
the site settings file and the per-run choices and returns
either a Parsl `Config` (for a cluster shape) or nothing (for
`local`).

**Changing the producer over.**  With the generator in place, the
producer stops forcing a local executor.  For a cluster shape
(now the default) it attaches the generated `Config` to the
flight (`flight.parsl_config`) and lets `dispatch` select the
Parsl path (6.2.3); for the `local` opt-out it attaches
nothing and dispatch runs in process.  This removes
the only reason the seed and database builds run on the login
node, and is the code tracked as TODO C100.  Because the
generator lives in kaleidoscope and `dispatch` makes the
local-versus-cluster choice itself, every client uses this
same change -- no client writes its own executor builder.  The
run-reuse cache-bypass the producer's executor helper used to
carry moves with it: it becomes a `dispatch` argument, since
it governs the cache the driver owns (6.2.5), not where a
unit runs.  The run-reuse cache (6.2.5) is unaffected:
workers execute each unit in its
own run directory on the shared filesystem exactly as the
local executor does, so a cluster run and a local run share
one cache.

**Driver location -- login node or its own batch job.**  The
decisions above settle where each *unit* runs -- the `Config`
and the dispatch shape.  They leave open where the *driver*
runs: the orchestrator process that reads the manifest,
prepares each unit (6.2.5), decides cache hits from local
files, and submits and awaits the rest.  That driver now does
real per-unit work before any SCF -- a makeinput build and,
when a solid's species/type assignment needs it, a fast
`imago -loen` run, once per unit including cache hits.  At seed
scale (a handful of solids) this is negligible and the driver
may run interactively.  At scale it is serial work that would
occupy a login node's terminal for the whole flight, so the
driver may itself be wrapped in a scheduler job.

**A separate orchestrator resource block.**  The driver's own
footprint is sized independently of the per-unit slice
(`memory_per_worker`, decision 1): the two describe different
things -- one calculation versus the orchestrator process --
and conflating them would missize both.  The orchestrator block
follows the dispatch shape.  Under `slurm-per-job` or `pooled`
the driver only prepares units and fans the calculations out to
worker jobs, so it asks for little -- modest memory, a core or
two, and a walltime long enough to outlast the flight it
supervises.  Under `local` the driver runs the SCFs itself, in
process, so its block must be compute-sized.  The block is a
new site/per-run setting alongside the worker sizing, not a
reuse of it.

**The orchestrator shape is overridable per run, key by key.**
The site block is a *default* shape, not a fixed one.  A run
overrides any of its three keys from the command line
(`--orchestrator-cores`, `--orchestrator-memory`,
`--orchestrator-walltime`, decision 2), and that is precisely
what keeps the settings file bounded: a second orchestrator
whose driver needs more memory -- a future builder, or this
producer under `--dispatch local`, where the driver runs the
SCFs itself -- says so for its own run instead of earning a
second block in the file.  Without the override, the file would
have to grow one block per orchestrator, which is the shape
ARCHITECTURE 9.4 rules out.

Three properties of the override, each a deliberate choice:

- **Per key, not whole block.**  Overriding the memory must
  leave the site's cores and walltime standing.  A
  whole-block replacement would silently discard the site
  facts the curator never meant to touch.  This is the
  general overlay rule of decision 1, applied at the last
  layer: the flags merge into the block the profile and
  queue overlays have already built, exactly as those two
  merged into the built-in defaults.
- **Walltime alone keeps a further fallback.**  An unset
  `cores` or `memory` simply goes unrequested and the
  scheduler applies its own default, which is harmless.  An
  unset walltime is not harmless -- a driver job with no time
  limit is a job that can hang a queue -- so when neither the
  flag nor the block names one, the driver's job takes the
  run's resolved `--walltime`.  It always carries a limit.
- **The worker flags do not reach the driver.**  `--walltime`
  and `--nodes` size the *worker* job class (decision 2).  A
  curator shortening `--walltime` to clear a short queue is
  speaking about the calculations, not about the process that
  submits them, and the orchestrator's own walltime continues
  to govern the driver's job unless
  `--orchestrator-walltime` says otherwise.

**A third job class -- the md block.**  `condense.py` writes a
LAMMPS submission file, and that job is neither a worker nor an
orchestrator.  A worker is one serial calculation; an
orchestrator is one driver process; an md job is many MPI ranks
of an external program filling a single node.  Sizing it as
either would missize it -- the same argument that separated the
orchestrator from the worker above, applied once more
(ARCHITECTURE 9.4).  The block holds `ranks`, `walltime`,
`memory`, and its own bring-up lines.

**Cluster facts come from the site file; everything else stays
with the script.**  `condense.py` already reads `condenserc.py`
for the chemistry and structure settings that are its own
business.  What it does not own is the cluster: the queue, the
account, and a node's core count are the same facts a flight
uses, and writing them down a second time in `condenserc.py`
would leave one truth in two files with nothing to mark which
had aged.  So the script reads cluster facts from `clusterrc.py`
and keeps the rest where they are.  Reading two settings files
is the price of not duplicating a fact, and it is the cheaper of
the two prices on offer.

**The md bring-up is its own, not `worker_init`.**  `worker_init`
starts imago; an external MD program does not need imago, and
does need something else entirely.  A separate `init` in the md
block is what lets a site record where it installed LAMMPS
without that location appearing anywhere in `src/` -- which is
the whole point of routing this through configuration instead of
a hard-coded template.

**Ranks derive from the node, and a missing node fact yields one
rank.**  A condensation run fills a node, so `ranks` defaults to
`cores_per_node` rather than to a number written into the
source.  A hard-coded count is exactly what left the previous
template asking for 125 tasks while also naming a partition
whose nodes have 48, so that the alternative it appeared to
offer could never have run.  `cores_per_node` is itself
optional, and where a site has not recorded it the generator
asks for a single rank and says so in a comment in the file it
writes.  A one-rank MD job is visibly wrong to whoever opens it,
which is the point: guessing a plausible core count instead
would produce a job that runs, and runs wrong, while never
announcing that the site was never configured.

**Sizing falls back; the bring-up does not.**  Where a site has
left the md block's *sizing* keys unset the generator supplies
them -- ranks from the node, walltime and memory from their
defaults -- the same latitude the orchestrator block has in
being allowed to stand empty.  The bring-up is different in
kind.  A rank count guessed wrong yields a job that runs
badly; an absent `init` yields a job that cannot start at all,
because nothing has put the MD program on the path.  So `init`
is marked in the settings file the way `worker_init` is:
shipped blank, flagged as required, and left blank by
`cluster_probe`, which cannot supply it -- where LAMMPS was
installed is site convention, exactly the fact-versus-policy
line the probe already draws.  The generator refuses to write
a submission file without it.

The *enforcement point* is chosen as deliberately as the
marking.  `init` is not added to the required core that the
loader checks on every read.  That check guards a dispatch,
and a site that flies calculations but never condenses has no
reason to record where an MD program lives; making it globally
required would refuse a flight over a setting the flight never
reads.  The requirement is real and it belongs to the md
generator, which is the only party that needs it.

**An unconfigured site is refused, not papered over.**
`condense.py` reads the site file through the same loader every
flight uses and inherits its verdict: where the required core
is unfilled, the run stops with an error naming what is
missing.  This is the rule decision 2 already states for a
dispatch, holding here for the same reason.  A file that looks
like a working submission while naming the wrong queue, the
wrong account, and no bring-up is worse than no file, because
it fails at the scheduler -- later, on another machine, with
nothing in the failure pointing back at the settings that were
never filled.  The case this protects is not the machine with
no configuration at all, which nobody condenses on; it is the
half-configured one, where enough is present that the omission
does not announce itself.

That refusal belongs at the *start* of the run, not at the
moment the file is written.  `condense.py` computes bonds,
angles and the whole LAMMPS input before it has any use for a
queue name, and an error surfacing after all of that would
throw the run away and be met a second time on the rerun.  So
the site file is read where the script reads its other
settings, before any work, and the submission file is later
written from settings already in hand.  This is the same "up
front, never deep in a run" discipline the loader already
states for a flight; it is worth restating here only because
the natural place to *use* the site file is nowhere near the
right place to *read* it.

Timing decides *which* file is read, besides deciding when the
refusal lands.  The loader searches the current directory
before `$IMAGO_RC`, so that a run may carry a settings file of
its own; and by the point the submission file is written the
script has moved into `lammps/`.  A read there would resolve
against a directory the run created rather than the one the
user launched from -- silently picking up a stray file, or
silently missing the intended one.  Reading at settings time
fixes the answer while the working directory still means what
the user meant by it.

**One thread per rank, written by the generator.**  The job
fills a node with MPI ranks, so each rank must confine itself
to one core.  A threaded BLAS left to its own devices assumes
it has the machine and starts a thread per core *in every
rank*, which on a forty-core node is sixteen hundred threads
contending for forty cores.  The generator therefore writes
`OMP_NUM_THREADS=1` itself rather than leaving it to the site's
`init`: it follows from the shape of the job -- ranks sized to
fill the node -- and that shape is the generator's own
arithmetic, not a site convention.  It is written after the
bring-up, so a module that sets a thread count of its own
cannot overwrite it.

**Every generated submission file brings up its own
environment.**  A bring-up is a sequence of shell commands, and
on a module-based cluster those are `module` commands, which
exist only in a shell whose profile has run.  A submission file
that omits the login shell appears to work whenever it happens
to be submitted from a shell already set up, and fails from
`cron`, from a workflow driver, or under `sbatch
--export=NONE` -- inheriting what it ought to establish.  Worse,
it fails *there* rather than where it was written, so the report
is of an unattended job dying rather than of a generator that
assumed its caller's environment.

Both generators therefore open with a login shell: the md job
because its `init` is module commands, and the orchestrator job
because `worker_init` may equally be.  The rule belongs to the
act of generating a submission file, not to either job class, so
neither generator is left as the one a site discovers the rule
through.

**Materialize on the login node, then submit.**  The one step
that needs the network is the structure fetch -- the
materialize pre-flight (`--materialize-only`, the `local`
opt-out of decision 2).  It runs on the login node first,
pinning and caching every structure, because compute nodes may
have no internet.  Only then is the driver's batch job
submitted.  Inside that job the prepare step (6.2.5) consumes
the already-fetched skeletons and touches no network, and
dispatch runs the calculations.  So the single
network-dependent step is isolated to the login node, up
front, and nothing downstream depends on a compute node
reaching COD.

**One flag, and one deferral.**  Which shape the driver's job
uses is the same per-run `--dispatch` choice (decision 2):
`local` inside the orchestrator job for seed scale now,
`slurm-per-job` or `pooled` later -- a flag, not a rewrite.
One thing is deferred with it.  At seed scale the driver
prepares every unit serially inside its job, which is exactly
what keeps a cache hit off the scheduler (6.2.5).  When that
serial prepare becomes the bottleneck, prepare-and-hit-test
can itself move onto dispatched worker units -- at the cost
that a hit then occupies a cheap worker slot rather than being
decided driver-local.  That transition is a later refinement,
turned on when the serial cost bites.

