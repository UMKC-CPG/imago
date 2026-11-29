### 13.7 Cluster dispatch configuration (DESIGN 6.2.11)

The generator turns (site facts + per-run choices) into the
`flight.parsl_config` the driver (13.5) loads.  It lives in
kaleidoscope so every client shares one copy.  The
command-line default is `slurm-pooled`, taken from the site's
`default_topology` (not hardcoded on the flag): the producer
and the seed are *meant* to reach the scheduler, so on a
cluster they do so with no flags, and a run with no settings
file present is a configuration error rather than a quiet
local fall-back (DESIGN 6.2.11, decision 2).  `local` is the deliberate
opt-out -- it builds no `Config` (returns None), needs no
settings file, and the driver (13.5) runs it under a
`LocalExecutor` in process.  The test suite, a laptop, and the
materialize pre-flight all request `local` explicitly, so they
neither read a settings file nor touch the scheduler.

Three layers feed it: the per-site resource-control file
(stable facts), the per-run choices (CLI flags), and -- the
deferred third -- the per-unit size, which is one uniform
slice for now (DESIGN 6.2.11, decision 3).  TODO C81 layers
predictive per-unit sizing on top later without disturbing
this code.

```
# Layer 1: the tiered per-site resource-control file.  A tiny
# required core; every other key is optional and falls back to
# the default shown.  Same *rc.py convention as the other
# resource-control files -- PURE DATA: a module returning one
# dict, nothing more.  The two required fields ship as None (a
# REQUIRED comment marks them); load_site_config refuses an
# unfilled one.  cluster_probe.py generates a filled starter.
#
# Most of the file is cluster FACT (queues, account, per-node
# capacity, environment bring-up), true no matter what runs.  The
# rest sizes a job, and there are exactly three job CLASSES: a
# worker (one calculation, the per-worker keys), an orchestrator
# (a driver that prepares units and fans them out), and an md job
# (an external MD program run as many MPI ranks on one node) --
# the last two as the grouped blocks at the end.  The file grows
# by job class, never by builder (ARCHITECTURE 9.4).
function clusterrc.parameters_and_defaults():
    return {
        # --- Required core (enough to dispatch at all) ---
        "partitions"        : None,      # REQUIRED list; [0]=default
        "worker_init"       : None,      # REQUIRED shell bring-up
        "account"           : None,      # set where required
        # --- Performance tuning (optional) ---
        "cores_per_node"    : None,      # None -> 1 worker/node
        "workers_per_node"  : None,      # None -> derive below
        "cores_per_worker"  : 1,         # serial imago today
        "nodes"             : 1,
        "walltime"          : "01:00:00",
        "default_topology"  : "slurm-pooled",
        "max_blocks"        : 1,         # pooled growth cap
        # Two DISTINCT memory concepts, deliberately not merged.
        #   memory_per_node is a node's physical capacity, in
        #   MEGABYTES -- a ceiling held for future packing and
        #   estimation checks, never spent as a request.
        #   memory_per_worker is what ONE calculation needs, in
        #   GIGABYTES -- the figure scheduler_options turns into a
        #   request.  None on either means "let the scheduler
        #   apply its own default" (DESIGN 6.2.11).
        "memory_per_node"   : None,
        "memory_per_worker" : 10,
        # --- Advanced / forward-looking (power users) ---
        "launcher"          : "single",  # MPI/GPU seam later
        "ranks_per_worker"  : 1,         # OpenMP/MPI balance:
        "threads_per_rank"  : 1,         #   product = cores held
        "binding"           : None,      # core/socket/NUMA pin
        "omp_places"        : None,      # finer thread placement
        "omp_proc_bind"     : None,
        "gpus_per_node"     : 0,
        "queue_overrides"   : {},        # per-queue key tweaks
        "profiles"          : {},        # named site profiles
        "extra_scheduler_options" : [],  # raw passthrough
        # --- The orchestrator job class (DESIGN 6.2.11) ---
        # The resources the DRIVER process asks for when it is
        #   wrapped in its own batch job.  ONE default shape shared
        #   by every orchestrator, overridden key by key per run
        #   via --orchestrator-{cores,memory,walltime}
        #   (resolve_orchestrator, below).  Under a fan-out
        #   dispatch the driver only prepares units and submits
        #   them, so it is modest; under --dispatch local it runs
        #   the SCFs in process, and that run raises the shape on
        #   the command line rather than editing this file.
        "orchestrator" : {
            "cores"    : 2,
            "memory"   : "8G",
            "walltime" : "24:00:00",     # outlast the flight
        },
        # --- The md job class (DESIGN 6.2.11) ---
        # An external molecular-dynamics program (LAMMPS today)
        #   run under MPI: many ranks filling ONE node, so it is
        #   sized by rank count rather than by the cores-per-task
        #   an orchestrator asks for.  `ranks` None falls back to
        #   cores_per_node, and where the site recorded neither,
        #   to a single rank -- visibly wrong to whoever opens the
        #   generated file, which is the intent.
        #
        # `init` is this class's OWN bring-up: worker_init starts
        #   imago, which an external program neither needs nor is
        #   served by, and holding the two apart is what keeps
        #   that program's install location out of src/ entirely.
        #   It ships blank and REQUIRED, as worker_init does: the
        #   sizing keys above merely size a job, whereas an absent
        #   bring-up leaves nothing on the path to run at all.
        #   But it is deliberately NOT checked by _require_core --
        #   that check guards every dispatch, and a site that
        #   flies calculations and never condenses must not be
        #   refused a flight over a setting no flight reads.  The
        #   md generator enforces it instead (build_md_sbatch).
        "md" : {
            "ranks"    : None,           # None -> cores_per_node
            "walltime" : "01:00:00",
            "memory"   : None,           # None -> no --mem
            "init"     : None,           # REQUIRED shell bring-up
        },
    }
```

```
function merge_settings(base, overlay):
    # The ONE merge every overlay uses -- profile, queue, and the
    # per-run flags alike (DESIGN 6.2.11, decision 1).  Per key, and
    # one level down: when a setting is itself a BLOCK of settings
    # (`orchestrator` and `md`), the overlay names only the keys it
    # means to change and the rest keep the value the layer beneath
    # gave them.
    #
    # Replacing the whole block instead would silently discard facts
    # the curator never mentioned -- "the driver needs 2G on the
    # debug queue" would also drop its cores and walltime, and they
    # would reappear as plausible-looking fallbacks rather than as
    # an error.  A block holds plain values, never further blocks,
    # so one level is the whole of the descent.  The md block's
    # `init` keeps that intact: a list of shell lines is a value,
    # exactly as top-level worker_init is, not a nested block.
    result = copy(base)
    for key, value in overlay.items():
        if is_block(base.get(key)) and is_block(value):
            result[key] = merge(base[key], value)   # one level
        else:
            result[key] = value
    return result


function load_site_config(profile=None, partition=None):
    # Reading the settings file and overlaying it are ONE
    #   operation (DESIGN 6.2.11, decision 1).  The loader takes
    #   the queue so it can apply the queue overlay itself; there
    #   is deliberately no way to obtain un-overlaid settings, so
    #   no reader can forget to overlay and end up with the
    #   cluster-wide walltime where a queue's cap belongs.
    #
    # Resolve clusterrc.py by precedence: the working directory
    #   first (a per-run override), then $IMAGO_RC (the global
    #   default).  cluster_probe.py uses the same order.
    site = clusterrc.parameters_and_defaults()
    # Overlay 1: a named profile (advanced tier), so a user with
    # several clusters selects one by name.
    if profile is not None:
        site = merge_settings(site, site["profiles"][profile])
    # The required core must be present; everything else has a
    # default.  A gap here is a config error raised up front,
    # never a crash mid-flight (the strict-contract discipline
    # the producer already follows, DESIGN 6.3.1).  It is checked
    # BEFORE the queue overlay because picking the default queue
    # reads `partitions`.
    require_core(site)               # partitions, worker_init
    # Overlay 2: the selected queue.  The queue is a per-run
    # choice, defaulting to the first entry of the (now
    # profile-overlaid) partitions list.
    queue = partition or site["partitions"][0]
    site = apply_queue_overrides(site, queue)
    # An override may set worker_init, so re-check the core it
    # could have emptied.  (It may not set partitions.)
    require_core(site)
    return site
```

The queue overlay itself (DESIGN 6.2.11, decision 1).  It is
called only from the loader above; it is kept a named step so
its two guards can be read -- and tested -- on their own.

```
function apply_queue_overrides(site, partition):
    # Overlay ONLY the selected queue's settings.  A file may
    # carry overrides for every queue on the cluster; the ones
    # this run does not use are simply not applied.
    override = site["queue_overrides"].get(partition)
    if override is None:
        return site

    for key in override:
        # A key naming no known setting is a TYPO, and a silently
        # ignored typo in a resource request is exactly what this
        # file exists to prevent.  Refuse it up front.
        if key not in site:
            raise ConfigError(
                "queue override for " + partition +
                " names unknown setting " + key)
        # partitions / profiles choose WHICH overlay applies, so an
        # overlay that rewrote them would refer to itself.
        if key in ("partitions", "profiles"):
            raise ConfigError(
                "queue override may not set " + key)
        # The guard descends one level, exactly as far as the merge
        # below does, so the merge cannot reach a place the guard
        # cannot see.  A typo INSIDE a block is the quieter fault:
        # it leaves the real key standing at its old value beside
        # the stray one, so the run uses the number the curator
        # meant to change and nothing says otherwise ("rank" for
        # "ranks" runs the job at the site's width).
        if is_block(site[key]) and is_block(override[key]):
            for inner in override[key]:
                if inner not in site[key]:
                    raise ConfigError(
                        "queue override for " + partition +
                        " names unknown setting " + key +
                        "." + inner)

    # Per key, one level down: a queue that names only the driver's
    # memory keeps the site's driver cores and walltime.
    return merge_settings(site, override)
```

```
# Layer 2: per-run choices.  Each CLI flag defaults from the
# site file -- the dispatch shape from default_topology
# (slurm-pooled) -- so a fully configured site needs no flags
# at all.  The flag surface is --dispatch {local, slurm-pooled,
# slurm-per-job}, --partition, --nodes, --walltime.  This runs
# only for a cluster shape; the local opt-out skips it (13.7
# run_flight short-circuits before load_site_config).  These four
# size the WORKER job class; the orchestrator's own shape is
# resolved separately below.
function resolve_choices(site, cli):
    return {
        "dispatch"  : cli.dispatch  or site["default_topology"],
        "partition" : cli.partition or site["partitions"][0],
        "nodes"     : cli.nodes     or site["nodes"],
        "walltime"  : cli.walltime  or site["walltime"],
    }
```

The orchestrator's shape resolves on its own, because it sizes a
different job class (a driver, not a calculation) and the two
must not be conflated (DESIGN 6.2.11).  This is what makes the
single site-default block *bounded*: a second orchestrator with
different needs overrides the shape for its run rather than
earning a second block in the settings file (ARCHITECTURE 9.4).

```
# Layer 2b: the driver's own per-run shape.  The flag surface is
# --orchestrator-cores, --orchestrator-memory,
# --orchestrator-walltime (DESIGN 6.2.11, decision 2).  An
# explicit flag wins over the site's orchestrator block, KEY BY
# KEY: overriding the memory must leave the site's cores and
# walltime standing, which a whole-block replacement would
# silently discard.  A key nobody sets stays absent, and
# build_orchestrator_sbatch decides what an absent key means --
# cores and memory simply go unrequested, while walltime falls
# back once more, to the run's resolved --walltime, so a driver
# job always carries a time limit.
#
# NOTE the worker flags do NOT reach here: --walltime and --nodes
# size the WORKER class.  A curator shortening --walltime is
# speaking about the calculations, not about the process that
# submits them.
function resolve_orchestrator(site, cli):
    shape = copy(site["orchestrator"])      # may be {} at a site
    for key in ("cores", "memory", "walltime"):
        flag = getattr(cli, "orchestrator_" + key, None)
        if flag is not None:
            shape[key] = flag
    return shape
```

```
function build_dispatch_config(site, choices):
    # Local: no Parsl Config at all.  The driver runs the flight
    # in process (13.5), one unit at a time, exactly as before.
    if choices["dispatch"] == "local":
        return None
    if choices["dispatch"] == "slurm-pooled":
        return build_pooled_config(site, choices)
    if choices["dispatch"] == "slurm-per-job":
        return build_per_job_config(site, choices)
    raise ConfigError("unknown dispatch " + choices["dispatch"])
```

Both cluster shapes are the *same* SlurmProvider wiring with
different block geometry, so one helper turns site facts plus
per-run choices into the provider and the two builders only
differ in how blocks map to units.

```
function slurm_provider(site, choices, nodes_per_block,
                        init_blocks, min_blocks, max_blocks,
                        workers_per_block = 1):
    # Guard the deferred parallel seam first: refuse any parallel
    # knob set away from its serial default (see _require_serial_only).
    _require_serial_only(site)
    # worker_init is the site's bring-up script, so a worker can
    # find imago; account/partition/walltime come from the resolved
    # choices; the memory, core, and GPU knobs ride along as raw
    # scheduler directives (scheduler_options).  workers_per_block is
    # how many calculations share a node, so the per-node memory and
    # core requests both scale with it.
    #
    # exclusive is stated, not defaulted.  The provider's own default
    # claims the whole node, which would undo the slice the request
    # just asked for (DESIGN 6.2.11): a one-core block would hold
    # every core on the node, and sibling blocks would each queue for
    # a node of their own rather than sharing one.  scheduler_options
    # names the cores that this then leaves us, so the two belong
    # together -- neither is correct without the other.
    return SlurmProvider(
        partition         = choices["partition"],
        account           = site["account"],
        walltime          = choices["walltime"],
        nodes_per_block   = nodes_per_block,
        init_blocks       = init_blocks,
        min_blocks        = min_blocks,
        max_blocks        = max_blocks,
        worker_init       = join_lines(site["worker_init"]),
        launcher          = make_launcher(site),
        exclusive         = false,
        scheduler_options = scheduler_options(
                                site, workers_per_block))
```

```
function build_pooled_config(site, choices):
    # One (optionally auto-scaled) allocation; many units stream
    # through its workers.  Size the block by the per-run nodes
    # and the site's per-node worker packing.  max_blocks lets
    # the pool grow when work backs up.  The SAME packed-worker
    # count caps the executor and scales the memory request.
    packed_workers = workers_per_node(site)
    provider = slurm_provider(site, choices,
        nodes_per_block = choices["nodes"],
        init_blocks = 1, min_blocks = 1,
        max_blocks  = site["max_blocks"],
        workers_per_block = packed_workers)
    executor = HighThroughputExecutor(
        label                = "imago-pooled",
        provider             = provider,
        cores_per_worker     = site["cores_per_worker"],
        max_workers_per_node = packed_workers)
    return Config(executors = [executor])
```

```
function build_per_job_config(site, choices):
    # One scheduler submission per unit: each unit maps to its
    # own one-node, one-worker block, so calculations queue and
    # run independently.  max_blocks bounds how many run at once.
    provider = slurm_provider(site, choices,
        nodes_per_block = 1,
        init_blocks = 0, min_blocks = 0,
        max_blocks  = site["max_blocks"],
        workers_per_block = 1)      # one calc/node -> one worker's mem
    executor = HighThroughputExecutor(
        label                = "imago-per-job",
        provider             = provider,
        max_workers_per_node = 1)   # exactly one unit per block
    return Config(executors = [executor])
```

```
function workers_per_node(site):
    # Explicit override wins; else derive from the node's cores
    # and the per-worker core count; else fall back to one worker
    # per node (the no-cores_per_node default).
    if site["workers_per_node"] is not None:
        return site["workers_per_node"]
    if site["cores_per_node"] is not None:
        return max(1, site["cores_per_node"] //
                      site["cores_per_worker"])
    return 1
```

```
function _require_serial_only(site):
    # The deferred parallel seam.  Today imago is serial: one
    # calculation on one core through the single-node launcher.  The
    # knobs that describe a parallel calculation -- a non-serial
    # launcher, the ranks_per_worker x threads_per_rank split, and the
    # binding / omp_* placement -- cannot be realized yet, so any of
    # them set away from its serial default is a clear error rather
    # than a silently dropped setting.  A real MPI launcher (TODO C100
    # / C81) replaces this guard and consumes those knobs at launch.
    serial_defaults = {launcher: "single", ranks_per_worker: 1,
        threads_per_rank: 1, binding: None, omp_places: None,
        omp_proc_bind: None}
    for knob, default in serial_defaults:
        if site[knob] != default:
            raise NotImplementedError(knob + " is the deferred "
                "parallel-imago seam; leave it at its serial default")
```

```
function make_launcher(site):
    # Serial today: one process per worker.  The MPI launcher that
    # would honour the ranks_per_worker x threads_per_rank split and
    # the binding / omp_* placement is the deferred seam (already
    # refused by _require_serial_only), so a non-serial launcher
    # raises rather than returning a launcher that does not exist yet.
    if site["launcher"] == "single":
        return SingleNodeLauncher()
    raise NotImplementedError("MPI launcher is the deferred seam")
```

```
function scheduler_options(site, workers_per_block = 1):
    # Assemble the raw scheduler directives the site facts imply --
    # the memory guard and the GPU request, which are allocation-time
    # requests and so belong in #SBATCH -- then append
    # extra_scheduler_options verbatim so a power user is never
    # blocked by the schema.  CPU/NUMA binding is NOT here: pinning is
    # a launch-time concern (srun --cpu-bind, OMP_PLACES), applied by
    # the launcher in the deferred parallel path, not a batch
    # directive.  Returns the directives joined into one string.
    #
    # The memory guard is DERIVED, not copied.  memory_per_worker is
    # what one calculation needs, while the scheduler's --mem is a
    # per-NODE figure, and a node runs workers_per_block calculations
    # at once (one under the per-job shape, the node's packed worker
    # count under the pooled shape).  memory_per_node is never spent
    # here: it is capacity, not a request (DESIGN 6.2.11).
    #
    # The core request is derived the SAME way and for the same
    # reason: the block asks for its own workers' slices and no more
    # (DESIGN 6.2.11, "a block asks for its slice, not for the node").
    # It must be stated -- a block that omits it takes the scheduler's
    # one-core default, which silently starves a packed pool.  One
    # task per node holds the whole worker pool (the dispatch driver
    # submits tasks_per_node = 1), so the node's cores are the task's
    # cores and --cpus-per-task carries the count.
    lines = []
    if site["memory_per_worker"]:
        node_memory_gb = (site["memory_per_worker"]
                          * workers_per_block)
        lines.append("#SBATCH --mem=" + node_memory_gb + "G")
    node_cores = site["cores_per_worker"] * workers_per_block
    lines.append("#SBATCH --cpus-per-task=" + node_cores)
    if site["gpus_per_node"] > 0: lines.append(gres_line(site))
    lines.extend(site["extra_scheduler_options"])
    return join_lines(lines)
```

The producer change-over (DESIGN 6.2.11; TODO C100) needs no
client-specific worker-builder.  Because the generator lives
in kaleidoscope and the driver auto-selects the executor
(13.5), every client -- the producer, the validation harness,
future flights -- uses the SAME two steps: attach the
generated config, then call dispatch.  The producer's old
`curation_executor` (which always returned a `LocalExecutor`
and carried the re-run switch) goes away; the re-run switch
becomes a `dispatch` argument, where the run-reuse cache it
governs already lives.

Those two steps are themselves shared, in kaleidoscope, so no
client copies them.  `resolve_dispatch` turns a dispatch choice
into `(parsl_config, choices)`, and `write_resolved_dispatch`
records the resolved choices beside the run; a client wires
them around its own dispatch call:

```
# SHARED in kaleidoscope -- the run_flight steps every client uses.
function resolve_dispatch(dispatch, partition, nodes, walltime,
                          profile):
    if dispatch == "local":
        # The deliberate opt-out: no settings file is read and no
        #   Config is built, so a laptop or the test suite runs in
        #   process without a clusterrc present at all.
        return (None, None)
    # A cluster shape: the settings file IS required here, and a gap
    #   in its required core is a config error raised up front
    #   (load_site_config), never a quiet local fall-back.  Passing
    #   the queue is what makes the loader overlay it; the remaining
    #   per-run choices then default from the overlaid site (DESIGN
    #   6.2.11, decision 1: defaults -> profile -> queue -> flags).
    site    = load_site_config(profile, partition)
    choices = resolve_choices(site, {dispatch, partition, nodes,
                                     walltime})
    return (build_dispatch_config(site, choices), choices)

function write_resolved_dispatch(run_dir, choices, profile):
    # A small human-readable record for reproducibility: the dispatch
    #   shape, queue, nodes, and walltime actually used, plus the
    #   profile when one was selected.  The stable site facts are NOT
    #   duplicated -- they live in clusterrc.py, and the profile name
    #   pins which overlay fed this run.
    write_lines(run_dir + "/resolved_dispatch.toml",
                ["profile" if profile, dispatch, partition,
                 nodes, walltime])
```

```
# CLIENT side -- the SAME shape for every flight; the client adds
#   only its own build (before) and harvest (after) around this.
function run_flight(flight, cli):
    flight.parsl_config, choices = resolve_dispatch(cli.dispatch,
        cli.partition, cli.nodes, cli.walltime, cli.profile)
    if cli.save_config and choices is not None:
        write_resolved_dispatch(flight.root, choices, cli.profile)
    # No explicit executor: the driver picks Local or Parsl from
    #   flight.parsl_config.  The re-run switch rides as a driver
    #   argument, not bundled into a worker (DESIGN 6.2.5).
    return dispatch(flight, force=cli.force)
```

The run-reuse cache (13.4) is untouched: a worker executes
each unit in its own run directory on the shared filesystem
exactly as the in-process local path does, so a cluster run
and a local run share one cache.

**The driver's own batch job.**  Everything above places each
*unit*.  It leaves open where the *driver* runs -- the
orchestrator process that reads the manifest, prepares every
unit (13.2 / 11.4), decides cache hits from local files, and
submits and awaits the rest.  Because the driver now does real
per-unit work before any SCF (a makeinput build, plus a fast
`imago -loen` when a solid's species assignment needs one, once
per unit *including cache hits*), at scale it would occupy a
login node's terminal for the whole flight.  So the driver may
be wrapped in a scheduler job of its own, sized from the site's
`orchestrator` block -- a job class distinct from the per-worker
sizing, because one process that fans work out and one process
that runs a calculation are different shapes and conflating them
would missize both (DESIGN 6.2.11; ARCHITECTURE 9.4).

The generator lives in kaleidoscope beside the `Config`
builders, so every future orchestrator renders its job the same
way.  Note the `extra_scheduler_options` passthrough: those
entries are already complete `#SBATCH` lines, exactly as
`scheduler_options` forwards them to Parsl, so they are copied
verbatim rather than given a second directive marker.

```
function build_orchestrator_sbatch(site, choices, command,
                                   orchestrator = None):
    # The driver is ONE process, so the header asks for one node
    # with the orchestrator shape.  `orchestrator` is the shape
    # resolve_orchestrator merged from the site block and this
    # run's flags; when a caller passes none, the site block
    # stands alone.  A missing walltime falls back to the run's
    # resolved walltime, so the driver's job always carries a
    # time limit.  `command` is the already-quoted command line
    # the batch job runs.  Test for ABSENCE, not falsiness: a caller
    # that deliberately passes an empty shape means "request nothing
    # but the fallbacks," and must not silently re-inherit the site
    # block.
    orch     = (orchestrator if orchestrator is not None
                else site.get("orchestrator", {}))
    cores    = orch.get("cores", 1)
    memory   = orch.get("memory")                 # None -> no --mem
    walltime = orch.get("walltime") or choices["walltime"]

    # A login shell, so worker_init below runs in a shell whose
    # profile has been read.  Where that bring-up uses `module`,
    # a plain shell would work only when the submitting shell had
    # already been set up, and fail from cron, a workflow driver,
    # or --export=NONE (DESIGN 6.2.11).
    lines = ["#!/bin/bash -l",
             "#SBATCH --job-name=imago-orchestrator"]
    if site["account"]:                           # some sites need none
        lines.append("#SBATCH --account=" + site["account"])
    lines.append("#SBATCH --partition=" + choices["partition"])
    lines.append("#SBATCH --nodes=1")
    lines.append("#SBATCH --cpus-per-task=" + cores)
    if memory:
        lines.append("#SBATCH --mem=" + memory)
    lines.append("#SBATCH --time=" + walltime)
    lines.extend(site["extra_scheduler_options"])   # already #SBATCH

    # The bring-up runs first so the batch job can find imago, then
    # the producer command itself.
    lines.append("")
    lines.extend(site["worker_init"])
    lines.append("")
    lines.append(command)
    return join_lines(lines)
```

`join_lines` finishes with a trailing newline, in this generator
and in the md one below, so the file ends the way a text file is
expected to end and the last command is a complete line.

**The md generator.**  The second submission-file generator sits
beside the first, so a reader who finds one finds the other and
the two stay alike where they can -- both open with a login
shell, for the reason DESIGN 6.2.11 gives.  It differs in four
ways, each following from the job being many MPI ranks of an
external program rather than one driver process: it asks for
`--ntasks` instead of `--cpus-per-task`; it runs the md block's
own bring-up instead of `worker_init`, and refuses to write a
file at all when that bring-up is missing; and it pins one
thread per rank, because ranks sized to fill a node must each
hold a single core.

```
function build_md_sbatch(site, choices, command, md = None):
    # Test for ABSENCE, not falsiness, exactly as the orchestrator
    # generator does: a caller passing an empty shape means
    # "request nothing but the fallbacks" and must not silently
    # re-inherit the site block.  The SIZING keys fall back; the
    # bring-up below does not, so a site with no md block at all
    # is refused rather than handed a job that cannot start.
    shape    = (md if md is not None else site.get("md", {}))
    memory   = shape.get("memory")                # None -> no --mem
    walltime = shape.get("walltime") or choices["walltime"]

    # The bring-up is required HERE rather than in the loader's
    #   required core (DESIGN 6.2.11).  Without it nothing puts the
    #   MD program on the path and the job cannot start -- but a
    #   flight that never condenses must not be refused over it, so
    #   this generator is the one that insists.  Same emptiness test
    #   the loader uses: None and [] are both unfilled.
    bring_up = shape.get("init")
    if is_empty(bring_up):
        raise ConfigError("the cluster settings file records no md "
                          "bring-up (md.init), so the generated job "
                          "would have no way to find the MD program; "
                          "fill it in clusterrc.py")

    # Ranks come from the node, never from a number written into
    #   the source: a hard-coded count is what once asked for 125
    #   tasks while naming a partition whose nodes hold 48.  Where
    #   the site recorded no core count there is nothing to derive
    #   from, so ask for ONE rank and say so in the file itself.
    #   A one-rank MD job is visibly wrong to whoever opens it,
    #   whereas a guessed count would run, and run wrong, without
    #   ever announcing that the site was never configured.
    ranks   = shape.get("ranks") or site["cores_per_node"]
    unsized = (ranks is None)
    if unsized:
        ranks = 1

    lines = ["#!/bin/bash -l",
             "#SBATCH --job-name=lmp"]
    if site["account"]:                           # some sites need none
        lines.append("#SBATCH --account=" + site["account"])
    lines.append("#SBATCH --partition=" + choices["partition"])
    lines.append("#SBATCH --nodes=1")
    lines.append("#SBATCH --ntasks=" + ranks)
    if memory:
        lines.append("#SBATCH --mem=" + memory)
    lines.append("#SBATCH --time=" + walltime)
    lines.extend(site["extra_scheduler_options"])   # already #SBATCH

    # Directives are done; a comment here cannot swallow one.
    if unsized:
        lines.append("")
        lines.append("# One rank only: this site's settings file")
        lines.append("#   records no cores_per_node, so there was")
        lines.append("#   nothing to size this job from.  Set it,")
        lines.append("#   or the md block's ranks, and rerun.")

    # The bring-up runs first so the batch job can find the MD
    #   program.  The thread pin comes AFTER it, so that a module
    #   setting a thread count of its own cannot overwrite it: the
    #   ranks were sized to fill the node, so each must hold one
    #   core, and a threaded BLAS left alone would start a thread
    #   per core in EVERY rank (DESIGN 6.2.11).
    lines.append("")
    lines.extend(bring_up)
    lines.append("")
    lines.append("export OMP_NUM_THREADS=1")
    lines.append("")
    lines.append(command)
    # Deliberately NOT written, both to stay alike with the
    #   orchestrator generator: --output/--error, leaving the
    #   scheduler's own default naming; and a cd to the submit
    #   directory, which SLURM has already done.
    return join_lines(lines)
```

**`condense.py` calls it for the condensation run.**  The script
reads `condenserc.py` for the settings that are its own business
and the site file for the cluster facts that are not (DESIGN
6.2.11).  It has no dispatch flags of its own, so its per-run
choices are simply the site's defaults -- but it reaches them
through the same resolver a flight uses, handed an empty flag
set, rather than reading `partitions[0]` and `walltime` out of
the site itself.  That is the case `resolve_choices` already
serves for a fully configured site that passes no flags, and
going through it means the day `condense.py` grows a
`--partition` of its own, the resolution needs no redesign.

It also inherits the loader's refusal.  Where the site's
required core is unfilled, `load_site_config` raises and no
submission file is written, rather than one being assembled
from guesses that would fail later at the scheduler with
nothing pointing back at the settings (DESIGN 6.2.11).

**The site is read at settings time, not at writing time**
(DESIGN 6.2.11).  The natural place to *use* the site file is
the last step of `create_lammps_files`, and that is the wrong
place to *read* it, for two reasons.  A refusal there arrives
after the bonds, the angles, the clustering and the whole
LAMMPS input have been computed, throwing that work away and
meeting the user again on the rerun; and by then the script has
entered the `lammps/` directory, so a read that searches the
current directory first (13.7 `load_site_config`) can resolve a
different settings file than the run started under.  So
`ScriptSettings` reads the site beside its `condenserc.py`
read, before any work, and hands the result down.  It reads it
*after* parsing the command line, so `--help` and a misspelled
flag still answer as they always did rather than being met by a
site-configuration error.

The submission file lands beside `lammps.in` and `lammps.dat`,
named `slurm`, exactly where the hand-built template used to be
written, so nothing downstream of it moves.

```
# Settings time, in ScriptSettings: read the site beside the
#   script's own rc file, before any work has been done and
#   while the current directory is still the one the user
#   launched from.
function condense_read_settings(cli):
    settings      = read_rc("condenserc.py")
    settings      = reconcile(settings, parse_command_line())
    # Raises where the required core is unfilled, and that
    #   refusal is inherited deliberately (DESIGN 6.2.11): a
    #   file naming the wrong queue and carrying no bring-up
    #   fails later, on another machine, with nothing pointing
    #   back to here.  Raised HERE so it costs a user nothing
    #   but the rerun of a run that has not started.
    settings.site = load_site_config()
    return settings
```

```
function condense_write_submission(site):
    # Called at the close of create_lammps_files, which has already
    #   entered the lammps/ directory, so the file lands beside the
    #   input it submits.  The site arrives already loaded, from
    #   settings time; nothing is read from disk here.
    #
    # No dispatch flags of its own, so every choice falls through
    #   to the site default -- reached through the shared resolver
    #   rather than by reading partitions[0] out of the site.
    choices = resolve_choices(site, flags_with_none_set())
    # The one line naming the MD program; everything above it in
    #   the file came from the site.
    command = 'mpirun -np "$SLURM_NTASKS" lmp -in lammps.in'
    write_file("slurm", build_md_sbatch(site, choices, command))
```

**Materialize on the login node, then submit.**  The one step
that needs the network is the structure fetch, because compute
nodes may have no internet.  So a `--submit` run materializes
every structure on the login node first, then submits the batch
job; inside that job the prepare step (11.4) consumes the
already-fetched skeletons and touches no network.  The batch job
re-invokes the producer with the same arguments *minus*
`--submit`, so it runs the build rather than submitting again.
`--submit` and `--materialize-only` are therefore mutually
exclusive: each names a different stopping point.

```
# In build_initial_potentials.py (the client), after the
# materialize pre-flight has fetched every structure.
function submit_orchestrator_batch(argv, args, data_root):
    # `argv` is the FLAG vector this run parsed -- the same list
    # main() was handed, with no program name in it.  It is passed
    # in rather than read from the process, because a library caller
    # may drive main(argv) with a vector that has nothing to do with
    # the process's own arguments; reading the process would then
    # submit a batch job running whatever launched us.
    # The driver's OWN job is sized from the same overlaid site the
    # units are, so the queue rides into the loader here too: a
    # debug queue that caps walltime caps the driver's job as well.
    site         = load_site_config(args.profile, args.partition)
    choices      = resolve_choices(site, args)
    orchestrator = resolve_orchestrator(site, args)
    # Re-run THIS producer inside the batch job, dropping --submit
    # so the batch invocation builds instead of resubmitting.  The
    # --orchestrator-* flags may ride along harmlessly: they are
    # read only when submitting, and the inner run does not submit.
    # The script names ITSELF by path, so the command is correct
    # however this process happened to be launched.
    inner   = [item for item in argv if item != "--submit"]
    command = shell_quote_all(
                  [interpreter, this_script_path, *inner])

    script_path = join(data_root, "orchestrator.sbatch")
    write_file(script_path,
               build_orchestrator_sbatch(site, choices, command,
                                         orchestrator))
    output = run(["sbatch", script_path], check = true)
    return last_token(output)      # "Submitted batch job <id>"
```

Which shape the driver's job uses is the same per-run
`--dispatch` choice: `local` inside the orchestrator job at seed
scale (the driver runs the SCFs in process, so the orchestrator
block is sized compute-heavy), `slurm-per-job` or `pooled` later
-- a flag, not a rewrite.  One thing rides with it, deferred: at
seed scale the driver prepares every unit serially inside its
job, which is exactly what keeps a cache hit off the scheduler
(13.4).  When that serial prepare becomes the bottleneck,
prepare-and-hit-test can move onto dispatched worker units, at
the cost that a hit then occupies a cheap worker slot rather
than being decided driver-local.

The discovery tool `cluster_probe.py` (a SEPARATE program, not
part of the pure-data clusterrc.py; DESIGN 6.2.11) reads what
the machine can report and writes a *starter* settings file, so
a newcomer does not hand-assemble the performance and advanced
tiers.  It is best-effort and scheduler-specific: every query
is wrapped so a missing tool or an unparseable line drops that
fact rather than aborting, and the result is a draft the user
reviews -- never an authority.

```
# In cluster_probe.py (a top-level script), NOT in clusterrc.py.
# ONLY the scheduler is queried -- never the login node's own
#   hardware (lscpu/numactl), which would describe the wrong machine.
function probe_site():
    facts = {}
    rows = parse_sinfo_rows(run_query("sinfo ... %R %c %m %G"))
    if rows:
        facts["partitions"] = distinct_partitions(rows)   # queue list
        # Each per-node number: fill it in only when every node AGREES;
        #   if the nodes disagree (a heterogeneous cluster) do NOT
        #   guess -- record the distinct values under *_options and
        #   leave the setting itself unset for the user.
        for setting in [cores, memory, gpus]:
            values = sorted(distinct values across rows)
            if len(values) == 1: facts[setting]       = values[0]
            else:                facts[setting+"_options"] = values
    # Accounts the user may charge (sacctmgr) -- a hint, not the answer.
    facts["accounts"] = user_associations()      # guarded; may be absent
    return facts

function render_starter_clusterrc(facts):
    # Self-contained: _starter_schema() is THIS tool's own copy of the
    #   settings (NOT imported from clusterrc -- a test keeps the two
    #   identical), so the tool writes a full starter without reading
    #   any clusterrc.py.  Each setting gets a one-line plain-language
    #   note.  Overlay the discovered values; leave blank + FILL IN
    #   both the required core (worker_init, partitions-if-none) AND
    #   any per-node number the nodes disagreed on, listing the values
    #   seen in a "nodes vary" note.  No login-node facts are written.
    #
    # The copy carries every job-class BLOCK the settings file has,
    #   orchestrator and md alike, in the same order and with the
    #   same defaults -- the drift test compares whole dictionaries,
    #   so a block added to one file and not the other fails it.
    #   "md.init" names a key one level inside a block, which is as
    #   deep as a block ever goes; it is blanked for the same reason
    #   worker_init is, being site convention no query can report
    #   (where an MD program was installed is policy, not fact).
    settings = _starter_schema()
    for key in ["partitions", "cores_per_node",
                "memory_per_node", "gpus_per_node"]:
        if key in facts: settings[key] = facts[key]
    return render_full_dict(settings, notes = _SETTINGS,
                            options = facts, account_hint = facts,
                            blanks = ["partitions", "worker_init",
                                      "md.init"])
```

