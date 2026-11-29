## 14. Resource Specification for a Single Parallel Run
## (ARCHITECTURE 6.5 ranks-only ruling; VISION Goal 4)

### 14.1 What this is

Under the ranks-only ruling (ARCHITECTURE 6.5) a parallel run
is described by ONE number: how many MPI ranks to spread it
across. This section specifies how a user states that -- with
the node placement and the scheduler housekeeping that go with
it -- and how `makeinput.py` turns it into a ready-to-submit
batch script, so that no one hand-writes a SLURM file.

It is the SINGLE-JOB resource request only. The flight layer
(section 6) that runs many calculations at once, and the cost
dataspace (section 8) that will one day PREDICT the right rank
count, are separate concerns; both consume the same one-number
request when they arrive, and neither is a prerequisite here.

### 14.2 The one knob, and where each part of it goes

The user states, in `makeinputrc.py` (the site-and-defaults
file they already edit) or overridden on the `makeinput.py`
command line:

- `ranks` -- the number of MPI ranks. One thread each, so this
  is also the core count and the scheduler task count.
- `nodes` -- how many nodes to place them on. Derived from
  `ranks` and the site's `cores_per_node` when the user does
  not give it (14.4); stated explicitly when a particular
  spread is wanted.
- `walltime` (the `time` field), `memory`, `partition`,
  `account` -- the scheduler housekeeping already present today.

`makeinput.py` writes these into the submission file it already
generates (queue type 3, SLURM):

```
#SBATCH -N <nodes>
#SBATCH -n <ranks>       ! the task count == SLURM_NTASKS
#SBATCH -c 1             ! one core per task: the ranks-only policy
#SBATCH -t <walltime>
#SBATCH --mem=<memory>
#SBATCH -p <partition>
#SBATCH -A <account>     ! omitted when empty
...
source <imago_rc>/imagorc
imago_env <flavor> || exit 1   ! only under a build flavor (14.6)
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export IMAGO_EXE="mpirun -np $SLURM_NTASKS"   ! only when ranks > 1
cd <project> ; "$IMAGO_BIN/imago.py" <job flags>
```

Three points fix the design:

- **The launcher rides the existing hook.** `imago.py` already
  prefixes the binary call with `$IMAGO_EXE` (ARCHITECTURE
  6.5). So a parallel run needs NO change to `imago.py`: the
  generated script sets `IMAGO_EXE` to `mpirun -np
  $SLURM_NTASKS`, and `$SLURM_NTASKS` is exactly the `-n
  <ranks>` above -- the rank count is stated once and read
  once. When `ranks == 1` the script leaves `IMAGO_EXE` unset
  and the serial path is byte-for-byte unchanged.
- **One thread per rank is emitted, not assumed.** The script
  exports `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`
  (ARCHITECTURE 6.5). The build still links a threaded BLAS;
  the policy is set here, at the one place the run is launched.
- **`imago.dat` is untouched.** Nothing about ranks, nodes or
  threads enters the engine's input file. The engine learns
  its rank count from `MPI_Comm_size` at run time (the O_MPI
  module, PSEUDOCODE 24) and its thread count from the
  environment above. So the submission file is the SINGLE
  source of the resource request, and the "does imago.dat or
  the SLURM file carry it" question resolves cleanly: neither
  feeds the engine a number; the engine reads the world the
  script launched.

### 14.3 Seam inventory (read at c15fb05)

Everything the change consumes or produces:

- `makeinputrc.py`, the defaults dictionary -- carries
  `partition`, `account`, `memory`, `cpus`, `nodes`, `time`,
  `queue_type` today. `cpus` is renamed `ranks` (its meaning
  under ranks-only: the MPI rank count == SLURM `-n`); a
  `cores_per_node` site entry is added for the derivation of
  14.4. Loaded by makeinput at start-up.
- `makeinput.py` `Settings.__init__` -- reads the dictionary
  into `self.ranks`, `self.nodes`, `self.cores_per_node`,
  `self.partition`, `self.account`, `self.memory`, `self.time`.
  To spare existing rc files a forced edit (the installed
  `.imago/makeinputrc.py` and the many `jobs/*/makeinputrc.py`
  copies still carry `cpus` and lack `cores_per_node`), the
  read is by FALLBACK, not by direct subscript:
  `ranks = rc.get("ranks", rc.get("cpus", 1))` accepts the old
  key, and `cores_per_node = rc.get("cores_per_node", <site
  default>)` supplies one when the key is absent. Only the
  template `src/scripts/makeinputrc.py` is updated to the new
  names; old copies keep working (no forced migration).
- `makeinput.py` command-line parse -- the tokens that set
  `cpus`/`nodes` today become `ranks`/`nodes`, so a run may
  override the rc defaults per invocation.
- `makeinput.py` submission-file writer (the `queue_type == 3`
  branch) -- emits the `-N/-n/-c/-t/--mem/-p/-A` header from
  those fields, the two thread exports, and the conditional
  `IMAGO_EXE` launcher. This is the ONLY behavioural change:
  today the branch hard-codes `OMP_NUM_THREADS=1` and never
  emits a launcher, so its generated script runs serial even
  when `-n` exceeds one.
- `imago.py`, the `IMAGO_EXE` hook (`sub_mechanism`) --
  UNCHANGED; it already prefixes the launcher.
- The engine (`mpi.F90`, O_MPI) -- UNCHANGED; `MPI_Comm_size`
  already delivers the rank count, and no `imago.dat` field is
  added or read.

### 14.4 Deriving nodes from ranks

The user's real intent is usually "give me N ranks"; the node
count is a placement detail the site fixes. So when `nodes` is
not stated, makeinput derives it as
`ceil(ranks / cores_per_node)` from the site's cores-per-node;
and when it IS stated, makeinput uses it and WARNS if `ranks >
nodes * cores_per_node` (an over-subscription the scheduler
would reject or silently pack). `cores_per_node` is a site fact
in `makeinputrc.py`, set once per machine -- the "describe the
site once" of VISION Goal 4, in its smallest form.

### 14.5 What this is not

No flight layer, no cost prediction, no per-phase allocation
(there is none under ranks-only). The section adds one clean
front-end to the single-job path and nothing more; the same
`ranks` number is what the flight layer (section 6) and the
cost dataspace (section 8) will later generate and predict.

### 14.6 The job runs the build its inputs were made under

A batch job starts in a fresh shell, and the first thing the
generated script does there is source `imagorc`. That file sets
`IMAGO_BIN` to the production directory `$IMAGO_DIR/bin`
without looking at what the variable held before. A user who
activated a build flavor (ARCHITECTURE 4.1: `imago_env mpi`,
`imago_env asan`, ...) and then ran `makeinput.py` therefore
gets a script that silently runs a DIFFERENT build from the one
in their shell -- and when production holds no engine at all
(scripts only, the engine reached solely through flavors), a
script that cannot run.

The rule: **the generated script selects the flavor that was
active when `makeinput.py` ran.** Immediately after the `source`
line it carries

```
imago_env <flavor> || exit 1
```

and carries no such line when production was active. The
`|| exit 1` matters: `imago_env` returns non-zero when the
flavor directory is missing (deleted or never built on this
machine), and a job that carried on would run production under
a launcher meant for another build. Stopping is the visible
outcome.

Why select by NAME through `imago_env`, and not write the
`IMAGO_BIN` path into the script: the switcher is the one place
that knows what activating a flavor means (`IMAGO_BIN`, `PATH`,
`PYTHONPATH`, and per-flavor extras such as the sanitizer
options). A script that exported the path itself would be a
second, partial copy of that knowledge.

Why makeinput decides, and not `imagorc`: making `imagorc` keep
an inherited `IMAGO_BIN` would tie the job to whatever the
submitting shell exported at `sbatch` time -- invisible in the
script, and absent entirely when the scheduler does not forward
the environment. Written into the script, the choice can be
read, edited and resubmitted.

**Recognizing the active flavor.** `imago_env` leaves exactly
one durable trace: `IMAGO_BIN` equals `$IMAGO_DIR/envs/<name>/bin`.
makeinput compares the two environment variables after
normalizing both paths:

- `IMAGO_BIN` is `$IMAGO_DIR/bin`, or is unset: production; no
  line is written.
- `IMAGO_BIN` is `$IMAGO_DIR/envs/<name>/bin` and `<name>` is
  made only of letters, digits, `_` and `-`: flavor `<name>`.
- anything else (a hand-assembled overlay directory, or a
  flavor name outside that alphabet): no line is written and a
  warning on standard error says the job will run production,
  naming the directory that could not be carried over. The run
  is not aborted (VISION Principle 16).

The alphabet restriction is ARCHITECTURE 13 applied: the name
arrives from an environment variable and is written into a file
the shell will execute, so it is data on its way to becoming
code. makeinput writes the name it REBUILT from the match
against that alphabet, never the original text, so the safety
of the emitted line is a local property of the function that
emits it.

**Seam inventory (read at 7899124).**

- `IMAGO_DIR`, `IMAGO_BIN` -- exported by `.imago/imagorc`
  (`IMAGO_BIN` unconditionally to `$IMAGO_DIR/bin`), then
  `IMAGO_BIN` repointed by `imago_env` in `.imago/envs.sh`.
  Read by makeinput from its own environment at the moment the
  submission file is written; makeinput reads neither today
  (it reads only `IMAGO_RC`, for the `source` line).
- `imago_env` -- a shell function defined by `envs.sh`, which
  `imagorc` sources as its last act. So the function exists in
  the job's shell once the `source` line has run, and the new
  line must come AFTER it. `imagorc` also resets `IMAGO_EXE` to
  empty, so the launcher export must stay after it too, as it
  is today.
- What `imago_env <name>` does inside the job: checks that
  `$IMAGO_DIR/envs/<name>/bin` exists (returns 1 otherwise),
  drops the previously active bin from `PATH` / `PYTHONPATH`,
  prepends the flavor bin to both, and exports `IMAGO_BIN`. It
  prints two lines to standard output, which land in the job's
  output file and record which build ran. `imagorc` has by then
  already put the production bin on `PATH`; it stays there
  BEHIND the flavor bin, which is harmless -- a flavor bin holds
  a link for every production script, so nothing falls through.
- `imago.py` -- UNCHANGED. It takes `bin_dir` from `IMAGO_BIN`
  and the launcher from `IMAGO_EXE`, both now correct by the
  time it starts.
- The submission-file writer (`_make_sub_file`) -- the one
  routine edited. All three job bodies (plain, XANES base,
  XANES target) and all four queue types share the `source`
  line, so all gain the flavor line; the shell function is
  bash, as `imagorc` itself already is.
- NOT covered: the launcher and the Python interpreter. The
  job finds `mpirun` and `python3` on the `PATH` the scheduler
  forwards from the submitting shell (the `cpgp` environment
  and the Imago virtual environment). That is a separate seam
  from the build choice and is left as it is.

