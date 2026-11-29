## 35. The Single-Run Resource Specification
## (DESIGN 14; ARCHITECTURE 6.5; VISION Goal 4)

### 35.1 What this codes

DESIGN 14 turns one number -- `ranks` -- into a ready-to-submit
SLURM script under the ranks-only policy. This section specifies
the `makeinput.py` and `makeinputrc.py` changes that do it: the
`cpus` -> `ranks` rename, the `cores_per_node` site fact, the
node derivation, and the submission-file writer that emits the
MPI launcher and the one-thread-per-rank exports it does not
emit today. No engine code and no `imago.dat` field (DESIGN
14.2): the SLURM file is the single source of the request.

### 35.2 Seam inventory (read at c15fb05)

The `cpus` name appears in five places in `makeinput.py` and
once in `makeinputrc.py`; all become `ranks`:
- `makeinputrc.py` defaults dict: `cpus` -> `ranks`; a new
  `cores_per_node` site entry; `nodes` default becomes 0,
  meaning "derive it" (35.3).
- `Settings.__init__`: `self.cpus = rc["cpus"]` becomes
  `self.ranks = rc.get("ranks", rc.get("cpus", 1))` -- the
  fallback accepts an old rc file that still has `cpus` -- and
  `self.cores_per_node = rc.get("cores_per_node", <site
  default>)` is added beside it, so a file lacking the new key
  still loads. Only the template `src/scripts/makeinputrc.py`
  gains the new names; installed and `jobs/*` copies keep
  working (no forced migration).
- `_parse_slurm`: the `-n` token sets `self.ranks` (was
  `self.cpus`); `-N` sets `self.nodes` as today.
- The two help strings that name `cpus` (the `-slurm` usage
  line and the summary-help line).
- The submission-file writer, `queue_type == 3` branch: the
  `-n {settings.cpus}` header line and the run body.

Nothing else reads `self.cpus`. `imago.py`'s `IMAGO_EXE` hook
and `mpi.F90` are untouched (DESIGN 14.3), so the engine and
the launcher need no edit.

### 35.3 Node derivation and the over-subscription warning

After the rc defaults and any `-slurm` overrides are in hand,
and before the submission file is written:

```
resolveNodes (ranks, nodes, cores_per_node):
   if nodes <= 0:                     ! not stated: derive it
      nodes = ceil (ranks / cores_per_node)
   else if ranks > nodes * cores_per_node:
      warn to stderr:
         "ranks R exceed nodes N x cores_per_node C (= NC);
          the scheduler will reject or pack them."
   return nodes
```

`cores_per_node` is the site fact of 35.2; `ceil` is integer
division rounding up. The warning is NOT fatal (VISION
Principle 16: report the judgment, let the user decide).

### 35.4 The submission-file writer (queue_type == 3)

The header and the run body, replacing today's hard-coded
single-thread serial form:

```
write the SLURM header:
   #SBATCH -p <partition>
   #SBATCH -A <account>        only when account != ""
   #SBATCH -J <proj_name>
   #SBATCH -o <proj_name>.o%J
   #SBATCH -e <proj_name>.e%J
   #SBATCH -N <nodes>          resolved by 35.3
   #SBATCH -n <ranks>
   #SBATCH -c 1                one core per task (ranks-only)
   #SBATCH -t <time>
   #SBATCH --mem=<memory>

write the run body:
   source <imago_rc>/imagorc
   if flavor != "":            resolved by 35.6
      imago_env <flavor> || exit 1
   export OMP_NUM_THREADS=1
   export OPENBLAS_NUM_THREADS=1
   if ranks > 1:
      export IMAGO_EXE="mpirun -np $SLURM_NTASKS"
   cd <project dir>
   "$IMAGO_BIN/imago.py" <job flags, exactly as today>
```

What changes from today's writer, and nothing else: the `-c 1`
line; the `-n <ranks>` name (was `-n <cpus>`); the second
thread export; and the conditional launcher. The XANES bodies
(the `h == 0` base and the per-orbital target) gain the same
thread exports and the same conditional launcher; their
`imago.py` invocations do not change. When `ranks == 1` no
launcher is exported, so the run is serial exactly as today.

### 35.5 Checks

1. **Serial run unaffected.** `ranks = 1`: the generated file
   has no `IMAGO_EXE` line and `-n 1`, so `imago.py` runs the
   serial binary exactly as today; the added
   `OPENBLAS_NUM_THREADS=1` is a no-op for a one-rank run.
   A `bn_small` deck's run behaviour is unchanged.
2. **Parallel launch.** `ranks = 8`, `cores_per_node = 8`, no
   `nodes`: the header carries `-N 1 -n 8 -c 1`; the body
   exports `IMAGO_EXE="mpirun -np $SLURM_NTASKS"` and
   `OMP_NUM_THREADS=1`.
3. **Node derivation.** `ranks = 16`, `cores_per_node = 8`,
   `nodes` unset -> `-N 2`. `ranks = 20`, same -> `-N 3` (the
   ceiling, not the floor).
4. **Over-subscription warning.** `ranks = 16`, `nodes = 1`,
   `cores_per_node = 8`: `-N 1` is emitted AND a stderr warning
   is printed; the run is NOT aborted.
5. **CLI override.** `-slurm -n 4 -N 1` overrides the rc
   `ranks`/`nodes`; the summary and the `command` file record
   the resolved values.
6. **No engine change.** `imago.dat` is byte-identical to
   today for the same physics input; no ranks/threads field
   appears anywhere the engine reads.

### 35.6 Carrying the active build flavor into the job

DESIGN 14.6: the generated script must run the build that was
active when `makeinput.py` ran, because the `source imagorc`
line at its head resets `IMAGO_BIN` to production.

**Seam inventory (read at 7899124).**

- `IMAGO_DIR`, `IMAGO_BIN` -- environment variables, set by
  `.imago/imagorc` and (for `IMAGO_BIN`) repointed by
  `imago_env` in `.imago/envs.sh` to `$IMAGO_DIR/envs/<name>/bin`.
  Read here with `os.environ.get(..., "")`, once, inside
  `_make_sub_file`, which is called once per file set.
- `imago_env` -- a bash function that exists in the job's shell
  only after `source <imago_rc>/imagorc` has run (`imagorc`
  sources `envs.sh` last). The emitted line therefore follows
  the `source` line in every body. It precedes the thread and
  launcher exports only by convention; nothing in `imago_env`
  touches them.
- `_make_sub_file` in `makeinput.py` -- writes the `source`
  line at three sites (plain body, XANES base body, XANES
  target body), each followed by `f.writelines(thread_env)`.
  `thread_env` is the list the shared run-time environment is
  already collected in, built once before the file is opened.
  The flavor line is placed at the FRONT of that list, so all
  three bodies gain it from the one existing `writelines` call
  and it lands directly after each `source` line.
- Produced: at most one line of text in the submission file,
  and at most one warning on standard error per file set.
  Nothing is added to `Settings`, to the rc file or to the
  command line: the flavor is a fact about the shell, not an
  option.

**The resolver.** A module-level function, pure apart from
reading its two arguments:

```
activeFlavorName (imago_dir, imago_bin):
   ! Returns (flavor, unrecognized).  flavor is "" for
   !   production; unrecognized is true when imago_bin points
   !   somewhere this routine cannot carry into a job.
   if imago_bin == "" or imago_dir == "":
      return ("", false)             ! nothing to compare
   root = normalize (imago_dir)      ! collapse //, trailing /
   bin  = normalize (imago_bin)
   if bin == root/bin:
      return ("", false)             ! production
   if parent (parent (bin)) == root/envs
         and basename (bin) == "bin":
      text  = basename (parent (bin))
      match = full match of text against [A-Za-z0-9_-]+
      if match:
         return (the matched string, false)   ! REBUILT value
   return ("", true)
```

`normalize` is a purely textual path normalization; no link is
resolved, because both variables are built from the same
`IMAGO_DIR` text by `imagorc` and `imago_env` and so agree
textually whenever they agree at all. The returned name is the
string the pattern matched, not `text` (ARCHITECTURE 13,
"validate by rebuilding"): the emitted shell line is safe by
what this function constructs.

**The writer's use of it,** before the submission file is
opened and beside the existing thread and launcher lines:

```
(flavor, unrecognized) = activeFlavorName (env IMAGO_DIR,
                                           env IMAGO_BIN)
if unrecognized:
   warn to stderr:
      "WARNING: IMAGO_BIN (<path>) is neither the production
       bin nor a build flavor under $IMAGO_DIR/envs; the
       submission file will run the production build."
if flavor != "":
   put  "imago_env <flavor> || exit 1"  first in thread_env
```

**Checks.**

7. **Production unchanged.** `IMAGO_BIN = $IMAGO_DIR/bin`, or
   either variable unset: the generated file is byte-identical
   to the one 35.4 produced before this subsection; nothing is
   printed.
8. **Flavor carried.** `IMAGO_BIN = $IMAGO_DIR/envs/mpi/bin`:
   the line after `source .../imagorc` is
   `imago_env mpi || exit 1`, in the plain body and in both
   XANES bodies; a trailing slash or doubled slash in either
   variable changes nothing.
9. **Unrecognized directory.** `IMAGO_BIN = /some/overlay/bin`:
   no `imago_env` line, one warning naming that path, exit
   status of `makeinput.py` unaffected.
10. **Hostile name.** `IMAGO_BIN = $IMAGO_DIR/envs/a;rm -rf x/bin`
    (and a name holding a space, a `$`, or a newline): treated
    as check 9 -- no `imago_env` line is written at all.
11. **Missing flavor at run time.** With `envs/<flavor>` renamed
    away after generation, the job stops at the `imago_env`
    line with its "is not built" message and never reaches
    `imago.py`.
12. **Live.** A deck generated under `imago_env mpi` with
    `-slurm -n 2` and submitted unedited runs the MPI engine on
    two ranks; the job output opens with `imago_env`'s
    "active flavor = mpi" lines.


