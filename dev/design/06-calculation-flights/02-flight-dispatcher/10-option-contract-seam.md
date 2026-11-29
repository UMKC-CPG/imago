#### 6.2.10 The makeinput/imago option-contract seam

*The collision this resolves.*  A unit carries a single
`options` dict (6.2.1), and the default wingbeat forwarded it
**whole** to both tools: `makeinput.build_run_dir(structure,
options, ...)` to build the input deck, and
`imago.ScriptSettings.from_options(options)` to drive the run.
That only works if every key is meaningful to both readers, and
it is not.  makeinput validates **strictly** -- an unrecognised
dest is a contract fault and raises (`unknown makeinput option:
'basis'`) -- while imago reads **leniently**, taking only the
keys it knows.  The two tools also use **disjoint vocabularies**
for the same physics: the basis choice is an imago run-time
selection (`scf_basis`, coded `fb -> 2` via `BASIS_CODE_MAP`)
and is never a makeinput dest at all, because makeinput writes
*all three* basis sets into `imago.dat` as an overlapping set
and the Fortran run selects one.  So the first imago-only key
the producer emitted (`basis`) aborted every unit before
makeinput could build anything.

*Two root causes, kept separate.*

1. **One options dictionary, two tools.**  The single `options`
   dictionary must serve a strict consumer (makeinput) and a
   lenient one (imago) whose recognised keys do not overlap.
2. **Wrong vocabulary.**  The producer emitted physics names
   (`functional`, `kpoint_integration`, `kpoint_shift`,
   `scf_threshold`) where the tools expect their own dest names
   and coded values (`xccode = 100`, `scfkpint = 1`, ...), and it
   emitted build-identity bookkeeping (`imago_commit`) that is
   not a tool input at all.

*Freedom to refactor the tools.*  `makeinput.py` and `imago.py`
are **ours to change** -- they are not fixed external programs.
Where a change to either makes the split cleaner (a new dest such
as the `-converg` option below, an exported `OPTION_KEYS` set, a
helper that reports which keys a tool recognises, or a tidier
`from_options` contract), prefer changing the tool over
contorting the wingbeat around its present shape.  The decisions
below assume that latitude.

*Decision 1 -- the wingbeat owns the split.*  Partitioning the
options dictionary is the **wingbeat's** responsibility, not
`run_structure`'s.  The wingbeat is the one component that
already runs *both* tools
and is, by construction, the imago-specific adapter (6.2.2);
letting it route options keeps the dispatch core domain-ignorant
(Principle 8) while placing the makeinput/imago knowledge exactly
where the rest of that knowledge already lives.  `run_structure`
is therefore no longer a splitter (this amends 6.1.3 / 6.3.6):
the wingbeat calls `makeinput.build_run_dir` and
`imago.run_prepared` itself, handing each its own separated set
of options.

*Decision 2 -- the producer speaks the tools' vocabulary; the
wingbeat is a pure router.*  `make_producer_options` (5.7)
translates the manifest's human-readable physics
(`functional = "wigner"`, `kpoint_integration =
"linear-tetrahedral"`, `basis = "fb"`) into the **dest-keyed,
coded** options the `from_options` APIs already require
(`xccode = 100`, `scfkpint = 1`, `scf_basis = "fb"`, ...).  The
wingbeat then routes purely by namespace and never value-codes:
the translation lives in the producer, where the physics intent
is known, mirroring how `-xccode` already takes the integer code
defined in `xc_code.dat`.

*The physics names still feed the builder -- through their own
channel.*  Those same three names also drive the flight builder's
predictor and its `PredictionRecord` (6.2.8), which need the human
words (`wigner`), not the codes (`100`).  They reach the builder as
a separate `submodel` dict, never through `options`: the coded
`options` stay strictly tool-facing, and the human sub-model keeps
its own home (6.2.8 / 6.2.9).  Only the basis appears in both
channels -- as `submodel["basis"]` and the run-time `scf_basis` --
because it is genuinely both a prediction input and an imago
setting; `functional` and `kpoint_integration` carry a different
value in each channel (`wigner` vs `100`) and so never collide.

*The routing rule (two buckets).*  The wingbeat splits a
unit's options into:

- **imago run options** -- the fixed, known imago key set
  `{job, edge, scf_basis, pscf_basis, serialxyz, valgrind}`
  (6.1), exported as `imago.OPTION_KEYS` so the wingbeat does not
  hard-code it -> handed to `from_options`.
- **makeinput build options** -- everything else, handed to
  `build_run_dir`.  makeinput **keeps its strict unknown-key
  check**, which now serves as the typo backstop: a key that is
  neither an imago key nor a real makeinput dest still raises, so
  the safety that strictness buys is preserved.

*Bookkeeping is not an option.*  `options` is a dictionary of
*tool inputs*, and a fact that reaches neither tool has no business
in it.  The build identity is the standing example: it is recorded
per run and never compared (6.2.5), so it is neither an imago
setting nor a makeinput dest nor part of the key.  It therefore
rides on the `CalcUnit` itself, in a small free-form `record`
mapping the driver copies verbatim into `status.toml` at launch
and never interprets.  That keeps a third "dropped before
forwarding" bucket out of the routing rule entirely, and it keeps
makeinput's strict check meaningful -- an unrecognised key in
`options` is now always a typo, never a deliberate passenger.

| Producer emits | Bucket | Tool dest / note |
| --- | --- | --- |
| `scf_basis` | imago | basis selection, `fb -> 2` |
| `kpd` | makeinput | k-point density (already correct) |
| `xccode` | makeinput | XC functional code (wigner = 100) |
| `scfkpint` | makeinput | k-point integration (LAT = 1) |
| `kpshift` | makeinput | gamma-centred mesh offset |
| `converg` | makeinput | SCF threshold (new dest; below) |
| build identity | not an option | rides on `unit.record` (above) |

*Designed for setting migration -- not rigid about today's
split.*  The routing is by each tool's recognised-key set, not a
hard-wired ownership map, so a setting can move between the tools
without reworking the seam.  Concretely, the basis lives on the
imago side **today** only because `scf_basis` is in
`imago.OPTION_KEYS` and no makeinput basis dest exists; if a
future makeinput grows a real basis option, dropping `scf_basis`
from `imago.OPTION_KEYS` lets the basis key fall through to
makeinput on its own.  The one case the present "imago set, else
makeinput" rule does not yet cover is a setting that must reach
**both** tools at once; that would be handled by routing on each
tool's explicit recognised-set and forwarding a shared key to
both -- the natural extension point, deferred until a real
both-tools setting exists.

*Decision 3 -- SCF convergence threads like `xccode`.*  makeinput
currently has **no** dest for the SCF convergence limit: it
sources `converg_main` from the rc file and writes it into
`imago.dat`.  To let the producer pin it per reference solid, add
a makeinput option `-converg` (dest `converg`, `type=float`) that
**overrides** the rc `converg_main` when supplied and falls back
to it when absent -- structurally identical to `-xccode`
defaulting to 100.  `make_producer_options` maps the manifest
`scf_threshold` onto `converg`.  The value stays a cache-key
scalar (6.2.5), so `standard_key_fields`' `_KEY_SCALAR_NAMES` is
`("converg",)` -- the cache keys on the dest the run actually
used, and on nothing else scalar.

*Related robustness fix (surfaced by the failed smoke run).*
When every unit fails this way, no `result.toml` is written, and
opening a missing one raised `FileNotFoundError`.  A failed or
result-less unit must be treated as **non-converged** (logged and
skipped, 5.7), never an uncaught crash: the report entry `collect`
builds from `status.toml` (6.2.3) carries the terminal status, and
the climb dispatcher's `next_rung` reads it before ever opening a
`result.toml` -- a unit whose status is not a completed run yields
the FAILED marker, so the material stops non-converged (4e.5) and no
missing `result.toml` is opened.

*Follow-on code (for TODO).*  (a) add makeinput `-converg`;
(b) rewrite `make_producer_options` to emit the dest-keyed, coded
vocabulary above; (c) export `imago.OPTION_KEYS` and retire the
third routing bucket -- delete `kaleidoscope.wingbeats`'
`CACHE_ONLY_KEYS` and the partition branch that reads it, and have
the producer's unit builders set `unit.record` instead, which is
where the build identity now travels.  Those two halves must land
*together*: with the bucket gone, a key that reaches neither tool
raises, so a `make_producer_options` still emitting `imago_commit`
into `options` would abort every unit with `unknown makeinput
option: 'imago_commit'` -- the very failure this seam was written
to fix.  (d) move the
partition into `ImagoWingbeat.run` and retire the single-shared-
options call to `run_structure`; (e) update `_KEY_SCALAR_NAMES`;
(f) the completion gate reads `status.toml` before any `result.toml`
-- `collect` records the terminal status in the report entry and the
climb dispatcher checks it before reading a result -- so a missing one
cannot crash the harvest.

