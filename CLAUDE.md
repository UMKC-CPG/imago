# Imago Project

## Document Hierarchy

This project follows a five-level document chain. All design
documents live in `dev/`. Read them in order when starting work:

1. `dev/VISION.md` -- goals, principles, non-negotiables
2. `dev/ARCHITECTURE.md` -- layout, modules, dependencies
3. `dev/DESIGN.md` -- algorithms, data structures, math
4. `dev/PSEUDOCODE.md` -- language-agnostic algorithm specs
5. Source code in `src/`

`dev/TODO.md` tracks tasks organized by level. Use `/focus` to
start a session and `/refine` to check consistency across the
chain.

**Every one of these documents is an index.** `dev/VISION.md`,
`dev/ARCHITECTURE.md`, `dev/DESIGN.md`, `dev/PSEUDOCODE.md`, and
`dev/TODO.md` each hold a table of sections; the sections
themselves live one per file in the directory of the same name
(`dev/vision/`, `dev/architecture/`, `dev/design/`,
`dev/pseudocode/`, `dev/todo/`). As single files DESIGN and
PSEUDOCODE had each reached 900 KB, at which point no reader --
human or machine -- could load one to change a paragraph. Read the
index to find the section, then read only that file.

**The same rule applies at every depth.** A section file that
passes roughly 1,500 lines becomes an index itself, over a
directory of the same name beside it:
`design/05-initial-potential-db.md` indexes
`design/05-initial-potential-db/02-toml-schema.md`, which is
DESIGN 5.2. When a section file contains a `Sections` table, it is
an index -- follow the table down rather than expecting the content
in that file. Section numbers and the paths of existing files never
change when a split happens, so a citation by number ("DESIGN
6.2.5", "PSEUDOCODE 41.6") always resolves: each component of the
number is one step down the directory tree.

When you add a section at any depth, create its file AND add its
row to the index directly above it in the same edit. An index that
has drifted from its directory is the one failure mode this layout
introduces, and `/refine` checks for it.

**Do not create a file at the top of `dev/`.** The top holds the
four chain documents, `TODO.md`, and `README.md`, and nothing else.
A working note goes in `dev/notes/`, a campaign ledger in
`dev/campaigns/` (`debug.md`, `performance.md`, `security.md`), and
a new topic of a chain document in that document's directory.
`dev/README.md` states the layout rule in full and describes
everything in `dev/` that is not part of the chain.

## Chain Discipline: No Code Without Pseudocode

The chain runs downward: VISION -> ARCHITECTURE -> DESIGN ->
PSEUDOCODE -> code. A new feature enters at the top and flows
down. Each level is the specification for the one below it, and
each is written before that one exists.

**The gate.** Before editing any file under `src/`, the
governing PSEUDOCODE section must already exist and must already
describe the change. If it does not, stop and write it first,
and say so plainly rather than proceeding and back-filling
afterward. A back-filled level is not a level: nobody reviewed
the code against it, so it records what was built rather than
specifying what should have been.

**Announce the level.** When beginning a coded task, name the
PSEUDOCODE section that governs it before touching `src/`. Being
unable to name one is itself the answer -- the pseudocode is
missing and must be written.

**A detailed TODO entry is not pseudocode.** This is the trap
that has actually caught us. A task entry that names the
functions, the files, and the call sequence reads like a
specification and is detailed enough to code from directly. It
is not a level of the chain. It is never checked against DESIGN
by `/refine`, and once its box is ticked it is never read again.
When a task's plan grows specific enough to implement from, that
specificity belongs in PSEUDOCODE -- move it there and leave the
TODO entry pointing at the section.

**Why this matters more than it looks.** The chain is what lets
a reader who has been away trust the source. Code with a
pseudocode section above it can be checked against a spec that a
human agreed to. Code without one can only be checked against
itself, which is no check at all. Skipping the level costs
nothing on the day it is skipped and costs the project its
reviewability forever after.

**The one legitimate upward edit.** Pseudocode may be brought
into agreement with existing code only where that code has first
been verified to implement DESIGN faithfully. Anywhere else, a
disagreement between pseudocode and code means the *code* is
wrong. Never edit the pseudocode to match code merely because
the code is already written.

**New work grafted onto existing code needs a seam inventory.**
Writing a level from the level above is sufficient only when the
new work is a new subsystem. When it must attach to a running
program, the lower levels take that program as a SECOND input,
and a graft point specified without reading the code on the
other side of it is specified from imagination.

So a DESIGN or PSEUDOCODE section that modifies existing code is
not finished until it names, for every quantity the new code
consumes or produces: where it comes from, who allocates it, who
loads it, and when. Write that inventory into the section. It is
what a later reader checks the prose against, and it is where
this project's specification errors have actually occurred --
every one of them at a boundary with a routine nobody had read,
none of them in the algorithm itself.

The inventory also settles structure that would otherwise look
like taste. If a quantity is loaded per k-point inside an
existing loop, a new consumer of it has to sit in that loop; that
is a consequence of the seam, not a preference.

**Verify the section you are copying from.** Modelling new
pseudocode on an existing section propagates that section's
defects sideways into work that then looks independently
derived. Check the model section against its own code first.

## Level Awareness

During development conversations, the programmer may shift
between levels of the design chain without explicitly noticing.
For example, a discussion about a code fix may drift into
questioning an algorithm's design, or a design discussion may
surface a conflict with a core principle.

When you notice the conversation has moved to a different level
than where it started, say so briefly. For example: "This sounds
like it's becoming an ARCHITECTURE question -- should we capture
it there before continuing with the code?" The goal is awareness,
not interruption. Let the programmer decide whether to switch
context, propagate the change to the appropriate document, or
stay focused and defer.

Do not enforce rigid boundaries. The levels exist to organize
thinking, not to prevent it. A developer who is on a productive
train of thought should not be stopped -- but when the thought
resolves, help them recognize which documents it touches so
nothing is left inconsistent.

## Secondary Agents and Forks

Do NOT spin up secondary agents, forks, or background
subagents to edit documents or code without the programmer's
explicit say-so. Asking is mandatory, and it must be a plain,
visible question -- "Do you want me to fan this out to a
separate agent, or should I just do it inline here?" -- never
buried inside an obtuse command or a multi-step sequence the
programmer cannot easily see and veto.

The default for any bounded edit (a known set of spots across a
few files) is to do it INLINE in the main thread, one edit at a
time, so the programmer can follow along. Forks are expensive
(they clone the whole conversation context) and confusing to
watch alongside the main thread. Reserve them for genuinely
parallel work or broad read-only searches, and only after an
explicit, transparent yes.

## Several Sessions in One Working Tree

The programmer runs more than one Claude session in this
working tree at a time, each on a separate piece of work. The
sessions share everything: the files, the git index, the chain
documents and the ledgers. Two sessions on separate work do not
collide by editing the same lines. They collide when one of them
acts on "everything that has changed" and so takes up the
other's unfinished work. That has happened: a build script took
its list of files from `git diff`, and compiled another
session's half-made edit into its test engine.

**Each session keeps one claim file**, written before its first
edit: `jobs/claude/claims/<work-name>.md`, where the name is that
of the session's directory under `jobs/claude/`. A session
writes only its own claim, so there is nothing to lock. `jobs/`
is not tracked, so a claim never reaches a commit. The claim
states:

- the name of the work and the date it started;
- every file under `src/` that the session edits or will edit;
- the numbers it has reserved: BUG, SEC and task numbers, and
  new sections of the chain documents;
- the build trees, overlay `bin` directories and scratch
  directories that are its own.

Keep the claim current. A file is added to it before the file
is edited, not afterwards.

**The rules.**

1. **Read every claim before starting, and write your own
   before the first edit.** Then read the others once more. If
   two claims name the same file or the same number, the one
   written later stops and asks the programmer.
2. **Never edit a file that another claim names.** If the work
   turns out to need one, stop and ask. This scheme protects
   sessions whose work is separate; it does not make two
   sessions safe on the same code, and this rule is what turns
   that case into a question.
3. **Name files explicitly, from your own claim.** A build
   script, a patch, a copy into a build tree or a test run never
   takes its list of files from `git diff`, `git status` or a
   wildcard over the tree.
4. **Commit by path.** `git commit <paths>` commits those paths
   and nothing else, whatever else is staged. Never
   `git add -A`, `git add .` or `git commit -a`; and never a
   plain `git commit` after `git add`, because the index is
   shared and may hold the other session's files. Check
   `git status` first: a file you do not recognise belongs to
   someone else and is left alone.
5. **Never restore across the tree.** No `git stash`, no
   `git reset`, no `git checkout` or `git restore` of anything
   but a file in your own claim, and of that file only after
   confirming it holds no change you have not saved.
6. **Reserve a number before using it.** Look at the register
   (the ledger, the index of the chain document, the task file)
   and at every claim, take the next free number, and write it
   into your claim first.
7. **Edit a shared register in one small step.** The ledgers,
   the indexes of the chain documents, `dev/TODO.md` and the
   memory index are edited by every session. Read the file
   immediately before the edit, change only your own entry or
   row, and never write the whole file back.
8. **Build only in your own trees.** Never build in, copy files
   into, or remove anything from a build tree, an overlay or a
   scratch directory that another claim names. To reuse
   another session's compiled objects, ask.
9. **Delete the claim when the work is committed.** A claim
   whose session has ended without doing so is not yours to
   remove: report it to the programmer.

A session that finds another session's work mixed into its own
-- in a build, a commit or a file -- stops, says so plainly, and
changes nothing of the other's.

## Coding Style

### Line Length

Lines MUST NOT exceed 80 characters. This is a hard limit.

Short statements whose content is naturally brief (`implicit
none`, `endif`, `integer :: i`) are fine at their natural length
-- there is nothing to fill them with. The rule applies when
content is available: long expository comments, argument lists,
complex expressions, etc.

**Common failure mode -- do not do this:**
```fortran
   ! Guard each deallocation because
   !   this subroutine is called from
   !   multiple program paths.
```
Those three ~35-character lines have plenty of content to fill
longer lines. Write them as:
```fortran
   ! Guard each deallocation because this subroutine is called
   !   from multiple program paths.
```
The idea: let each line run toward 80 before wrapping. Do not
break at natural phrase boundaries when the line is only at
40-50 characters. The result will be fewer, fuller lines -- not
lines padded with filler.

### Documentation and Naming

CRITICAL: All program code must include rich, expressive
documentation so that students reading the source can easily
follow what is happening. Every function, class, and non-trivial
block should carry clear explanatory comments or docstrings that
describe purpose, inputs, outputs, and any relevant physics or
math.

Variable names must be readable and self-documenting. Avoid
cryptic one- or two-letter abbreviations. Prefer concise but
meaningful names that a reader can understand without
cross-referencing a legend. Slightly-too-long names are far
better than opaque short ones.

Good naming examples:
- `elec_mom` instead of `em` or `electron_momentum`
- `nuc_pot` instead of `np` or `nuclear_potential`
- `grid_spacing` instead of `gs` or
  `the_spacing_between_grid_points`

The goal is a middle ground: short enough to keep expressions
tidy, long enough that any student can read the code cold and
follow the logic without guessing what a variable holds.

### Structured Comment Blocks

Some comments contain *structured* content whose visual layout
is itself meaningful: equations with aligned `=` signs, ASCII
tables, multi-line derivations, sub-lists keyed by hand-aligned
labels, or commented-out code that you may re-enable later.
These blocks must be marked so the reflow tools
(`rewrap_prose.py`) leave them alone.  Without the marker the
tool will treat them as flowing prose and mash the lines into a
paragraph, destroying the layout.

The marker convention is per-language but is conceptually
identical: the comment opener gets *doubled* to signal
"structured content, do not reflow."

**Python** -- prefix the comment lines with `##` (double hash)
instead of `#`.  Any line that begins with `##` is treated as
protected and is never reflowed.  Use this for:
  - Commented-out code blocks
  - Structured equation blocks (multi-line derivations, aligned
    `=`)
  - ASCII tables and aligned sub-lists
  - Any block where the visual layout carries meaning

Example:
```python
# This prose comment may be reflowed by rewrap_prose.py.

## K_theta = 0.15 * sqrt(K_arm1 * K_arm2) * scale
##         = 0.15 * sqrt(400 * 900) * 1.0
##         = 90.0
```

**Fortran** -- prefix the comment lines with `!!` (double
exclamation, with content after) for structured prose, OR use
`!` immediately followed by content (no space) for
commented-out code.  Both forms are recognised by the reflow
engine as "do not touch."

Example:
```fortran
! This prose comment may be reflowed by rewrap_prose.py.

!! K_theta = 0.15 * sqrt(K_arm1 * K_arm2) * scale
!!         = 0.15 * sqrt(400 * 900) * 1.0
!!         = 90.0

!do i = 1, n           ! commented-out code: no space after !
!  call compute(i)
!end do
```

When writing a comment, ask: "if a reflow tool joined these
lines into one paragraph, would I lose meaningful structure?"
If yes, use the doubled form (`##` for Python, `!!` for
Fortran).  Plain `#`/`! ` (single, with space) is the right
choice only for genuine free-flowing prose paragraphs that have
no internal structure.

## What This Is

Imago is an electronic structure code that implements the OLCAO
(Orthogonalized Linear Combination of Atomic Orbitals) method.
It is applicable to a broad range of material systems: crystals,
amorphous solids, nanoparticles, molecules, interfaces, grain
boundaries, and more. Key characteristics:
- **All-electron**: no pseudopotentials; core electrons are
  treated explicitly
- **Periodic boundary conditions**: used throughout, even for
  non-periodic systems
- **LCAO basis**: wavefunctions expressed as linear combinations
  of atomic orbitals
- **Orthogonalization**: valence orbitals are orthogonalized to
  the core, reducing the size of the secular (eigenvalue)
  equation

Imago is the successor to the long-running OLCAO codebase.  The
method retains its established name; only the code has been
rebranded.

## Working Convention

Use `/focus <name>` to load context for a specific subprogram or
script before working on it. This avoids reading the whole
codebase unnecessarily.

## Where Claude Runs Calculations

`jobs/` is the programmer's working area and holds the
programmer's own calculations. Every calculation, test run,
benchmark or check that Claude launches goes under
`jobs/claude/`, never beside the programmer's directories at
the top of `jobs/`.

- **One directory per piece of work**, named for it:
  `jobs/claude/rel_r4/`, `jobs/claude/pf9/`. The runs go inside.
- **Overlay copies go there too.** A temporary `bin` or `share`
  made so that a test build or a changed data file can be used
  without touching the production install belongs inside the
  same directory (`jobs/claude/rel_r4/bin/`), not at the top of
  `jobs/` under a name like `rel_r4_bin`.
- **Run from inside it.** `imago.py` places its scratch files
  under `$IMAGO_TEMP` in a tree that mirrors the run directory,
  so runs under `jobs/claude/` keep their scratch under
  `$IMAGO_TEMP/imago/jobs/claude/` and it can be found and
  removed as one piece. Build logs and stand-alone test programs
  go there too, never loose at the top of `$IMAGO_TEMP`.
- **Cite the real path.** When a chain document, a TODO entry or
  a campaign ledger names the place a check was run, it names
  the `jobs/claude/...` path.
- **Say what can go.** When a piece of work is closed, tell the
  programmer which directories under `jobs/claude/` and which
  scratch are no longer needed. Scratch is by far the larger
  part: a benchmark leaves tens of gigabytes. Do not delete
  either without being asked.
- **Do not write into the programmer's directories.** If a check
  needs one of the programmer's structures or decks, copy it
  into `jobs/claude/` and run it there.

Directories at the top of `jobs/` that older documents cite
(`jobs/pf9`, `jobs/rel_r4`, ...) date from before this rule.

## Repository Layout

```
src/                  Source code
  imago/              Primary electronic-structure engine
                      (HDF5-based)
  atomSCF/            Atomic SCF (generates basis/potential)
  makeKPoints/        k-point mesh generation
  gaussFit/           Gaussian fitting of charge density
  contract/           Basis set contraction
  applySpaceGroup/    Space group symmetry operations
  scripts/            Utility scripts (Python, bash)
  tests/              Test suite
  data/               Source databases (unpacked to share/ at
                      install time)
  kinds.f90           Shared: precision kinds
  constants.f90       Shared: physical/mathematical constants
  mathSubs.f90        Shared: mathematical helper routines
  elementData.f90     Shared: periodic table data
  readData.f90        Shared: input file parsing
  writeData.f90       Shared: output file writing
  radialGrid.f90      Shared: radial grid definitions
bin/                  Installed executables and scripts
                      (generated)
build/                CMake out-of-source build directory
                      (generated)
share/                Basis set and potential databases
                      (generated; built by unpackIMAGODB)
dev/                  Design document chain
.imago/               Resource-control files for the user's
                      installed scripts
rappture/             nanoHUB / Rappture integration
middleware/           nanoHUB invoke wrapper
skl/                  Example skeleton input files
```

## Language and Build

- Fortran 90 for all programs; Python and bash for scripts
- CMake build system; out-of-source build in `build/`
- Compiler set via `$FC` env var (must match the HDF5-compiled
  Fortran compiler)
- Install prefix set via `$IMAGO_DIR` env var
- HDF5 is used for primary I/O in `imago`
- Supported compilers: gfortran, ifort

## Key Conventions

- All Fortran files use `implicit none` and the shared
  `kinds.f90` precision types
- Shared modules in `src/` are compiled once and used across
  subprograms
- Scripts are standalone tools
- **Runnable scripts log their invocation.** Every user-invokable
  script appends the issued command line to a file named `command`
  in the current directory -- a dated `Date:` / `Cmnd: <argv>`
  block per run -- so the exact invocation is recoverable later.
  The standard helper is a module-level `record_command()` (copied
  per script, matching the existing convention) called from the
  `if __name__ == "__main__":` block, NOT from inside `main()`:
  placing it at the real entry point logs the actual `sys.argv` and
  keeps it from firing (and writing stray `command` files) when the
  test suite calls `main(argv)` directly. This applies to scripts
  that take a command to run; the `*rc.py` resource-control files
  and imported library modules (no `__main__`) are exempt.

## Security Conventions

**ARCHITECTURE 13 governs this; `dev/campaigns/security.md` is
the ledger of findings.** Read ARCHITECTURE 13 before writing any
code that reads a file someone else wrote or starts a child
process. The rules below are the short form; the reasoning,
and the mistakes that produced each one, are there.

Imago reads files it did not write -- skeletons from
collaborators, structures from public databases, manifests from
curators, scratch directories shared on a cluster -- and it
launches other programs. Every defect the security campaign
found was at the intersection of those two facts.

**Data is never code.** Never `eval`, `exec` or `pickle.load`
anything whose origin is a file, a database, a prompt or an
environment variable, however restricted the namespace looks.
Use `tomllib`: TOML cannot express a call. Where text genuinely
must become a value, write a parser for the grammar you mean to
accept -- not a sandbox.

**Starting a process has one shape.** A list argv, never a
string. `shell=False` written out at the call even though it is
the default. The program name taken from a closed set of
constants declared in the module and checked before it is
joined to a directory. Data *for* the child written to a file
and passed as `stdin=`, never as an argument to the call.

**Validate by rebuilding, not by testing.** A check that raises
and then forwards the original value leaves the guarantee
upstream. Return a value you constructed instead --
`str(int(text))`, `repr(float(text))` -- so the safety of the
call is a local property of the function making it. This
distinction is subtle, easy to get wrong, and took this project
two rounds to learn.

**Reachability is not an import question.** Before claiming
module A cannot reach module B, check who calls INTO A, not
only what A imports. A helper that A exports joins A's callers
to B's data. This project asserted "no path, direct or
indirect" on an import list alone and was wrong. Put the guard
between the shared helper and the sink, where it protects every
caller including ones not yet written.

**Do not write code for a scanner.** Every rule above earns its
place by making the program better to read and harder to
misuse. Where a construct cannot be removed without harming the
program -- a script whose job is to launch another program must
contain a call that starts one -- say so in the ledger and
stop. And do not predict what a scanner will report: this
project has guessed in both directions and been wrong both
times.

**When you touch any of this, update the ledger.** A security
change to a `src/scripts/` leaf tool is worked inline, outside
the PSEUDOCODE gate. A finding inside the compiled engine goes
down the chain normally.

## Documentation Policy

This is an academic codebase used by students who frequently
need to read and understand the source code.  When refactoring
or writing any code (scripts, Fortran programs, Python
modules):
- **Preserve all existing documentation.**  Every comment
  block, usage note, option explanation, and conceptual
  description must be carried over when restructuring code.
  Do not summarize or abbreviate.
- **Use appropriate formats.**  In Python, use module-level
  docstrings, class/method docstrings, argparse help text, and
  inline comments.  In Fortran, use header comment blocks and
  inline comments.
- **Explain the "why", not just the "what".**  Students benefit
  from knowing the physics/chemistry motivation, not just the
  code mechanics.
