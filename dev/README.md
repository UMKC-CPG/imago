# The `dev/` Directory

Everything here is development material. Only some of it is part of
the design chain, and the distinction matters: a chain document
*specifies* behavior and is binding on the level below it, while
everything else merely *records* something. Confusing the two is how
a project ends up with code justified by a note nobody ratified.

## The layout rule

One rule organizes this directory, and it is the same rule at every
depth:

> **A document too large to read whole becomes an index over a
> directory of the same name beside it.**

`DESIGN.md` is an index over `design/`. Inside `design/`, a section
that outgrows one file becomes an index over a directory named after
it, and so on down for as far as the material needs:

```
DESIGN.md                    index of the design sections
design/
  01-mesh.md                 Design 1, whole in one file
  02-solver.md               Design 2, grown into an index
  02-solver/
    01-preconditioner.md     Design 2.1
    02-convergence.md        Design 2.2, grown into an index
    02-convergence/
      01-criteria.md         Design 2.2.1
```

Three consequences follow, and they are what make the layout safe to
grow:

**The top of `dev/` holds six files and no others.** They are this
file, the four chain documents, and `TODO.md`. Everything else is a
directory. A new file never goes at the top: if it is part of a
document it goes in that document's directory, and if it is not, it
goes in the directory that says what kind of thing it is (`notes/`,
`campaigns/`, and the others below). A loose file with an invented
name beside `DESIGN.md` reads as a sixth chain level, and it is not
one.

**A section's path never changes when it is split.** `02-solver.md`
stays where it was and keeps its row in the parent index; only its
contents move down into `02-solver/`. Nothing that pointed at it
needs editing.

**A section's number never changes either.** Design 2.2 was the
`2.2` heading inside `02-solver.md` before the split and is the file
`02-solver/02-convergence.md` after it. The number is read off the
path, one component per directory level. References by number, which
is how PSEUDOCODE, TODO, and source comments cite the chain, all
survive.

### When to split

Split a file when it passes roughly 1,500 lines, along the numbered
subsections it already has. Do not split earlier: every level of
index costs a reader one lookup, and a 300-line section spread over
six files is harder to follow than the same section in one.

The five top-level documents are the exception: each is split
whatever its size, so that a reader finds every one of them organized
the same way.

A long file with no numbered subsections is one topic. Leave it
whole rather than cutting it at arbitrary points.

### What an index holds

An index holds its table of children and whatever is true of all of
them: scope, conventions, notation. It holds no section content. A
file that became an index keeps its header and its statement of
purpose, and gains a `Sections` table in the same form as its
parent's.

Name a section file `NN-topic.md`: the section's number within its
parent, zero-padded, and a few lower-case words from its title. Keep
the name short enough that its index row stays within 80 characters;
the title in the row carries the full wording.

Add a file and its index row in the same edit, at every depth. An
index that has drifted from its directory is the one failure mode
this layout introduces. `/refine` checks for it first and
`/bigcommit` checks again.

## The chain

| Path | Level | Question it answers |
| --- | --- | --- |
| `VISION.md` + `vision/` | 1 | Why does this project exist? |
| `ARCHITECTURE.md` + `architecture/` | 2 | How is it organized? |
| `DESIGN.md` + `design/` | 3 | How do the algorithms work? |
| `PSEUDOCODE.md` + `pseudocode/` | 4 | What are the steps, precisely? |
| `../src/` | 5 | The implementation. |

Each of the four documents is an index. The numbered sections live in
`vision/NN-topic.md`, `architecture/NN-topic.md`,
`design/NN-topic.md`, and `pseudocode/NN-topic.md`.

## Not the chain

`TODO.md` + `todo/` tracks tasks. It is a work queue, not a
specification — see the "A detailed TODO entry is not pseudocode"
warning in `../CLAUDE.md`. It follows the same layout rule: `TODO.md`
is an index, and each level and each campaign has its own file under
`todo/`.

`notes/` holds dated working notes: discussion write-ups, state-of-
the-project snapshots, recipes, and anything else that captures
thinking in progress. Name files `topic.md` or `topic-YYYY-MM-DD.md`.
A note is never binding. When something in a note becomes a decision,
promote it into the chain and leave the note as provenance.

`figures/` holds diagrams and their editable sources (`.png` next to
the `.pptx` or `.svg` that produced it). Chain documents may embed
them; the figure itself specifies nothing.

`notes/layout-migration/` holds the cut lists that record exactly
where each single-file document was cut when this layout was adopted.
With `.claude/commands/scripts/split_document.py --verify` they let
anyone confirm that a split moved text without changing it.

## The other directories

Imago has `campaigns/`, `tools/`, and `env/`. It has no `spikes/` or
`figures/` yet; create one from the pattern described here when it is
first needed, rather than inventing a new category.

**`campaigns/`** — one ledger per long, bounded hunt through the
whole code base for one class of problem: `campaigns/debug.md` for
correctness bugs, `campaigns/performance.md` for time and memory,
`campaigns/security.md` for what a hostile input could make the
program do. Give each a Purpose, a Status, a Methodology, and a
findings list ranked by that campaign's own severity scale. A ledger
that outgrows one file splits by the layout rule like anything else.

Keep the ledgers separate rather than merging them. A bug ledger
ranks findings by what the program does wrong on honest input; a
security ledger ranks them by what an adversary can force on
dishonest input; a performance ledger by cost. A bug that never fires
on a real deck can still be a critical vulnerability, and a glaring
numerical bug can have no security consequence at all. One severity
scale cannot serve two unrelated questions.

A ledger records *findings*. The *tasks* a campaign generates go in
that campaign's file under `todo/`, which points at the ledger.

**`spikes/`** — throwaway experiments kept because their *results*
are cited in the chain. A spike is not production code and is not
held to the architecture: it exists to answer one question, and it
stays in the repository only so the answer can be re-checked when the
hardware, libraries, or problem size change. Give the directory a
`README.md` with one entry per spike recording: the question it
answered, the answer, where in the chain that answer is now cited,
any trap it guards against, and the exact command to re-run it.

Spikes pay for themselves. On an earlier project one caught a
remembered physical constant that was wrong by exactly a factor of
two, before it reached DESIGN, the code, and the code's own tests.

**`tools/`** — small analysis programs used on the project but not
shipped with it: output differs, timing harnesses, warning-manifest
checkers.

**`env/`** — environment specifications (conda YAML, pip requirement
lists). Directly in `env/` are the loose recipes a new user or
developer follows to create the environments (`cpg.yml`, `cpgp.yml`,
`imago-requirements.txt`) and `imago-shell.sh`, an optional file a
user sources from `~/.bashrc` to get the `cpg`, `cpgp` and `simago`
commands; the documentation site's Setup pages walk through them. A subdirectory named for a machine (`env/hellbender/`)
holds the same files with every version written out, recording what
the project was actually built and run against there.

## Two kinds of note worth naming

Both live in `notes/`. They are singled out because earlier projects
needed them and first created them as loose files at the top.

**`notes/prior-art.md`** — a cross-cutting record of existing work,
inside or outside the group, that overlaps this project, so
ARCHITECTURE and DESIGN can point at already-built assets instead of
re-deriving them. Each entry should say plainly what is *usable now*,
what is *design-only*, and what to *leave behind*.

**A staging note** — when a decision must survive between sessions
but is not yet ratified (a table of candidate parameter values with
their literature sources, say), give it its own file in `notes/` and
mark its status in the header. When it is ratified, distill it into
the chain and keep the note as the provenance record for *why* each
value was chosen.

## The preamble every non-chain document needs

Any document added here that is not a chain level must say so in its
header, so no later reader mistakes it for one:

> **Document hierarchy:** this is a tracking artifact, not a sixth
> level of the chain (VISION → ARCHITECTURE → DESIGN → PSEUDOCODE →
> code). It sits alongside those documents and references them where
> a finding touches a design decision, but it does not itself specify
> behavior. When something here reveals a flaw at a chain level, that
> flaw is propagated up the chain in the normal way, and the entry
> here is left as a pointer.
