## 20. A Fitted Basis Database Reaches a Calculation

Governs: the basis step of `src/scripts/makeinput.py`. Implements
the second item of Stage 0 of the test programme
(`dev/todo/atomic-basis.md`). ARCHITECTURE 16.6 item 2 (how a
finished basis is named and released) stays open; 20.8 says what
this section settles of it and what it leaves.

### 20.1 Problem

The fitter of DESIGN 19 writes a basis file for one element. The
tests of the programme need many such bases, made with different
settings, each used in real calculations and compared. Today
`makeinput.py` has one source for a basis: for every element it
copies a contraction input from the basis database and runs the
program `contract`, which writes the `.wf` file that goes into the
engine's input. A fitter-made `.wf` has no way in.

The programmer ruled on 2026-12-03 that the tests use the fitted
basis only and that the database route (`makeBDB.py`, `contract`)
is neither probed nor changed. So the route must go around
`contract`, and must not let the two kinds of basis be mixed in
one calculation by accident.

The programmer ruled on 2026-12-04 that the route uses the option
that already names the place a basis comes from, `-basisdb`, and
not a new option; that fitted bases and the present contraction
inputs are not kept in the same directory; that an element with no
fitted basis stops makeinput; and that the default of `-basisdb`
will at some later time be changed to point at a fitted database.

The programmer ruled further on 2026-12-04 on what a fitted basis
set is and where it lives:

- One strategy of making a basis is applied to every element. A
  basis set is one directory, named for the strategy, holding one
  directory per element (`si`, `sn`, `c`, `mo`, ...), each with
  that element's own input, output and basis files. Another
  strategy is another top directory with the same element
  directories inside. Several bases of one element are never kept
  together in one directory.
- The place for basis sets is `$IMAGO_DATA/atomicBDB/<name of the
  basis set>/`. At some later time the present contraction inputs
  of all elements move to `$IMAGO_DATA/atomicBDB/contracted/`.
- So the decision that remains is the name of the top directory
  of a basis set.

In the terms of this section a basis set is a basis database, and
`-basisdb` names its top directory.

### 20.2 Two Kinds of Basis Database

`-basisdb DIRECTORY` names a basis database. A basis database
holds one directory per element, named with the element's symbol
in lower case. There are two kinds, told apart by what an
element's directory holds.

**A contraction database** is the present one
(`$IMAGO_DATA/atomicBDB`, made by `makeBDB.py`). The directory of
an element holds inputs to `contract` and the potential of the
isolated atom:

```
  <database>/si/contract1_si          input to contract
  <database>/si/nocore_contract1_si   the same with no core
  <database>/si/gauss.fit             isolated-atom potential
```

**A fitted database** holds finished basis files. The directory of
an element holds what the fitter writes when it is run in that
directory, where the files take the element's symbol in lower case
as their name unless another is asked for (DESIGN 19.3):

```
  <database>/si/si.wf               the basis the engine reads
  <database>/si/si_nocore.wf        the same with no core
  <database>/si/si.fit.toml         the fit record (DESIGN 19.11)
  <database>/si/si.definition.toml  the definition that was run
```

**The file `<element>.wf` is the mark of a fitted database.** An
element's directory that holds it is a fitted one. No separate
marker file says which kind a database is: a marker can be
forgotten or can disagree with the contents, and the contents are
what makeinput is about to read in any case.

**One database is one kind.** The two kinds are separate
directories. During the tests one fitted database is one trial:
every element in it was made with the same settings (the same
smallest exponent, compression, charge rule), which is what a test
compares. Nothing enforces the sameness of settings; the fit
records state the settings of each element, so it can be checked.
A database may hold elements a given structure does not use.

No new program builds a fitted database. It is made by running the
fitter once per element, each in its own directory. A program that
makes one for a list of elements belongs to the test runner (task
AB10).

### 20.3 What the Basis Step Does

Before any basis is prepared, makeinput looks in the database at
the directory of every element of the structure and sorts the
elements into those with a fitted basis (the directory holds
`<element>.wf`) and those without.

- **Every element has one:** the database is a fitted one. The
  basis step copies each element's `.wf` file into makeinput's
  working directory and does not run `contract`. Everything after
  that step is as before: the file is copied whole into the
  engine's input, and the counts of states are read from it
  (20.6).
- **No element has one:** the database is a contraction database
  and the basis step runs exactly as it does today.
- **Some have one and some do not:** makeinput stops and names the
  elements of each group. It never draws the missing elements from
  another database: a calculation that silently mixed a fitted
  basis for silicon with a contracted one for oxygen would be
  attributed to the fitted database and would measure neither.
  This is also what an incomplete fitted database looks like, so
  it is how a missing element is reported.

A structure none of whose elements has a fitted basis in the
database is therefore handled as a contraction database, and if
the directory is not one of those either the contraction route
fails as it does today, on the first contraction input it cannot
find.

**The two kinds in one directory.** If the directory of an element
holds both `<element>.wf` and a contraction input
(`contract1_<element>`), makeinput stops and names the directory.
The programmer's ruling is that the kinds do not share a
directory, and a directory that holds both cannot say which basis
was meant.

**Options that belong to contraction are refused.** With a fitted
database, `-subbasis` and `-basisVis` stop makeinput with a
message. `-subbasis` picks among the numbered contraction inputs
of an element, and a fitted database has one basis per element, so
there is nothing to pick; every species of an element uses the one
file. `-basisVis` asks `contract` for plot files, and `contract`
is not run.

**The no-core file** is needed in the two cases in which the
contraction route uses its own no-core variant: the option
`-nocore`, and an atom whose core is excited (XANES). In those
cases a missing `<element>_nocore.wf` stops makeinput and names
the file. Otherwise the no-core file need not exist.

### 20.4 What the Calculation Records

VISION Principle 17 asks that a calculation can say which basis
it drew from. For a fitted database that means: which directory,
and what was in it at the time. makeinput does two things.

- It copies the fit record of every element used,
  `<element>.fit.toml`, into `inputs/basis_record/`. The record
  holds the definition, the runs, the fitter's version and the
  measures, so the calculation keeps the pedigree of its basis
  even if the database is later changed or removed. A missing fit
  record stops makeinput: a basis with no record is not one the
  tests can use. (The draft of 2026-12-03 called this directory
  `inputs/trial_basis/`; the name was changed with the option,
  because a fitted database will outlive the trials.)
- It writes the absolute path of the database to standard output
  and into its summary file. (The `command` file already holds
  the option as it was typed.)

The basis file itself is already kept: the engine's input
contains it whole.

A calculation whose core is excited writes one set of inputs for
the ground state and one for each target atom, each in its own
directory. Every set gets its own copy of the records.

With a contraction database nothing is recorded that is not
recorded today.

### 20.5 The Path of the Database

The basis step changes into makeinput's working directory
(`.inputTemp/`) before it reads the database, so a path given
relative to the directory makeinput was started in is today looked
for in the wrong place and is not found. The path is made absolute
once, before that change of directory, and both kinds of database
are read through the absolute path. This repairs relative paths
for the contraction route as well; an absolute path, and the
default, behave as before.

### 20.6 Seam Inventory

What the basis step consumes and produces, and what is on the
other side. Read from `makeinput.py` on 2026-12-03 and again on
2026-12-04.

- **The basis database is used in one place only.**
  `settings.atomic_bdb` is set from `-basisdb` in the reading of
  the command line, or else to `$IMAGO_DATA/atomicBDB` in
  `setup_environment`, and is read in `_contract_basis` and
  nowhere else. That function, for each element and species,
  copies a contraction input and `gauss.fit` from the database,
  runs `contract`, and renames the result
  `.inputTemp/<basis name>.wf`. It records the names in
  `settings.basis_files[element][species]` and
  `settings.basis_files_nc[element][species]` (both indexed from
  one, with an unused entry at zero).
- **The one consumer** is `_print_basis_set`. It opens
  `.inputTemp/<name>` for the name in `basis_files` (or
  `basis_files_nc` for an atom whose core is excited, in which
  case it also opens the name in `basis_files` to count core
  states), copies the lines into the engine's input, and reads
  the counts of terms and of orbitals by counting lines. The
  layout it expects is the one DESIGN 19.13 records and the
  fitter writes.
- **So the graft point is the call of `_contract_basis`,** and
  what must be produced is exactly: the files present in
  `.inputTemp/`, and the two name tables filled for every element
  and species. Nothing downstream can tell how the files came to
  be there. `_contract_basis` itself is left as it is; the choice
  between it and the new function is made by its caller,
  `print_imago`, at the step that calls it today.
- **`gauss.fit`,** the potential of the isolated atom, is copied
  from the contraction database only to serve `contract`, and is
  removed afterward. A fitted database does not hold it. The
  potential a calculation starts from comes from the potential
  database through a different function, and is unchanged (the
  programme holds the potential functions fixed).
- **`-nocore`** makes the contraction route contract the no-core
  input but store the result under the ordinary name. The fitted
  route does the same: with `-nocore` the no-core file is copied
  to the ordinary name.
- **The names of the copies** in `.inputTemp/` are
  `fitted_<element>.wf`, `fitted_nocore_<element>.wf` and
  `fitted_<element>.fit.toml`. They differ from the contraction
  route's `contract1_<element>.wf` so that a working directory
  used first with one kind of database and then with the other
  cannot pick up a stale file (next item).
- **`.inputTemp/` is not emptied between runs,** and the
  contraction route skips `contract` when the `.wf` it wants is
  already there. The fitted route always copies, replacing what
  is there, so the database named on the command line is what is
  used.
- **`inputs/` does not exist when the basis step runs.** It is
  made afterward, once for each set of inputs, and when a core is
  excited each set is moved into its own directory before the
  next is made. So the fit records are first copied into
  `.inputTemp/` by the basis step, and copied from there into
  `inputs/basis_record/` inside the loop over the sets of inputs,
  directly after `inputs/` is made.
- **The element's name** comes from the structure
  (`settings.element_list`, lower case, indexed from one). It
  becomes part of a file path, so it is looked up first in the
  table of elements that the structure object carries
  (`sc.element_data.get_element_z`, which returns nothing for a
  name not in the table), and the table's own spelling
  (`sc.element_data.element_names[z]`) is used to build the path
  (ARCHITECTURE 13: validate by rebuilding). The database
  directory is taken as given: it is where the person running
  makeinput says the database is, and it is only read from.
- **The summary file** is written by `print_summary` after all
  sets of inputs. It gains one line, written only for a fitted
  database, so the summary of a contraction run is unchanged.
- **The callable build of PSEUDOCODE 14** already passes
  `-basisdb` under the key `basisdb`
  (`src/tests/test_makeinput_build_api.py` holds it). Nothing
  there changes, and the test runner will use that path.
- **No program is started** by the fitted route.

**Checked by experiment before this section was written.** The
existence test above was used to place a fitter-made silicon
basis ahead of `contract`, with no change to any program
(`jobs/claude/grasp_basis/route_check/`, silicon in the diamond
structure, 4x4x4 k-points, full basis, serial build):

| | Contraction database | Fitted basis |
| --- | --- | --- |
| makeinput and engine | ran | ran |
| valence, core dimension | 26, 10 | 26, 10 |
| SCF iterations | 3 | 5 |
| total energy (Hartree) | -7.76525 | -7.71418 |
| gap (Hartree) | 0.0378 | 0.0340 |

So the engine and `_print_basis_set` accept the fitter's file as
it is. The energies are not a judgment of the basis: the fitted
one is provisional in every setting, and the potential functions
were made for the other.

### 20.7 What Was Considered and Rejected

- **A separate option, `-trialbasis`,** refused together with
  `-basisdb`. This was the draft of 2026-12-03. The programmer
  rejected it: the place a basis comes from already has an option,
  and the fitted basis is meant to become its default.
- **A marker file that states the kind of a database.** Rejected
  in 20.2.
- **Fitted files beside the contraction inputs** in the present
  database. Ruled out by the programmer, and refused in 20.3.
- **All elements' files in one flat directory.** A contraction
  database has one directory per element, the fitter's four files
  per element would stand a hundred elements deep in one listing,
  and a database that is to become the default should have the
  shape the present default has.
- **Placing the file in `.inputTemp/` by hand,** as the
  experiment did. It works only because of an existence test
  meant for something else, leaves no trace in the command that
  was run, and uses the contraction route's file name for a basis
  that did not come from it.
- **Extending `-subbasis` to name a file for one element.** It
  would allow, and make easy, the mixed calculation that 20.3
  forbids.
- **Drawing from the default database the elements a fitted
  database lacks.** Rejected for the reason given in 20.3.

### 20.8 What Stays Open

Settled: the shape of a fitted basis set, and that basis sets
live under `$IMAGO_DATA/atomicBDB/`, one top directory each (the
rulings of 20.1). Still open under ARCHITECTURE 16.6 item 2:

- **The name of the top directory of a basis set,** which is the
  name of the strategy and of the released version. The
  programmer's expectation (2026-12-04) is a name indexed with a
  version number while the work is in development.
- **When basis sets go into `$IMAGO_DATA/atomicBDB/`.** Ruled on
  2026-12-04: not until the whole sequence, from the Grasp2K runs
  to the fitted files, can be run from start to finish for all
  elements. Then the inputs, the outputs and the basis files of
  each element go into `$IMAGO_DATA/atomicBDB/<name of the basis
  set>/<element>/`. Until then every fitted basis set is made and
  kept under `jobs/claude/` and is given to `makeinput.py` by its
  path.
- **How a calculation states that name.** Today it states the
  path of the database and keeps the fit records.
- **The move of the present contraction inputs** into
  `$IMAGO_DATA/atomicBDB/contracted/`. Until it is made,
  `$IMAGO_DATA/atomicBDB/` is itself the contraction database
  and holds the element directories directly, so a basis set
  placed inside it today would sit beside directories named for
  elements. The move touches the default of `-basisdb` in
  `setup_environment`, and `makeBDB.py`, `makePotDB.py` and
  `structure_control.py`, which each build the path
  `$IMAGO_DATA/atomicBDB` for themselves. It is not designed
  here.
- **The change of the default of `-basisdb`** to a fitted basis
  set, made when the tests have chosen one, not before.
- **Whether `-basisdb` should accept the bare name of a basis
  set** and look for it under `$IMAGO_DATA/atomicBDB/`. Today it
  takes a path.

### 20.9 Tests

1. With a fitted database, the basis block of the engine's input
   is the database's file line for line, for a structure with two
   elements, and `contract` is not started.
2. An element with no fitted basis, beside one that has one,
   stops makeinput with both groups of elements in the message;
   no input is written.
3. A contraction database is recognised as one and goes to the
   contraction route.
4. An element's directory that holds both kinds is refused.
5. `-subbasis` and `-basisVis` with a fitted database are refused.
6. `-nocore` uses the no-core file under the ordinary name; a
   missing no-core file is refused only when one is needed.
7. The fit records are copied into `inputs/basis_record/`; a
   missing fit record is refused.
8. A stale `fitted_<element>.wf` in `.inputTemp/` is replaced.
9. A database given by a relative path is found.
10. An element name that is not in the table of elements is
    refused before any path is built from it.
11. Live: the silicon calculation of 20.6 repeated through
    `-basisdb` gives the same total energy as the experiment.
