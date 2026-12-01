## 18. The Grasp2K Driver: Recipes, Configurations and Run Records

*Serves VISION Goal 9. ARCHITECTURE 16 places the driver as the
first of three stages and defines the recipe and the run record;
ARCHITECTURE 13 governs how it starts Grasp2K. PSEUDOCODE 44 is
the specification of the code. Every statement below about what
a Grasp2K program asks or prints was established by running that
program; the runs are in `jobs/claude/grasp_basis/probe/`.*

### 18.1 The Problem

`graspElems.py` runs six Grasp2K programs in sequence for an
element and writes the orbitals of that element on a numerical
grid. As found, it has these faults.

1. **Unoccupied orbitals are obtained by substitution.** The
   orbitals a larger basis adds (Si 3d, 4s, 4p) are listed as
   orbitals into which electrons of the ground configuration may
   be moved two at a time. Grasp2K then returns the orbital that
   lowers the energy most. That orbital is compact, sits on top
   of the occupied ones, and is not the atomic-like excited
   orbital a basis needs.
2. **The list of states is never sorted.** `csl` writes every
   state of the configuration in one run. Grasp2K expects them
   grouped by total angular momentum J and parity (`rcsfblock`
   does it). Unsorted, `rmcdhf` sees one group carrying the
   label of its last state.
3. **The number of groups is guessed** from text `csl` prints,
   and the answers sent to `rmcdhf` are one line out of step
   with its questions. The run completes because `rmcdhf` asks
   again when it cannot read an answer.
4. **Nothing Grasp2K prints is kept,** so whether and how well a
   run converged cannot be told afterwards. The exit status is
   zero whether or not it converged.
5. **The optimization is fixed:** every orbital varied at once,
   one level, a limit of 100000 cycles.
6. **Batch mode is a second copy of the whole sequence** written
   as shell text, and has drifted from the first.
7. **The radial grid is whatever the programs default to** and
   is stated nowhere.

### 18.2 The Recipe

A recipe (ARCHITECTURE 16.3) has these fields.

| Field | Meaning | Default |
| --- | --- | --- |
| `name` | names the run directory | built by 18.3 |
| `element` | element symbol | required |
| `charge` | charge of the ion, 0 or more | 0 |
| `target` | the orbital the run is for, e.g. `4s` | none |
| `parent` | recipe whose orbitals are held fixed, 18.12 | none |
| `nucleus` | `fermi` or `point`, 18.13 | by rule, 18.13 |
| `core` | closed inner subshells | by rule, 18.4 |
| `peel` | the remaining subshells | by rule, 18.4 |
| `occupation` | electrons in each peel subshell | by rule, 18.4 |
| `grid` | `rnt`, `h`, `hp`, `points` | resource file |
| `stages` | the optimization steps, 18.6 | by process name |

**`core`, `peel` and `occupation` are given together or not at
all.** Given, they are used as written and `charge` and `target`
only describe them. Absent, they are derived by the rule of
18.4. This is the override the rule needs: an element for which
the rule gives the wrong ion is handled by a recipe file that
states the configuration, and no code changes.

**A recipe comes from one of two places:** a TOML file named on
the command line, or the command-line options (18.9), which
build one or more recipes by rule. Either way the driver writes
the recipe it is about to run, with every field filled in, as
`recipe.toml` in the run directory before starting Grasp2K. That
file is itself a valid recipe file: running it repeats the run.

### 18.3 The Recipe Name

`q<charge>_ground` when there is no target, `q<charge>_<target>`
when there is: `q0_ground`, `q1_4s`. A recipe file may state any
name made of letters, digits, `_`, `-` and `.`. The run
directory is `<element>/<name>/` (ARCHITECTURE 16.5).

### 18.4 The Configuration Rule

Given an element, a charge and an optional target, the rule
produces `core`, `peel` and `occupation`.

1. **Start from the neutral ground state** as `isotopes.dat`
   gives it: the `CORE` line and the `OCCUPATION` line.
2. **Remove one electron for each unit of charge,** each time
   from the outermost occupied peel subshell. *Outermost* means
   the largest principal quantum number n, and among equals the
   largest orbital quantum number l. Iron therefore loses 4s
   before 3d; silicon loses 3p before 3s.
3. **If there is a target and it holds no electron, move one
   electron into it** from the outermost occupied peel subshell,
   by the same ordering.
4. **Drop empty subshells from the peel,** and order what is
   left by n, then l.
5. **If the peel is now empty or a single s subshell, list the
   outermost core subshell in the peel too,** full. The atom
   described is the same; core and peel are two lists. It is
   done because `csl` needs a peel and crashes (in both the old
   and the new build of Grasp2K) when the peel holds one s
   subshell and nothing else. An empty peel arises only without
   a target, for an ion that is all closed shells (Si at charge
   4), which 18.12 needs as a parent.

The rule stops with a message when the charge exceeds the
number of electrons in the peel, or when a target is named and
ionization has left no electron to move into it: a core
subshell would then have to give up an electron, and which one
is not something a rule should guess.

**Not handled: an atom or ion with a single electron, in an s
orbital, and no core** (H, He at charge 1). There is no core to
list in the peel, so step 5 cannot help, and `csl` crashes. The
run is reported as failed. A full 1s subshell alone is not
affected: C at charge 4 and neutral He, both 1s(2), run. The
consequence under `fixed_ion` (18.12) is wider than the two
cases: no unoccupied orbital of hydrogen or helium can be made,
because helium's parent is He at charge 1 and hydrogen's parent
has no electron.

Examples, each checked against the rule by hand:

| Element | Charge | Target | Occupation |
| --- | --- | --- | --- |
| Si | 0 | none | 3s(2) 3p(2) |
| Si | 0 | 4s | 3s(2) 3p(1) 4s(1) |
| Si | 1 | 4s | 3s(2) 4s(1) |
| Si | 3 | 4p | 4p(1) |
| Si | 3 | 4s | 2p(6) 4s(1), core 1s 2s (step 5) |
| Si | 4 | none | 2p(6), core 1s 2s (step 5) |
| Fe | 0 | 4p | 3d(6) 4s(1) 4p(1) |
| Fe | 1 | 4p | 3d(6) 4p(1) |
| Fe | 2 | 4p | 3d(5) 4p(1) |

**The rule is a default, not a claim about the true ground
state of every ion.** Removing electrons in a fixed order gives
the observed ion for most elements and not for all. Where it
does not, the explicit fields of 18.2 are the remedy.

**No substitutions are used.** The configuration given is the
only one. Every orbital in the result is occupied in it, which
is what makes each one an atomic-like orbital (fault 1).

### 18.5 States, Groups and Levels

`csl` is given the core, the peel, the occupation, no restriction
on J, and zero substitutions. `rcsfblock` then sorts its output.
In the sorted file the groups are separated by a line holding
only `*`, each state occupies three lines, and the third ends in
the state's J and parity (`1-`, `3/2+`).

**The driver reads the groups from that file.** The result is a
list of (label, number of states), in file order, which is the
order `rmcdhf` asks about them. After each `rmcdhf` step the
list is compared with the one `rmcdhf` prints when it loads the
file (`There are N blocks (block J/Parity NCF):` and the line
after it), and the run stops if they differ.

Which levels are optimized is a property of a step (18.6):

- **`configuration_average`** (the default): every level of
  every group, weighted by 2J+1. This is the average over all
  states of the configuration with each counted once, so the
  orbitals do not depend on which level happens to lie lowest.
  The answer for a group of N states is `1-N`; the weighting is
  `rmcdhf`'s choice 5.
- **`lowest_level`**: the single level of lowest energy. Which
  group holds it is known only after a calculation, so this
  value is allowed only in a step that follows another, and the
  level is taken from the energies the earlier step reported.
  The answer is that level's number for its group and an empty
  line for every other group.

`rmcdhf` asks for the weighting only when more than one level
is selected in total. The driver sends that answer under the
same condition.

### 18.6 Steps and Stopping Conditions

A recipe's optimization is a list of one or more steps. Each
step is one run of `rwfnestimate` followed by one run of
`rmcdhf`.

| Field | Values | Default |
| --- | --- | --- |
| `start` | `thomas_fermi`, `screened_hydrogenic`, `previous` | `thomas_fermi` first, then `previous` |
| `levels` | `configuration_average`, `lowest_level` | `configuration_average` |
| `vary` | `all`, or a list of subshells | `all` |
| `spectroscopic` | `all`, `none`, or a list | `all` |
| `max_cycles` | whole number, 1 or more | resource file |
| `accuracy` | a positive number, or absent | absent |
| `inconsistency_limit` | a positive number | resource file |

- **`start`** is where the step's first guess comes from.
  `previous` reads the orbitals the step before it produced.
- **`vary`** names the orbitals the step may change; the rest
  are held as the first guess gave them. A list uses Grasp2K's
  own labels (`4s`, `3p-`, `3p`; `3p*` for both j partners).
- **`spectroscopic`** names the orbitals required to have the
  number of radial nodes their label implies. Every orbital in
  a configuration without substitutions is of that kind, hence
  the default.
- **`max_cycles`** stops the step after that many cycles
  whether or not it has converged.
- **`accuracy`** is the largest inconsistency an orbital may
  have for the step to count as converged. Absent, Grasp2K uses
  the sixth power of the grid step `h` (1.6e-8 at `h` = 0.05).
  Grasp2K also stops when the relative change in the weighted
  energy falls below a thousandth of this number.

- **`inconsistency_limit`** is the driver's own test, applied
  after Grasp2K has finished: the step counts as converged only
  if the inconsistency of every orbital in Grasp2K's summary is
  at or below this number. It exists because of the second way
  Grasp2K stops. A step whose energy has stopped changing ends
  as if converged whatever state its orbitals are in; in the
  survey Fe 3d(6) 4s(1) 6s(1) ended that way with an orbital
  inconsistency of 0.47, where a sound run has about 1e-6. The
  default is 1e-4. Nothing is passed to Grasp2K for this field.

**A process is a named list of steps,** so that a common choice
need not be written out:

| Process | Steps |
| --- | --- |
| `configuration_average` | one step, all defaults |
| `lowest_level` | that step, then one with `levels = lowest_level` |

The default process is named in the resource file and is
`fixed_ion` (18.12). A recipe file may instead give its own
list of steps; that is how a new sequence is tried without
changing the driver. `--max-cycles` and `--accuracy` on the
command line apply to every step of a named process.

A third process, `fixed_ion`, and a fourth value of `start`,
`parent`, are specified in 18.12. They were considered at first
and left out; the survey showed they are needed.

### 18.7 The Radial Grid

Grasp2K's grid is `r(i) = rnt * (exp((i-1) * h) - 1)` for
`hp` = 0, with `points` values of i. The four numbers are in the
recipe and the driver states them in every run.

**They are written into `isodata`, the file `rnucleus`
produces,** by replacing the values that follow its last four
labels (`RNT:`, `H:`, `HP:`, `NNNP:`). `rnucleus` is told to
keep its own defaults and the driver then overwrites them.

*Rejected: answering `rnucleus`'s own questions about the grid.*
It refuses a number of points unless that number is strictly
greater than `(0.05/h) * 590`, and it also refuses one greater
than the limit compiled into it. With the limit at 590 the
default grid can therefore not be restated at all, and `hp` is
not offered.

After each `rmcdhf` step the grid printed in its summary is
compared with the recipe, and the run stops if they differ. That
catches a number of points above the compiled limit.

Defaults, in the resource file: `rnt` = 2e-6, `h` = 0.05,
`hp` = 0, `points` = 590.

### 18.8 What Is Kept, and the Run Record

In the run directory, for each program started:

- `<program>.answers`, the lines given to it, as now;
- `<program>.out`, everything it printed (both output streams).

For the programs run once per step the names carry the step
number: `rmcdhf.1.answers`, `rmcdhf.1.out`. After each step the
driver renames what `rmcdhf` wrote so that the next step does
not overwrite it: `rwfn.out` to `step<k>.w`, `rmcdhf.sum` to
`step<k>.sum`, `rmcdhf.log` to `step<k>.log`, `rmix.out` to
`step<k>.mix`. When the last step is done, `readrwf` turns its
`.w` file into the text file `rwfn.out`, the name the parser
reads.

**A step has converged when** `rmcdhf` wrote a complete summary,
its output contains neither of the two messages it prints
otherwise (`Maximum iterations in SCF Exceeded` and
`Convergence not obtained`), and no orbital's inconsistency in
the summary exceeds the step's `inconsistency_limit` (18.6).

*A third message, `Failure; equation for orbital ... could not
be solved using method N`, was first treated as a failure and is
not one.* `rmcdhf` prints it when one of its methods of solving
an orbital's equation fails, then tries another, and the step
often ends converged (found in the survey: Si at charge 1 with
target 4p). The number of times it appears is recorded as
`solver_retries`. `rmcdhf` can
also stop part way, for example when an orbital comes unbound
and runs off the end of the grid; its exit status is still zero
and its summary is cut short. A summary that cannot be read is
therefore a step that did not converge.

**A step that has not converged does not stop the driver.** The
record says so, later steps are not run, `rwfn.out` is still
produced from the last step that ran, and the driver's exit
status is 1 after all requested recipes have been tried. One ion
that will not converge must not prevent the rest of a survey.

`record.toml` holds:

```
[run]        date, grasp_bin, driver version (git describe, if
             available)
[recipe]     every field of 18.2, filled in
[[group]]    label, states                 (one per group)
[[step]]     number, converged, cycles, accuracy_used,
             max_inconsistency, weighted_energy, solver_retries,
             messages (only when not converged)
[[step.level]]    group, level, j, parity, energy
[[step.orbital]]  label, energy, mean_radius, inconsistency,
                  last_point
[result]     converged (every step), final_step
```

Energies are in Hartree and radii in Bohr, as Grasp2K prints
them. `last_point` is the index of the grid point beyond which
Grasp2K holds the orbital to be zero.

### 18.9 The Command Line

```
graspElems.py [options] SPEC ...
graspElems.py [options] --recipe FILE ...
```

`SPEC` is as before: `ELEM BASIS`, `ELEM all`, `total`,
`total BASIS`, with `BASIS` one of `MB`, `FB`, `EB`.

**What `ELEM BASIS` means has changed.** It expands to:

- one recipe for the neutral atom with no target; and
- for each orbital the `VALE` line of that basis lists and the
  neutral ground state leaves empty, one recipe per requested
  charge, with that orbital as the target.

| Option | Meaning |
| --- | --- |
| `-q`, `--charges Q ...` | charges for the target recipes |
| `-t`, `--targets ORB ...` | use these targets, not the `VALE` list |
| `--recipe FILE ...` | run these recipe files; no `SPEC` |
| `--process NAME` | a process of 18.6 |
| `--max-cycles N` | for every step |
| `--accuracy X` | for every step |
| `--inconsistency-limit X` | for every step |
| `--grid RNT H HP POINTS` | the radial grid |
| `-s`, `--summarize` | print a table; run nothing |
| `-b`, `--batch` | write job files; run nothing |
| `-nc`, `--num-cores N` | recipes per job file |

**There is no default charge.** Which charge suits which orbital
is the open question of ARCHITECTURE 16.6. When a `SPEC` yields
a target and no charge was given, the driver stops and says so.

**`--summarize`** expands the same `SPEC`s or recipe files to the
same recipes, reads each one's `record.toml`, and prints one
line per recipe: element, name, occupation, whether converged,
cycles, the largest inconsistency left in any orbital, and for
the target orbital (each j partner) its energy and mean radius.
A recipe not yet run is listed as such.

**`--batch`** writes each recipe's `recipe.toml` into its run
directory and writes job files in which every line starts this
same script on one of those files:

```
graspElems.py --recipe <element>/<name>/recipe.toml \
    > <element>/<name>/driver.log 2>&1 &
```

`--num-cores` of them go in each job file, followed by `wait`.
The head of each job file is copied from `SBATCHhead` in the
current directory, which the driver creates with generic
contents if it is absent. There is then one implementation of
the sequence, and a batch run and a direct run of one recipe
cannot differ (fault 6). Every path written into a job file is
quoted.

### 18.10 Seam Inventory

What the driver consumes and produces, and who owns each.

| Quantity | Source | Notes |
| --- | --- | --- |
| atomic number | `element_data.ElementData.get_element_z` | as now |
| `CORE`, `VALE` (three lines), `OCCUPATION` | `$IMAGO_DIR/share/isotopes.dat`, read by `elemData.getElemData` at a fixed stride of 18 lines from line 60 | installed copy of `src/data/isotopes.dat`; the reader is unchanged |
| isotope mass number, mass, spin, moments | same reader | answers to `rnucleus`, unchanged |
| `NUM_SUBSTITUTIONS`, `ERWF` | same reader | read, no longer used |
| defaults | `graspElemsrc.py` in `$IMAGO_RC` | gains grid, `max_cycles`, process |
| Grasp2K programs | `$GRASP_BIN`, else `$GRASP_DIR/bin` | `rcsfblock` joins the closed set |
| `isodata` | written by `rnucleus`, grid values rewritten by the driver | read by every later program |
| `rcsl.out` | written by `csl` | renamed `rcsf.inp` |
| `rcsf.out` | written by `rcsfblock` from `rcsf.inp` | replaces `rcsf.inp`; the driver reads the groups from it |
| `mcp.*` | written by `rangular` | read by `rmcdhf` |
| `rwfn.inp` | written by `rwfnestimate` | read by `rmcdhf`; rewritten each step |
| `rwfn.out` (binary), `rmcdhf.sum`, `rmcdhf.log`, `rmix.out` | written by `rmcdhf` | renamed per step, 18.8 |
| `rwfn.out` (text) | written by `readrwf` | consumed by `org_radwavefn.py` |
| `recipe.toml`, `record.toml` | written by the driver | `record.toml` is read back only by `--summarize` |

**Changed for the consumer of `rwfn.out`:** the run directory is
`<element>/<name>/`, not `<basis>/<element>/`, and the files
`rwfn-orig.inp` and the binary `rwfn.inp` of the final state are
no longer left under those names. `org_radwavefn.py` takes the
path of `rwfn.out` as an argument and is not otherwise affected.
`src/tests/test_org_radwavefn.py` looks for
`jobs/atoms/MB/C/rwfn.out`, which this change neither creates
nor removes.

**Answers to `rmcdhf`, in order.** With no `accuracy`: `y`; one
line per group; the weighting `5` if more than one level in
total; the orbitals to vary; the spectroscopic orbitals; the
cycle limit. With an `accuracy`: `n`, `n`, `n`, `y`, the
accuracy; then the same lines from the groups through the cycle
limit; then `n` and `1`. The three `n` decline the default
settings, debug output, and a change to the speed of light or
grid; the closing `n` and `1` decline further changes and keep
`rmcdhf`'s default order of orthogonalization.

### 18.12 The Fixed-Ion Process

**What the survey showed.** Of 71 runs for C, Si and Fe at
charges 0 to 3 (`jobs/claude/grasp_basis/survey/`), nine did
not converge. In all nine the target has the same orbital
quantum number l as another partly filled subshell of the same
configuration, in eight of them with one electron in each:
2s(1) 3s(1), 3p(1) 4p(1), 4s(1) 5s(1). When two orbitals of the
same symmetry hold the same number of electrons, mixing one into
the other changes the average energy very little, so the
calculation has nothing firm to hold them apart. Grasp2K's
output shows the result: the inner orbital acquires a radial
node that belongs to the outer one, and the step stops.

**The remedy is to not vary the inner orbitals at all.** The
orbitals of the ion WITHOUT the target electron are computed
first, in a calculation of their own in which the difficulty
cannot arise. The target orbital is then computed in the field
of those orbitals, held fixed. Tried by hand on two of the nine
(`jobs/claude/grasp_basis/probe/fixed/`): Si 3s(1) 4s(1)
converged in 6 cycles and Si 3s(2) 3p(1) 4p(1) in 9, each with
an inconsistency of 2e-5.

This also gives the orbitals of a basis a common footing. Every
target orbital obtained at one charge is computed in the field
of the same ion, and is orthogonal to that ion's orbitals.

**The parent.** A recipe gains one optional field, `parent`: the
name of another recipe of the same element. The parent's run
directory is `<element>/<parent>/`.

**A fourth value of `start`: `parent`.** Allowed in the first
step only, and only in a recipe that names a parent. The first
guess takes every orbital the parent's final result holds from
that result, and the orbitals it does not hold (the target) by
the Thomas-Fermi estimate.

**A third process: `fixed_ion`.**

| Recipe | Steps |
| --- | --- |
| with a target | one step: `start = parent`; `vary` and `spectroscopic` are the target's j partners; other fields default |
| without a target | as `configuration_average` |

For a recipe with a target built by rule, `fixed_ion` sets
`parent` to the name of the rule's recipe for the same element
at one more unit of charge with no target:
`q<charge+1>_ground`. That is the ion left when the target
electron is taken away, because the rule moves the target
electron out of the outermost occupied subshell, the same
subshell the next unit of charge removes an electron from.
`fixed_ion` refuses a target that already holds an electron
after ionization, since the parent would then not be that ion.

**Expansion.** With `fixed_ion`, the expansion of 18.9 places
each target recipe's parent in the list before it, once however
many targets share it. Recipes are run in list order.

**At run time,** before starting Grasp2K for a recipe with a
parent, the driver reads the parent's `record.toml` and stops
the recipe (not the program) unless all of these hold:

1. the record exists and says the parent converged;
2. the parent's grid equals the recipe's grid;
3. the parent's electrons, core and peel together, are exactly
   the recipe's electrons less one in the target.

The third is what makes "held fixed" meaningful when a recipe
file names a parent by hand. The driver then copies the
parent's final orbital file into the run directory as
`parent.w`, so that the directory holds everything the run
read, and the record gains a table `[parent]` with the parent's
name and the date of the parent's run.

**Batch files.** A recipe with a parent cannot run before or
beside it. In batch mode a job line therefore starts the driver
on a *family*: a parent's recipe file followed by the recipe
files of every recipe that names it, run in that order by one
process. A recipe with no parent and no children is a family of
one. `--num-cores` counts families.

**Consequence for the charge.** The largest usable charge for
an element is one less than the number of its electrons outside
the core, and at that charge the parent is an ion of closed
shells (C at charge 4, Si at charge 4). Step 5 of 18.4 lets
those be run.

**What the survey with `fixed_ion` showed**
(`jobs/claude/grasp_basis/survey_fixed/` and
`survey_fixed_tight/`; 68 target runs in each):

| Process | Converged |
| --- | --- |
| `configuration_average` | 59 |
| `fixed_ion` | 57 |
| `fixed_ion` with `--accuracy 1e-10` | 66 |

With Grasp2K's own accuracy, `fixed_ion` cured the runs it was
meant to and lost others to the 1e-4 limit of 18.6 by a small
margin (1.0e-4 to 3e-4). The cause is Grasp2K's second way of
stopping: with one diffuse orbital varied the total energy
settles within a few cycles, and the step ends before the
orbital has. A tighter accuracy tightens that energy test with
it, and the same runs then end at about 1e-5 after one or two
more cycles. Where both processes converge the target's mean
radius differs by 0.04 per cent at the median and 2.3 per cent
at most.

Still failing with the tighter accuracy: Fe `q1_5p` (stopped by
Grasp2K) and Fe `q0_6s` (an inconsistency of 0.47 that does not
move; the orbital's mean radius is 30 Bohr).

Three decisions followed, made by the programmer on 2026-11-30.

**1. `fixed_ion` carries an accuracy of 1e-10.** A process may
have an accuracy of its own, used for every step of every recipe
built under that process (the parents included, as in the
survey) when none is given on the command line or in a recipe
file. `--accuracy` still overrides it. The other two processes
have none and leave Grasp2K's choice.

**2. `fixed_ion` is the default process** in the resource file.

**3. The first guess for the target has an alternative, tried
automatically.** A step gains a field `guess`: a list of one or
two of `thomas_fermi` and `screened_hydrogenic`, without
repeats. It is allowed only with `start = parent`, where it
names the estimate used for the orbitals the parent lacks; its
default there is both, in that order. The step is run with the
first guess. If it does not converge and another guess remains,
everything that attempt wrote (answers, output, the `step<k>.*`
files) is moved into `step<k>_failed_<guess>/` in the run
directory and the step is run again with the next guess. The
record gives each step the `guess` it ended with and the list
`failed_guesses`. Seen by hand: Fe 3d(6) 5p(1) stops with the
Thomas-Fermi estimate and finishes with the screened hydrogenic
one. A step with any other `start` has no `guess`.

Answers to `rwfnestimate` for `start = parent` therefore end
with the menu number of the guess in use (`2` or `3`) and `*`.

**Seam, additional to 18.10.**

| Quantity | Source | Notes |
| --- | --- | --- |
| parent's `record.toml` | written by the driver's run of the parent | read for the three checks and the date |
| parent's `step<final_step>.w` | written by `rmcdhf` in the parent's run | copied to `parent.w`; read by `rwfnestimate` |

Answers to `rwfnestimate` for `start = parent`: `y`; `1` (a
Grasp2K file); `parent.w`; `*` (every orbital it holds); `2`
(Thomas-Fermi); `*` (the rest). Established by running it: with
`*` it takes the orbitals the file has and asks again for the
remainder.

### 18.13 Hydrogen, Helium and One-Electron Atoms

*Every statement about Grasp2K below was established by running
it; the hand runs are in `jobs/claude/grasp_basis/probe/`
(`one_*`, `pt/`, `hep/`) and the driver's in
`jobs/claude/grasp_basis/h_he/`, where all 15 runs of `H EB
He EB --charges 0 1` converge.*

**What fails, and why.** Three separate things.

1. **`csl` crashes on a single electron in a lone s subshell
   with no core** (18.4). That is neutral H, He at charge 1, and
   any one-electron run whose target is an s orbital.
2. **Hydrogen's nucleus cannot be built.** `rnucleus` describes
   a nucleus by a Fermi distribution with a root-mean-square
   radius of 0.836 A^(1/3) + 0.570 fm (A the mass number) and a
   skin thickness of 2.3 fm. A Fermi distribution with that skin
   cannot have a radius below 1.81 fm, which the formula gives
   only from A = 4 upward. For A = 1 `rnucleus` writes a size
   parameter of 1e-103 without complaint, and `rmcdhf` then
   finds no bound orbital. This was hidden behind fault 1.
3. **`fixed_ion` asks for a parent that cannot exist.** The
   parent of a hydrogen target is a bare nucleus.

**The state list of one s electron is written by the driver.**
When the configuration is one electron in one s subshell with no
core, `csl` is not run. The file it would have written has eight
lines and one state:

```
Core subshells:

Peel subshells:
  2s
CSF(s):
  2s ( 1)
      1/2
         1/2+
```

`rcsfblock` is still run on it, and returns it unchanged. This
is the only configuration for which the driver writes the list;
a p, d or f electron alone gives two relativistic subshells and
`csl` handles it. The layout was taken from files `csl` wrote for
neighbouring cases and is fixed by a test.

**The nucleus is a recipe field.** `nucleus` is `fermi` or
`point`. By rule it is `point` when the mass number of the
isotope in `isotopes.dat` is below 4 or the atomic number is 2
or less, and `fermi` otherwise. That is hydrogen and helium. For
a point nucleus `rnucleus` is given a mass number of 0, and does
not ask its question about the radius. The mass, spin and
moments are given as before. With a point nucleus hydrogen's
levels come out as the Dirac equation gives them: 1s at
-0.5000066566 Hartree, 2s at -0.1250020802.

**Why helium too** (found when this section was coded, and not
part of what was first agreed). For an atom with ONE electron
and a finite nucleus, `rmcdhf` finds the right energy and never
brings the orbital to consistency: it stays near 1e-3, above the
limit of 18.6, where every other run reaches 1e-6. Seen for He
at charge 1, Li at charge 2 and C at charge 5
(`jobs/claude/grasp_basis/probe/hep/`). With a point nucleus the
same run reaches 1e-9 in two cycles. The rule builds
one-electron atoms only for hydrogen and helium, and helium's is
the parent of every unoccupied helium orbital. The whole element
is given the one description so that a parent and the runs that
use it agree, and the driver now refuses a parent whose
`nucleus` differs from the recipe's. For He at charge 1 the two
descriptions differ by 1.4e-8 Hartree in the energy.

*Rejected: giving `rnucleus` a radius and a skin thickness for
hydrogen.* It would need a skin thickness chosen for the
purpose, and the size of the proton changes these energies in
the tenth decimal place.

**An atom with one electron has no parent.** Under `fixed_ion`,
a recipe whose configuration holds exactly one electron in all
is given the plain single step and no parent: there is no other
orbital to hold fixed, and nothing for the target to mix with.

**A combination the rule cannot build is skipped, not fatal.**
`ELEM BASIS` with `--charges` asks for every unoccupied orbital
at every charge, and for some elements some charges are
impossible: hydrogen at any charge above 0, lithium at charge 1
with a target (no electron is left outside the core to move).
As coded, the first such case ends the program, so `total FB
--charges 1` stops at lithium. Instead, the expansion of 18.9
leaves that recipe out, goes on, and the driver prints the list
of what was left out and why before it runs anything. A recipe
FILE that asks for an impossible configuration still ends the
program, since there the user asked for exactly that.

**What this gives** for the two elements:

| Run | Configuration | How |
| --- | --- | --- |
| H neutral | 1s(1) | written list, point nucleus |
| H, target 2s, 3s | 2s(1), 3s(1) | written list, point nucleus, no parent |
| H, target 2p, 3p | 2p(1), 3p(1) | `csl`, point nucleus, no parent |
| He neutral | 1s(2) | `csl`, point nucleus |
| He at charge 1 (parent) | 1s(1) | written list, point nucleus |
| He, target at charge 0 | 1s(1) 2s(1) and so on | `csl`; parent He at charge 1 |
| He, target at charge 1 | 2s(1), 2p(1) and so on | one electron: no parent |

Hydrogen has results at charge 0 only and helium at charges 0
and 1. That is the physics and not a limitation of the driver.

**Seam, additional to 18.10.** `rcsf.inp` is written by the
driver in the one case above, in place of `csl`'s `rcsl.out`.
The mass number comes from the isotope name already read from
`isotopes.dat` (`1H` gives 1). `rmcdhf`'s summary says
`point nucleus` in place of its Fermi parameters; `read_summary`
does not read either.

### 18.11 Tests

The parts that do not start a program are tested without
Grasp2K: the configuration rule against the table of 18.4, the
reader of the sorted state list, the construction of every
answer file, the rewriting of `isodata`, the reading of a
summary and of an output for convergence, the expansion of
`SPEC`s into recipes, and the round trip of a recipe through
`recipe.toml`. The Grasp2K files they read are real ones, copied
into `src/tests/fixtures/grasp/` from a run of the driver.

The sequence as a whole is checked by running it: Si with no
target must reproduce the orbital energies of the configuration
average obtained by hand in `jobs/claude/grasp_basis/probe/`.
