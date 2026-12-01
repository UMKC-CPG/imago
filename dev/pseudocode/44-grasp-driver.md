## 44. The Grasp2K Driver
## (DESIGN 18; ARCHITECTURE 16, 13; VISION Goal 9)

### 44.1 What this codes

The driver of DESIGN 18 in `src/scripts/graspElems.py`, its
resource file `.imago/graspElemsrc.py`, and its tests. The seam
inventory is DESIGN 18.10 and is not repeated. Nothing here was
modelled on another PSEUDOCODE section. `run_grasp` as it stands
was read against ARCHITECTURE 13 and is kept; 44.7 states the
two changes made to it.

Names below are the ones the code uses. A *subshell* is a text
label: non-relativistic (`3p`) in a recipe's configuration,
Grasp2K's relativistic form (`3p-`, `3p`) in what Grasp2K
prints.

### 44.2 Constants and the resource file

```
GRASP_PROGRAMS = { rnucleus, csl, rcsfblock, rangular,
                   rwfnestimate, rmcdhf, readrwf }
ORBITAL_LETTERS = "spdfghi"          # l = position in the text
BASIS_NAMES = [MB, FB, EB]
START_CHOICES = { thomas_fermi: "2", screened_hydrogenic: "3",
                  previous: "1" }    # rwfnestimate's menu
LEVEL_CHOICES = { configuration_average, lowest_level }
PROCESSES = {
  configuration_average: [ {} ],
  lowest_level:          [ {}, {levels: lowest_level} ] }
NOT_CONVERGED_MESSAGES = [
  "Maximum iterations in SCF Exceeded",
  "Convergence not obtained" ]
SOLVER_RETRY_MESSAGE = "Failure; equation for orbital"
```

`graspElemsrc.py` returns, besides `batch` and `num_cores`:
`grid_rnt` 2.0e-6, `grid_h` 0.05, `grid_hp` 0.0, `grid_points`
590, `max_cycles` 200, `inconsistency_limit` 1.0e-4, `process`
"configuration_average".

### 44.3 Subshell helpers

```
parse_subshell(label) -> (n, l):
  label must match  digits, then one of ORBITAL_LETTERS,
  nothing else;  n >= l + 1
    else: stop -- "'<label>' is not a subshell such as 3p"
  return (int(digits), position of the letter)

subshell_label(n, l) -> text:        # built, never forwarded
  return str(n) + ORBITAL_LETTERS[l]

subshell_capacity(l) = 2 * (2*l + 1)

parse_occupation(text) -> ordered map (n, l) -> electrons:
  for each blank-separated token, which must match
      <subshell>(<digits>):
    electrons must be 1 .. subshell_capacity(l)
    a subshell named twice: stop
  an empty text gives an empty map

format_occupation(map) -> text:
  join "<label>(<electrons>)" for keys sorted by (n, l)

validate_grasp_orbital(label) -> text:   # for vary/spectroscopic
  must match  digits, letter of ORBITAL_LETTERS, optional "-",
  optional "*";  rebuild the text from the matched parts and
  return the rebuilt text
```

### 44.4 The configuration rule (DESIGN 18.4)

```
derive_configuration(core_text, ground_occupation_text,
                     charge, target)
      -> (core_text, peel_text, occupation_text):
  occupation = parse_occupation(ground_occupation_text)
  core = [parse_subshell(s) for s in core_text.split()]

  repeat charge times:
    occupied = keys of occupation with electrons > 0
    if occupied is empty: stop -- see below
    outermost = max(occupied)            # compares (n, l)
    occupation[outermost] -= 1

  if sum of occupation < 1:
    stop -- "<element> at charge <charge> leaves no electron
            outside the core <core_text>; state the
            configuration in a recipe file"

  if target is given:
    target_key = parse_subshell(target)
    if target_key in core: stop -- "target is a core subshell"
    if occupation.get(target_key, 0) == 0:
      donors = keys with electrons > 0, other than target_key
      outermost = max(donors)
      occupation[outermost] -= 1
      occupation[target_key] = 1

  drop keys with 0 electrons
  if one key remains, its l is 0, and core is not empty:
    moved = max(core);  remove it from core
    occupation[moved] = subshell_capacity(l of moved)
  peel_text = labels of the remaining keys sorted by (n, l),
              blank-separated
  return (core_text rebuilt from core, peel_text,
          format_occupation(occupation))
```

After ionization at least one electron remains, so `donors` is
never empty when the target is unoccupied.

### 44.5 The recipe

```
recipe = record of:
  name, element, charge, target (text or none),
  core, peel, occupation      (texts)
  grid = {rnt, h, hp, points}
  stages = list of {start, levels, vary, spectroscopic,
                    max_cycles, accuracy (number or none),
                    inconsistency_limit}

build_stages(stage_inputs, defaults) -> stages:
  for k, given in enumerate(stage_inputs):      # k from 0
    start = given.start or
            ("thomas_fermi" if k == 0 else "previous")
    start must be in START_CHOICES;
      "previous" with k == 0: stop
    levels = given.levels or "configuration_average"
    levels must be in LEVEL_CHOICES;
      "lowest_level" with k == 0: stop -- "lowest_level needs
          an earlier step to find the level"
    vary = "all", or a non-empty list each passed through
           validate_grasp_orbital
    spectroscopic = "all", "none", or such a list
    max_cycles = int(given.max_cycles or defaults.max_cycles),
                 must be >= 1
    accuracy = none, or float(given.accuracy), must be > 0
    inconsistency_limit = float(given.inconsistency_limit or
        defaults.inconsistency_limit), must be > 0
  an empty stage_inputs: stop

make_recipe(element, charge, target, element_table, settings)
      -> recipe:                       # by rule
  (core, peel, occupation) = derive_configuration(
      element_table core and occupation for element,
      charge, target)
  name = "q<charge>_ground" or "q<charge>_<target label>"
  grid from settings
  stages = build_stages(PROCESSES[settings.process] with
           settings.max_cycles and settings.accuracy laid over
           every step, settings)

read_recipe_file(path, element_table, settings) -> recipe:
  data = tomllib load of path;  table = data["recipe"]
  element must be a known element symbol
  charge = int, >= 0 (default 0);  target through
      parse_subshell and subshell_label, or none
  if any of core / peel / occupation is present, all three
      must be:  core and peel through parse_subshell per
      token, occupation through parse_occupation, each then
      rebuilt as text;  every occupied subshell must be in
      peel, none of peel in core
    else derive_configuration as in make_recipe
  name = table.name if present, must match
      [A-Za-z0-9_.-]+ and not be "." or "..";  else as in
      make_recipe
  grid = table.grid, each of the four from the file or from
      settings;  rnt > 0, h > 0, hp >= 0, points >= 2
  stages = build_stages(table.stage list if present, else the
      named process table.process or settings.process)
  an unknown key anywhere: stop and name it

write_recipe_file(recipe, path):
  the same layout read_recipe_file accepts: [recipe] with the
  scalar fields, [recipe.grid], and one [[recipe.stage]] per
  step.  Texts are written as TOML basic strings, numbers with
  repr.  An absent target or accuracy is left out.
```

Reading `write_recipe_file`'s output with `read_recipe_file`
returns an equal recipe (tested, 44.12).

### 44.6 From the command line to a list of recipes

```
expand_specs(specs, charges, targets, element_table, settings)
      -> list of recipes:
  pairs = build_comm_list(specs)      # existing; (element,
                                      # basis) pairs, unchanged
  for each (element, basis), in order, skipping a repeat of an
      (element, charge, target) already produced:
    add make_recipe(element, 0, none)
    if targets were given:  wanted = targets
    else:
      ground = parse_occupation(OCCUPATION of element)
      wanted = subshells on the VALE line of basis that are
               not keys of ground
    if wanted is not empty and charges is empty:
      stop -- "<element> <basis> has unoccupied orbitals
              (<list>) and no charge was given; use --charges"
    for each target in wanted, for each charge in charges:
      add make_recipe(element, charge, target)
```

`--recipe FILE ...` gives the list directly through
`read_recipe_file`. `SPEC`s together with `--recipe` is an
error, as is neither.

### 44.7 Starting a program

`run_grasp(program, stdin_text, cwd, tag)` is the existing
function with two changes.

1. `tag` (text, may be empty) is placed between the program
   name and the suffix of the files it writes:
   `rmcdhf.1.answers`.
2. Output is not captured in memory and discarded. The child's
   standard output and standard error both go to
   `<program>[.<tag>].out`, opened for writing by the driver
   and passed as `stdout=`, with `stderr=subprocess.STDOUT`.

It returns the path of the `.out` file. A non-zero exit status
stops the run of that recipe with the last 20 lines of the
`.out` file shown; it is reported as a failed recipe (44.10),
not by leaving the program.

### 44.8 Reading what Grasp2K wrote

```
read_groups(rcsf_path) -> list of (label, states):
  skip lines up to and including the line "CSF(s):"
  set aside empty lines after the last state;  an empty line
      INSIDE the list counts (the second line of a state is
      empty when every subshell of it is full)
  lines_in_group = 0;  label = none
  for each remaining line:
    if line.strip() == "*":
      close the group (below);  continue
    lines_in_group += 1
    if lines_in_group % 3 == 0: label = last blank-separated
        token of the line
  close the final group
  close: lines_in_group must be a positive multiple of 3;
         append (label, lines_in_group / 3)

read_printed_groups(output_text) -> list of (label, states):
  find the line containing "blocks  (block   J/Parity   NCF)";
  the tokens of the lines that follow, up to the line that
  starts "Enter ASF", are triples (index, label, states)

set_grid(isodata_path, grid):
  lines = the file's lines
  for (tag, value) in [("RNT:", rnt), ("H:", h), ("HP:", hp),
                       ("NNNP:", points)]:
    find the LAST line equal to tag after strip;  not found:
        stop -- "isodata has no <tag> entry"
    replace the line after it with the value: floats as
        "%.16E", points as str(int)
  write the file back

read_summary(sum_path) -> record of:
  grid: the numbers after "RNT  =", "H    =", "N    ="
  orbitals: from the table headed by the line containing
      "Self" then "Subshell      e", one row per line until a
      blank line: label, energy (col 2), inconsistency (col 7),
      last_point (col 8).  A label is "<n><letter>" with an
      optional "-".
  mean_radius: from the table whose header has "<  r  >"
      five times: column 4 of each row (the columns are the
      powers -3, -1, 1, 2, 4)
  levels: after "Eigenenergies:", rows of (level, J, parity,
      energy) until a blank line follows at least one row
  Numbers written with a D exponent are read by replacing D
  with E.

read_step_output(output_text) -> (cycles, messages,
                                  weighted_energy,
                                  solver_retries):
  cycles = number of lines starting " Iteration number"
  messages = those of NOT_CONVERGED_MESSAGES found
  solver_retries = number of times SOLVER_RETRY_MESSAGE occurs
  weighted_energy = the number on the LAST line containing
      "Weighted average energy of these levels", or, when
      there is none (one level selected), none
```

### 44.9 The answers

```
rnucleus_answers(atomic_number, isotope) -> text:
  as now: Z, mass number, "n", mass, spin, dipole moment,
  quadrupole moment, "n"

csl_answers(recipe) -> text:
  "y", core, peel, "n", "n", occupation, "" (every J),
  "" (no further configuration), "0"

level_lines(groups, stage, previous_levels) -> (lines, count):
  configuration_average:
    one line per group: "1" if states == 1 else "1-<states>"
    count = total states
  lowest_level:
    (j, parity, level) of the row of previous_levels with the
        least energy;  its group is the one whose label equals
        j followed by parity
    that group's line is str(level), every other line is ""
    count = 1

rmcdhf_answers(groups, stage, previous_levels) -> text:
  (lines, count) = level_lines(...)
  body = lines
  if count > 1: body += ["5"]
  body += ["*" if vary == "all" else blank-joined vary]
  body += ["*" if spectroscopic == "all" else
           "" if "none" else blank-joined list]
  body += [str(max_cycles)]
  if accuracy is none:  ["y"] + body
  else: ["n", "n", "n", "y", "%.6E" of accuracy] + body
        + ["n", "1"]

rwfnestimate_answers(stage, step_number) -> text:
  thomas_fermi / screened_hydrogenic: "y", menu number, "*"
  previous: "y", "1", "step<step_number - 1>.w", "*"
```

Every text ends with a newline after its last line.

### 44.10 Running one recipe

```
run_recipe(recipe, element_table) -> converged (true/false):
  work_dir = <cwd>/<element>/<name>;  create it
  write_recipe_file(recipe, work_dir/recipe.toml)

  run rnucleus;  set_grid(work_dir/isodata, recipe.grid)
  run csl;  rename rcsl.out -> rcsf.inp
  run rcsfblock with "y";  rename rcsf.out -> rcsf.inp
  groups = read_groups(work_dir/rcsf.inp)
  run rangular with "y"

  steps = [];  previous_levels = none;  final_step = 0
  for k = 1 .. number of stages:
    stage = recipe.stages[k-1]
    run rwfnestimate, tag str(k)
    out_path = run rmcdhf, tag str(k)
    output = text of out_path
    printed = read_printed_groups(output)
    printed != groups: stop -- both lists shown
    (cycles, messages, weighted_energy) =
        read_step_output(output)
    if rmcdhf.sum is absent:
      converged = false;  record the step with what is known
      break
    rename rwfn.out -> step<k>.w,  rmcdhf.sum -> step<k>.sum,
           rmcdhf.log -> step<k>.log, rmix.out -> step<k>.mix
    summary = read_summary(step<k>.sum)
      cannot be read (rmcdhf stopped part way and left it cut
      short, still with exit status zero): converged = false;
      record the step with what is known and the reason as a
      message;  break.  final_step stays at the step before.
    summary.grid differs from recipe.grid in rnt or h by more
        than 1e-12 relative, or in points at all:
        stop -- "the grid Grasp2K used is not the grid asked
                for" with both
    largest = max of the orbitals' inconsistency
    if largest > stage.inconsistency_limit: add to messages
        "largest orbital inconsistency <largest> exceeds the
         limit <limit>"
    converged = messages is empty
    accuracy_used = stage.accuracy or recipe.grid.h ** 6
    append to steps: k, converged, cycles, accuracy_used,
        max of the orbitals' inconsistency, weighted_energy,
        summary.levels (each with its group index and level
        number within the group), summary.orbitals with
        mean_radius
    final_step = k;  previous_levels = summary.levels
    if not converged: break

  if final_step > 0:
    run readrwf with "1", "step<final_step>.w", "rwfn.out"
  write_record(work_dir/record.toml, recipe, groups, steps,
               final_step)
  return (final_step == number of stages and every step
          converged)
```

A level's number within its group is its position among the
rows of the same J and parity, counted from 1 in the order
printed, which is the order of increasing energy.

A `stop` inside `run_recipe` raises one exception type,
`RecipeFailure`, carrying the message. `run_all` catches it:

```
run_all(recipes, element_table) -> exit status:
  failed = []
  for each recipe:
    print element, name, occupation
    try: ok = run_recipe(...)
    on RecipeFailure: print the message;  ok = false
    if not ok: failed.append(element/name)
  print how many ran and list failed
  return 1 if failed else 0
```

`write_record` writes the layout of DESIGN 18.8 by the same
means as `write_recipe_file`. `[run].date` is the local date
and time in ISO form; `grasp_bin` is the directory `run_grasp`
used; the version is the output of `git describe --always
--dirty` run in the script's directory with a list argument
vector and `shell=False`, or the text "unknown" if that fails
for any reason.

### 44.11 Summary table and batch files

```
summarize(recipes):
  print a header, then for each recipe one or more lines:
    record = tomllib load of <element>/<name>/record.toml
    absent: element, name, "not run"
    step = the entry of record.step whose number is
           record.result.final_step (the step rwfn.out came
           from);  if there is none, the last entry
    rows = step.orbital entries whose label, without a
           trailing "-", equals the recipe's target;  with no
           target, one row with dashes for the orbital columns
    each row: element, name, occupation, "yes"/"NO", cycles,
        step.max_inconsistency, orbital label, energy,
        mean_radius
  Columns are aligned with fixed widths.

make_batch(recipes, num_cores):
  if SBATCHhead is absent, write it:
      #!/bin/bash
      #SBATCH -J grasp
      #SBATCH -o grasp
      #SBATCH -n <num_cores>
      #SBATCH -t 30:00:00
  head = lines of SBATCHhead
  for each consecutive group of num_cores recipes, numbered
      from 1:
    write JobGrasp-<number>:
      head, with the number appended to the -J line and
          "<number>.o%j" to the -o line
      cd <shlex.quote of the absolute current directory>
      for each recipe in the group:
        create its run directory;  write its recipe.toml
        "<quoted path of this script> --recipe <quoted
         recipe.toml path> > <quoted driver.log path> 2>&1 &"
      wait
    make the file executable (make_executable, existing)
```

The paths of `recipe.toml` and `driver.log` are relative to the
directory of the `cd`.

### 44.12 Entry point and settings

`ScriptSettings` keeps its form: defaults from the resource
file, then the command line. Its changes:

- `parse_command_line(argv)` takes the argument list, and the
  options of DESIGN 18.9 are added, each with its default in
  the help text;
- `--charges` values are whole numbers >= 0; `--targets` values
  pass through `parse_subshell`; `--process` is a choice among
  the keys of `PROCESSES`; `--grid` takes four numbers;
- the call that records the command line leaves the
  constructor.

```
record_command():        # module level, replaces recordCLP
  append to ./command:  "Date: <date>" / "Cmnd: <argv joined
  by blanks>" / blank line      # the existing format

main(argv = none) -> exit status:
  settings = ScriptSettings(argv)
  element_table = elemData();  element_table.getElemData()
  recipes = from --recipe files, or expand_specs(...)
  if settings.summarize: summarize(recipes);  return 0
  if settings.batch: make_batch(...);  return 0
  return run_all(recipes, element_table)

if run as a program:  record_command();  sys.exit(main())
```

**Removed:** `count_blocks`, `get_val_atoms`, `get_num_subs`,
`run_element`, `run_pipeline`, `make_scripts`, `recordCLP`, and
the `re` use that served `count_blocks` alone.

### 44.13 Tests

`src/tests/test_graspelems.py`, with real files in
`src/tests/fixtures/grasp/` (`rcsf_si_3s2_3p1_4s1.inp`, the
`step1.sum` and `rmcdhf.1.out` of the same run, an `isodata`):

1. `derive_configuration` gives every row of the table in
   DESIGN 18.4, including the row where the core is opened for
   a lone s subshell, and stops for Si at charge 4.
2. `parse_occupation` and `format_occupation` round-trip;
   a count above the capacity is refused.
3. `read_groups` on the fixture gives
   `[("0-",1), ("1-",2), ("2-",1)]`; `read_printed_groups` on
   the output fixture gives the same list.
4. `rmcdhf_answers`: for those groups with all defaults the
   lines are `y, 1, 1-2, 1, 5, *, *, 200`; with an accuracy the
   prefix and suffix of 44.9; for `lowest_level` with the
   fixture's levels, one non-empty group line and no `5`.
5. `set_grid` changes exactly the four values and leaves every
   other line of the fixture as it was.
6. `read_summary` returns eight orbitals for the fixture, the
   4s energy and mean radius printed in it, four levels, and
   the grid.
7. `read_step_output` counts the fixture's cycles and finds no
   message; with a message line appended it finds that one; a
   solver-retry line appended is counted and is not a message.
8. `write_recipe_file` then `read_recipe_file` returns an equal
   recipe, for a recipe by rule and for one with an explicit
   configuration and two steps.
10. `step_verdict` (the part of `run_recipe` that applies the
   limit, as a function of the messages, the orbitals and the
   stage): no message and every inconsistency at or below the
   limit is converged; one orbital above it is not, and the
   message names both numbers.
9. `expand_specs`: `Si FB` with charges `[1, 2]` gives the
   ground recipe and two each for 3d, 4s, 4p; without charges
   it stops; a repeated spec adds nothing.

The element table for these tests is built in the test from
the tracked `src/data/isotopes.dat` by pointing the reader at
it, so the tests do not depend on an installed copy.

### 44.15 The fixed-ion process (DESIGN 18.12)

Changes to the sections above. Nothing here was coded before
this section was written.

```
START_CHOICES gains  parent: "1"
PROCESSES gains      fixed_ion: [ {start: parent,
                                   vary: target,
                                   spectroscopic: target} ]
    "target" is a placeholder that named_process_inputs
    replaces;  it is not a value a recipe file may hold.
Recipe gains         parent (text or none)

target_partners(target) -> list of Grasp2K labels:
  (n, l) = parse_subshell(target)
  l == 0: [ "<n>s" ]
  else:   [ "<n><letter>-", "<n><letter>" ]

derive_configuration, in place of its two stops and its last
step (44.4):
  in the ionization loop, no occupied subshell left: stop --
      "<element> has fewer than <charge> electrons outside
       the core <core_text>"
  target given and sum of occupation < 1: stop -- "... leaves
      no electron to move into <target>; state the
      configuration in a recipe file"
  after dropping empty keys:
  if core is not empty and (no key remains, or one key
      remains whose l is 0):
    move max(core) into occupation, full

named_process_inputs(process, settings, target):
  fixed_ion with target none: the steps of
      configuration_average
  otherwise as before, and every "target" placeholder becomes
      target_partners(target)

build_stages(stage_inputs, settings, has_parent):
  start == "parent" requires index == 0 and has_parent, else
      stop -- "start = parent needs a first step and a recipe
              that names a parent"

make_recipe:
  parent = none
  if settings.process == fixed_ion and target is given:
    before = occupation of the element after `charge`
        ionizations and before promotion (derive_configuration
        with no target, read back with parse_occupation)
    target already in before: stop -- "<target> is occupied in
        <element> at charge <charge>; fixed_ion has no parent
        for it"
    parent = default_recipe_name(charge + 1, none)

read_recipe_file / recipe_lines:
  parent: optional;  same pattern and refusals as name

expand_specs:
  add(element, charge, target) first calls
      add(element, charge + 1, none)
  when settings.process == fixed_ion and target is given

electron_map(core_text, occupation_text) -> map (n,l) -> count:
  every core subshell at its capacity, then the occupation

prepare_parent(recipe, work_dir) -> (name, date):
  path = <cwd>/<element>/<recipe.parent>
  record = tomllib load of path/record.toml
    cannot: RecipeFailure -- "the parent <name> has not been
            run"
  not record.result.converged: RecipeFailure -- "the parent
      <name> did not converge"
  record.recipe.grid != recipe.grid (the four numbers):
      RecipeFailure
  parent_map = electron_map(record.recipe.core,
                            record.recipe.occupation)
  own_map = electron_map(recipe.core, recipe.occupation)
  own_map[target key] -= 1;  drop it if 0
  recipe.target is none or parent_map != own_map:
      RecipeFailure -- "the parent <name> is not <element>
      <name of recipe> without its <target> electron"
  copy path/step<record.result.final_step>.w to
      work_dir/parent.w
  return (recipe.parent, record.run.date)

run_recipe:
  after write_recipe_file and before rnucleus:
    parent_info = prepare_parent(...) if recipe.parent else
                  none
  write_record gains parent_info and writes
      [parent] name, date  when it is not none

rwfnestimate_answers, start == parent:
  "y", "1", "parent.w", "*", "2", "*"

make_batch:
  families = for each recipe with no parent, in order: that
      recipe followed by every recipe whose parent is its
      name and whose element is its element.  A recipe whose
      parent is not in the list is a family of its own.
  num_cores families per job file.  One line per family:
    "<script> --recipe <file> <file> ... > <driver.log of
     the family's first recipe> 2>&1 &"
```

The three decisions at the end of DESIGN 18.12:

```
PROCESS_ACCURACY = { fixed_ion: 1.0e-10 }
GUESS_CHOICES = [ thomas_fermi, screened_hydrogenic ]
resource file: process = "fixed_ion"

named_process_inputs:
  accuracy = settings.accuracy, or if that is none
             PROCESS_ACCURACY.get(the process NAMED, before a
             fixed_ion recipe without a target is given the
             plain step), or none

Stage gains  guess (list, or none)
build_stages:
  start == parent:  guess = given.guess or GUESS_CHOICES;
      a non-empty list of GUESS_CHOICES members, no repeats
  otherwise: given.guess present: stop;  guess = none
recipe_lines writes guess when it is not none.

rwfnestimate_answers(stage, step_number, guess):
  start == parent: "y", "1", "parent.w", "*",
                   START_CHOICES[guess], "*"

run_recipe, the body of the loop over steps, becomes:
  guesses = stage.guess if stage.start == parent else [none]
  failed_guesses = []
  for position, guess in enumerate(guesses):
    step = attempt_step(...)       # everything from
        rwfnestimate to the verdict, as 44.10;  returns the
        step with `converged` and `usable` (a complete summary
        was read, so the step's orbitals can be written out)
    if step.converged or guess is the last: break
    move rwfnestimate.<k>.answers/.out, rmcdhf.<k>.answers/
        .out and every step<k>.* file into
        step<k>_failed_<guess>/ (created; an older one of the
        same name is removed first)
    failed_guesses.append(guess)
  step.guess = guess (when not none)
  step.failed_guesses = failed_guesses (when not empty)
  then as before: final_step = k if step.usable;  stop the
      loop over steps if not converged
write_record writes guess and failed_guesses.
```

Tests added to `test_graspelems.py` for the three decisions:

18. `named_process_inputs`: `fixed_ion` gives accuracy 1e-10
    for a recipe with a target and for one without; a command
    line accuracy replaces it; `configuration_average` gives
    none.
19. `build_stages`: `start = parent` gets both guesses by
    default; a `guess` with another `start`, an unknown guess
    and a repeated guess are refused.
20. `rwfnestimate_answers` with each guess.

Check: the survey repeated with no option but `--charges`
(`jobs/claude/grasp_basis/survey_default/`) converges at least
the 66 runs of `survey_fixed_tight/`.

Tests added to `test_graspelems.py` for the process itself:

11. `derive_configuration`: Si at charge 4 with no target gives
    core `1s 2s`, occupation `2p(6)`; Si at charge 5 stops; Si
    at charge 4 with a target stops.
12. `make_recipe` with `fixed_ion`: Si, charge 2, target 4s has
    parent `q3_ground` and one step with `start = parent`,
    `vary = ["4s"]`; target 4p gives `["4p-", "4p"]`; no target
    gives the plain step and no parent.
13. `expand_specs` with `fixed_ion`: `Si MB`, targets 4s 4p,
    charges 1 and 2 gives `q0_ground, q2_ground, q1_4s,
    q3_ground, q2_4s, q1_4p, q2_4p`.
14. Recipe round trip with a parent.
15. `rwfnestimate_answers` for `start = parent`.
16. `prepare_parent` against records written into a temporary
    directory: accepts the true parent and copies its file;
    refuses a missing record, a parent that did not converge, a
    different grid, and a parent with the wrong electrons.
17. `make_batch` writes one line per family, parent first.

Checks, by running under `jobs/claude/grasp_basis/`:

- the two hand results of DESIGN 18.12 are reproduced (Si
  `q2_4s` in 6 cycles, Si `q0_4p` in 9);
- the survey of C, Si and Fe at charges 0 to 3 is repeated with
  `--process fixed_ion` in a directory of its own, and the
  nine runs that failed are compared.

### 44.16 Hydrogen, helium and one-electron atoms (DESIGN 18.13)

```
NUCLEUS_CHOICES = { fermi, point }
POINT_NUCLEUS_BELOW_MASS_NUMBER = 4
POINT_NUCLEUS_UP_TO_ATOMIC_NUMBER = 2
Recipe gains  nucleus (text)

class NoConfiguration(Exception): the configuration rule
    cannot build what was asked.  derive_configuration raises
    it wherever 44.4 and 44.15 say "stop" for a charge or a
    target (not for a malformed subshell, which stays a stop).

mass_number(element, element_table) -> int:
  the isotope name of the element with the element symbol
  removed, through int();  not digits: stop

default_nucleus(element, element_table) -> text:
  "point" if mass_number < POINT_NUCLEUS_BELOW_MASS_NUMBER
      or atomic number <= POINT_NUCLEUS_UP_TO_ATOMIC_NUMBER
  else "fermi"

prepare_parent, a fourth refusal:
  record.recipe.nucleus (absent: "fermi") != recipe.nucleus:
      RecipeFailure

is_lone_s_electron(recipe) -> true/false:
  recipe.core is empty and parse_occupation(recipe.occupation)
  is one key with l == 0 and 1 electron

total_electrons(recipe) = sum of electron_map(core, occupation)

make_recipe:
  configuration by derive_configuration (may raise
      NoConfiguration)
  nucleus = default_nucleus(...)
  the fixed_ion branch (44.15) applies only when the
      configuration holds more than one electron;  with one
      electron: parent = none and the steps are those of
      configuration_average, with fixed_ion's accuracy

read_recipe_file:
  nucleus: optional, one of NUCLEUS_CHOICES, else the default
  NoConfiguration from the rule: stop with its message
recipe_lines writes nucleus.

expand_specs -> (recipes, skipped):
  add(element, charge, target):
    try make_recipe
    on NoConfiguration: append (element, charge, target,
        message) to skipped, once per combination;  return
    a target whose parent was skipped is skipped with it
  main prints, before running or writing anything:
    "Left out, because the configuration rule cannot build
     them:" and one line per entry;  nothing if none

rnucleus_answers(atomic_number, element, element_table,
                 nucleus):
  fermi: as 44.9
  point: Z, "0", mass, spin, dipole moment, quadrupole
         moment, "n"        # no question about the radius

single_s_state_list(recipe) -> text:
  label = the one peel subshell, as "<n>s"
  lines:
    "Core subshells:"
    ""
    "Peel subshells:"
    "  " + label
    "CSF(s):"
    "  " + label + " ( 1)"
    6 blanks + "1/2"
    9 blanks + "1/2+"
  a principal quantum number above 9 is refused
  (RecipeFailure): the layout has two columns for the label
  and no such run has been checked

run_recipe, in place of "run csl; rename rcsl.out":
  if is_lone_s_electron(recipe):
    write single_s_state_list(recipe) to rcsf.inp
  else: as before
  rcsfblock and everything after: unchanged
```

Tests added to `test_graspelems.py`:

21. `single_s_state_list` for 1s and 2s equals the text of
    DESIGN 18.13 with the label changed; `read_groups` on it
    gives `[("1/2+", 1)]`; a 10s is refused.
22. `default_nucleus`: H and He are `point`, Li and Si are
    `fermi`.
    `rnucleus_answers` for H has seven lines with `0` second;
    for Si it is unchanged.
23. `make_recipe` under `fixed_ion`: H with target 2s has no
    parent, the plain step and accuracy 1e-10; He with target
    2s at charge 0 has parent `q1_ground`; He with target 2s at
    charge 1 has none.
24. `expand_specs`: `H EB` with charges 0 and 1 gives the
    ground recipe and the four targets at charge 0 and lists
    the charge-1 combinations as skipped; `Li FB` with charge
    1 skips its targets and still returns the ground recipe.
25. Recipe round trip with `nucleus = "point"`; an unknown
    nucleus is refused.

Checks, by running under `jobs/claude/grasp_basis/`:

- `graspElems.py H EB He EB --charges 0 1`: every run that is
  not skipped converges; H 1s is -0.5000066566 Hartree, the
  hand result, and He at charge 1 is -2.0001065141 (the hand
  result -2.0001065003 was for a finite nucleus).
  DONE: `jobs/claude/grasp_basis/h_he/`, 15 of 15.
- The C, Si, Fe survey is repeated and its records are equal,
  apart from dates and the new `nucleus` line, to those of
  `survey_default/`. DONE: `survey_check/`, 83 records, none
  differs.

### 44.14 Order of work, and checks

1. Resource file, constants, helpers of 44.3 to 44.5, with
   tests 1, 2, 8.
2. Readers and answers (44.8, 44.9). Fixtures come from one run
   made with step 3's code; tests 3 to 7 follow it.
3. `run_grasp` changes, `run_recipe`, `run_all`.
   **Check:** `graspElems.py Si -t 4s -q 0` under
   `jobs/claude/grasp_basis/`: the `q0_4s` step must converge in
   the 7 cycles and give the four level energies of the hand
   run (-289.3109121, -289.3105195, -289.3030250,
   -289.3095678 Hartree).
4. `expand_specs`, `summarize`, `make_batch`, the entry point;
   test 9. **Check:** a job file written by `--batch` for two
   recipes, run by hand with `bash`, gives `record.toml` files
   equal, apart from the date, to those of the direct run.
5. Ledger entry in `dev/campaigns/security.md` for the changes
   to `run_grasp` and the new `git describe` call.
