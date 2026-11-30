## 17. Selecting the Exchange-Correlation Treatment

*Serves VISION Goal 9 (the relativistic layer is a choice the
user makes). ARCHITECTURE 15.3 sets the two requirements this
section meets: the permitted combinations are data held in one
place, and a combination that is not permitted cannot be
requested. PSEUDOCODE 43 is the specification of the code.*

### 17.1 The Problem

Several choices bear on how the exchange-correlation part of
a calculation is done: which functional, whether the two spin
directions are treated separately, which relativistic
corrections are included. More will follow (the later
relativistic layers of ARCHITECTURE 15.1, for example). The
choices are separate in what they mean but not in what is
available: the von Barth-Hedin functional exists only in a
spin-polarized form, the Wigner functional only in an
unpolarized one.

Two things are wanted:

1. A forbidden combination cannot be requested.
2. A user can see every permitted combination, and is shown
   them when a request cannot be met.

### 17.2 One Choice, Made by Code

**The user makes one choice: a row of `xc_code.dat`, named by
its code.** Each row is one permitted combination of
functional, spin treatment and relativistic corrections, and
has a code that no other row has. `makeinput.py -xccode N`
chooses the row; without the option the default code in the
resource-control file is used.

There is no option for any single feature. `makeinput.py` has
no `-rel`, and gains no option for spin, for the functional by
name, or for any feature added later. This is what keeps the
arrangement simple and lets it grow: a new feature or a new
combination is a change to the table, and to the engine that
must act on it, and to nothing in between.

It also makes requirement 1 hold by construction. A
combination with no row has no code, and there is no other way
to ask.

### 17.3 The Table

```
Functional            XC_Code  Spin  Rel  GGA
14
wigner                  100      1    0    0
ceperley-alder          101      1    0    0
hedin-lundqvist         102      1    0    0
ceperley-alder          150      2    0    0
von-barth-hedin         151      2    0    0
old-von-barth-hedin     152      2    0    0
pbe                     200      1    0    1
wigner                  300      1    1    0
ceperley-alder          301      1    1    0
hedin-lundqvist         302      1    1    0
ceperley-alder          350      2    1    0
von-barth-hedin         351      2    1    0
old-von-barth-hedin     352      2    1    0
pbe                     400      1    1    1

# Spin  1 = not spin polarized;  2 = spin polarized
# Rel   0 = no relativistic corrections
# Rel   1 = scalar (mass-velocity and Darwin terms)
# GGA   0 = uses the density only
# GGA   1 = also uses the gradient of the density
# The second line of this file is the number of rows.
```

The first line names the columns and the second is the number
of rows; both are as the engine already expects. No code
number changes, so no stored input file changes.

**The functional name is the bare functional.** It says
nothing about spin, relativity or the gradient; the other
columns say that, so every row of one functional carries the
identical name. A person reading the table finds the
functional, then reads across to the combination wanted and
its code. A name is written in lower-case letters, digits and
hyphens, begins with a letter, and is at most 25 characters
long (the length of the variable the engine reads it into).
None of those characters has a special meaning to a Fortran
list-directed read.

**The table explains itself.** The lines after the rows say
what each number in each column means. They are part of the
file so that the explanation is shown wherever the table is
shown, and so that a new column brings its explanation with
it. The engine reads the stated number of rows and never
reaches them. Each begins with `#` followed by a word that is
not a number -- the column name is repeated on every line for
that reason, and a line must never be continued as `#   1 =
...` -- because a whole number in the second place is the
test by which the Python readers tell a row from any other
line.

The two functionals that the table calls `von-barth-hedin`
and `old-von-barth-hedin` are distinct entries because the
engine evaluates them differently; which published form the
older one is has not been established (it was named
`unknown_old_vB_H`), and the name records that it is the
older of the two and nothing more.

### 17.4 What `makeinput.py` Does

When `-xccode` is given, `makeinput.py` reads the table and
looks for a row with that code.

- *Found.* The code goes to the input. Nothing else about
  the run depends on which row it is: in particular the limit
  on self-consistency iterations is the resource-control
  file's value (50) for every code, relativistic or not.
- *Not found.* The program stops, saying that the code is not
  in the table, naming the file, and printing the file as it
  is: header, rows and explanations.

```
makeinput error: exchange-correlation code 999 is not in
/.../share/xc_code.dat. The codes available are:

Functional            XC_Code  Spin  Rel  GGA
14
wigner                  100      1    0    0
...
```

When `-xccode` is not given the table is not opened. The
default code is passed on as it is, and the engine judges it.
A plain run, and every caller of `makeinput`'s callable
interface that passes no `xccode`, therefore does not depend
on the table.

The help text of `-xccode` says where the table is and that
an unknown code prints it.

### 17.5 The Engine and `imago.py`

Neither changes in what it does.

The engine reads the first five items of each row, in the
order of 17.3, finds the row whose code matches `XC_CODE`,
and takes `spin`, `rel` and `GGA` from it; a code with no row
stops the run (DESIGN 16.8). That stop is the second refusal
that ARCHITECTURE 15.3 requires: an input file written or
edited by hand can hold any number, but the run goes on only
for a number that has a row.

`imago.py` reads the spin count of the code by comparing the
code column exactly, as before.

### 17.6 How the Table Grows

- *A new functional, or a new combination of an existing
  one:* a new row with a new code, and the count on the
  second line raised.
- *A new value of an existing feature* (a second relativistic
  layer, `Rel = 2`): new rows, and a line of explanation for
  the value. The engine must already act on it.
- *A new feature:* a new column placed after the existing
  ones, a value in it on every row, new rows for the
  combinations it permits, and its lines of explanation. The
  engine's read gains one item; until it does, its five-item
  read passes over the new column, which is why a new column
  goes at the end.

`makeinput.py` changes in none of these cases.

### 17.7 Seam Inventory

What this section's code consumes and produces, and where
each comes from. Read from the source at `e574f40`.

- **The table.** `src/data/xc_code.dat`; installed to
  `share/` by `src/data/CMakeLists.txt`; found at run time as
  `$IMAGO_DATA/xc_code.dat`.
- **The default code.** `xc_code` in `makeinputrc.py`; loaded
  by `assign_rc_defaults` before any option is read.
- **`-xccode`.** Parsed by `_build_parser`; applied in
  `reconcile`, in the exchange-correlation block.
- **The chosen code.** `self.xc_code`; written under
  `XC_CODE` in `imago.dat` by the input writer.
- **The iteration limit.** `num_iter_main` in
  `makeinputrc.py` (50); loaded by `assign_rc_defaults`; set
  to 150 by `-rel` in `reconcile`; written to `imago.dat` by
  the input writer. No command-line option sets it. The
  override goes with `-rel`, and nothing replaces it.
- **`-rel` and `self.rel`.** The option is parsed by
  `_build_parser` and applied in `reconcile`, where it
  replaces the code by a lookup (`relativistic_partner_code`)
  and sets `self.rel`. `self.rel` also has a default, `rel`
  in `makeinputrc.py`. Nothing reads `self.rel`.
- **The engine's read.** `potential.f90`, the loop over
  `xc_code.dat` where the potential is initialized; two
  lines, then as many five-item rows as the second line
  says, the name into a 25-character variable.
- **The spin count for the run.** `imago.py`,
  `xc_code_spin`; rows are the lines with at least five
  fields and a whole number in the second.
- **The callable interface.** `ScriptSettings.from_options`
  overlays a mapping keyed by option name on the parser's
  defaults, then calls the same `reconcile`.
- **Codes held elsewhere.** `build_initial_potentials.py`
  holds `_FUNCTIONAL_TO_XCCODE`, a map from four functional
  names to codes, and passes `xccode` through the callable
  interface.

Two consequences:

- The check sits in `reconcile`, which the command line and
  the callable interface share. A caller that passes `xccode`
  is therefore checked as well and needs `$IMAGO_DATA`; and
  the refusal must be raised as `MakeinputError`, never by
  ending the process.
- The installed copy of the table is replaced only by an
  install. The old and the new table have the same codes, so
  between a change to the source table and the next install
  every run behaves as before, and the listing shows the old
  names.

### 17.8 Checks

1. *The table obeys 17.3:* the count line equals the number
   of rows; codes are unique; no two rows agree in name,
   `Spin` and `Rel`; `GGA` is the same on every row of one
   functional; every name fits the grammar and the length;
   no line of explanation is taken for a row.
2. *Every code in the table is accepted,* and the iteration
   limit is the resource-control file's value for each.
3. *A code that is not in the table is refused,* and the
   message holds the file's text whole.
4. *The other refusals:* an unreadable table; `$IMAGO_DATA`
   unset when `-xccode` is given.
5. *The table is not opened* when `-xccode` is not given.
6. *The other map agrees:* every entry of
   `_FUNCTIONAL_TO_XCCODE` is the code of the row with that
   name, `Spin = 1` and `Rel = 0`.
7. *Live:* after an install, the engine reads the new table
   and reproduces the energies of an earlier run for one
   unpolarized, one polarized and one relativistic code.

### 17.9 Alternatives Not Taken

- **An option for each feature** (`-rel`, an option for
  spin, the functional by name), with the row found from the
  features stated. It lets a user ask without looking at the
  table, but every feature then needs an option, a rule for
  what the unstated features default to, and a message for
  each way a request can fail; and each new feature adds to
  all three. The table is short enough to read, and reading
  it is the surest way to see what is permitted.
- **A `Family` column beside decorated names.** The name
  column carried the spin and relativity of the row a second
  time (`Ceperley-Alder(LSDA)`, `Ceperley-Alder(rel)`), and a
  sixth column was added to say which rows were one
  functional. Two columns then named the functional. With
  the bare name neither the decoration nor the sixth column
  is needed.
- **Storing a matrix,** one row per functional and one column
  per combination of the other features. Every new feature
  would change the columns of the file and the reader of
  every program with it. The long form holds the same
  information, is what the engine already reads, and gains
  rows instead of columns.
- **A tree: functional, then spin, then relativity.** It
  imposes an order on features that have none, and a nested
  file would need a parser of its own in the engine.
- **Features as separate entries of the engine's input**
  (TODO R8). The engine would receive the functional, the
  spin treatment and the layer as three inputs and check the
  combination itself. It changes the input format, the
  engine's reader and every stored input file. It remains
  open as R8 for the case where the number of rows becomes a
  burden.
