## 43. Selecting the Exchange-Correlation Treatment
## (DESIGN 17; ARCHITECTURE 15.3; VISION Goal 9)

### 43.1 What this codes

The selection of DESIGN 17: the table of exchange-correlation
codes with bare functional names and its own explanation, the
check of `-xccode` against it in `makeinput.py` with the table
printed on a refusal, and the removal of `-rel`.

It replaces the part of PSEUDOCODE 42.9 that governed
`xc_code.dat` and `makeinput.py`. The parts of 42.9 that
govern the engine's statement of the layer and the exact
match in `imago.py` stand. Nothing here was modelled on
another PSEUDOCODE section. The rule for telling a row from
another line (43.3) is the one `xc_code_spin` in `imago.py`
uses, which was read and is correct for the table of 43.2.

The seam inventory is DESIGN 17.7 and is not repeated.

### 43.2 The table

**Changed: `src/data/xc_code.dat`.** The whole file becomes
the one printed in DESIGN 17.3: the header line loses
`Family`; the count line stays `14`; each row is the bare
functional name followed by the four numbers it has today;
one blank line and the six lines of explanation follow the
rows. The names, by code:

```
100, 300 : wigner
101, 150, 301, 350 : ceperley-alder
102, 302 : hedin-lundqvist
151, 351 : von-barth-hedin
152, 352 : old-von-barth-hedin
200, 400 : pbe
```

### 43.3 Reading the table

A module-level function in `makeinput.py`, in the place of
`relativistic_partner_code`.

```
read_xc_table(table_path) -> (table_text, codes_in_table):
  open table_path and read it whole into table_text
    cannot: stop -- "cannot read the table of
            exchange-correlation codes <path>: <reason>"
  codes_in_table = empty list
  for each line of table_text:
    fields = split on white space
    fewer than five fields: next line
    code = int(fields[1])
      not a whole number: next line
    append code to codes_in_table
  return table_text, codes_in_table
```

The header, the count, the blank line and the lines of
explanation are passed over by the two tests. Each code is
rebuilt by `int()` (ARCHITECTURE 13). `table_text` is used
only to be shown to the user. The codes are returned as a
list, in the order of the file, so that a test can see a
repeated code.

### 43.4 The check, and where it is called

**Changed: `ScriptSettings.reconcile`,** the
exchange-correlation block, where `-xccode` is applied:

```
if args.xccode is not None:
  IMAGO_DATA unset or empty:
    stop -- "-xccode is checked against the table of
            exchange-correlation codes, but $IMAGO_DATA is
            not set"
  table_path = $IMAGO_DATA/xc_code.dat
  table_text, codes_in_table = read_xc_table(table_path)
  wanted_code = int(args.xccode)
  wanted_code not in codes_in_table:
    stop -- "exchange-correlation code <wanted_code> is not
            in <table_path>. The codes available are:"
            then a blank line, then table_text
  self.xc_code = wanted_code
```

Every stop is a `MakeinputError`. When `-xccode` is not given
nothing in this block runs.

**Removed from `reconcile`:** the block that handles `-rel`,
including its `self.num_iter_main = 150`. Nothing in
`reconcile` sets `num_iter_main` afterwards; it is the
resource-control file's value (50) for every code.

**Removed from `_add_parser_arguments`:** the `-rel` option
and its comment.

**Removed: `relativistic_partner_code`.**

**Removed: `self.rel`** (its assignment in
`assign_rc_defaults`) and the `rel` entry of
`src/scripts/makeinputrc.py`. Nothing reads either. The
installed copy, `.imago/makeinputrc.py`, is NOT edited: it is
the user's own file, an install never overwrites it, and the
installed `makeinput.py` reads its `rel` entry until the new
script is installed. After that the entry is an unused key
and may be deleted by hand or left.

### 43.5 Help text

- `-xccode`, in the parser: "Exchange-correlation code: one
  row of $IMAGO_DATA/xc_code.dat, which lists each permitted
  combination of functional, spin polarization and
  relativistic corrections. A code that is not in the table
  prints the table. Default: 100
  (Wigner, not spin polarized, not relativistic)."
- `-xccode`, in the long usage text: the same, at the length
  of its neighbours. The description of the two relativistic
  corrections and of what stays non-relativistic (core and
  basis), which the `-rel` entry carries today, moves into
  this entry and is kept whole.
- The `-rel` entry of the long usage text and the `-rel` line
  of the defaults list are removed.

No help string cites a chain document.

### 43.6 Comments in the other readers

No behaviour changes in either; two comments describe a
column that is gone.

- `potential.f90`, the loop over `xc_code.dat`: the comment
  about a sixth item becomes a statement that the read takes
  the five items of DESIGN 17.3, that a column added after
  them for a new feature is passed over until this read is
  extended, and that the lines after the last row are an
  explanation for people which this loop never reaches.
- `imago.py`, `xc_code_spin`: the row layout in the comment
  loses `[family]`, and the comment names the lines of
  explanation among those passed over.

### 43.7 The tests

`src/tests/test_relativistic_selection.py` becomes
`src/tests/test_xc_code_selection.py` (moved with `git mv`).
Its tests of `xc_code_spin` are kept unchanged. The tests of
`relativistic_partner_code`, of the family words and of
`-rel` are replaced by the checks of DESIGN 17.8, items 1 to
6:

```
table (the source file):
  number of rows found by read_xc_table == the count line
  codes unique
  (name, Spin, Rel) unique
  GGA the same on every row of one name
  every name matches [a-z][a-z0-9-]{0,24}
  the engine's view: lines 3 to 2+count are exactly the rows

codes and partners, from a list written by hand:
  the fourteen codes with their Spin and Rel; the table
  holds exactly these
  xc_code_spin returns the Spin of each

through ScriptSettings.from_options, IMAGO_DATA pointing at
a directory holding a copy of the source table:
  {"xccode": c} for each of the fourteen
      -> xc_code == c, an int;
         num_iter_main == the rc value, for every code
  {"xccode": 999}
      -> MakeinputError; its text holds "999", the table
         path, and the whole text of the file
  {"rel": True}
      -> MakeinputError (unknown option)
  {"xccode": 100} with the table missing -> MakeinputError
  {"xccode": 100} with IMAGO_DATA unset  -> MakeinputError
  {} with IMAGO_DATA unset
      -> xc_code is the rc default, no error

the other map:
  each (name, code) of
  build_initial_potentials._FUNCTIONAL_TO_XCCODE is a row
  of the table with that name, Spin 1 and Rel 0
```

Any other test in the suite that passes `xccode` through the
callable interface now needs `$IMAGO_DATA` to hold the table;
each is found by running the suite and is given the same
fixture.

### 43.8 Order of work, and checks

1. The table (43.2), the code (43.3 to 43.6) and the tests
   (43.7) in one change.
2. The full test suite.
3. An install, so that `$IMAGO_DATA/xc_code.dat` is the new
   table; then DESIGN 17.8 item 7, run under `jobs/`: codes
   101, 150 and 301 on the cell used for increment R4, each
   compared with R4's energies.
4. `makeinput.py -xccode 999`, read by eye.

### 43.9 Found while reading, and not opened here

- `build_initial_potentials.py` holds its own map from
  functional names to codes. It agrees with the table, and
  43.7 now pins that. It is TODO R12.
- The reference manual (`docs/`) documents `-rel` and prints
  its own copy of the table of codes. It is TODO R13.
