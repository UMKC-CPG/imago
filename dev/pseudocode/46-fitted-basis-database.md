## 46. A Fitted Basis Database in makeinput
## (DESIGN 20; ARCHITECTURE 16, 13; VISION Principle 17)

### 46.1 What this codes

The basis step of `src/scripts/makeinput.py` when `-basisdb` names
a fitted database (DESIGN 20), and its tests in
`src/tests/test_makeinput_fitted_basis.py`. Three new functions,
two new calls in `print_imago`, one new line in `print_summary`.
`_contract_basis` and `_print_basis_set` are not edited. No option
is added to the command line.

The seam inventory is DESIGN 20.6 and is not repeated. Nothing
here was modelled on another PSEUDOCODE section. Names below are
the ones the code uses.

Every refusal below raises `MakeinputError`, the exception the
callable build of PSEUDOCODE 14 already uses, so that a refusal
inside a long-lived caller does not end that caller.

### 46.2 Constants

```
FITTED_PREFIX        = "fitted_"          # copies in .inputTemp/
FITTED_NOCORE_PREFIX = "fitted_nocore_"
BASIS_FILE_EXT       = ".wf"
NOCORE_SUFFIX        = "_nocore"          # <element>_nocore.wf
FIT_RECORD_EXT       = ".fit.toml"
CONTRACT_INPUT_STEM  = "contract1_"       # mark of the other kind
BASIS_RECORD_DIR     = "basis_record"     # under inputs/
```

`settings.fitted_basis_db` is a new attribute of the settings
object. It is the absolute path of the database when the database
is a fitted one, and is absent-as-empty-text otherwise. It is set
in 46.4 and read in 46.6 and 46.7. The settings object's
constructor sets it to "" so that every reader finds it.

### 46.3 The element's name, rebuilt

```
table_element_name(sc, elem_name) -> text:
  z = sc.element_data.get_element_z(elem_name)
  if z is nothing:
    refuse: "<elem_name> is not in the table of elements"
  return sc.element_data.element_names[z]
```

The returned text is the table's own entry, never the argument.
Every path below is built from the returned text only.

### 46.4 Which kind of database

```
classify_basis_db(settings, sc) -> (database, is_fitted):
  database = absolute path of settings.atomic_bdb, taken against
             the current directory          # called BEFORE the
                                            #   basis step changes
                                            #   into .inputTemp/
  with_fitted    = []
  without_fitted = []
  for element = 1 .. settings.num_elements:
    name = table_element_name(sc, settings.element_list[element])
    element_dir = database / name
    has_fitted   = element_dir / (name + ".wf")          is a file
    has_contract = element_dir / ("contract1_" + name)   is a file
    if has_fitted and has_contract:
      refuse: "<element_dir> holds both a fitted basis and a
               contraction input; the two kinds of basis database
               are kept in separate directories"
    append name to with_fitted if has_fitted,
                else to without_fitted

  if without_fitted is empty:  return (database, true)
  if with_fitted is empty:     return (database, false)
  refuse: "<database> has a fitted basis for <with_fitted> but
           none for <without_fitted>; a calculation takes every
           element from one database"
```

A structure has at least one element, so the two lists are never
both empty.

### 46.5 The fitted basis step

Called in place of `_contract_basis` when the database is fitted.
It runs in the directory makeinput was started in and does not
change directory; every path into `.inputTemp/` is written with
the directory's name in front.

```
_copy_fitted_basis(settings, sc, database):
  print "      Copying Fitted Elemental Wave Functions"
  print "      Fitted basis database: <database>"

  if settings.basis_sub_out is not empty:
    refuse: "-subbasis picks among contraction inputs; the fitted
             basis database <database> has one basis per element"
  if settings.do_basis_vis == 1:
    refuse: "-basisVis asks the contract program for plots; the
             contract program is not run with the fitted basis
             database <database>"

  need_nocore = (settings.no_core == 1)
                or (number of settings.xanes_atoms > 0)

  settings.basis_files    = [nothing]       # entry 0 unused
  settings.basis_files_nc = [nothing]
  settings.fit_records    = []              # names in .inputTemp/

  for element = 1 .. settings.num_elements:
    name = table_element_name(sc, settings.element_list[element])
    element_dir = database / name
    with_core = element_dir / (name + ".wf")
    no_core   = element_dir / (name + "_nocore.wf")
    record    = element_dir / (name + ".fit.toml")

    copy_with_core = "fitted_" + name + ".wf"
    copy_no_core   = "fitted_nocore_" + name + ".wf"
    copy_record    = "fitted_" + name + ".fit.toml"

    if record is not a file:
      refuse: "the fitted basis of <name> has no fit record
               <record>"
    if need_nocore and no_core is not a file:
      refuse: "this calculation needs the basis of <name> with no
               core, and <no_core> does not exist"

    # -nocore: the no-core basis under the ordinary name, as the
    #   contraction route does.
    source = no_core if settings.no_core == 1 else with_core
    copy source  to .inputTemp/copy_with_core    (replace)
    if need_nocore:
      copy no_core to .inputTemp/copy_no_core    (replace)
    copy record  to .inputTemp/copy_record       (replace)
    append copy_record to settings.fit_records

    # Every species of the element uses the one file.
    files    = [nothing]
    files_nc = [nothing]
    for species = 1 .. settings.num_species[element]:
      append copy_with_core to files
      append copy_no_core   to files_nc
    append files    to settings.basis_files
    append files_nc to settings.basis_files_nc

  settings.fitted_basis_db = database
```

`with_core` is known to exist: 46.4 found it for every element.
`basis_files_nc` is filled whether or not the no-core copy was
made, as the contraction route fills it; `_print_basis_set` reads
it only for an atom whose core is excited, and then the copy was
made.

### 46.6 The record in each set of inputs

```
_record_fitted_basis(settings):
  if settings.fitted_basis_db == "":  return
  make directory inputs/basis_record       (no error if present)
  for copy_record in settings.fit_records:
    # "fitted_si.fit.toml" -> "si.fit.toml": the name the fitter
    #   gave it.
    plain = copy_record with the leading "fitted_" removed
    copy .inputTemp/copy_record to inputs/basis_record/plain
```

### 46.7 The two calls and the summary line

In `print_imago`, step 3 becomes:

```
  (database, is_fitted) = classify_basis_db(settings, sc)
  settings.atomic_bdb = database          # absolute (DESIGN 20.5)
  if is_fitted:  _copy_fitted_basis(settings, sc, database)
  else:          _contract_basis(settings, sc)
```

and in the loop over the sets of inputs, directly after
`inputs/` is made:

```
  _record_fitted_basis(settings)
```

In `print_summary`, after the line that gives the number of types
of the base set of inputs and before the lines for excited cores:

```
  if settings.fitted_basis_db != "":
    write "Fitted Basis Database   =  <settings.fitted_basis_db>"
```

The help text of `-basisdb`, in the module's opening text and in
the argument's own help, gains the statement of DESIGN 20.2 and
20.3: the two kinds, how they are told apart, and that a database
with a fitted basis for some of a structure's elements and not
others is refused. The stated default does not change.

### 46.8 Tests

`src/tests/test_makeinput_fitted_basis.py`, unit tests in a
temporary directory. Each builds a small database on disk, a
settings object with only the attributes 46.4 to 46.6 read, and a
stand-in for the structure object that carries the real table of
elements. The numbers are those of DESIGN 20.9.

```
 1  two elements, fitted: basis_files name the copies; each copy
    is the database's file byte for byte; _contract_basis is
    replaced by a function that fails if called, through the
    dispatch of 46.7 taken alone
 2  one element fitted, one not: refused; the message names both
 3  no element fitted: classify returns is_fitted false
 4  an element directory with both kinds: refused
 5  -subbasis refused; -basisVis refused
 6  -nocore: the ordinary name holds the no-core file; without
    -nocore and with no core excited a missing no-core file is
    accepted; with a core excited it is refused
 7  records land in inputs/basis_record/ under the fitter's
    names; a missing record is refused; with a contraction
    database _record_fitted_basis makes nothing
 8  a stale fitted_<element>.wf in .inputTemp/ is replaced
 9  a relative settings.atomic_bdb is returned absolute
10  an element name not in the table is refused
```

Test 1's dispatch is exercised through a small function so that
it can be called without the rest of `print_imago`:

```
_prepare_basis(settings, sc):
  the four lines of 46.7 that replace step 3
```

`print_imago` calls `_prepare_basis` at step 3.

Test 11 of DESIGN 20.9 is a live run, made under
`jobs/claude/grasp_basis/route_check/` and reported in the TODO
entry, not in the test suite.
