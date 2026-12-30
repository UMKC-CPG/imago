"""test_xc_code_selection.py -- Tests of how the exchange-correlation
treatment of a calculation is selected (DESIGN 17; PSEUDOCODE 43).

Several choices bear on the exchange-correlation part of a calculation:
which functional, whether the two spin directions are treated
separately, and which relativistic corrections are included.  The table
``xc_code.dat`` holds one row for each PERMITTED combination, and each
row has a code of its own.  The user makes every one of those choices
at once by naming a row with ``makeinput.py -xccode``; there is no
separate option for any single one.  Four things are pinned here:

* The table itself (``src/data/xc_code.dat``) -- it must obey the rules
  that make a code a complete and unambiguous choice.
* ``makeinput.read_xc_table`` and the check of ``-xccode`` -- a code in
  the table is accepted and changes nothing else about the run; a code
  that is not in the table is refused, and the refusal shows the user
  the whole table.  The default radial spacing of the sample points of
  the exchange-correlation mesh is the one thing that follows the code:
  it is finer for a functional that uses the gradient of the density.
* ``imago.xc_code_spin`` -- reads the spin count of a code.  It must
  match the code against the code column exactly, not against any text
  in the row.
* ``reference_runs._FUNCTIONAL_TO_XCCODE`` -- a second place where
  codes are written down (the map the kaleidoscope clients translate
  a manifest's functional name with); it must agree with the table.

The tests read the table from the SOURCE tree, beside this file, so
that they test the table that will be installed and not whatever an
earlier installation left in ``$IMAGO_DATA``.

conftest.py's ``SCRIPTS_DIR`` insertion lets us import ``makeinput``,
``imago`` and ``reference_runs`` directly.
"""

import os
import re

import pytest

import reference_runs
import imago
import makeinput
import makeinputrc
from makeinput import MakeinputError, read_xc_table


# The table of exchange-correlation codes in the source tree.
SOURCE_TABLE = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "..", "data", "xc_code.dat"))

# Every row the table is meant to hold, as
#   code: (functional name, Spin, Rel, GGA).
#   Written out here by hand, independently of the table, so that an
#   accidental edit of the table is caught.
EXPECTED_ROWS = {
    100: ("wigner", 1, 0, 0),
    101: ("ceperley-alder", 1, 0, 0),
    102: ("hedin-lundqvist", 1, 0, 0),
    150: ("ceperley-alder", 2, 0, 0),
    151: ("von-barth-hedin", 2, 0, 0),
    200: ("pbe", 1, 0, 1),
    300: ("wigner", 1, 1, 0),
    301: ("ceperley-alder", 1, 1, 0),
    302: ("hedin-lundqvist", 1, 1, 0),
    350: ("ceperley-alder", 2, 1, 0),
    351: ("von-barth-hedin", 2, 1, 0),
    400: ("pbe", 1, 1, 1),
}

# The codes whose functional uses the gradient of the density as well as
#   the density (1 in the column GGA), in the order of the table.
#   Written out by hand as the rows above are.
GRADIENT_CODES = [200, 400]

# Two codes that the table held until an older coding of the von
#   Barth-Hedin functional was retired (DESIGN 38).  A deck that still
#   names one must be refused like any code that is not in the table,
#   and not run with some other functional in its place.
RETIRED_CODES = (152, 352)

# The form a functional name must have: lower-case letters, digits and
#   hyphens, beginning with a letter, at most 25 characters (the length
#   of the variable the Fortran program reads the name into).
NAME_PATTERN = re.compile(r"[a-z][a-z0-9-]{0,24}")

# The limit on SCF iterations that the resource-control file sets.  No
#   exchange-correlation code may change it.
RC_ITERATION_LIMIT = makeinputrc.parameters_and_defaults()["num_iter_main"]


def _source_table_text():
    """Return the whole text of the table in the source tree."""
    with open(SOURCE_TABLE, "r") as source_fh:
        return source_fh.read()


def _source_table_rows():
    """Return the rows of the source table as a list of
    (name, code, spin, rel, gga), recognized exactly as the Python
    readers recognize them: at least five fields, with a whole number in
    the second."""
    rows = []
    for line in _source_table_text().splitlines():
        fields = line.split()
        if len(fields) < 5:
            continue
        try:
            code = int(fields[1])
        except ValueError:
            continue
        rows.append((fields[0], code, int(fields[2]), int(fields[3]),
                     int(fields[4])))
    return rows


def _write_table(tmp_path, data_lines):
    """Write a small table of codes with the real file's two leading
    lines (column header, then the count of rows) and return its path."""
    table_path = tmp_path / "xc_code.dat"
    header = "Functional  XC_Code  Spin  Rel  GGA\n"
    table_path.write_text(
        header + f"{len(data_lines)}\n" + "\n".join(data_lines) + "\n")
    return str(table_path)


def _stage_data_directory(tmp_path, monkeypatch):
    """Make a directory holding a copy of the source table, point
    $IMAGO_DATA at it, and return the path of the copied table."""
    data_dir = tmp_path / "share"
    data_dir.mkdir()
    table_path = data_dir / "xc_code.dat"
    table_path.write_text(_source_table_text())
    monkeypatch.setenv("IMAGO_DATA", str(data_dir))
    return str(table_path)


# ---------------------------------------------------------------------------
# The table itself
# ---------------------------------------------------------------------------

def test_table_holds_exactly_the_expected_rows():
    found_rows = {
        code: (name, spin, rel, gga)
        for name, code, spin, rel, gga in _source_table_rows()
    }
    assert found_rows == EXPECTED_ROWS


def test_table_count_line_matches_its_rows():
    """The Fortran program reads as many rows as the second line says,
    so the count must equal the number of rows actually present."""
    count_line = _source_table_text().splitlines()[1]
    assert int(count_line) == len(_source_table_rows())


def test_rows_are_where_the_fortran_program_reads_them():
    """The Fortran program skips one line, reads the count, and then
    reads that many lines as rows.  So the rows must be the lines that
    immediately follow the count, with nothing else among them; the
    lines of explanation must come after the last row."""
    lines = _source_table_text().splitlines()
    row_count = int(lines[1])
    lines_read_as_rows = lines[2:2 + row_count]
    for line, row in zip(lines_read_as_rows, _source_table_rows()):
        fields = line.split()
        assert len(fields) == 5
        assert (fields[0], int(fields[1])) == (row[0], row[1])


def test_codes_are_unique():
    """A code names one row.  The codes are counted from the list that
    read_xc_table returns, which keeps a repeated code visible."""
    _, codes_in_table, _ = read_xc_table(SOURCE_TABLE)
    assert len(codes_in_table) == len(set(codes_in_table))
    assert sorted(codes_in_table) == sorted(EXPECTED_ROWS)


def test_no_two_rows_are_the_same_combination():
    """Two rows with the same functional, spin and relativity would be
    two codes for one calculation."""
    combinations = [(name, spin, rel)
                    for name, _, spin, rel, _ in _source_table_rows()]
    assert len(combinations) == len(set(combinations))


# The module of the functionals, which the engine and the atomic program
#   both compile, and the line that declares the name of a functional in
#   it: a character constant whose own name begins with "name".
FUNCTIONAL_MODULE = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "xcFunctionals.f90"))
MODULE_NAME_PATTERN = re.compile(
    r"^\s*character \(len=\*\), parameter :: name\w+\s*=\s*\"([^\"]+)\"",
    re.MULTILINE)

# How many functionals the module has.  A functional added to the module
#   changes this number here, in the same piece of work.
NUM_MODULE_FUNCTIONALS = 5


def _module_functional_names():
    """The names of the functionals the module has, read from the text
    of its source: the values of its name constants."""
    with open(FUNCTIONAL_MODULE, encoding="ascii") as module_file:
        return MODULE_NAME_PATTERN.findall(module_file.read())


def test_every_name_in_the_table_is_a_functional_of_the_module():
    """The engine turns the name in a row of the table into a functional
    by asking the module, and stops when the module does not have the
    name.  So a row whose name is spelled differently from the module's
    constant is a code that no calculation can use.  This holds the two
    files together without running a program.  The module's names are
    found by a search of its source, and the search is itself checked:
    it must find the number of functionals the module has, each once."""
    module_names = _module_functional_names()
    assert len(module_names) == NUM_MODULE_FUNCTIONALS
    assert len(set(module_names)) == len(module_names)
    for name, code, _, _, _ in _source_table_rows():
        assert name in module_names, (
            f"code {code} names {name!r}, which is not a functional of "
            f"{FUNCTIONAL_MODULE}")


def test_gradient_flag_is_a_property_of_the_functional():
    """Whether a functional uses the density gradient does not depend
    on spin or relativity, so every row of one name agrees on GGA."""
    gga_of_name = {}
    for name, _, _, _, gga in _source_table_rows():
        assert gga_of_name.setdefault(name, gga) == gga


def test_functional_names_have_the_required_form():
    for name, _, _, _, _ in _source_table_rows():
        assert NAME_PATTERN.fullmatch(name), name


def test_explanation_lines_are_not_taken_for_rows():
    """The lines after the rows explain the columns.  None of them may
    look like a row to the Python readers."""
    table_text = _source_table_text()
    assert "# Spin" in table_text and "# Rel" in table_text
    assert len(_source_table_rows()) == len(EXPECTED_ROWS)


# ---------------------------------------------------------------------------
# read_xc_table
# ---------------------------------------------------------------------------

def test_read_xc_table_returns_the_file_whole_and_its_codes():
    table_text, codes_in_table, gradient_codes = read_xc_table(SOURCE_TABLE)
    assert table_text == _source_table_text()
    assert all(type(code) is int for code in codes_in_table)
    assert all(type(code) is int for code in gradient_codes)


def test_read_xc_table_names_the_codes_that_use_the_gradient():
    """The codes whose row has 1 in the column GGA are exactly the two
    codes of the functional of Perdew, Burke and Ernzerhof.  makeinput
    chooses the default spacing of the sample points from this list."""
    _, _, gradient_codes = read_xc_table(SOURCE_TABLE)
    assert gradient_codes == GRADIENT_CODES


def test_read_xc_table_keeps_a_repeated_code_visible(tmp_path):
    table_path = _write_table(tmp_path, [
        "wigner  100  1  0  0",
        "pbe     100  1  0  1",
    ])
    _, codes_in_table, gradient_codes = read_xc_table(table_path)
    assert codes_in_table == [100, 100]
    assert gradient_codes == [100]


def test_read_xc_table_missing_file_raises(tmp_path):
    with pytest.raises(MakeinputError, match="Cannot read"):
        read_xc_table(str(tmp_path / "no_such_table.dat"))


# ---------------------------------------------------------------------------
# makeinput -xccode through the option handling
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("code", sorted(EXPECTED_ROWS))
def test_every_code_in_the_table_is_accepted(tmp_path, monkeypatch, code):
    """Each code is accepted as given, and choosing it changes nothing
    else: the SCF iteration limit stays at the rc file's value whether
    or not the code is a relativistic one."""
    _stage_data_directory(tmp_path, monkeypatch)
    settings = makeinput.ScriptSettings.from_options({"xccode": code})
    assert settings.xc_code == code
    assert type(settings.xc_code) is int
    assert settings.num_iter_main == RC_ITERATION_LIMIT


def test_code_on_the_command_line_is_accepted(tmp_path, monkeypatch):
    _stage_data_directory(tmp_path, monkeypatch)
    settings = makeinput.ScriptSettings.from_command_line(
        ["-xccode", "351"])
    assert settings.xc_code == 351


def test_unknown_code_is_refused_and_shows_the_table(tmp_path, monkeypatch):
    """The refusal names the code and the file, and carries the whole
    text of the table so the user can pick a code from it."""
    table_path = _stage_data_directory(tmp_path, monkeypatch)
    with pytest.raises(MakeinputError) as refusal:
        makeinput.ScriptSettings.from_options({"xccode": 999})
    message = str(refusal.value)
    assert "999" in message
    assert table_path in message
    assert _source_table_text() in message


@pytest.mark.parametrize("code", RETIRED_CODES)
def test_retired_codes_are_refused_by_makeinput(tmp_path, monkeypatch,
                                                code):
    """A retired code is refused by name, against the table that will
    be installed."""
    _stage_data_directory(tmp_path, monkeypatch)
    with pytest.raises(MakeinputError) as refusal:
        makeinput.ScriptSettings.from_options({"xccode": code})
    assert str(code) in str(refusal.value)


def test_xccode_with_missing_table_raises(tmp_path, monkeypatch):
    monkeypatch.setenv("IMAGO_DATA", str(tmp_path))
    with pytest.raises(MakeinputError, match="Cannot read"):
        makeinput.ScriptSettings.from_options({"xccode": 100})


def test_xccode_without_imago_data_raises(monkeypatch):
    monkeypatch.delenv("IMAGO_DATA", raising=False)
    with pytest.raises(MakeinputError, match="IMAGO_DATA"):
        makeinput.ScriptSettings.from_options({"xccode": 100})


def test_default_code_is_checked_against_the_table(tmp_path, monkeypatch):
    """Without -xccode the rc file's code is used, and it too is looked
    up in the table: the table says whether the code's functional uses
    the gradient of the density, which the default spacing of the
    sample points depends on."""
    _stage_data_directory(tmp_path, monkeypatch)
    settings = makeinput.ScriptSettings.from_options({})
    rc_default_code = makeinputrc.parameters_and_defaults()["xc_code"]
    assert settings.xc_code == rc_default_code
    assert settings.num_iter_main == RC_ITERATION_LIMIT


def test_default_code_without_imago_data_raises(monkeypatch):
    monkeypatch.delenv("IMAGO_DATA", raising=False)
    with pytest.raises(MakeinputError, match="IMAGO_DATA"):
        makeinput.ScriptSettings.from_options({})


def test_default_code_missing_from_the_table_is_refused(tmp_path,
                                                        monkeypatch):
    """A table without the rc file's default code refuses a run that
    names no code, as it would refuse that code given with -xccode."""
    data_dir = tmp_path / "share"
    data_dir.mkdir()
    _write_table(data_dir, ["pbe  200  1  0  1"])
    monkeypatch.setenv("IMAGO_DATA", str(data_dir))
    rc_default_code = makeinputrc.parameters_and_defaults()["xc_code"]
    with pytest.raises(MakeinputError) as refusal:
        makeinput.ScriptSettings.from_options({})
    assert str(rc_default_code) in str(refusal.value)


# ---------------------------------------------------------------------------
# The default radial spacing of the sample points follows the functional
# ---------------------------------------------------------------------------
#
# Along each ray of the exchange-correlation mesh every radius is the one
# before it times a spacing, so a spacing nearer 1 gives more points.  A
# functional that uses the gradient of the density is given a finer
# default than one that uses the density alone, because the fit of its
# potential is more sensitive to the spacing.

@pytest.mark.parametrize("code", sorted(EXPECTED_ROWS))
def test_default_spacing_follows_the_functional(tmp_path, monkeypatch,
                                                code):
    _stage_data_directory(tmp_path, monkeypatch)
    rc_defaults = makeinputrc.parameters_and_defaults()
    settings = makeinput.ScriptSettings.from_options({"xccode": code})
    if code in GRADIENT_CODES:
        assert settings.xc_spacing_samp == 0.9
        assert settings.xc_spacing_samp == \
            rc_defaults["xc_spacing_samp_gradient"]
    else:
        assert settings.xc_spacing_samp == 0.8
        assert settings.xc_spacing_samp == rc_defaults["xc_spacing_samp"]
    # Nothing else of the mesh depends on the functional.
    assert settings.xc_in_samp == rc_defaults["xc_in_samp"]
    assert settings.xc_out_samp == rc_defaults["xc_out_samp"]
    assert settings.num_samp_vectors == rc_defaults["num_samp_vectors"]


@pytest.mark.parametrize("code", [100, 200])
def test_spacing_given_by_the_user_is_used_for_either_kind(
        tmp_path, monkeypatch, code):
    _stage_data_directory(tmp_path, monkeypatch)
    settings = makeinput.ScriptSettings.from_options(
        {"xccode": code, "samp": [0.1, 3.5, 0.7]})
    assert settings.xc_in_samp == 0.1
    assert settings.xc_out_samp == 3.5
    assert settings.xc_spacing_samp == 0.7


def test_rc_file_without_the_gradient_spacing_gets_the_fall_back(
        tmp_path, monkeypatch):
    """A makeinputrc.py written before the entry existed still works,
    and a functional of the gradient still gets the finer spacing."""
    _stage_data_directory(tmp_path, monkeypatch)
    older_rc = makeinputrc.parameters_and_defaults()
    del older_rc["xc_spacing_samp_gradient"]
    monkeypatch.setattr(makeinput.ScriptSettings, "_load_rc",
                        staticmethod(lambda: older_rc))
    settings = makeinput.ScriptSettings.from_options({"xccode": 200})
    assert settings.xc_spacing_samp == 0.9


def test_there_is_no_rel_option():
    """A relativistic calculation is chosen by its code.  There is no
    separate option for it, on the command line or through the callable
    interface."""
    with pytest.raises(MakeinputError, match="unknown makeinput option"):
        makeinput.ScriptSettings.from_options({"rel": True})
    with pytest.raises(SystemExit):
        makeinput.ScriptSettings.from_command_line(["-rel"])


# ---------------------------------------------------------------------------
# The codes written down in reference_runs
# ---------------------------------------------------------------------------

def test_functional_map_of_reference_runs_agrees():
    """reference_runs holds its own map from functional names to
    codes.  Each entry must be the table's row of that name that is
    not spin polarized and not relativistic."""
    functional_map = reference_runs._FUNCTIONAL_TO_XCCODE
    assert functional_map
    for name, code in functional_map.items():
        assert EXPECTED_ROWS[code][:3] == (name, 1, 0)


# ---------------------------------------------------------------------------
# imago.xc_code_spin
# ---------------------------------------------------------------------------

def _stage_run(tmp_path, monkeypatch, xc_code_text, data_lines=None):
    """Make a run directory holding an imago.dat with the given XC_CODE
    and point $IMAGO_DATA at a table (the source table by default)."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    (run_dir / "imago.dat").write_text(
        "TITLE\nXC_CODE\n" + xc_code_text + "\nEND\n")
    data_dir = tmp_path / "share"
    data_dir.mkdir()
    if data_lines is None:
        (data_dir / "xc_code.dat").write_text(_source_table_text())
    else:
        _write_table(data_dir, data_lines)
    monkeypatch.setenv("IMAGO_DATA", str(data_dir))
    return str(run_dir)


@pytest.mark.parametrize("code, spin", [
    (code, row[1]) for code, row in sorted(EXPECTED_ROWS.items())
])
def test_xc_code_spin_for_every_code(tmp_path, monkeypatch, code, spin):
    run_dir = _stage_run(tmp_path, monkeypatch, str(code))
    assert imago.xc_code_spin(run_dir, run_dir, imago.FileNames()) == spin


def test_xc_code_spin_matches_the_code_column_only(tmp_path, monkeypatch):
    """A row whose NAME contains the digits of the wanted code, placed
    ahead of the right row, must not be taken for it.  (A search for the
    code text anywhere in the line would return spin 2 here.)"""
    run_dir = _stage_run(tmp_path, monkeypatch, "100", data_lines=[
        "decoy100  150  2  0  0",
        "real      100  1  0  0",
    ])
    assert imago.xc_code_spin(run_dir, run_dir, imago.FileNames()) == 1


def test_xc_code_spin_unknown_code_stops(tmp_path, monkeypatch):
    run_dir = _stage_run(tmp_path, monkeypatch, "999")
    with pytest.raises(SystemExit) as stop:
        imago.xc_code_spin(run_dir, run_dir, imago.FileNames())
    assert "999" in str(stop.value)
    assert "xc_code.dat" in str(stop.value)


@pytest.mark.parametrize("code", RETIRED_CODES)
def test_retired_codes_are_refused_by_imago(tmp_path, monkeypatch, code):
    """A deck that still names a retired code is stopped before the
    engine is started, with a message that names the code and the
    table."""
    run_dir = _stage_run(tmp_path, monkeypatch, str(code))
    with pytest.raises(SystemExit) as stop:
        imago.xc_code_spin(run_dir, run_dir, imago.FileNames())
    assert str(code) in str(stop.value)
    assert "xc_code.dat" in str(stop.value)
