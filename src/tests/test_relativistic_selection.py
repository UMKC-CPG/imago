"""test_relativistic_selection.py -- Tests of how a scalar-relativistic
calculation is selected (DESIGN 16.8; PSEUDOCODE 42.9).

The Fortran program decides whether to apply the scalar-relativistic
corrections from the exchange-correlation code alone: the table
``xc_code.dat`` has a ``Rel`` column, and each non-relativistic
functional has a partner row with ``Rel = 1``.  Three pieces of
Python touch that table, and each is pinned here:

* ``makeinput.relativistic_partner_code`` -- what ``makeinput.py
  -rel`` uses to replace a code with its relativistic partner.  The
  partner is the row with the same ``Family`` word, the same spin
  and the same gradient flag, and ``Rel = 1``.
* ``imago.xc_code_spin`` -- reads the spin count of a code.  It must
  match the code against the code column exactly, not against any
  text in the row.
* The table itself (``src/data/xc_code.dat``) -- every functional in
  it must have exactly one relativistic partner, or ``-rel`` would
  stop for a functional that the table appears to support.

The tests read the table from the SOURCE tree, beside this file, so
that they test the table that will be installed and not whatever an
earlier installation left in ``$IMAGO_DATA``.

conftest.py's ``SCRIPTS_DIR`` insertion lets us import ``makeinput``
and ``imago`` directly.
"""

import os

import pytest

import imago
import makeinput
from makeinput import MakeinputError, relativistic_partner_code


# The table of exchange-correlation codes in the source tree.
SOURCE_TABLE = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "..", "data", "xc_code.dat"))

# Every (code, relativistic partner) pair the table is meant to hold.
#   Written out here by hand, independently of the table, so that an
#   accidental edit of a Family word is caught.
EXPECTED_PARTNERS = {
    100: 300,   # Wigner
    101: 301,   # Ceperley-Alder, not spin polarized
    102: 302,   # Hedin-Lundqvist
    150: 350,   # Ceperley-Alder, spin polarized
    151: 351,   # von Barth-Hedin
    152: 352,   # the older von Barth-Hedin
    200: 400,   # PBE
}


def _write_table(tmp_path, data_lines):
    """Write a small table of codes with the real file's two leading
    lines (column header, then the count of rows) and return its path."""
    table_path = tmp_path / "xc_code.dat"
    header = "Functional  XC_Code  Spin  Rel  GGA  Family\n"
    table_path.write_text(
        header + f"{len(data_lines)}\n" + "\n".join(data_lines) + "\n")
    return str(table_path)


# ---------------------------------------------------------------------------
# relativistic_partner_code on the real table
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("code, partner", sorted(EXPECTED_PARTNERS.items()))
def test_each_functional_has_its_relativistic_partner(code, partner):
    """Every non-relativistic code maps to the expected relativistic one."""
    assert relativistic_partner_code(code, SOURCE_TABLE) == partner


@pytest.mark.parametrize("code", sorted(EXPECTED_PARTNERS.values()))
def test_relativistic_code_is_returned_unchanged(code):
    """Asking for the partner of an already relativistic code is not an
    error and changes nothing, so -rel may be combined with such a code."""
    assert relativistic_partner_code(code, SOURCE_TABLE) == code


def test_result_is_an_integer_built_here():
    """The value returned is an int, not text carried through from the
    file (ARCHITECTURE 13: validate by rebuilding)."""
    assert type(relativistic_partner_code(100, SOURCE_TABLE)) is int


def test_table_count_line_matches_its_rows():
    """The second line of the table is the number of data rows.  The
    Fortran program reads exactly that many rows, so a wrong count would
    hide rows from it."""
    with open(SOURCE_TABLE, "r") as table_fh:
        lines = [line for line in table_fh.read().splitlines() if line.strip()]
    assert int(lines[1].split()[0]) == len(lines) - 2


def test_family_words_contain_no_digit():
    """A family word with a digit in it could be mistaken for a code by a
    careless reader of the table; the table promises there is none."""
    with open(SOURCE_TABLE, "r") as table_fh:
        data_lines = table_fh.read().splitlines()[2:]
    for line in data_lines:
        family = line.split()[5]
        assert not any(character.isdigit() for character in family), line


# ---------------------------------------------------------------------------
# relativistic_partner_code: the ways it must stop
# ---------------------------------------------------------------------------

def test_unknown_code_raises():
    with pytest.raises(MakeinputError, match="is not in"):
        relativistic_partner_code(999, SOURCE_TABLE)


def test_missing_table_raises(tmp_path):
    with pytest.raises(MakeinputError, match="Cannot read"):
        relativistic_partner_code(100, str(tmp_path / "absent.dat"))


def test_functional_without_relativistic_form_raises(tmp_path):
    table_path = _write_table(tmp_path, [
        "Lonely(LDA)   100  1  0  0  lonely",
        "Other(rel)    300  1  1  0  other",
    ])
    with pytest.raises(MakeinputError, match="no relativistic form"):
        relativistic_partner_code(100, table_path)


def test_ambiguous_table_raises(tmp_path):
    table_path = _write_table(tmp_path, [
        "Twin(LDA)     100  1  0  0  twin",
        "Twin(rel-a)   300  1  1  0  twin",
        "Twin(rel-b)   301  1  1  0  twin",
    ])
    with pytest.raises(MakeinputError, match="ambiguous"):
        relativistic_partner_code(100, table_path)


def test_partner_must_share_spin_and_gradient_flag(tmp_path):
    """The same family word on a row of different spin, or of different
    gradient flag, is not the partner."""
    table_path = _write_table(tmp_path, [
        "Same(LDA)        100  1  0  0  same",
        "Same(LSDA,rel)   350  2  1  0  same",
        "Same(GGA,rel)    400  1  1  1  same",
        "Same(rel)        300  1  1  0  same",
    ])
    assert relativistic_partner_code(100, table_path) == 300


# ---------------------------------------------------------------------------
# makeinput -rel end to end through the option handling
# ---------------------------------------------------------------------------

def test_rel_option_replaces_the_code(tmp_path, monkeypatch):
    """-rel together with -xccode, in either order, ends with the
    relativistic partner as the code and the iteration limit at 150."""
    data_dir = tmp_path / "share"
    data_dir.mkdir()
    with open(SOURCE_TABLE, "r") as source_fh:
        (data_dir / "xc_code.dat").write_text(source_fh.read())
    monkeypatch.setenv("IMAGO_DATA", str(data_dir))

    for argv in (["-xccode", "101", "-rel"], ["-rel", "-xccode", "101"]):
        settings = makeinput.ScriptSettings.from_command_line(argv)
        assert settings.xc_code == 301
        assert settings.rel == 1
        assert settings.num_iter_main == 150


def test_rel_option_without_imago_data_raises(monkeypatch):
    monkeypatch.delenv("IMAGO_DATA", raising=False)
    with pytest.raises(MakeinputError, match="IMAGO_DATA"):
        makeinput.ScriptSettings.from_command_line(["-rel"])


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
        with open(SOURCE_TABLE, "r") as source_fh:
            (data_dir / "xc_code.dat").write_text(source_fh.read())
    else:
        _write_table(data_dir, data_lines)
    monkeypatch.setenv("IMAGO_DATA", str(data_dir))
    return str(run_dir)


@pytest.mark.parametrize("code, spin", [
    (100, 1), (101, 1), (102, 1), (150, 2), (151, 2), (152, 2), (200, 1),
    (300, 1), (301, 1), (302, 1), (350, 2), (351, 2), (352, 2), (400, 1),
])
def test_xc_code_spin_for_every_code(tmp_path, monkeypatch, code, spin):
    run_dir = _stage_run(tmp_path, monkeypatch, str(code))
    assert imago.xc_code_spin(run_dir, run_dir, imago.FileNames()) == spin


def test_xc_code_spin_matches_the_code_column_only(tmp_path, monkeypatch):
    """A row whose NAME contains the digits of the wanted code, placed
    ahead of the right row, must not be taken for it.  (A search for the
    code text anywhere in the line would return spin 2 here.)"""
    run_dir = _stage_run(tmp_path, monkeypatch, "100", data_lines=[
        "Decoy100(LSDA)  150  2  0  0  decoy",
        "Real(LDA)       100  1  0  0  real",
    ])
    assert imago.xc_code_spin(run_dir, run_dir, imago.FileNames()) == 1


def test_xc_code_spin_unknown_code_stops(tmp_path, monkeypatch):
    run_dir = _stage_run(tmp_path, monkeypatch, "999")
    with pytest.raises(SystemExit) as stop:
        imago.xc_code_spin(run_dir, run_dir, imago.FileNames())
    assert "999" in str(stop.value)
    assert "xc_code.dat" in str(stop.value)
