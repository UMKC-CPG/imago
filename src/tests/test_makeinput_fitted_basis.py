## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""test_makeinput_fitted_basis.py -- Unit tests for makeinput.py's
basis step when the basis database is a fitted one (DESIGN 20,
PSEUDOCODE 46).

The option ``-basisdb`` names a basis database, and there are two
kinds.  A *contraction* database holds inputs to the ``contract``
program (``si/contract1_si``); a *fitted* database holds finished
basis files that ``interFit.py`` wrote (``si/si.wf``).  makeinput
recognizes the kind from the contents and, for a fitted database,
copies the files instead of running ``contract``.

makeinput has no end-to-end test harness (a full run needs a real
structure, the databases and the Imago binaries), so these tests
call the four functions that carry the new behaviour directly:

* ``_classify_basis_db``   -- which kind of database is this?
* ``_copy_fitted_basis``   -- the basis step for a fitted database
* ``_record_fitted_basis`` -- the fit records kept in ``inputs/``
* ``_prepare_basis``       -- the choice between the two routes

Each test builds a small database in a temporary directory.  The
"basis files" in it are short texts, not real basis sets: these
functions only locate and copy files, and never read inside them.
The numbers in the test names are those of DESIGN 20.9.
"""

import os
from types import SimpleNamespace

import pytest

import makeinput
from makeinput import MakeinputError, ScriptSettings
from element_data import ElementData


# Temp-file unit tests -- no Fortran binaries, no full makeinput run.
pytestmark = pytest.mark.unit


# ==============================================================
#  Fixtures and helpers
# ==============================================================

@pytest.fixture(scope="module")
def structure_stand_in(imago_data_dir):
    """An object with the one attribute of StructureControl that the
    basis step reads: ``element_data``, the real table of elements
    read from $IMAGO_DATA/elements.dat."""
    table = ElementData()
    table.init_element_data()
    return SimpleNamespace(element_data=table)


def _settings_for(database, elements, species_counts=None):
    """Return a settings object carrying only what the basis step
    reads, for a structure made of the given elements.

    ``__init__`` (and its resource-file load) is bypassed, as in
    test_makeinput_build_api.py, and the attributes are set by hand
    to the values a bare run would have: no substitutions, no plots,
    the core kept, no XANES atoms.

    The per-element lists are indexed from one, as makeinput's are,
    so each carries an unused entry at zero.
    """
    if species_counts is None:
        species_counts = [1] * len(elements)
    settings = ScriptSettings.__new__(ScriptSettings)
    settings.atomic_bdb = str(database)
    settings.num_elements = len(elements)
    settings.element_list = [None] + list(elements)
    settings.num_species = [None] + list(species_counts)
    settings.basis_sub_out = []
    settings.do_basis_vis = 0
    settings.no_core = 0
    settings.xanes_atoms = []
    settings.fitted_basis_db = ""
    settings.fit_records = []
    return settings


def _add_fitted_element(database, name, with_nocore=True,
                        with_record=True, fit_passed="true"):
    """Create the fitter's files for one element in a fitted
    database.  Each file's text says which file it is, so a test can
    tell from a copy's contents where it came from.  ``fit_passed``
    is the text written for the record's ``[fit] passed`` value, or
    None to leave the ``[fit]`` table out of the record."""
    element_dir = database / name
    element_dir.mkdir(parents=True, exist_ok=True)
    (element_dir / f"{name}.wf").write_text(f"with-core basis of {name}\n")
    if with_nocore:
        (element_dir / f"{name}_nocore.wf").write_text(
            f"no-core basis of {name}\n")
    if with_record:
        record_text = f'element = "{name}"\n'
        if fit_passed is not None:
            record_text += f"\n[fit]\npassed = {fit_passed}\n"
        (element_dir / f"{name}.fit.toml").write_text(record_text)


def _add_contraction_element(database, name):
    """Create the mark of a contraction database for one element: the
    input to the contract program."""
    element_dir = database / name
    element_dir.mkdir(parents=True, exist_ok=True)
    (element_dir / f"contract1_{name}").write_text("contract input\n")


@pytest.fixture
def run_dir(tmp_path, monkeypatch):
    """A makeinput working directory: the current directory, with the
    ``.inputTemp/`` directory that ``setup_environment`` would have
    made before the basis step runs."""
    work = tmp_path / "run"
    work.mkdir()
    (work / makeinput.INPUT_TEMP).mkdir()
    monkeypatch.chdir(work)
    return work


# ==============================================================
#  1. A fitted database is used as it is; contract is not run
# ==============================================================

def test_1_fitted_database_is_copied_and_contract_not_run(
        tmp_path, run_dir, structure_stand_in, monkeypatch):
    """With a fitted database for both elements, the name tables
    point at copies in .inputTemp/ that equal the database's files
    byte for byte, and the contraction route is never entered."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    _add_fitted_element(database, "o")
    # Silicon has two species here: both must use the one file.
    settings = _settings_for(database, ["si", "o"], species_counts=[2, 1])

    def contract_must_not_run(*unused_args):
        raise AssertionError("the contraction route was entered")
    monkeypatch.setattr(makeinput, "_contract_basis",
                        contract_must_not_run)

    makeinput._prepare_basis(settings, structure_stand_in)

    assert settings.basis_files == [
        None, [None, "fitted_si.wf", "fitted_si.wf"],
        [None, "fitted_o.wf"]]
    assert settings.basis_files_nc == [
        None, [None, "fitted_nocore_si.wf", "fitted_nocore_si.wf"],
        [None, "fitted_nocore_o.wf"]]
    for name in ("si", "o"):
        copied = run_dir / makeinput.INPUT_TEMP / f"fitted_{name}.wf"
        original = database / name / f"{name}.wf"
        assert copied.read_bytes() == original.read_bytes()
    assert settings.fitted_basis_db == str(database)


# ==============================================================
#  2. Some elements fitted and some not: refused
# ==============================================================

def test_2_incomplete_fitted_database_is_refused(
        tmp_path, run_dir, structure_stand_in):
    """Silicon has a fitted basis and oxygen has none.  makeinput
    stops, naming both groups, and copies nothing."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    settings = _settings_for(database, ["si", "o"])

    with pytest.raises(MakeinputError) as refusal:
        makeinput._prepare_basis(settings, structure_stand_in)

    message = str(refusal.value)
    assert "fitted basis for si" in message
    assert "none for o" in message
    assert os.listdir(run_dir / makeinput.INPUT_TEMP) == []


def test_2_missing_elements_are_not_drawn_from_a_contraction_input(
        tmp_path, run_dir, structure_stand_in):
    """The same refusal when the element without a fitted basis does
    have a contraction input: the two kinds are never mixed in one
    calculation."""
    database = tmp_path / "mixed_db"
    _add_fitted_element(database, "si")
    _add_contraction_element(database, "o")
    settings = _settings_for(database, ["si", "o"])

    with pytest.raises(MakeinputError):
        makeinput._prepare_basis(settings, structure_stand_in)


# ==============================================================
#  3. A contraction database goes to the contraction route
# ==============================================================

def test_3_contraction_database_goes_to_contract(
        tmp_path, run_dir, structure_stand_in, monkeypatch):
    """No element has a fitted basis, so the database is treated as
    a contraction database and ``_contract_basis`` is called."""
    database = tmp_path / "contraction_db"
    _add_contraction_element(database, "si")
    settings = _settings_for(database, ["si"])

    assert makeinput._classify_basis_db(
        settings, structure_stand_in) == (str(database), False)

    calls = []
    monkeypatch.setattr(makeinput, "_contract_basis",
                        lambda settings, sc: calls.append("contract"))
    makeinput._prepare_basis(settings, structure_stand_in)
    assert calls == ["contract"]
    assert settings.fitted_basis_db == ""


# ==============================================================
#  4. Both kinds in one element directory: refused
# ==============================================================

def test_4_element_directory_with_both_kinds_is_refused(
        tmp_path, run_dir, structure_stand_in):
    """A directory that holds a fitted basis and a contraction input
    cannot say which basis was meant."""
    database = tmp_path / "both_db"
    _add_fitted_element(database, "si")
    _add_contraction_element(database, "si")
    settings = _settings_for(database, ["si"])

    with pytest.raises(MakeinputError) as refusal:
        makeinput._classify_basis_db(settings, structure_stand_in)
    assert "holds both" in str(refusal.value)


# ==============================================================
#  5. Options of the contract program are refused
# ==============================================================

def test_5_subbasis_is_refused(tmp_path, run_dir, structure_stand_in):
    """-subbasis picks among contraction inputs; a fitted database
    has one basis per element."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    settings = _settings_for(database, ["si"])
    settings.basis_sub_out = ["si"]

    with pytest.raises(MakeinputError) as refusal:
        makeinput._prepare_basis(settings, structure_stand_in)
    assert "-subbasis" in str(refusal.value)


def test_5_basisvis_is_refused(tmp_path, run_dir, structure_stand_in):
    """-basisVis asks the contract program for plots, and it is not
    run with a fitted database."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    settings = _settings_for(database, ["si"])
    settings.do_basis_vis = 1

    with pytest.raises(MakeinputError) as refusal:
        makeinput._prepare_basis(settings, structure_stand_in)
    assert "-basisVis" in str(refusal.value)


# ==============================================================
#  6. The no-core file
# ==============================================================

def test_6_nocore_option_stores_the_nocore_file_under_the_ordinary_name(
        tmp_path, run_dir, structure_stand_in):
    """Under -nocore the ordinary name holds the no-core basis, as
    the contraction route arranges it."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    settings = _settings_for(database, ["si"])
    settings.no_core = 1

    makeinput._prepare_basis(settings, structure_stand_in)

    ordinary = run_dir / makeinput.INPUT_TEMP / "fitted_si.wf"
    assert ordinary.read_text() == "no-core basis of si\n"


def test_6_missing_nocore_file_is_accepted_when_not_needed(
        tmp_path, run_dir, structure_stand_in):
    """Without -nocore and with no core excited, the no-core file
    need not exist."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si", with_nocore=False)
    settings = _settings_for(database, ["si"])

    makeinput._prepare_basis(settings, structure_stand_in)

    temp_dir = run_dir / makeinput.INPUT_TEMP
    assert (temp_dir / "fitted_si.wf").is_file()
    assert not (temp_dir / "fitted_nocore_si.wf").exists()


def test_6_missing_nocore_file_is_refused_for_an_excited_core(
        tmp_path, run_dir, structure_stand_in):
    """A XANES calculation needs the no-core basis of every element,
    so a missing one stops makeinput and names the file."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si", with_nocore=False)
    settings = _settings_for(database, ["si"])
    settings.xanes_atoms = [1]

    with pytest.raises(MakeinputError) as refusal:
        makeinput._prepare_basis(settings, structure_stand_in)
    assert "si_nocore.wf" in str(refusal.value)


def test_6_excited_core_gets_both_copies(
        tmp_path, run_dir, structure_stand_in):
    """With a core excited and the core kept elsewhere, both the
    with-core and the no-core copies are made, each from its own
    file."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    settings = _settings_for(database, ["si"])
    settings.xanes_atoms = [1]

    makeinput._prepare_basis(settings, structure_stand_in)

    temp_dir = run_dir / makeinput.INPUT_TEMP
    assert (temp_dir / "fitted_si.wf").read_text() == (
        "with-core basis of si\n")
    assert (temp_dir / "fitted_nocore_si.wf").read_text() == (
        "no-core basis of si\n")


# ==============================================================
#  7. The fit records
# ==============================================================

def test_7_fit_records_are_kept_in_inputs(
        tmp_path, run_dir, structure_stand_in):
    """The record of each element's fit lands in
    inputs/basis_record/ under the name the fitter gave it."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    _add_fitted_element(database, "o")
    settings = _settings_for(database, ["si", "o"])
    makeinput._prepare_basis(settings, structure_stand_in)

    os.makedirs(makeinput.INPUTS_DIR)
    makeinput._record_fitted_basis(settings)

    record_dir = run_dir / makeinput.INPUTS_DIR / "basis_record"
    assert sorted(os.listdir(record_dir)) == ["o.fit.toml", "si.fit.toml"]
    assert (record_dir / "si.fit.toml").read_bytes() == (
        database / "si" / "si.fit.toml").read_bytes()


def test_7_missing_fit_record_is_refused(
        tmp_path, run_dir, structure_stand_in):
    """A basis with no record of its fit is not one a calculation
    can state the pedigree of."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si", with_record=False)
    settings = _settings_for(database, ["si"])

    with pytest.raises(MakeinputError) as refusal:
        makeinput._prepare_basis(settings, structure_stand_in)
    assert "si.fit.toml" in str(refusal.value)


def test_7_passed_fit_is_used_without_a_warning(
        tmp_path, run_dir, structure_stand_in, capsys):
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    settings = _settings_for(database, ["si"])
    makeinput._prepare_basis(settings, structure_stand_in)
    assert "WARNING" not in capsys.readouterr().out


@pytest.mark.parametrize("fit_passed", ["false", '"true"', "1", None])
def test_7_failed_fit_is_used_with_a_warning(
        tmp_path, run_dir, structure_stand_in, capsys, fit_passed):
    """A fit that did not meet its tolerance is still copied and the
    calculation still prepared, but a warning names the element and
    the record (PSEUDOCODE 48.5).  Only the TOML value ``true``
    counts as passed: the text "true", the number 1 and a record
    with no ``[fit]`` table at all are each warned about."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si", fit_passed=fit_passed)
    _add_fitted_element(database, "o")
    settings = _settings_for(database, ["si", "o"])

    makeinput._prepare_basis(settings, structure_stand_in)

    printed = capsys.readouterr().out
    warnings = [line for line in printed.splitlines()
                if "WARNING" in line]
    # One warning, for silicon; oxygen's fit passed.
    assert len(warnings) == 1
    assert "the fit of si did not pass" in warnings[0]
    assert str(database / "si" / "si.fit.toml") in warnings[0]
    # The basis is used as it is.
    copied = run_dir / makeinput.INPUT_TEMP / "fitted_si.wf"
    assert copied.read_bytes() == (
        database / "si" / "si.wf").read_bytes()


def test_7_unreadable_fit_record_is_refused(
        tmp_path, run_dir, structure_stand_in):
    """A record that is not valid TOML cannot say whether the fit
    passed, and that is refused rather than guessed at."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si", fit_passed="= = =")
    settings = _settings_for(database, ["si"])

    with pytest.raises(MakeinputError) as refusal:
        makeinput._prepare_basis(settings, structure_stand_in)
    assert "si.fit.toml" in str(refusal.value)
    assert "cannot be read" in str(refusal.value)


def test_7_contraction_database_records_nothing(tmp_path, run_dir):
    """With a contraction database the record step makes nothing."""
    settings = _settings_for(tmp_path / "unused", ["si"])
    os.makedirs(makeinput.INPUTS_DIR)

    makeinput._record_fitted_basis(settings)

    assert os.listdir(makeinput.INPUTS_DIR) == []


# ==============================================================
#  8. A stale copy is replaced
# ==============================================================

def test_8_stale_copy_in_input_temp_is_replaced(
        tmp_path, run_dir, structure_stand_in):
    """.inputTemp/ is not emptied between runs.  A copy left by an
    earlier run with another database must not survive."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    settings = _settings_for(database, ["si"])
    stale = run_dir / makeinput.INPUT_TEMP / "fitted_si.wf"
    stale.write_text("basis left by an earlier run\n")

    makeinput._prepare_basis(settings, structure_stand_in)

    assert stale.read_text() == "with-core basis of si\n"


# ==============================================================
#  9. A relative path to the database
# ==============================================================

def test_9_relative_database_path_is_made_absolute(
        run_dir, structure_stand_in):
    """A database given relative to the directory makeinput was
    started in is found, and the settings afterward hold its
    absolute path (the contraction route changes directory before it
    reads the database)."""
    database = run_dir / "my_db"
    _add_fitted_element(database, "si")
    settings = _settings_for("my_db", ["si"])

    makeinput._prepare_basis(settings, structure_stand_in)

    assert settings.atomic_bdb == str(database)
    assert settings.fitted_basis_db == str(database)


# ==============================================================
#  10. An element name that is not in the table
# ==============================================================

@pytest.mark.parametrize("bad_name", ["../si", "si/../../etc", "xx", ""])
def test_10_unknown_element_name_is_refused(
        tmp_path, run_dir, structure_stand_in, bad_name):
    """The element name becomes part of a path, so a name that is
    not an element's symbol is refused before any path is built."""
    database = tmp_path / "fitted_db"
    _add_fitted_element(database, "si")
    settings = _settings_for(database, [bad_name])

    with pytest.raises(MakeinputError) as refusal:
        makeinput._prepare_basis(settings, structure_stand_in)
    assert "table of elements" in str(refusal.value)


def test_10_element_name_is_rebuilt_from_the_table(structure_stand_in):
    """The name used in paths is the table's own lower-case entry,
    whatever letter case the structure used."""
    assert makeinput._table_element_name(structure_stand_in, "Si") == "si"
