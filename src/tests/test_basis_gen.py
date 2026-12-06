## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for ``basis_gen.py``, the runner that tries fitted basis
sets on tagged reference systems (DESIGN 22; PSEUDOCODE 48.6 to
48.13).

No engine is run here.  The plan, the manifests, the structures, the
basis databases and the run directories are all small made-up files,
so that each step of the runner is tested on its own: reading a
plan, choosing systems, changing a volume, checking the databases,
building kaleidoscope units, reading a run and writing the tables.

Two tests at the end use real files when they are present on the
machine (an engine output and a fitted database left by earlier
work under ``jobs/claude/``) and are skipped when they are not.
"""

import os
import tomllib

import pytest

import basis_gen
from basis_gen import BasisGenError

pytestmark = pytest.mark.unit


# ==============================================================
#  Made-up inputs
# ==============================================================

## A silicon skeleton with one atom, as makeinput reads it.
_SILICON_SKELETON = (
    "title\n"
    "Si crystal\n"
    "end\n"
    "cell\n"
    "   5.43070 5.43070 5.43070 90.000 90.000 90.000\n"
    "fract 1\n"
    "Si 0.0000000 0.00000000 0.00000000\n"
    "space 227_a\n"
    "supercell 1 1 1\n"
    "prim\n")

## A quartz-like skeleton with two elements and species numbers.
_SILICA_SKELETON = (
    "title\n"
    "silica\n"
    "end\n"
    "cell\n"
    "   4.9130 4.9130 5.4050 90.000 90.000 120.000\n"
    "fractional 3\n"
    "Si1 0.4697 0.0000 0.0000\n"
    "O1 0.4135 0.2669 0.1191\n"
    "O2 0.2669 0.4135 0.5476\n"
    "space 152_a\n"
    "supercell 1 1 1\n"
    "full\n")

_MANIFEST_HEAD = (
    "schema_version = 3\n\n"
    "[characterization]\n"
    "[[characterization.fingerprint]]\n"
    'method = "reduce"\n'
    "sub_spec = { level = 2, thick = 0.5, cutoff = 5.0, "
    "tolerance = 0.05 }\n\n"
    "[defaults]\n"
    'basis = "fb"\nfunctional = "wigner"\n'
    'kpoint_integration = "gaussian"\n'
    "kpoint_spec = { density = 60.0 }\n"
    "scf_threshold = 1e-06\n")


def _solid_text(reference_id, structure_file, role="calibration",
                cost_tier=1, tests_basis_of=("Si",),
                chemical_setting=("elemental",), tagged=True,
                extra=""):
    """One ``[[reference_solid]]`` of a manifest, as TOML text."""

    text = (
        "\n[[reference_solid]]\n"
        f'reference_id = "{reference_id}"\n'
        'system_type = "crystalline"\n'
        f'structure_path = "{structure_file}"\n' + extra)
    if tagged:
        symbols = ", ".join(f'"{item}"' for item in tests_basis_of)
        settings = ", ".join(f'"{item}"' for item in chemical_setting)
        text += (
            "\n[reference_solid.basis_development]\n"
            f'role = "{role}"\n'
            f"cost_tier = {cost_tier}\n"
            f"tests_basis_of = [{symbols}]\n"
            f"chemical_setting = [{settings}]\n")
    return text


def _add_fitted_element(database, element, passed="true"):
    """Create the fitter's files for one element in a database."""

    element_dir = database / element
    element_dir.mkdir(parents=True, exist_ok=True)
    (element_dir / f"{element}.wf").write_text(f"basis of {element}\n")
    if passed is not None:
        (element_dir / f"{element}.fit.toml").write_text(
            "[fit]\n"
            'date = "2026-12-05T16:44:04"\n'
            'fitter_version = "53004ec"\n'
            f"passed = {passed}\n")


@pytest.fixture
def campaign(tmp_path):
    """A directory holding a manifest of four systems, their
    structures, and two basis databases:

    * ``si_diamond``  calibration, tier 1, tests Si, elemental
    * ``silica``      calibration, tier 2, tests Si and O, oxide
    * ``si_big``      validation,  tier 3, tests Si, elemental
    * ``untagged``    no basis_development table at all

    The databases ``db_a`` and ``db_b`` each hold silicon and
    oxygen."""

    (tmp_path / "si.skl").write_text(_SILICON_SKELETON)
    (tmp_path / "silica.skl").write_text(_SILICA_SKELETON)
    (tmp_path / "manifest.toml").write_text(
        _MANIFEST_HEAD
        + _solid_text("si_diamond", "si.skl")
        + _solid_text("silica", "silica.skl", cost_tier=2,
                      tests_basis_of=("Si", "O"),
                      chemical_setting=("oxide",))
        + _solid_text("si_big", "si.skl", role="validation",
                      cost_tier=3)
        + _solid_text("untagged", "si.skl", tagged=False))
    for database_name in ("db_a", "db_b"):
        for element in ("si", "o"):
            _add_fitted_element(tmp_path / database_name, element)
    return tmp_path


_PLAN_TEXT = (
    "plan_version = 1\n"
    'name = "trial"\n'
    'manifests = ["manifest.toml"]\n\n'
    "[[basis]]\n"
    'name = "a"\n'
    'database = "db_a"\n\n'
    "[[basis]]\n"
    'name = "b"\n'
    'database = "db_b"\n')


def _write_plan(directory, text=_PLAN_TEXT, tail=""):
    path = directory / "plan.toml"
    path.write_text(text + tail)
    return str(path)


def _plan(directory, tail=""):
    return basis_gen.load_plan(_write_plan(directory, tail=tail))


# ==============================================================
#  Reading a plan (48.6)
# ==============================================================

def test_plan_is_read(campaign):
    plan = _plan(
        campaign,
        tail=("\n[select]\n"
              'role = "calibration"\n'
              "cost_tier = 1\n"
              'tests_basis_of = ["Si"]\n'
              'chemical_setting = ["elemental"]\n'
              "\n[run]\n"
              'time_limit = "0-00:30:00"\n'
              "volume_scales = [0.95, 1.0, 1.05]\n"))
    assert plan.name == "trial"
    assert plan.plan_dir == str(campaign)
    assert plan.manifests == [str(campaign / "manifest.toml")]
    assert plan.bases == [("a", str(campaign / "db_a")),
                          ("b", str(campaign / "db_b"))]
    assert plan.select == {
        "role": "calibration", "cost_tier": [1],
        "tests_basis_of": ["si"], "chemical_setting": ["elemental"]}
    assert plan.time_limit_seconds == 1800.0
    assert plan.volume_scales == [0.95, 1.0, 1.05]


def test_plan_defaults(campaign):
    plan = _plan(campaign)
    assert plan.select == {}
    assert plan.time_limit_seconds is None
    assert plan.volume_scales == [1.0]


@pytest.mark.parametrize("value, seconds", [
    ('"1-00:00:00"', 86400.0), ('"02:00:00"', 7200.0),
    ('"10:00"', 600.0), ('"45"', 45.0), ("45", 45.0)])
def test_plan_time_limit_forms(campaign, value, seconds):
    plan = _plan(campaign, tail=f"\n[run]\ntime_limit = {value}\n")
    assert plan.time_limit_seconds == seconds


## Each case: what to do to the good plan, and a word the refusal
##   must contain.
_BAD_PLANS = [
    (lambda text: text.replace("plan_version = 1", "plan_version = 2"),
     "plan_version"),
    (lambda text: text + '\nwalltime = "1:00:00"\n', "walltime"),
    (lambda text: text.replace('name = "trial"', 'name = "Trial 1"'),
     "slug"),
    (lambda text: text.replace(
        'manifests = ["manifest.toml"]', "manifests = []"),
     "manifests"),
    (lambda text: text.replace("manifest.toml", "absent.toml"),
     "does not exist"),
    (lambda text: text.replace('name = "b"', 'name = "a"'), "twice"),
    (lambda text: text.replace('name = "b"', 'name = "B!"'), "slug"),
    (lambda text: text.replace("db_b", "db_absent"),
     "not a directory"),
    (lambda text: text + 'fitter = "x"\n', "fitter"),
    (lambda text: text.split("[[basis]]")[0], "at least one"),
    (lambda text: text + '\n[select]\nrole = "testing"\n', "role"),
    (lambda text: text + "\n[select]\ncost_tier = 7\n", "cost_tier"),
    (lambda text: text + '\n[select]\ntests_basis_of = ["Xx"]\n',
     "not an element"),
    (lambda text: text + '\n[select]\nchemical_setting = ["wet"]\n',
     "chemical_setting"),
    (lambda text: text + '\n[select]\nlevel = 1\n', "level"),
    (lambda text: text + '\n[run]\ntime_limit = "soon"\n',
     "time_limit"),
    (lambda text: text + "\n[run]\nvolume_scales = [0.1]\n",
     "volume_scales"),
    (lambda text: text + "\n[run]\nvolume_scales = [1.0, 1.0]\n",
     "twice"),
    (lambda text: text + "\n[run]\nvolume_scales = []\n",
     "volume_scales"),
    (lambda text: text + "\n[run]\nretries = 2\n", "retries"),
]


@pytest.mark.parametrize(
    "change, word", _BAD_PLANS,
    ids=[word + str(index) for index, (_, word)
         in enumerate(_BAD_PLANS)])
def test_faulty_plan_is_refused(campaign, change, word):
    path = _write_plan(campaign, text=change(_PLAN_TEXT))
    with pytest.raises(BasisGenError, match=word):
        basis_gen.load_plan(path)


def test_plan_that_is_not_toml_is_refused(campaign):
    path = _write_plan(campaign, text="= = =\n")
    with pytest.raises(BasisGenError, match="not valid TOML"):
        basis_gen.load_plan(path)


# ==============================================================
#  Choosing the systems (48.7)
# ==============================================================

def _selected_ids(campaign, select_lines=""):
    tail = "\n[select]\n" + select_lines if select_lines else ""
    plan = _plan(campaign, tail=tail)
    return [solid.reference_id
            for solid, _ in basis_gen.select_systems(plan)]


def test_no_selection_takes_every_tagged_system(campaign):
    # In manifest order, and never the system with no tags.
    assert _selected_ids(campaign) == [
        "si_diamond", "silica", "si_big"]


@pytest.mark.parametrize("select_lines, expected", [
    ('role = "calibration"\n', ["si_diamond", "silica"]),
    ('role = "validation"\n', ["si_big"]),
    ("cost_tier = 2\n", ["silica"]),
    ("cost_tier = [1, 3]\n", ["si_diamond", "si_big"]),
    # Element symbols are compared without regard to case.
    ('tests_basis_of = ["o"]\n', ["silica"]),
    ('tests_basis_of = ["SI"]\n',
     ["si_diamond", "silica", "si_big"]),
    ('chemical_setting = ["oxide"]\n', ["silica"]),
    ('chemical_setting = ["oxide", "elemental"]\n',
     ["si_diamond", "silica", "si_big"]),
    # Conditions together must all be met.
    ('role = "calibration"\nchemical_setting = ["elemental"]\n',
     ["si_diamond"]),
    # Leaving out: one value in common is enough, case ignored.
    ('without_tests_basis_of = ["O"]\n', ["si_diamond", "si_big"]),
    ('without_tests_basis_of = ["o", "Fe"]\n',
     ["si_diamond", "si_big"]),
    ('without_chemical_setting = ["elemental"]\n', ["silica"]),
    ('without_chemical_setting = ["magnetic", "oxide"]\n',
     ["si_diamond", "si_big"]),
    # Leaving out wins over choosing: silica tests Si AND O.
    ('tests_basis_of = ["Si"]\nwithout_tests_basis_of = ["O"]\n',
     ["si_diamond", "si_big"]),
    ('chemical_setting = ["oxide", "elemental"]\n'
     'without_chemical_setting = ["oxide"]\ncost_tier = [1, 2]\n',
     ["si_diamond"]),
])
def test_selection(campaign, select_lines, expected):
    assert _selected_ids(campaign, select_lines) == expected


def test_selected_systems_carry_resolved_settings(campaign):
    plan = _plan(campaign)
    solid, manifest_dir = basis_gen.select_systems(plan)[0]
    assert manifest_dir == str(campaign)
    # From the manifest's [defaults], since the solid states none.
    assert solid.functional == "wigner"
    assert solid.kpoint_spec["density"] == 60.0


def test_empty_selection_is_refused(campaign):
    with pytest.raises(BasisGenError, match="selects no system"):
        _selected_ids(campaign, 'chemical_setting = ["nitride"]\n')
    # Leaving everything out is an empty selection too.
    with pytest.raises(BasisGenError, match="selects no system"):
        _selected_ids(campaign, 'without_tests_basis_of = ["Si"]\n')


@pytest.mark.parametrize("select_lines, word", [
    ('without_tests_basis_of = ["Xx"]\n', "not an element"),
    ('without_chemical_setting = ["wet"]\n',
     "without_chemical_setting"),
    ("without_tests_basis_of = []\n", "without_tests_basis_of"),
])
def test_faulty_leaving_out_is_refused(campaign, select_lines, word):
    with pytest.raises(BasisGenError, match=word):
        _selected_ids(campaign, select_lines)


def test_system_without_a_density_is_refused(campaign):
    text = (campaign / "manifest.toml").read_text().replace(
        "kpoint_spec = { density = 60.0 }",
        "kpoint_spec = { shift = [0.0, 0.0, 0.0] }")
    (campaign / "manifest.toml").write_text(text)
    with pytest.raises(BasisGenError, match="kpoint_spec.density"):
        _selected_ids(campaign)


def test_reference_id_in_two_manifests_is_refused(campaign):
    (campaign / "second.toml").write_text(
        _MANIFEST_HEAD + _solid_text("si_diamond", "si.skl"))
    path = _write_plan(campaign, text=_PLAN_TEXT.replace(
        '["manifest.toml"]', '["manifest.toml", "second.toml"]'))
    with pytest.raises(BasisGenError, match="selected twice"):
        basis_gen.select_systems(basis_gen.load_plan(path))


def test_broken_manifest_is_refused_by_name(campaign):
    (campaign / "manifest.toml").write_text("schema_version = 9\n")
    with pytest.raises(BasisGenError, match="manifest.toml"):
        _selected_ids(campaign)


# ==============================================================
#  Skeletons: the elements and a changed volume (48.7)
# ==============================================================

def test_skeleton_elements(campaign):
    assert basis_gen.skeleton_elements(
        str(campaign / "si.skl")) == ["si"]
    # Species numbers are removed, each element is listed once, in
    #   the order first seen; the keyword there is "fractional".
    assert basis_gen.skeleton_elements(
        str(campaign / "silica.skl")) == ["si", "o"]


def test_skeleton_keywords_are_read_as_the_skeleton_reader_does(
        tmp_path):
    """The reader of skeleton files takes any first word beginning
    with ``frac`` or ``cart``, and ``cell`` may be followed by
    ``fixed``."""

    path = tmp_path / "layer.skl"
    path.write_text(
        "title\n"
        "A layer of graphene\n"
        "with 15 Angstrom of vacuum\n"
        "end\n"
        "cell fixed\n"
        "   2.46100 2.46100 20.00000 90.000 90.000 120.000\n"
        "frac 2\n"
        "C 0.33333333 0.66666667 0.50000000\n"
        "C 0.66666667 0.33333333 0.50000000\n"
        "space 1_a\n"
        "supercell 1 1 1\n"
        "full\n")
    assert basis_gen.skeleton_elements(str(path)) == ["c"]

    scaled_path = tmp_path / "scaled.skl"
    basis_gen.scaled_skeleton(str(path), 8.0, str(scaled_path))
    scaled = scaled_path.read_text().splitlines()
    # Only the lattice line changed, and by the cube root of 8.
    assert scaled[:5] == path.read_text().splitlines()[:5]
    assert scaled[5].split() == [
        "4.92200000", "4.92200000", "40.00000000", "90.000",
        "90.000", "120.000"]

    # Cartesian coordinates are introduced by "cart".
    cartesian = tmp_path / "molecule.skl"
    cartesian.write_text(
        "title\nx\nend\ncell\n15 15 15 90 90 90\n"
        "cart 2\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7414\nspace 1_a\n"
        "supercell 1 1 1\nfull\n")
    assert basis_gen.skeleton_elements(str(cartesian)) == ["h"]


def test_lattice_given_as_vectors_is_refused_for_scaling(tmp_path):
    path = tmp_path / "vectors.skl"
    path.write_text(
        "title\nx\nend\ncellxyz\n5 0 0\n0 5 0\n0 0 5\n"
        "frac 1\nSi 0 0 0\nspace 1_a\nsupercell 1 1 1\nfull\n")
    # Its elements can still be read ...
    assert basis_gen.skeleton_elements(str(path)) == ["si"]
    # ... but its volume cannot be changed.
    with pytest.raises(BasisGenError, match="cellxyz"):
        basis_gen.scaled_skeleton(
            str(path), 0.9, str(tmp_path / "out.skl"))


def test_skeleton_without_atoms_is_refused(tmp_path):
    path = tmp_path / "bad.skl"
    path.write_text("title\nx\nend\ncell\n1 1 1 90 90 90\n")
    # The refusal is the skeleton reader's own, with the file named.
    with pytest.raises(BasisGenError) as refusal:
        basis_gen.skeleton_elements(str(path))
    assert "bad.skl" in str(refusal.value)
    assert "skeleton reader could not read" in str(refusal.value)


def test_missing_skeleton_is_refused_by_name(tmp_path):
    with pytest.raises(BasisGenError, match="does not exist"):
        basis_gen.read_skeleton(str(tmp_path / "absent.skl"))


def test_reading_a_skeleton_leaves_no_files_behind(
        campaign, tmp_path, monkeypatch, capsys):
    """The reader's working files (sginput, sgoutput) and its
    printed line stay out of the directory and off the screen."""

    here = tmp_path / "here"
    here.mkdir()
    monkeypatch.chdir(here)
    structure = basis_gen.read_skeleton(str(campaign / "si.skl"))
    # The space group was applied: two atoms from the one listed.
    assert structure.num_atoms == 2
    assert os.listdir(here) == []
    assert os.getcwd() == str(here)
    assert capsys.readouterr().out == ""


def _cell_volume(lengths, angles_degrees):
    """The volume of a cell from its lengths and angles."""

    import math
    cos_a, cos_b, cos_g = (
        math.cos(math.radians(angle)) for angle in angles_degrees)
    return (lengths[0] * lengths[1] * lengths[2] * math.sqrt(
        1.0 - cos_a ** 2 - cos_b ** 2 - cos_g ** 2
        + 2.0 * cos_a * cos_b * cos_g))


@pytest.mark.parametrize("skeleton_name", ["si.skl", "silica.skl"])
@pytest.mark.parametrize("scale", [0.9, 1.05])
def test_scaled_skeleton(campaign, skeleton_name, scale):
    original_path = campaign / skeleton_name
    scaled_path = campaign / "out" / "scaled.skl"
    basis_gen.scaled_skeleton(
        str(original_path), scale, str(scaled_path))

    original = original_path.read_text().splitlines()
    scaled = scaled_path.read_text().splitlines()
    assert len(scaled) == len(original)
    cell_index = original.index("cell") + 1
    # Every line but the cell is exactly as it was.
    for line_index, line in enumerate(original):
        if line_index != cell_index:
            assert scaled[line_index] == line
    old_words = original[cell_index].split()
    new_words = scaled[cell_index].split()
    # The angles are the same text, not merely the same numbers.
    assert new_words[3:] == old_words[3:]
    old_volume = _cell_volume(
        [float(word) for word in old_words[:3]],
        [float(word) for word in old_words[3:]])
    new_volume = _cell_volume(
        [float(word) for word in new_words[:3]],
        [float(word) for word in new_words[3:]])
    assert new_volume == pytest.approx(scale * old_volume, rel=1e-7)
    # The shape is kept: every length changed by the same factor.
    ratios = [float(new) / float(old) for new, old
              in zip(new_words[:3], old_words[:3])]
    assert max(ratios) == pytest.approx(min(ratios), rel=1e-7)


def test_cell_that_is_not_six_numbers_is_refused(tmp_path):
    path = tmp_path / "vectors.skl"
    path.write_text("title\nx\nend\ncell\n1 0 0\n0 1 0\n0 0 1\n")
    with pytest.raises(BasisGenError, match="six numbers"):
        basis_gen.scaled_skeleton(
            str(path), 0.9, str(tmp_path / "out.skl"))


# ==============================================================
#  Checking the basis databases (48.7)
# ==============================================================

def _checked(campaign, allow_failed=False, select_lines=""):
    tail = "\n[select]\n" + select_lines if select_lines else ""
    plan = _plan(campaign, tail=tail)
    systems = basis_gen.select_systems(plan)
    skeletons = {
        solid.reference_id: os.path.join(
            manifest_dir, solid.structure_path)
        for solid, manifest_dir in systems}
    return basis_gen.check_databases(
        plan, systems, skeletons, allow_failed)


def test_complete_databases_pass(campaign):
    fit_info = _checked(campaign)
    assert set(fit_info) == {
        ("a", "si"), ("a", "o"), ("b", "si"), ("b", "o")}
    silicon = fit_info[("a", "si")]
    assert silicon.passed is True
    assert silicon.date == "2026-12-05T16:44:04"
    assert silicon.fitter_version == "53004ec"


def test_only_the_needed_elements_are_required(campaign):
    # With silicon systems alone, oxygen need not be in a database.
    import shutil
    shutil.rmtree(campaign / "db_b" / "o")
    fit_info = _checked(
        campaign, select_lines='chemical_setting = ["elemental"]\n')
    assert set(fit_info) == {("a", "si"), ("b", "si")}


def test_every_fault_is_reported_together(campaign):
    import shutil
    shutil.rmtree(campaign / "db_a" / "o")
    (campaign / "db_b" / "si" / "si.fit.toml").unlink()
    _add_fitted_element(campaign / "db_b", "o", passed="false")
    with pytest.raises(BasisGenError) as refusal:
        _checked(campaign)
    message = str(refusal.value)
    assert "no basis of o" in message
    assert "has no fit record" in message
    assert "the fit of o did not pass" in message
    assert "--allow-failed-fit" in message


def test_failed_fit_is_allowed_and_marked(campaign):
    _add_fitted_element(campaign / "db_b", "si", passed="false")
    fit_info = _checked(campaign, allow_failed=True)
    assert fit_info[("b", "si")].passed is False
    assert fit_info[("a", "si")].passed is True


def test_record_that_does_not_say_passed_counts_as_failed(campaign):
    (campaign / "db_a" / "si" / "si.fit.toml").write_text(
        'element = "si"\n')
    with pytest.raises(BasisGenError, match="did not pass"):
        _checked(campaign)


def test_tagged_element_must_be_in_the_structure(campaign):
    text = (campaign / "manifest.toml").read_text().replace(
        'tests_basis_of = ["Si", "O"]', 'tests_basis_of = ["Si", "N"]')
    (campaign / "manifest.toml").write_text(text)
    with pytest.raises(BasisGenError, match="basis of N"):
        _checked(campaign)


def test_element_name_never_becomes_a_path(tmp_path):
    with pytest.raises(BasisGenError, match="not an element"):
        basis_gen._table_element("../si", "somewhere")
    assert basis_gen._table_element("si", "somewhere") == "si"


# ==============================================================
#  Building the units (48.7)
# ==============================================================

def _built(campaign, tail=""):
    plan = _plan(campaign, tail=tail)
    systems = basis_gen.select_systems(plan)
    workspace = str(campaign / "work")
    units, facts, skeletons = basis_gen.build_units(
        plan, systems, workspace)
    return plan, units, facts, skeletons, workspace


def test_units_one_for_each_system_volume_and_basis(campaign):
    _, units, facts, skeletons, workspace = _built(
        campaign,
        tail="\n[run]\nvolume_scales = [0.95, 1.0]\n")
    # Two elemental systems at two volumes, the oxide at one; two
    #   bases each: (2 + 1 + 2) * 2 runs.
    assert [(unit.id,) + unit.calc for unit in units] == [
        ("si_diamond", "basis-a", "vol-0p950"),
        ("si_diamond", "basis-b", "vol-0p950"),
        ("si_diamond", "basis-a", "vol-1p000"),
        ("si_diamond", "basis-b", "vol-1p000"),
        ("silica", "basis-a", "vol-1p000"),
        ("silica", "basis-b", "vol-1p000"),
        ("si_big", "basis-a", "vol-0p950"),
        ("si_big", "basis-b", "vol-0p950"),
        ("si_big", "basis-a", "vol-1p000"),
        ("si_big", "basis-b", "vol-1p000")]
    assert len(facts) == len(units)
    assert skeletons["silica"] == str(campaign / "silica.skl")

    # The stated volume uses the structure file untouched; another
    #   volume uses a scaled copy in the workspace.
    assert units[2].structure == str(campaign / "si.skl")
    scaled = os.path.join(
        workspace, "structures", "si_diamond-vol-0p950.skl")
    assert units[0].structure == scaled
    assert os.path.isfile(scaled)
    assert facts[0].volume_scale == 0.95
    assert facts[1].basis_name == "b"


def test_unit_options_and_identity(campaign):
    plan, units, _, _, _ = _built(
        campaign, tail='\n[run]\ntime_limit = "10:00"\n')
    unit = units[0]
    assert unit.kind == "basis_development"
    assert unit.options == {
        # the manifest's settings, coded for the tools
        "scf_basis": "fb", "xccode": 100, "scfkpint": 0,
        "converg": 1e-06,
        # what the runner adds
        "kpd": 60.0, "basisdb": str(campaign / "db_a"),
        "no_fingerprint": True, "verboseness": "normal,detail",
        "time_limit": 600.0}
    # The identity: three input files and two scalars.  Neither the
    #   time limit nor the database's name is part of it.
    assert [key_file.path for key_file in unit.key_fields.files] == [
        "inputs/structure.dat", "inputs/kp-scf.dat",
        "inputs/imago.dat"]
    assert unit.key_fields.scalars == {
        "scf_basis": "fb", "verboseness": "normal,detail"}
    assert unit.record["basis"] == "a"
    assert unit.record["volume_scale"] == 1.0
    assert unit.record["imago_commit"]


def test_unit_has_no_time_limit_unless_the_plan_gives_one(campaign):
    _, units, _, _, _ = _built(campaign)
    assert "time_limit" not in units[0].options


def test_shared_structure_pool_is_in_the_curation_tree(
        monkeypatch, tmp_path):
    monkeypatch.setenv("IMAGO_DATA", str(tmp_path / "share"))
    assert basis_gen.shared_structure_pool() == str(
        tmp_path / "share" / "curation" / "structures")
    # It is the directory the producer of the potential database
    #   uses, so that one fetch serves both programs.
    from reference_structures import structure_cache_dir
    assert basis_gen.shared_structure_pool() == structure_cache_dir(
        str(tmp_path / "share" / "atomicPDB"))


def test_shared_structure_pool_needs_the_data_root(monkeypatch):
    monkeypatch.delenv("IMAGO_DATA", raising=False)
    with pytest.raises(BasisGenError, match="IMAGO_DATA is not set"):
        basis_gen.shared_structure_pool()


def test_fetched_structures_go_to_the_shared_pool(
        campaign, monkeypatch, tmp_path):
    """A structure named by a file is read where it lies and needs
    no pool; one named by a database number is materialized in the
    shared pool, never under the workspace."""

    asked = []

    def fake_materialize(solid, manifest_dir, pdb_root,
                         cache_dir=None):
        asked.append((solid.reference_id, cache_dir))
        return os.path.join(manifest_dir, "si.skl")

    monkeypatch.setattr(
        basis_gen, "materialize_structure", fake_materialize)
    plan = _plan(campaign)
    systems = basis_gen.select_systems(plan)

    # Every structure of the fixture is a file: no pool is asked
    #   for, so the data root may be absent.
    monkeypatch.delenv("IMAGO_DATA", raising=False)
    basis_gen.build_units(plan, systems, str(campaign / "work"))
    assert asked and all(pool is None for _, pool in asked)

    # The same systems declared by database number.
    import dataclasses
    fetched_systems = [
        (dataclasses.replace(solid, cod_id=2104737,
                             cod_revision="201401",
                             structure_path=None), manifest_dir)
        for solid, manifest_dir in systems]
    asked.clear()
    with pytest.raises(BasisGenError, match="IMAGO_DATA is not set"):
        basis_gen.build_units(
            plan, fetched_systems, str(campaign / "work"))
    monkeypatch.setenv("IMAGO_DATA", str(tmp_path / "share"))
    basis_gen.build_units(
        plan, fetched_systems, str(campaign / "work"))
    pool = str(tmp_path / "share" / "curation" / "structures")
    assert asked and all(used == pool for _, used in asked)


def test_units_are_accepted_by_kaleidoscope(campaign):
    # Every id and calc level must be a slug and every unit distinct;
    #   kaleidoscope's own check of a flight says so.
    from kaleidoscope import Flight
    from kaleidoscope.dispatch import validate_flight
    _, units, _, _, workspace = _built(
        campaign, tail="\n[run]\nvolume_scales = [0.95, 1.0, 1.05]\n")
    validate_flight(Flight(root=workspace, units=units))


def test_volume_tag():
    assert basis_gen.volume_tag(1.0) == "vol-1p000"
    assert basis_gen.volume_tag(0.95) == "vol-0p950"
    assert basis_gen.volume_tag(1.05) == "vol-1p050"


# ==============================================================
#  Reading the engine's output (48.9)
# ==============================================================

## The parts of a real engine output that the runner reads, line for
##   line as the engine wrote them (a silicon run of 2026-12-05),
##   with the unread middle removed.
_ENGINE_OUTPUT = """\
***************************************************
*************  Parse The Command Line  ************
Date is: 2026/12/05 Time is: 17:32:16.300

Date is: 2026/12/05 Time is: 17:32:16.301
*************  Parse The Command Line  ************
***************************************************

***************************************************
****************  Secular Equation  ***************
Date is: 2026/12/05 Time is: 17:32:18.046

 Overlap matrix conditioning (valence dimension      26)
   rcond is 1 for a perfectly conditioned basis and falls
   toward 1E-16 as the basis functions approach linear
   k-point         1-norm          rcond     rcond*norm
         1     6.2051E+00     6.3059E-04     3.9129E-03
         2     1.0697E+01     9.9083E-05     1.0599E-03
   worst k-point     2   rcond     9.9083E-05

Date is: 2026/12/05 Time is: 17:32:18.061
****************  Secular Equation  ***************
***************************************************

***************************************************
************  Populate Electron Levels  ***********
Date is: 2026/12/05 Time is: 17:32:18.061

***************************************************
****************  Secular Equation  ***************

 Overlap matrix conditioning (valence dimension      99)
   worst k-point     7   rcond     1.0000E-01

****************  Secular Equation  ***************
***************************************************

 Run timing: 1 rank, 1.9 s wall
 stage                                     calls   wall s % run serial % balance
 Parse The Command Line                        1      0.0   0.0        -       -
 Init. Lattice Vector Finding Structures       1      0.0   1.1        -       -
 Overlap Integrals                             1      0.1   1.3       67     1.0
 Kinetic Energy Integrals                      1      0.2   0.5       10     1.0
 Nuclear Potential Integrals                   1      0.3   4.1        2     1.0
 Electronic Potential Integrals                1      1.1  59.5        0     1.0
 Secular Equation                              4      0.0   2.3        -       -
 all stages                                           1.7  90.3
 run                                                  1.9 100.0

***************************************************
 Methods exercised by this run.  Please cite:
"""

## The warning the engine writes beneath the "worst k-point" line
##   when the overlap matrix is close to singular.
_ENGINE_WARNING = (
    " WARNING: the overlap matrix is close to singular. Worst rcond\n"
    "         2.0585E-13 at k-point     1 (warning limit"
    "   1.0000E-10).\n")


def _row():
    return basis_gen.RunRow(
        reference_id="si_diamond", basis="a", volume_scale=1.0,
        run_dir="/nowhere")


def test_engine_output_of_a_finished_run(tmp_path):
    path = tmp_path / "gs_scf-fb.out"
    path.write_text(_ENGINE_OUTPUT)
    row = _row()
    basis_gen.read_engine_output(str(path), row)

    # The FIRST conditioning report, not the later one.
    assert row.valence_dimension == 26
    assert row.worst_rcond == pytest.approx(9.9083e-05)
    assert row.worst_rcond_kpoint == 2
    assert row.rcond_warning is False
    assert row.stage_seconds == {
        "Parse The Command Line": 0.0,
        "Init. Lattice Vector Finding Structures": 0.0,
        "Overlap Integrals": 0.1,
        "Kinetic Energy Integrals": 0.2,
        "Nuclear Potential Integrals": 0.3,
        "Electronic Potential Integrals": 1.1,
        "Secular Equation": 0.0}
    assert row.integral_seconds == pytest.approx(1.7)
    # The run reached its end, so it has no "last stage".
    assert row.last_stage is None


def test_engine_output_cut_off_before_the_timing_table(tmp_path):
    cut = _ENGINE_OUTPUT.split("***************************************"
                               "************\n****************  "
                               "Secular Equation  ***************\n\n"
                               " Overlap matrix conditioning "
                               "(valence dimension      99)")[0]
    path = tmp_path / "fort.20"
    path.write_text(cut)
    row = _row()
    basis_gen.read_engine_output(str(path), row)
    # What was printed before the stop is still read ...
    assert row.worst_rcond == pytest.approx(9.9083e-05)
    # ... there are no times, and the last stage begun is named.
    assert row.stage_seconds == {}
    assert row.integral_seconds is None
    assert row.last_stage == "Populate Electron Levels"


def test_engine_output_stopped_in_an_early_stage(tmp_path):
    path = tmp_path / "fort.20"
    path.write_text("\n".join(_ENGINE_OUTPUT.splitlines()[:3]) + "\n")
    row = _row()
    basis_gen.read_engine_output(str(path), row)
    assert row.worst_rcond is None
    assert row.valence_dimension is None
    assert row.last_stage == "Parse The Command Line"


def test_engine_warning_is_noticed(tmp_path):
    worst_line = "   worst k-point     2   rcond     9.9083E-05\n"
    path = tmp_path / "out"
    path.write_text(_ENGINE_OUTPUT.replace(
        worst_line, worst_line + _ENGINE_WARNING, 1))
    row = _row()
    basis_gen.read_engine_output(str(path), row)
    assert row.rcond_warning is True


def test_warning_elsewhere_is_not_taken_for_this_one(tmp_path):
    # A warning of some other stage, after the stage's closing line
    #   of asterisks, is not about the overlap matrix.
    path = tmp_path / "out"
    path.write_text(_ENGINE_OUTPUT.replace(
        "************  Populate Electron Levels  ***********\n",
        "************  Populate Electron Levels  ***********\n"
        " WARNING: something else\n", 1))
    row = _row()
    basis_gen.read_engine_output(str(path), row)
    assert row.rcond_warning is False


# ==============================================================
#  Reading a run directory (48.9)
# ==============================================================

def _unit_and_facts(campaign):
    plan, units, facts, skeletons, workspace = _built(campaign)
    systems = basis_gen.select_systems(plan)
    fit_info = basis_gen.check_databases(
        plan, systems, skeletons, False)
    return units[0], facts[0], fit_info


def _make_run(tmp_path, status, with_output=True, in_scratch=False,
              extra="", runtime_text=""):
    """A made-up run directory with the given status."""

    run_dir = tmp_path / "run"
    (run_dir / "intermediate").mkdir(parents=True)
    result = (
        f'status = "{status}"\n'
        "scf_iterations = 5\n"
        "total_energy = -7.71348718\n"
        "runtime_seconds = 2.2\n" + extra + "\n[outputs]\n")
    if with_output and not in_scratch:
        (run_dir / "gs_scf-fb.out").write_text(_ENGINE_OUTPUT)
        result += f'out = "{run_dir}/gs_scf-fb.out"\n'
    if with_output and in_scratch:
        # Cut just after the banner that opens the stage following
        #   the first secular equation: the engine was stopped there.
        opening_banner = (
            "************  Populate Electron Levels  ***********\n")
        (run_dir / "intermediate" / "fort.20").write_text(
            _ENGINE_OUTPUT.split(opening_banner)[0] + opening_banner)
    (run_dir / "result.toml").write_text(result)
    (run_dir / "runtime").write_text(runtime_text)
    return str(run_dir)


def test_run_that_converged(campaign, tmp_path):
    unit, facts, fit_info = _unit_and_facts(campaign)
    run_dir = _make_run(tmp_path, "converged")
    row = basis_gen.read_run(run_dir, unit, facts, fit_info)
    assert row.outcome == "converged"
    assert (row.reference_id, row.basis, row.volume_scale) == (
        "si_diamond", "a", 1.0)
    assert row.total_energy == pytest.approx(-7.71348718)
    assert row.iterations == 5
    assert row.run_seconds == 2.2
    assert row.worst_rcond == pytest.approx(9.9083e-05)
    assert row.integral_seconds == pytest.approx(1.7)
    assert row.settings == {
        "basis": "fb", "functional": "wigner",
        "kpoint_integration": "gaussian", "kpoint_density": 60.0,
        "scf_threshold": 1e-06, "cell": "prim"}
    assert [fit.element for fit in row.fit] == ["si"]
    assert row.fit_passed is True


def test_run_that_did_not_converge(campaign, tmp_path):
    unit, facts, fit_info = _unit_and_facts(campaign)
    run_dir = _make_run(tmp_path, "not_converged")
    row = basis_gen.read_run(run_dir, unit, facts, fit_info)
    assert row.outcome == "not_converged"
    assert row.worst_rcond is not None


def test_run_that_timed_out_is_read_from_scratch(campaign, tmp_path):
    unit, facts, fit_info = _unit_and_facts(campaign)
    run_dir = _make_run(
        tmp_path, "timed_out", in_scratch=True,
        extra='message = "engine stopped at the time limit of 5 s"\n')
    row = basis_gen.read_run(run_dir, unit, facts, fit_info)
    assert row.outcome == "timed_out"
    # Read through the `intermediate` link: what the engine had
    #   printed, and the stage it was in.
    assert row.worst_rcond == pytest.approx(9.9083e-05)
    assert row.last_stage == "Populate Electron Levels"
    assert row.integral_seconds is None
    assert "time limit" in row.message


def test_run_that_stopped_gives_the_engines_words(campaign, tmp_path):
    unit, facts, fit_info = _unit_and_facts(campaign)
    engine_words = (
        "The overlap matrix at k-point 3 is not positive definite "
        "(leading minor of order 17 of 26). The basis is linearly "
        "dependent there.")
    run_dir = _make_run(
        tmp_path, "failed", with_output=False,
        extra='message = "fort.2 was not written"\n',
        runtime_text="some lines\n " + engine_words + "\nmore\n")
    row = basis_gen.read_run(run_dir, unit, facts, fit_info)
    assert row.outcome == "stopped"
    assert row.engine_message == engine_words
    assert row.worst_rcond is None


def test_stopped_run_without_engine_words_keeps_the_message(
        campaign, tmp_path):
    unit, facts, fit_info = _unit_and_facts(campaign)
    run_dir = _make_run(
        tmp_path, "failed", with_output=False,
        extra='message = "fort.2 was not written"\n')
    row = basis_gen.read_run(run_dir, unit, facts, fit_info)
    assert row.engine_message == "fort.2 was not written"


def test_unknown_status_is_stopped(campaign, tmp_path):
    unit, facts, fit_info = _unit_and_facts(campaign)
    run_dir = _make_run(tmp_path, "exploded", with_output=False)
    row = basis_gen.read_run(run_dir, unit, facts, fit_info)
    assert row.outcome == "stopped"


def test_directory_with_no_record_is_not_run(campaign, tmp_path):
    unit, facts, fit_info = _unit_and_facts(campaign)
    row = basis_gen.read_run(
        str(tmp_path / "absent"), unit, facts, fit_info)
    assert row.outcome == "not_run"
    assert row.total_energy is None


def test_missing_report_is_refused_only_for_a_finished_run():
    finished = _row()
    finished.outcome = "converged"
    with pytest.raises(BasisGenError, match="conditioning report"):
        basis_gen.refuse_if_report_missing([finished])
    # A run that stopped or timed out may honestly have none.
    for outcome in ("timed_out", "stopped", "not_run"):
        unfinished = _row()
        unfinished.outcome = outcome
        basis_gen.refuse_if_report_missing([unfinished])
    finished.worst_rcond = 1.0e-4
    basis_gen.refuse_if_report_missing([finished])


# ==============================================================
#  The result files (48.10)
# ==============================================================

def _rows():
    """Three rows: one finished, one timed out with a failed fit,
    one that stopped."""

    fit_good = basis_gen.FitFacts("si", True, "2026-12-05", "abc")
    fit_bad = basis_gen.FitFacts("si", False, None, None)
    finished = basis_gen.RunRow(
        reference_id="si_diamond", basis="a", volume_scale=1.0,
        run_dir="/work/wingbeats/si_diamond/basis-a/vol-1p000",
        settings={"basis": "fb", "kpoint_density": 60.0},
        fit=[fit_good], outcome="converged",
        total_energy=-7.71348718, iterations=5, run_seconds=2.2,
        valence_dimension=26, worst_rcond=9.9083e-05,
        worst_rcond_kpoint=2, rcond_warning=True,
        stage_seconds={"Overlap Integrals": 0.1,
                       "Init. Lattice Vector Finding Structures": 0.0},
        integral_seconds=1.2)
    timed_out = basis_gen.RunRow(
        reference_id="si_diamond", basis="b", volume_scale=0.95,
        run_dir="/work/b", settings={"basis": "fb"},
        fit=[fit_bad], fit_passed=False, outcome="timed_out",
        last_stage="Electronic Potential Integrals")
    stopped = basis_gen.RunRow(
        reference_id="silica", basis="a", volume_scale=1.0,
        run_dir="/work/c", outcome="stopped",
        engine_message='The overlap "matrix"\n is not positive')
    return [finished, timed_out, stopped]


def test_results_toml_parses_and_holds_the_rows(campaign):
    plan = _plan(campaign)
    text = basis_gen.format_results_toml(
        plan, _rows(), "abc123", "2026-12-06T10:00:00")
    parsed = tomllib.loads(text)
    assert parsed["results_version"] == 1
    assert parsed["plan"] == "trial"
    assert parsed["imago_commit"] == "abc123"
    finished, timed_out, stopped = parsed["run"]

    assert finished["outcome"] == "converged"
    assert finished["total_energy"] == pytest.approx(-7.71348718)
    assert finished["worst_rcond"] == pytest.approx(9.9083e-05)
    assert finished["rcond_warning"] is True
    assert finished["settings"] == {
        "basis": "fb", "kpoint_density": 60.0}
    # Stage names with spaces and a full stop survive as keys.
    assert finished["stage_seconds"] == {
        "Overlap Integrals": 0.1,
        "Init. Lattice Vector Finding Structures": 0.0}
    assert finished["fit"] == [{
        "element": "si", "passed": True, "date": "2026-12-05",
        "fitter_version": "abc"}]
    # A finished run has no "last stage".
    assert "last_stage" not in finished

    # What is not known is left out, not written as a blank.
    assert "total_energy" not in timed_out
    assert timed_out["fit_passed"] is False
    assert timed_out["last_stage"] == "Electronic Potential Integrals"
    assert timed_out["fit"] == [{"element": "si", "passed": False}]

    # A message of several lines with quotes is still one string.
    assert stopped["engine_message"] == (
        'The overlap "matrix" is not positive')


def test_results_text_table():
    text = basis_gen.format_results_text(_rows())
    lines = text.splitlines()
    assert len(lines) == 4
    assert lines[0].split() == [
        "system", "basis", "volume", "outcome", "energy", "iter",
        "valeDim", "rcond", "k-point", "integrals(s)", "run(s)",
        "note"]
    assert lines[1].split()[:11] == [
        "si_diamond", "a", "1.000", "converged", "-7.71348718", "5",
        "26", "9.9083e-05", "2", "1.2", "2.2"]
    assert lines[1].endswith("rcond warning")
    # A number that is not known is a dash; the notes say why a row
    #   needs care, and judge nothing.
    assert lines[2].split()[:11] == [
        "si_diamond", "b", "0.950", "timed_out", "-", "-", "-", "-",
        "-", "-", "-"]
    assert lines[2].endswith(
        "failed fit; last stage: Electronic Potential Integrals")
    # The columns line up.
    assert lines[1].index("converged") == lines[2].index("timed_out")


# ==============================================================
#  The whole runner, with the dispatch replaced
# ==============================================================

def test_run_plan_read_only_writes_the_tables(campaign, monkeypatch):
    """With ``read_only`` nothing is prepared or dispatched; rows
    are read from whatever run directories exist."""

    def must_not_be_called(*args, **kwargs):
        raise AssertionError("a read-only run launched something")

    monkeypatch.setattr(
        basis_gen, "prepare_units", must_not_be_called)
    monkeypatch.setattr(basis_gen, "dispatch", must_not_be_called)
    monkeypatch.setattr(
        basis_gen, "make_executor", must_not_be_called)

    plan = _plan(campaign)
    workspace = campaign / "work"
    # One finished run already on disk, for the first unit.
    first_run = (workspace / "wingbeats" / "si_diamond" / "basis-a"
                 / "vol-1p000")
    first_run.mkdir(parents=True)
    (first_run / "gs_scf-fb.out").write_text(_ENGINE_OUTPUT)
    (first_run / "result.toml").write_text(
        'status = "converged"\ntotal_energy = -7.7\n'
        f'[outputs]\nout = "{first_run}/gs_scf-fb.out"\n')

    rows = basis_gen.run_plan(
        plan, str(workspace), read_only=True)

    assert len(rows) == 6
    assert rows[0].outcome == "converged"
    assert rows[0].run_dir == str(first_run)
    assert {row.outcome for row in rows[1:]} == {"not_run"}
    parsed = tomllib.loads((workspace / "results.toml").read_text())
    assert len(parsed["run"]) == 6
    assert (workspace / "results.txt").read_text().count("\n") == 7
    # The plan as it was run is kept beside the results.
    assert (workspace / "plan.toml").read_text() == (
        campaign / "plan.toml").read_text()


def test_run_plan_dispatches_once_and_closes_the_executor(
        campaign, monkeypatch):
    calls = []

    class _Executor:
        def close(self):
            calls.append("close")

    monkeypatch.setattr(
        basis_gen, "resolve_dispatch",
        lambda *args: (calls.append(("resolve",) + args), (None, None)
                       )[1])
    monkeypatch.setattr(
        basis_gen, "prepare_units",
        lambda flight, workspace: calls.append("prepare"))
    monkeypatch.setattr(
        basis_gen, "make_executor",
        lambda config: (calls.append("executor"), _Executor())[1])

    def fake_dispatch(flight, executor=None, force=False):
        calls.append(("dispatch", len(flight.units), force))
        raise RuntimeError("the scheduler fell over")

    monkeypatch.setattr(basis_gen, "dispatch", fake_dispatch)

    with pytest.raises(RuntimeError):
        basis_gen.run_plan(
            _plan(campaign), str(campaign / "work"),
            dispatch_shape="local", force=True)
    # Prepared before dispatch, and the executor closed even though
    #   the dispatch failed.
    assert calls == [
        ("resolve", "local", None, None, None, None), "prepare",
        "executor", ("dispatch", 6, True), "close"]


def test_failed_fit_stops_the_plan_before_anything_is_prepared(
        campaign, monkeypatch):
    _add_fitted_element(campaign / "db_b", "si", passed="false")
    monkeypatch.setattr(
        basis_gen, "prepare_units",
        lambda *args: pytest.fail("prepared after a refusal"))
    with pytest.raises(BasisGenError, match="did not pass"):
        basis_gen.run_plan(
            _plan(campaign), str(campaign / "work"),
            dispatch_shape="local")


def test_main_exit_status(campaign, monkeypatch, capsys):
    monkeypatch.setattr(
        basis_gen, "run_plan", lambda plan, workspace, **kw: _rows())
    plan_path = _write_plan(campaign)
    # The calculations' outcomes do not change the exit status.
    assert basis_gen.main([plan_path]) == 0
    assert "si_diamond" in capsys.readouterr().out
    # A refusal prints its message and exits 1.
    (campaign / "plan.toml").write_text("plan_version = 9\n")
    assert basis_gen.main([plan_path]) == 1
    assert "plan_version" in capsys.readouterr().err


# ==============================================================
#  Real files, when the machine has them
# ==============================================================

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
_EARLIER_WORK = os.path.join(
    _REPO_ROOT, "jobs", "claude", "overlap_cond")


def test_real_engine_output_is_read():
    """The engine's actual wording, from a stored silicon run."""

    path = os.path.join(
        _EARLIER_WORK, "si_detail_v2", "gs_scf-fb.out")
    if not os.path.isfile(path):
        pytest.skip("no stored engine output on this machine")
    row = _row()
    basis_gen.read_engine_output(path, row)
    assert row.valence_dimension == 26
    assert row.worst_rcond == pytest.approx(9.9083e-05)
    assert row.worst_rcond_kpoint == 2
    assert row.rcond_warning is False
    assert row.last_stage is None
    assert set(basis_gen.INTEGRAL_STAGES) <= set(row.stage_seconds)
    assert row.integral_seconds == pytest.approx(1.2, abs=0.05)


def test_real_inputs_are_stable_and_tell_two_bases_apart(tmp_path):
    """The identity of a run rests on the bytes of three input
    files.  Built twice from the same inputs they must be the same
    bytes (no date, no path of the build), and built from two bases
    the engine's input must differ.  This also shows that makeinput
    accepts every option the runner gives it."""

    database_a = os.path.join(_EARLIER_WORK, "fitted_0.02")
    database_b = os.path.join(_EARLIER_WORK, "fitted_0.005")
    if not (os.path.isdir(database_a) and os.path.isdir(database_b)
            and os.environ.get("IMAGO_DATA")):
        pytest.skip("no fitted databases or no Imago environment")
    from kaleidoscope import Flight
    import reference_runs

    (tmp_path / "si.skl").write_text(_SILICON_SKELETON)
    (tmp_path / "manifest.toml").write_text(
        _MANIFEST_HEAD + _solid_text("si_diamond", "si.skl"))
    (tmp_path / "plan.toml").write_text(
        "plan_version = 1\n"
        'name = "trial"\n'
        'manifests = ["manifest.toml"]\n'
        f'[[basis]]\nname = "a"\ndatabase = "{database_a}"\n'
        f'[[basis]]\nname = "b"\ndatabase = "{database_b}"\n')
    plan = basis_gen.load_plan(str(tmp_path / "plan.toml"))
    systems = basis_gen.select_systems(plan)

    built = {}
    for attempt in ("first", "second"):
        workspace = str(tmp_path / attempt)
        units, _, _ = basis_gen.build_units(
            plan, systems, workspace)
        reference_runs.prepare_units(
            Flight(root=workspace, units=units), workspace)
        built[attempt] = {
            (unit.calc[0], key_file.path):
                open(key_file.source, "rb").read()
            for unit in units for key_file in unit.key_fields.files}

    assert built["first"] == built["second"]
    first = built["first"]
    assert first[("basis-a", "inputs/imago.dat")] != (
        first[("basis-b", "inputs/imago.dat")])
    assert first[("basis-a", "inputs/structure.dat")] == (
        first[("basis-b", "inputs/structure.dat")])
