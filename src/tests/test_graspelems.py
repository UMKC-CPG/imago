## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for graspElems.py, the Grasp2K driver (PSEUDOCODE 44.13).

None of these tests starts a Grasp2K program.  They cover the parts of
the driver that decide WHAT is run and that read back what was written:
the rule that turns an element, a charge and a target orbital into an
electron configuration; the reader of the sorted list of states; the
answer scripts given to each program; the rewriting of the radial grid;
the readers of rmcdhf's summary and printed output; and the recipe file.

The Grasp2K files in fixtures/grasp/ are real.  They were copied from a
run of the driver for silicon with the configuration 3s(2) 3p(1) 4s(1)
(jobs/claude/grasp_basis/check/Si/q0_4s), and one sorted state list
from the ground-state run beside it.
"""

import os
import shutil
import types

import pytest

import graspElems as ge


FIXTURE_DIR = os.path.join(os.path.dirname(__file__), 'fixtures',
                           'grasp')
ISOTOPE_FILE = os.path.join(os.path.dirname(__file__), '..', 'data',
                            'isotopes.dat')

# The groups of states of Si 3s(2) 3p(1) 4s(1): label and count.
SI_4S_GROUPS = [("0-", 1), ("1-", 2), ("2-", 1)]


def fixture_path(name):
    return os.path.join(FIXTURE_DIR, name)


def fixture_text(name):
    with open(fixture_path(name)) as fixture_file:
        return fixture_file.read()


@pytest.fixture(scope='module')
def element_table():
    """Element data read from the tracked source copy of isotopes.dat,
    so that the tests do not depend on an installed copy."""
    table = ge.elemData()
    table.getElemData(ISOTOPE_FILE)
    return table


@pytest.fixture
def settings():
    """The few settings make_recipe and read_recipe_file consult."""
    return types.SimpleNamespace(
        grid={'rnt': 2.0e-6, 'h': 0.05, 'hp': 0.0, 'points': 590},
        max_cycles=200, accuracy=None, inconsistency_limit=1.0e-4,
        process='configuration_average')


def expanded_to_run(specs, charges, targets, element_table, settings):
    """Expand specifications that leave nothing out; return the
    recipes alone."""
    recipes, skipped = ge.expand_specs(specs, charges, targets,
                                       element_table, settings)
    assert skipped == []
    return recipes


def default_stage(**changes):
    fields = dict(start='thomas_fermi',
                  levels='configuration_average', vary='all',
                  spectroscopic='all', max_cycles=200, accuracy=None)
    fields.update(changes)
    return ge.Stage(**fields)


# ---------------------------------------------------------------------------
# 1. The configuration rule (DESIGN 18.4)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("element, charge, target, expected", [
    ("Si", 0, None, "3s(2) 3p(2)"),
    ("Si", 0, "4s", "3s(2) 3p(1) 4s(1)"),
    ("Si", 1, "4s", "3s(2) 4s(1)"),
    ("Si", 3, "4p", "4p(1)"),
    ("Fe", 0, "4p", "3d(6) 4s(1) 4p(1)"),
    ("Fe", 1, "4p", "3d(6) 4p(1)"),
    ("Fe", 2, "4p", "3d(5) 4p(1)"),
])
def test_configuration_rule(element_table, element, charge, target,
                            expected):
    atomic_number = ge._ed.get_element_z(element)
    core, peel, occupation = ge.derive_configuration(
        element, element_table.coreAtoms[atomic_number-1],
        element_table.occAtoms[atomic_number-1], charge, target)
    assert occupation == expected
    assert core == element_table.coreAtoms[atomic_number-1]
    # The peel lists exactly the occupied subshells, in order.
    assert peel.split() == [entry.split('(')[0]
                            for entry in expected.split()]


def test_configuration_rule_opens_the_core_for_a_lone_s_subshell():
    # Si at charge 3 with target 4s would leave the peel holding 4s
    #   alone, which makes Grasp2K's csl crash.  The outermost core
    #   subshell is listed in the peel instead; the atom is the same.
    core, peel, occupation = ge.derive_configuration(
        "Si", "1s 2s 2p", "3s(2) 3p(2)", 3, "4s")
    assert core == "1s 2s"
    assert peel == "2p 4s"
    assert occupation == "2p(6) 4s(1)"


def test_configuration_rule_refuses_a_core_target():
    with pytest.raises(ge.NoConfiguration):
        ge.derive_configuration("Si", "1s 2s 2p", "3s(2) 3p(2)", 0,
                                "2p")


# ---------------------------------------------------------------------------
# 2. Occupation texts
# ---------------------------------------------------------------------------

def test_occupation_round_trip():
    text = "3d(6) 4s(2)"
    occupation = ge.parse_occupation(text)
    assert occupation == {(3, 2): 6, (4, 0): 2}
    assert ge.format_occupation(occupation) == text


def test_occupation_refuses_too_many_electrons():
    with pytest.raises(SystemExit):
        ge.parse_occupation("3s(3)")


def test_subshell_must_have_l_below_n():
    assert ge.parse_subshell("3d") == (3, 2)
    with pytest.raises(SystemExit):
        ge.parse_subshell("2d")


# ---------------------------------------------------------------------------
# 3. The groups of states
# ---------------------------------------------------------------------------

def test_read_groups():
    groups = ge.read_groups(fixture_path('rcsf_si_3s2_3p1_4s1.inp'))
    assert groups == SI_4S_GROUPS


def test_read_groups_with_an_empty_middle_line():
    # In the ground configuration 3s(2) 3p-(2) every subshell is
    #   full, and the second line of that state is empty.
    groups = ge.read_groups(fixture_path('rcsf_si_3s2_3p2.inp'))
    assert groups == [("0+", 2), ("1+", 1), ("2+", 2)]


def test_read_printed_groups():
    assert ge.read_printed_groups(
        fixture_text('rmcdhf.1.out')) == SI_4S_GROUPS


# ---------------------------------------------------------------------------
# 4. The answers given to rmcdhf
# ---------------------------------------------------------------------------

def test_rmcdhf_answers_default():
    text = ge.rmcdhf_answers(SI_4S_GROUPS, default_stage(), None)
    assert text.splitlines() == [
        "y", "1", "1-2", "1", "5", "*", "*", "200"]
    assert text.endswith("\n")


def test_rmcdhf_answers_with_accuracy():
    text = ge.rmcdhf_answers(
        SI_4S_GROUPS, default_stage(accuracy=1.0e-9), None)
    lines = text.splitlines()
    assert lines[:5] == ["n", "n", "n", "y", "1.000000E-09"]
    assert lines[5:-2] == ["1", "1-2", "1", "5", "*", "*", "200"]
    assert lines[-2:] == ["n", "1"]


def test_rmcdhf_answers_lowest_level():
    summary = ge.read_summary(fixture_path('step1.sum'))
    levels = ge.number_levels(summary['levels'])
    stage = default_stage(start='previous', levels='lowest_level')
    lines = ge.rmcdhf_answers(SI_4S_GROUPS, stage,
                              levels).splitlines()
    # The lowest level of the fixture is the J = 0 one: its group is
    #   answered, the other two get empty lines, and the weighting
    #   "5" is not sent because only one level is selected.
    assert lines == ["y", "1", "", "", "*", "*", "200"]


def test_rmcdhf_answers_vary_list_and_no_spectroscopic():
    stage = default_stage(vary=["4s"], spectroscopic='none',
                          max_cycles=50)
    lines = ge.rmcdhf_answers([("1/2+", 1)], stage,
                              None).splitlines()
    assert lines == ["y", "1", "4s", "", "50"]


def test_rwfnestimate_answers():
    assert ge.rwfnestimate_answers(
        default_stage(), 1).splitlines() == ["y", "2", "*"]
    assert ge.rwfnestimate_answers(
        default_stage(start='previous'), 2).splitlines() == [
            "y", "1", "step1.w", "*"]


def test_csl_answers():
    recipe = ge.Recipe(
        name="q0_4s", element="Si", charge=0, target="4s",
        core="1s 2s 2p", peel="3s 3p 4s",
        occupation="3s(2) 3p(1) 4s(1)", grid={}, stages=[])
    assert ge.csl_answers(recipe).splitlines() == [
        "y", "1s 2s 2p", "3s 3p 4s", "n", "n",
        "3s(2) 3p(1) 4s(1)", "", "", "0"]


# ---------------------------------------------------------------------------
# 5. The radial grid
# ---------------------------------------------------------------------------

def test_set_grid_changes_only_the_four_values(tmp_path):
    isodata_path = tmp_path / 'isodata'
    shutil.copy(fixture_path('isodata'), isodata_path)
    before = fixture_text('isodata').splitlines()

    ge.set_grid(str(isodata_path),
                {'rnt': 1.0e-6, 'h': 0.025, 'hp': 0.5, 'points': 400})
    after = isodata_path.read_text().splitlines()

    assert len(after) == len(before)
    changed = [index for index in range(len(before))
               if before[index] != after[index]]
    labels = [before[index-1].strip() for index in changed]
    assert labels == ["RNT:", "H:", "HP:", "NNNP:"]
    assert float(after[changed[0]]) == 1.0e-6
    assert float(after[changed[1]]) == 0.025
    assert float(after[changed[2]]) == 0.5
    assert int(after[changed[3]]) == 400


# ---------------------------------------------------------------------------
# 6 and 7. What rmcdhf wrote and printed
# ---------------------------------------------------------------------------

def test_read_summary():
    summary = ge.read_summary(fixture_path('step1.sum'))

    assert summary['grid'] == {'rnt': 2.0e-6, 'h': 0.05,
                               'points': 590}
    labels = [orbital['label'] for orbital in summary['orbitals']]
    assert labels == ["1s", "2s", "2p-", "2p", "3s", "3p-", "3p",
                      "4s"]

    outer = summary['orbitals'][-1]
    assert outer['energy'] == pytest.approx(0.10819605, abs=1e-7)
    assert outer['mean_radius'] == pytest.approx(7.16689, abs=1e-4)
    assert outer['last_point'] > 300
    assert 0 < outer['inconsistency'] < 1.0e-4

    assert len(summary['levels']) == 4
    numbered = ge.number_levels(summary['levels'])
    assert [(level['group'], level['level']) for level in numbered] \
        == [("0-", 1), ("1-", 1), ("1-", 2), ("2-", 1)]
    assert numbered[0]['energy'] == pytest.approx(-289.3109121,
                                                  abs=1e-6)


def test_read_step_output():
    output_text = fixture_text('rmcdhf.1.out')
    cycles, messages, weighted_energy, solver_retries = \
        ge.read_step_output(output_text)
    assert cycles == 7
    assert messages == []
    assert solver_retries == 0
    assert weighted_energy == pytest.approx(-289.30828208, abs=1e-7)

    cycles, messages, _, _ = ge.read_step_output(
        output_text + "\n  Maximum iterations in SCF Exceeded.\n")
    assert messages == ['Maximum iterations in SCF Exceeded']

    # A failed method that rmcdhf recovers from is counted and does
    #   not by itself mean the step failed to converge.
    _, messages, _, solver_retries = ge.read_step_output(
        output_text + "\n Failure; equation for orbital  4p- could "
        "not be solved using method 1\n")
    assert messages == []
    assert solver_retries == 1


# ---------------------------------------------------------------------------
# 8. The recipe file
# ---------------------------------------------------------------------------

def test_recipe_round_trip_by_rule(element_table, settings, tmp_path):
    recipe = ge.make_recipe("Si", 1, "4s", element_table, settings)
    assert recipe.name == "q1_4s"
    assert recipe.occupation == "3s(2) 4s(1)"

    recipe_path = tmp_path / 'recipe.toml'
    ge.write_recipe_file(recipe, str(recipe_path))
    assert ge.read_recipe_file(str(recipe_path), element_table,
                               settings) == recipe


def test_recipe_round_trip_explicit(element_table, settings,
                                    tmp_path):
    recipe = ge.Recipe(
        name="fe2_high-spin.a", element="Fe", charge=2, target="4p",
        core="1s 2s 2p 3s 3p", peel="3d 4p",
        occupation="3d(5) 4p(1)",
        grid={'rnt': 1.0e-6, 'h': 0.025, 'hp': 0.0, 'points': 500},
        stages=[default_stage(max_cycles=30),
                default_stage(start='previous', levels='lowest_level',
                              vary=["4p*"], spectroscopic='none',
                              accuracy=1.0e-9)])
    recipe_path = tmp_path / 'recipe.toml'
    ge.write_recipe_file(recipe, str(recipe_path))
    assert ge.read_recipe_file(str(recipe_path), element_table,
                               settings) == recipe


def test_recipe_file_refuses_unknown_field(element_table, settings,
                                           tmp_path):
    recipe_path = tmp_path / 'recipe.toml'
    recipe_path.write_text('[recipe]\nelement = "Si"\ncolour = 3\n')
    with pytest.raises(SystemExit):
        ge.read_recipe_file(str(recipe_path), element_table, settings)


def test_recipe_file_refuses_a_path_as_name(element_table, settings,
                                            tmp_path):
    recipe_path = tmp_path / 'recipe.toml'
    recipe_path.write_text(
        '[recipe]\nelement = "Si"\nname = "../elsewhere"\n')
    with pytest.raises(SystemExit):
        ge.read_recipe_file(str(recipe_path), element_table, settings)


def test_first_step_cannot_be_lowest_level(settings):
    with pytest.raises(SystemExit):
        ge.build_stages([{'levels': 'lowest_level'}], settings)


# ---------------------------------------------------------------------------
# 10. The driver's own convergence test
# ---------------------------------------------------------------------------

def test_step_verdict_applies_the_inconsistency_limit():
    stage = default_stage(inconsistency_limit=1.0e-4)
    sound = [{'inconsistency': 2.0e-6}, {'inconsistency': 9.0e-5}]
    assert ge.step_verdict([], sound, stage) == (True, [], 9.0e-5)

    # One orbital far from consistent: Grasp2K reported nothing, the
    #   driver still calls the step not converged and says why.
    unsound = sound + [{'inconsistency': 0.47}]
    converged, messages, largest = ge.step_verdict([], unsound, stage)
    assert not converged
    assert largest == 0.47
    assert "4.70e-01" in messages[0] and "1.00e-04" in messages[0]

    # A message from Grasp2K alone is enough.
    converged, messages, _ = ge.step_verdict(
        ['Maximum iterations in SCF Exceeded'], sound, stage)
    assert not converged and len(messages) == 1


# ---------------------------------------------------------------------------
# 11 to 17. The fixed-ion process (DESIGN 18.12)
# ---------------------------------------------------------------------------

@pytest.fixture
def fixed_settings(settings):
    settings.process = 'fixed_ion'
    return settings


def test_closed_shell_ion_opens_the_core():
    # Si at charge 4 is all closed shells.  csl needs a peel, so the
    #   outermost core subshell is listed there.
    assert ge.derive_configuration(
        "Si", "1s 2s 2p", "3s(2) 3p(2)", 4, None) == (
            "1s 2s", "2p", "2p(6)")
    with pytest.raises(ge.NoConfiguration):
        ge.derive_configuration("Si", "1s 2s 2p", "3s(2) 3p(2)", 5,
                                None)
    with pytest.raises(ge.NoConfiguration):
        ge.derive_configuration("Si", "1s 2s 2p", "3s(2) 3p(2)", 4,
                                "4s")


def test_fixed_ion_recipe(element_table, fixed_settings):
    recipe = ge.make_recipe("Si", 2, "4s", element_table,
                            fixed_settings)
    assert recipe.parent == "q3_ground"
    assert len(recipe.stages) == 1
    assert recipe.stages[0].start == 'parent'
    assert recipe.stages[0].vary == ["4s"]
    assert recipe.stages[0].spectroscopic == ["4s"]

    recipe = ge.make_recipe("Si", 2, "4p", element_table,
                            fixed_settings)
    assert recipe.stages[0].vary == ["4p-", "4p"]

    # Without a target there is nothing to hold fixed.
    recipe = ge.make_recipe("Si", 3, None, element_table,
                            fixed_settings)
    assert recipe.parent is None
    assert recipe.stages[0].start == 'thomas_fermi'
    assert recipe.stages[0].vary == 'all'


def test_fixed_ion_expansion_puts_parents_first(element_table,
                                                fixed_settings):
    recipes = expanded_to_run(["Si", "MB"], [1, 2], ["4s", "4p"],
                              element_table, fixed_settings)
    assert [recipe.name for recipe in recipes] == [
        "q0_ground", "q2_ground", "q1_4s", "q3_ground", "q2_4s",
        "q1_4p", "q2_4p"]


def test_fixed_ion_recipe_round_trip(element_table, fixed_settings,
                                     tmp_path):
    recipe = ge.make_recipe("Si", 2, "4p", element_table,
                            fixed_settings)
    recipe_path = tmp_path / 'recipe.toml'
    ge.write_recipe_file(recipe, str(recipe_path))
    assert 'parent = "q3_ground"' in recipe_path.read_text()
    assert ge.read_recipe_file(str(recipe_path), element_table,
                               fixed_settings) == recipe


def test_start_parent_needs_a_parent(settings):
    with pytest.raises(SystemExit):
        ge.build_stages([{'start': 'parent'}], settings)
    stages = ge.build_stages([{'start': 'parent'}], settings,
                             has_parent=True)
    assert stages[0].start == 'parent'


def test_rwfnestimate_answers_for_parent():
    stage = default_stage(start='parent')
    assert ge.rwfnestimate_answers(
        stage, 1, 'thomas_fermi').splitlines() == [
            "y", "1", "parent.w", "*", "2", "*"]
    assert ge.rwfnestimate_answers(
        stage, 1, 'screened_hydrogenic').splitlines() == [
            "y", "1", "parent.w", "*", "3", "*"]


def test_fixed_ion_carries_its_own_accuracy(settings):
    # For a recipe with a target, and for the ions run without one
    #   whose orbitals the others hold fixed.
    for target in ("4s", None):
        inputs = ge.named_process_inputs('fixed_ion', settings,
                                         target)
        assert [given['accuracy'] for given in inputs] == [1.0e-10]

    # An accuracy from the command line replaces it.
    settings.accuracy = 1.0e-8
    inputs = ge.named_process_inputs('fixed_ion', settings, "4s")
    assert inputs[0]['accuracy'] == 1.0e-8

    # The process that varies everything leaves Grasp2K's choice.
    settings.accuracy = None
    inputs = ge.named_process_inputs('configuration_average',
                                     settings, "4s")
    assert 'accuracy' not in inputs[0]


def test_guess_of_a_step(settings):
    stages = ge.build_stages([{'start': 'parent'}], settings,
                             has_parent=True)
    assert stages[0].guess == ['thomas_fermi', 'screened_hydrogenic']

    stages = ge.build_stages(
        [{'start': 'parent', 'guess': ['screened_hydrogenic']}],
        settings, has_parent=True)
    assert stages[0].guess == ['screened_hydrogenic']

    # No guess without a parent to start from.
    assert ge.build_stages([{}], settings)[0].guess is None
    with pytest.raises(SystemExit):
        ge.build_stages([{'guess': ['thomas_fermi']}], settings)

    for bad_guess in (['coulomb'], [],
                      ['thomas_fermi', 'thomas_fermi']):
        with pytest.raises(SystemExit):
            ge.build_stages(
                [{'start': 'parent', 'guess': bad_guess}], settings,
                has_parent=True)


def write_parent_record(directory, converged=True, points=590,
                        core="1s 2s", occupation="2p(6) 3s(1)",
                        nucleus="fermi"):
    """Write the record and orbital file of a parent run."""
    os.makedirs(directory)
    with open(os.path.join(directory, 'record.toml'), 'w') as record:
        record.write(
            '[run]\ndate = "2026-11-30T12:00:00"\n'
            f'[recipe]\nnucleus = "{nucleus}"\ncore = "{core}"\n'
            f'occupation = "{occupation}"\n'
            '[recipe.grid]\nrnt = 2e-06\nh = 0.05\nhp = 0.0\n'
            f'points = {points}\n'
            f'[result]\nconverged = {str(converged).lower()}\n'
            'final_step = 1\n')
    with open(os.path.join(directory, 'step1.w'), 'wb') as orbitals:
        orbitals.write(b'orbitals of the parent')


def test_prepare_parent(element_table, fixed_settings, tmp_path,
                        monkeypatch):
    monkeypatch.chdir(tmp_path)
    recipe = ge.make_recipe("Si", 2, "4s", element_table,
                            fixed_settings)
    work_dir = tmp_path / 'Si' / 'q2_4s'
    work_dir.mkdir(parents=True)
    parent_dir = str(tmp_path / 'Si' / 'q3_ground')

    # Not run yet.
    with pytest.raises(ge.RecipeFailure, match="has not been run"):
        ge.prepare_parent(recipe, str(work_dir))

    # The true parent: Si at charge 3, which the rule writes with
    #   2p listed in the peel.  The child lists 2p in the core; the
    #   electrons are the same.
    write_parent_record(parent_dir)
    assert ge.prepare_parent(recipe, str(work_dir)) == (
        "q3_ground", "2026-11-30T12:00:00")
    assert (work_dir / 'parent.w').read_bytes() \
        == b'orbitals of the parent'

    for changes, reason in (
            (dict(converged=False), "did not converge"),
            (dict(points=400), "different radial grid"),
            (dict(nucleus="point"), "description of the nucleus"),
            (dict(occupation="2p(6) 3s(2)"), "without its target")):
        shutil.rmtree(parent_dir)
        write_parent_record(parent_dir, **changes)
        with pytest.raises(ge.RecipeFailure, match=reason):
            ge.prepare_parent(recipe, str(work_dir))


def test_batch_families(element_table, fixed_settings):
    recipes = expanded_to_run(["Si", "MB"], [1, 2], ["4s", "4p"],
                              element_table, fixed_settings)
    families = ge.batch_families(recipes)
    assert [[recipe.name for recipe in family]
            for family in families] == [
                ["q0_ground"],
                ["q2_ground", "q1_4s", "q1_4p"],
                ["q3_ground", "q2_4s", "q2_4p"]]


def test_make_batch_writes_one_line_per_family(
        element_table, fixed_settings, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    recipes = expanded_to_run(["Si", "MB"], [1], ["4s", "4p"],
                              element_table, fixed_settings)
    ge.make_batch(recipes, 8)
    lines = [line for line in
             (tmp_path / 'JobGrasp-1').read_text().splitlines()
             if '--recipe' in line]
    assert len(lines) == 2
    family_line = lines[1]
    assert (family_line.index('Si/q2_ground/recipe.toml')
            < family_line.index('Si/q1_4s/recipe.toml')
            < family_line.index('Si/q1_4p/recipe.toml'))
    assert family_line.endswith('> Si/q2_ground/driver.log 2>&1 &')


# ---------------------------------------------------------------------------
# 21 to 25. Hydrogen, helium and one-electron atoms (DESIGN 18.13)
# ---------------------------------------------------------------------------

def one_electron_recipe(element, orbital):
    return ge.Recipe(
        name="q0", element=element, charge=0, target=None, core="",
        peel=orbital, occupation=f"{orbital}(1)", grid={}, stages=[])


def test_single_s_state_list(tmp_path):
    text = ge.single_s_state_list(one_electron_recipe("H", "2s"))
    assert text == ("Core subshells:\n"
                    "\n"
                    "Peel subshells:\n"
                    "  2s\n"
                    "CSF(s):\n"
                    "  2s ( 1)\n"
                    "      1/2\n"
                    "         1/2+\n")
    assert "  1s ( 1)\n" in ge.single_s_state_list(
        one_electron_recipe("H", "1s"))

    # The driver's own reader of state lists understands it.
    list_path = tmp_path / 'rcsf.inp'
    list_path.write_text(text)
    assert ge.read_groups(str(list_path)) == [("1/2+", 1)]

    # Only this one configuration is written by the driver.
    with pytest.raises(ge.RecipeFailure):
        ge.single_s_state_list(one_electron_recipe("H", "10s"))
    with pytest.raises(ge.RecipeFailure):
        ge.single_s_state_list(one_electron_recipe("H", "2p"))


def test_is_lone_s_electron():
    assert ge.is_lone_s_electron(one_electron_recipe("H", "1s"))
    assert not ge.is_lone_s_electron(one_electron_recipe("H", "2p"))
    # A full 1s, or an s electron above a core, goes through csl.
    helium = one_electron_recipe("He", "1s")
    helium.occupation = "1s(2)"
    assert not ge.is_lone_s_electron(helium)
    lithium = one_electron_recipe("Li", "2s")
    lithium.core = "1s"
    assert not ge.is_lone_s_electron(lithium)


def test_default_nucleus(element_table):
    # Grasp2K's finite nucleus cannot be built below mass number 4,
    #   and its one-electron atoms do not settle with a finite
    #   nucleus, which matters for helium's ion.
    assert ge.default_nucleus("H", element_table) == 'point'
    assert ge.default_nucleus("He", element_table) == 'point'
    assert ge.default_nucleus("Li", element_table) == 'fermi'
    assert ge.default_nucleus("Si", element_table) == 'fermi'


def test_rnucleus_answers(element_table):
    point = ge.rnucleus_answers(1, "H", element_table,
                                'point').splitlines()
    assert len(point) == 7
    assert point[:2] == ["1", "0"]
    assert point[-1] == "n"

    fermi = ge.rnucleus_answers(14, "Si", element_table,
                                'fermi').splitlines()
    assert len(fermi) == 8
    assert fermi[:3] == ["14", "28", "n"]


def test_one_electron_atoms_have_no_parent(element_table,
                                           fixed_settings):
    # Hydrogen with its electron in 2s: nothing to hold fixed.
    recipe = ge.make_recipe("H", 0, "2s", element_table,
                            fixed_settings)
    assert recipe.occupation == "2s(1)"
    assert recipe.parent is None
    assert recipe.nucleus == 'point'
    assert recipe.stages[0].start == 'thomas_fermi'
    assert recipe.stages[0].vary == 'all'
    assert recipe.stages[0].accuracy == 1.0e-10

    # Helium keeps one electron in 1s, so there is a parent ...
    recipe = ge.make_recipe("He", 0, "2s", element_table,
                            fixed_settings)
    assert recipe.occupation == "1s(1) 2s(1)"
    assert recipe.parent == "q1_ground"
    # ... until it is ionized, when it too has one electron.
    recipe = ge.make_recipe("He", 1, "2s", element_table,
                            fixed_settings)
    assert recipe.occupation == "2s(1)"
    assert recipe.parent is None


def test_impossible_combinations_are_left_out(element_table,
                                              fixed_settings):
    recipes, skipped = ge.expand_specs(
        ["H", "EB"], [0, 1], [], element_table, fixed_settings)
    assert [recipe.name for recipe in recipes] == [
        "q0_ground", "q0_2s", "q0_2p", "q0_3s", "q0_3p"]
    assert [(charge, target) for _, charge, target, _ in skipped] \
        == [(1, "2s"), (1, "2p"), (1, "3s"), (1, "3p")]

    # Lithium at charge 1 has no electron outside its core to move
    #   into a target.  The neutral atom is still run.
    recipes, skipped = ge.expand_specs(
        ["Li", "FB"], [1], [], element_table, fixed_settings)
    assert [recipe.name for recipe in recipes] == ["q0_ground"]
    assert skipped and all(charge == 1
                           for _, charge, _, _ in skipped)


def test_recipe_round_trip_with_a_point_nucleus(
        element_table, fixed_settings, tmp_path):
    recipe = ge.make_recipe("H", 0, "2p", element_table,
                            fixed_settings)
    recipe_path = tmp_path / 'recipe.toml'
    ge.write_recipe_file(recipe, str(recipe_path))
    assert 'nucleus = "point"' in recipe_path.read_text()
    assert ge.read_recipe_file(str(recipe_path), element_table,
                               fixed_settings) == recipe

    recipe_path.write_text(
        '[recipe]\nelement = "H"\nnucleus = "liquid_drop"\n')
    with pytest.raises(SystemExit):
        ge.read_recipe_file(str(recipe_path), element_table,
                            fixed_settings)


# ---------------------------------------------------------------------------
# 9. From specifications to recipes
# ---------------------------------------------------------------------------

def test_expand_specs(element_table, settings):
    recipes = expanded_to_run(["Si", "FB"], [1, 2], [],
                              element_table, settings)
    assert [recipe.name for recipe in recipes] == [
        "q0_ground", "q1_3d", "q2_3d", "q1_4s", "q2_4s", "q1_4p",
        "q2_4p"]


def test_expand_specs_needs_a_charge(element_table, settings):
    with pytest.raises(SystemExit):
        expanded_to_run(["Si", "FB"], [], [], element_table, settings)


def test_expand_specs_does_not_repeat(element_table, settings):
    once = expanded_to_run(["Si", "FB"], [1], [], element_table,
                           settings)
    twice = expanded_to_run(["Si", "FB", "Si", "FB"], [1], [],
                            element_table, settings)
    assert twice == once


def test_minimal_basis_of_a_filled_atom_needs_no_charge(
        element_table, settings):
    # Every orbital of silicon's minimal basis is occupied in the
    #   neutral atom, so there is one recipe and no ion.
    recipes = expanded_to_run(["Si", "MB"], [], [], element_table,
                              settings)
    assert [recipe.name for recipe in recipes] == ["q0_ground"]
