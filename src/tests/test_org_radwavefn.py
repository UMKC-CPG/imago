## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""test_org_radwavefn.py -- Tests for the reader of Grasp2K orbitals.

Every test builds the small ``rwfn.out`` and ``record.toml`` files it
needs in a temporary directory, from functions whose integrals are
known in closed form. None depends on a finished Grasp2K run.

The functions used are those of a hydrogen-like atom of nuclear charge
Z, written as P(r) = r R(r):

##  1s:  P = 2 Z^(3/2) r exp(-Z r)
##  2p:  P = (Z^(5/2) / (2 sqrt(6))) r^2 exp(-Z r / 2)

Each has unit norm, and the mean radii are 3/(2Z) and 5/Z.
"""

import os
import sys

import numpy as np
import pytest

TESTS_DIR = os.path.dirname(__file__)
SCRIPTS_DIR = os.path.join(os.path.dirname(TESTS_DIR), 'scripts')
REPO_ROOT = os.path.dirname(os.path.dirname(TESTS_DIR))
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

import org_radwavefn as orw  # noqa: E402

ISOTOPES_FILE = os.path.join(REPO_ROOT, 'src', 'data', 'isotopes.dat')

# The grid every finished driver run has used so far.
RNT, H, HP, NUM_POINTS = 2.0e-6, 0.05, 0.0, 590


def make_grid(num_points=NUM_POINTS, rnt=RNT, h=H):
    """Radii that follow Grasp2K's grid law with hp = 0."""
    return rnt * (np.exp(h * np.arange(num_points)) - 1.0)


def hydrogen_1s(radii, charge=1.0):
    return 2.0 * charge**1.5 * radii * np.exp(-charge * radii)


def hydrogen_2p(radii, charge=1.0):
    return (charge**2.5 / (2.0 * np.sqrt(6.0)) * radii**2
            * np.exp(-charge * radii / 2.0))


def fortran_d(value):
    """Write a number the way Grasp2K does, with a D exponent."""
    return f"{value:24.16E}".replace("E", "D")


def write_rwfn(path, orbitals):
    """Write an rwfn.out; ``orbitals`` is a list of
    (n, kappa, energy, p, q, r)."""
    with open(path, 'w') as handle:
        handle.write("G92RWF\n")
        for principal, kappa, energy, large, small, radii in orbitals:
            handle.write(f"{principal:8d}{kappa:8d}"
                         f"{fortran_d(energy)}{len(radii):8d}\n")
            handle.write(fortran_d(1.0) + "\n")
            for block in (large, small, radii):
                for value in block:
                    handle.write(fortran_d(value) + "\n")


def write_record(path, core="", occupation="1s(1)", target=None,
                 converged=True, h=H):
    """Write the parts of a driver record that the reader uses."""
    lines = ['[recipe]', 'name = "test"', 'element = "H"',
             'charge = 0', f'core = "{core}"',
             f'occupation = "{occupation}"']
    if target is not None:
        lines.append(f'target = "{target}"')
    lines += ['[recipe.grid]', f'rnt = {RNT}', f'h = {h}',
              f'hp = {HP}', f'points = {NUM_POINTS}',
              '[result]',
              f'converged = {"true" if converged else "false"}',
              'final_step = 1']
    with open(path, 'w') as handle:
        handle.write("\n".join(lines) + "\n")


def make_run(directory, orbitals, **record_options):
    os.makedirs(directory, exist_ok=True)
    write_rwfn(os.path.join(directory, 'rwfn.out'), orbitals)
    write_record(os.path.join(directory, 'record.toml'),
                 **record_options)
    return str(directory)


@pytest.fixture
def hydrogen_run(tmp_path):
    radii = make_grid()
    large = hydrogen_1s(radii)
    return make_run(tmp_path / 'H' / 'q0_ground',
                    [(1, -1, 0.5, large, np.zeros_like(radii), radii)])


# -- kappa helpers and labels ------------------------------------------

class TestLabels:
    def test_kappa_round_trip(self):
        for ang_mom in range(4):
            for kappa in orw.ltok(ang_mom):
                assert orw.lktol(kappa) == ang_mom

    def test_small_component_angular_momentum(self):
        assert orw.sktol(-1) == 1
        assert orw.sktol(1) == 0
        assert orw.sktol(-2) == 2

    def test_parse_label(self):
        assert orw.parse_label('3p') == (3, 1)
        assert orw.parse_label('10s') == (10, 0)

    @pytest.mark.parametrize('bad', ['p3', '3x', '3p-', '1p', '2d',
                                     '', '3p ', '03p'])
    def test_parse_label_refuses(self, bad):
        with pytest.raises(ValueError):
            orw.parse_label(bad)


# -- 1. reading the orbital file ---------------------------------------

class TestReadRwfn:
    def test_every_point_is_kept(self, hydrogen_run):
        orbitals = orw.read_rwfn(os.path.join(hydrogen_run, 'rwfn.out'))
        orbital = orbitals[(1, -1)]
        assert len(orbital['r']) == NUM_POINTS
        assert orbital['r'][0] == 0.0
        assert orbital['energy'] == 0.5
        np.testing.assert_allclose(orbital['r'], make_grid(), rtol=1e-14)

    def test_d_exponent_is_read(self):
        assert orw.to_real('  0.5000D+01 ', 'here') == 5.0

    def test_bad_first_line(self, tmp_path):
        path = tmp_path / 'rwfn.out'
        path.write_text("NOT THE HEADER\n")
        with pytest.raises(ValueError, match='G92RWF'):
            orw.read_rwfn(str(path))

    def test_short_block(self, hydrogen_run):
        path = os.path.join(hydrogen_run, 'rwfn.out')
        with open(path) as handle:
            lines = handle.readlines()
        with open(path, 'w') as handle:
            handle.writelines(lines[:-5])
        with pytest.raises(ValueError, match='ends before'):
            orw.read_rwfn(path)

    def test_repeated_orbital(self, tmp_path):
        radii = make_grid(20)
        large = hydrogen_1s(radii)
        zero = np.zeros_like(radii)
        path = tmp_path / 'rwfn.out'
        write_rwfn(path, [(1, -1, 0.5, large, zero, radii),
                          (1, -1, 0.5, large, zero, radii)])
        with pytest.raises(ValueError, match='twice'):
            orw.read_rwfn(str(path))

    def test_non_numeric_field(self, hydrogen_run):
        path = os.path.join(hydrogen_run, 'rwfn.out')
        with open(path) as handle:
            lines = handle.readlines()
        lines[10] = "__import__('os')\n"
        with open(path, 'w') as handle:
            handle.writelines(lines)
        with pytest.raises(ValueError, match='not a number'):
            orw.read_rwfn(path)

    def test_bad_header(self, tmp_path):
        path = tmp_path / 'rwfn.out'
        path.write_text("G92RWF\n 1 -1 0.5\n")
        with pytest.raises(ValueError, match='four fields'):
            orw.read_rwfn(str(path))


# -- 2. and 3. the grid law and the weights ----------------------------

class TestGrid:
    def test_grid_law_accepts_its_own_grid(self):
        orw.check_grid_law(make_grid(), RNT, H, HP)

    def test_grid_law_refuses_another_spacing(self):
        with pytest.raises(ValueError, match='grid'):
            orw.check_grid_law(make_grid(h=0.051), RNT, H, HP)

    def test_weights_integrate_hydrogen_1s(self):
        radii = make_grid()
        weights = orw.grid_weights(radii, RNT, H, HP)
        norm = np.sum(weights * hydrogen_1s(radii)**2)
        assert abs(norm - 1.0) < 1e-10

    def test_weights_integrate_mean_radius(self):
        radii = make_grid()
        weights = orw.grid_weights(radii, RNT, H, HP)
        mean = np.sum(weights * hydrogen_2p(radii)**2 * radii)
        assert abs(mean - 5.0) < 1e-9


# -- 4. occupations ------------------------------------------------------

class TestOccupations:
    def test_p_electrons_are_shared_by_capacity(self):
        result = orw.occupations_by_kappa('1s', '2s(2) 2p(3)')
        assert result[(1, -1)] == 2.0
        assert result[(2, -1)] == 2.0
        assert result[(2, 1)] == pytest.approx(1.0)
        assert result[(2, -2)] == pytest.approx(2.0)

    def test_full_core_d_shell(self):
        result = orw.occupations_by_kappa('3d', '4s(1)')
        assert result[(3, 2)] == pytest.approx(4.0)
        assert result[(3, -3)] == pytest.approx(6.0)

    def test_repeated_subshell(self):
        with pytest.raises(ValueError, match='twice'):
            orw.occupations_by_kappa('1s 2s', '2s(1)')

    def test_malformed_entry(self):
        with pytest.raises(ValueError, match='occupation'):
            orw.occupations_by_kappa('', '2p[3]')


# -- 5. the j average ----------------------------------------------------

class TestOneComponent:
    def make_p_run(self, tmp_path, upper_sign=1.0):
        """A 2p orbital whose two partners differ: charges 1.0, 1.1."""
        radii = make_grid()
        lower = hydrogen_2p(radii, 1.0)
        upper = upper_sign * hydrogen_2p(radii, 1.1)
        zero = np.zeros_like(radii)
        run_dir = make_run(tmp_path / 'X' / 'run',
                           [(2, 1, 0.1, lower, zero, radii),
                            (2, -2, 0.1, upper, zero, radii)],
                           occupation='2p(1)')
        return orw.read_run(run_dir, 1e-8), radii

    def test_weighted_mean(self, tmp_path):
        run, radii = self.make_p_run(tmp_path)
        result = orw.one_component(run, 2, 1)
        expected = (hydrogen_2p(radii, 1.0)
                    + 2.0 * hydrogen_2p(radii, 1.1)) / 3.0
        expected /= np.sqrt(np.sum(run['weights'] * expected**2))
        np.testing.assert_allclose(result, expected, atol=1e-12)
        assert np.sum(run['weights'] * result**2) == pytest.approx(1.0)

    def test_opposite_partner_is_turned(self, tmp_path):
        run, _ = self.make_p_run(tmp_path, upper_sign=-1.0)
        turned = orw.one_component(run, 2, 1)
        assert turned[100] > 0.0
        assert orw.mean_radius(run, turned) > 4.0

    def test_s_orbital_and_mean_radius(self, hydrogen_run):
        run = orw.read_run(hydrogen_run, 1e-8)
        result = orw.one_component(run, 1, 0)
        assert orw.mean_radius(run, result) == pytest.approx(1.5,
                                                              abs=1e-9)

    def test_missing_orbital(self, hydrogen_run):
        run = orw.read_run(hydrogen_run, 1e-8)
        with pytest.raises(ValueError, match='no orbital'):
            orw.one_component(run, 2, 0)

    def test_entries_of_each_kind(self, tmp_path):
        run, _ = self.make_p_run(tmp_path)
        one = orw.entries(run, 2, 1, 'one_component')
        assert [(e['label'], e['power']) for e in one] == [('2p', 2)]
        two = orw.entries(run, 2, 1, 'two_component')
        assert [(e['label'], e['power']) for e in two] == [
            ('2p-', 2), ('2p', 2)]
        four = orw.entries(run, 2, 1, 'four_component')
        assert [(e['label'], e['power']) for e in four] == [
            ('2p-', 2), ('2p-:small', 1), ('2p', 2), ('2p:small', 3)]
        with pytest.raises(ValueError):
            orw.entries(run, 2, 1, 'three_component')


# -- 6. the basis lists --------------------------------------------------

class TestBasisLists:
    def test_silicon(self):
        lists = orw.read_basis_lists('Si', ISOTOPES_FILE)
        assert lists['core'] == ['1s', '2s', '2p']
        assert lists['basis'] == {'3s': 1, '3p': 1, '3d': 2, '4s': 2,
                                  '4p': 2, '4d': 3, '5s': 3, '5p': 3}

    def test_potassium_keeps_3p_in_the_valence(self):
        lists = orw.read_basis_lists('k', ISOTOPES_FILE)
        assert lists['core'] == ['1s', '2s', '2p', '3s']
        assert lists['basis']['3p'] == 1
        assert lists['basis']['4s'] == 1
        assert lists['basis']['6s'] == 3

    def test_hydrogen_has_no_core(self):
        lists = orw.read_basis_lists('H', ISOTOPES_FILE)
        assert lists['core'] == []
        assert lists['basis'] == {'1s': 1, '2s': 2, '2p': 2,
                                  '3s': 3, '3p': 3}

    def test_unknown_element(self):
        with pytest.raises(ValueError, match='no element'):
            orw.read_basis_lists('Xx', ISOTOPES_FILE)


# -- 7. reading a run ----------------------------------------------------

class TestReadRun:
    def test_contents(self, hydrogen_run):
        run = orw.read_run(hydrogen_run, 1e-8)
        assert run['converged'] is True
        assert run['target'] is None
        assert run['occupations'] == {(1, -1): 1.0}
        assert (run['rnt'], run['h'], run['hp']) == (RNT, H, HP)
        density = orw.radial_density(run)
        assert np.sum(run['weights'] * density) == pytest.approx(1.0)

    def test_shorter_orbital_is_filled_with_zeros(self, tmp_path):
        radii = make_grid()
        short = 300
        zero = np.zeros_like(radii)
        run_dir = make_run(
            tmp_path / 'He' / 'run',
            [(1, -1, 1.0, hydrogen_1s(radii[:short], 2.0), zero[:short],
              radii[:short]),
             (2, -2, 0.1, hydrogen_2p(radii), zero, radii),
             (2, 1, 0.1, hydrogen_2p(radii), zero, radii)],
            core='1s', occupation='2p(1)', target='2p')
        run = orw.read_run(run_dir, 1e-6)
        assert len(run['orbitals'][(1, -1)]['p']) == NUM_POINTS
        assert run['orbitals'][(1, -1)]['p'][short] == 0.0
        assert run['target'] == '2p'

    def test_missing_orbital_of_the_configuration(self, tmp_path):
        radii = make_grid()
        run_dir = make_run(
            tmp_path / 'H' / 'run',
            [(1, -1, 0.5, hydrogen_1s(radii), np.zeros_like(radii),
              radii)],
            occupation='1s(1) 2s(1)')
        with pytest.raises(ValueError, match='configuration'):
            orw.read_run(run_dir, 1e-8)

    def test_norm_is_checked(self, tmp_path):
        radii = make_grid()
        run_dir = make_run(
            tmp_path / 'H' / 'run',
            [(1, -1, 0.5, 1.01 * hydrogen_1s(radii),
              np.zeros_like(radii), radii)])
        with pytest.raises(ValueError, match='integrates'):
            orw.read_run(run_dir, 1e-5)

    def test_grid_of_the_record_is_checked(self, tmp_path):
        radii = make_grid()
        run_dir = make_run(
            tmp_path / 'H' / 'run',
            [(1, -1, 0.5, hydrogen_1s(radii), np.zeros_like(radii),
              radii)], h=0.04)
        with pytest.raises(ValueError, match='grid'):
            orw.read_run(run_dir, 1e-8)

    def test_extend_run(self, tmp_path):
        radii = make_grid()
        short = 400
        run_dir = make_run(
            tmp_path / 'H' / 'run',
            [(1, -1, 0.5, hydrogen_1s(radii[:short]),
              np.zeros(short), radii[:short])])
        run = orw.read_run(run_dir, 1e-8)
        orw.extend_run(run, radii)
        assert len(run['weights']) == NUM_POINTS
        norm = np.sum(run['weights'] * run['orbitals'][(1, -1)]['p']**2)
        assert norm == pytest.approx(1.0)
