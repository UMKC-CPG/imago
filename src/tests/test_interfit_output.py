## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for interFit.py, the Gaussian fitter of Grasp2K orbitals.

No test depends on a finished Grasp2K run. Each builds small driver
runs in a temporary directory from hydrogen-like functions, whose
norms, mean radii and energies are known in closed form (the helpers
that write them are those of ``test_org_radwavefn.py``).

The made-up atom used most often is filed under boron and has two
runs:

  q0_ground   a tight 1s (nuclear charge 5), which the definitions
              call core, and an occupied 2p (charge 3)
  q1_3d       the same 1s, and a 3d (charge 6) that is the run's
              target

The charges are chosen so that every function is compact enough to be
fitted well with a smallest exponent of 0.12.
"""

import math
import os
import sys
import tomllib

import numpy as np
import pytest

TESTS_DIR = os.path.dirname(__file__)
SCRIPTS_DIR = os.path.join(os.path.dirname(TESTS_DIR), 'scripts')
REPO_ROOT = os.path.dirname(os.path.dirname(TESTS_DIR))
for directory in (SCRIPTS_DIR, TESTS_DIR):
    if directory not in sys.path:
        sys.path.insert(0, directory)

import interFit as fit  # noqa: E402
import interFitrc  # noqa: E402
import org_radwavefn as orw  # noqa: E402
from test_org_radwavefn import (  # noqa: E402
    H, HP, RNT, hydrogen_1s, hydrogen_2p, make_grid, make_run)


@pytest.fixture(autouse=True)
def element_database(monkeypatch):
    """Let ElementData read the tracked source copy of elements.dat."""
    monkeypatch.setenv('IMAGO_DATA', os.path.join(REPO_ROOT, 'src',
                                                  'data'))


def hydrogen_3d(radii, charge=1.0):
    """The 3d function of a hydrogen-like atom, as P = r R."""
    return (charge**3.5 * 4.0 / (81.0 * np.sqrt(30.0)) * radii**3
            * np.exp(-charge * radii / 3.0))


def make_mesh():
    radii = make_grid()
    return {"r": radii, "rnt": RNT, "h": H, "hp": HP,
            "weights": orw.grid_weights(radii, RNT, H, HP)}


@pytest.fixture
def boron_runs(tmp_path):
    """The two runs of the made-up atom; returns the runs directory."""
    radii = make_grid()
    zero = np.zeros_like(radii)
    core = (1, -1, 12.5, hydrogen_1s(radii, 5.0), zero, radii)
    make_run(tmp_path / 'B' / 'q0_ground',
             [core,
              (2, 1, 0.3, hydrogen_2p(radii, 3.0), zero, radii),
              (2, -2, 0.3, hydrogen_2p(radii, 3.0), zero, radii)],
             core='1s', occupation='2p(1)')
    make_run(tmp_path / 'B' / 'q1_3d',
             [core,
              (3, 2, 0.1, hydrogen_3d(radii, 6.0), zero, radii),
              (3, -3, 0.1, hydrogen_3d(radii, 6.0), zero, radii)],
             core='1s', occupation='3d(1)', target='3d')
    return str(tmp_path)


def boron_data(runs_dir, **changes):
    """A definition, as the TOML of one would be read."""
    data = {
        "name": "trial", "element": "B", "runs": runs_dir,
        "exponents": {"terms": 16, "largest": 1.0e3},
        "tolerance": {"core": {"fit_error": 0.05},
                      "valence": {"fit_error": 0.05},
                      "added": {"fit_error": 0.05}},
        "orbital": [
            {"label": "1s", "run": "q0_ground", "role": "core",
             "basis": 1},
            {"label": "2p", "run": "q0_ground", "role": "valence",
             "basis": 1},
            {"label": "3d", "run": "q1_3d", "role": "valence",
             "basis": 2}]}
    data.update(changes)
    return data


@pytest.fixture
def defaults():
    return interFitrc.parameters_and_defaults()


# -- numbers and the TOML writer -----------------------------------------

class TestNumbers:
    def test_fortran_e(self):
        assert fit.fortran_e(0.12) == '    0.12000000E+00'
        assert fit.fortran_e(-155.179) == '   -0.15517900E+03'
        assert fit.fortran_e(0.0) == '    0.00000000E+00'
        assert len(fit.fortran_e(2.0e5)) == 18

    def test_fortran_e_rounds_up_into_the_next_decade(self):
        assert fit.fortran_e(0.999999999) == '    0.10000000E+01'

    def test_rounded_keeps_eight_digits(self):
        assert fit.rounded(0.123456789123) == 0.12345679

    def test_toml_values_read_back(self):
        text = "\n".join(fit.toml_pairs({
            "text": 'a "quoted" \\ name', "flag": True, "count": 3,
            "number": 1.5e-7, "list": [1.0, 2.5], "nothing": None}))
        read = tomllib.loads(text)
        assert read == {"text": 'a "quoted" \\ name', "flag": True,
                        "count": 3, "number": 1.5e-7,
                        "list": [1.0, 2.5]}


# -- 8. and 9. the fit ----------------------------------------------------

class TestFit:
    def test_a_sum_of_gaussians_is_recovered(self):
        mesh = make_mesh()
        exponents = fit.geometric_series(0.12, 1.0e3, 12)
        true = np.zeros(12)
        true[[1, 4, 7]] = [0.5, 1.5, -0.7]
        true /= np.sqrt(fit.exact_norm(exponents, 1, true))
        target = fit.evaluate_fit(mesh["r"], exponents, 1, true)
        coefficients, condition = fit.fit_group(
            mesh["r"], mesh["weights"], exponents, 1, [target], None)
        fitted = fit.evaluate_fit(mesh["r"], exponents, 1,
                                  coefficients[0])
        error = np.sqrt(np.sum(mesh["weights"] * (fitted - target)**2))
        assert error < 1e-7
        assert condition > 1.0

    @pytest.mark.parametrize('power', [1, 2, 3])
    def test_exact_norm_agrees_with_the_grid(self, power):
        mesh = make_mesh()
        exponents = fit.geometric_series(0.12, 50.0, 6)
        coefficients = np.array([0.3, -0.2, 0.9, 0.1, -0.4, 0.05])
        function = fit.evaluate_fit(mesh["r"], exponents, power,
                                    coefficients)
        on_grid = np.sum(mesh["weights"] * function**2)
        exact = fit.exact_norm(exponents, power, coefficients)
        assert on_grid == pytest.approx(exact, rel=1e-8)

    def test_cancellation_factor_of_one_sign_is_one(self):
        # With every coefficient of one sign no term of the norm is
        #   negative, so the sum of magnitudes is the sum itself.
        factor = fit.cancellation_factor(
            [0.12, 0.5, 2.0], 1, [0.3, 0.2, 0.9])
        assert factor == pytest.approx(1.0, abs=1e-14)

    def test_cancellation_factor_of_two_terms(self):
        # Two s-type terms (power 1) with coefficients 1 and -1 and
        #   exponents 1 and 2. The pair sums are 2, 3, 3 and 4, so
        ##   terms:  2^-1.5,  -3^-1.5 (twice),  4^-1.5
        same = 2.0 ** -1.5 + 4.0 ** -1.5
        cross = 2.0 * 3.0 ** -1.5
        factor = fit.cancellation_factor([1.0, 2.0], 1, [1.0, -1.0])
        assert factor == pytest.approx((same + cross) / (same - cross),
                                       rel=1e-12)

    def test_cancellation_factor_beyond_double_precision(self):
        # Two nearly equal Gaussians with opposite coefficients: the
        #   terms cancel to about one part in 1e20, which ordinary
        #   arithmetic would return as zero or as noise. To leading
        #   order the norm of the difference is (15/16) d^2 2^-1.5
        #   for exponents 1 and 1 + d (the second difference of
        #   x^-1.5 at x = 2), against four terms of 2^-1.5.
        gap = 1.0e-10
        factor = fit.cancellation_factor([1.0, 1.0 + gap], 1,
                                         [1.0, -1.0])
        assert factor == pytest.approx(4.0 / (15.0 / 16.0 * gap**2),
                                       rel=1e-6)

    def test_geometric_series(self):
        series = fit.geometric_series(0.12, 2.0e5, 21)
        assert series[0] == 0.12 and series[-1] == 2.0e5
        ratios = np.array(series[1:]) / np.array(series[:-1])
        assert np.allclose(ratios, ratios[0], rtol=1e-6)

    def test_unusable_fit_fails_instead_of_stopping(self, monkeypatch):
        # With nearly dependent exponents the coefficients can be so
        #   large and cancelling that the computed norm is not
        #   positive. That is forced here. The fit must then hand back
        #   not-a-number coefficients, which fail every limit, and
        #   must not raise: a search over many trials goes on.
        mesh = make_mesh()
        exponents = fit.geometric_series(0.12, 1.0e3, 6)
        target = hydrogen_1s(mesh["r"], 2.0)
        monkeypatch.setattr(fit, "exact_norm",
                            lambda exponents, power, values: -1.0e-3)
        coefficients, _ = fit.fit_group(
            mesh["r"], mesh["weights"], exponents, 1, [target], None)
        assert len(coefficients[0]) == 6
        assert np.all(np.isnan(coefficients[0]))
        assert fit.judge({"fit_error": math.nan, "energy_error": None,
                          "signs_target": 0, "signs_fitted": 0},
                         {"fit_error": 0.01,
                          "energy_error": None})[0] is False

    def test_widening_series(self):
        series = fit.widening_series(0.12, 1.0e5, 18, 6.0)
        assert len(series) == 18
        assert series[0] == 0.12 and series[-1] == 1.0e5
        steps = np.diff(np.log(series))
        # The steps grow by the same amount each time, and the last
        #   is `growth` times the first.
        assert np.allclose(np.diff(steps), np.diff(steps)[0], atol=1e-6)
        assert steps[-1] / steps[0] == pytest.approx(6.0, rel=1e-5)

    def test_widening_with_growth_one_is_geometric(self):
        assert fit.widening_series(0.12, 2.0e5, 21, 1.0) == pytest.approx(
            fit.geometric_series(0.12, 2.0e5, 21), rel=1e-7)
        assert fit.widening_series(0.5, 9.0, 2, 3.0) == [0.5, 9.0]


# -- 10. and 11. the energy ----------------------------------------------

class TestEnergy:
    @pytest.mark.parametrize('charge', [1.0, 3.0])
    def test_hydrogen_like_1s(self, charge):
        mesh = make_mesh()
        radii = mesh["r"]
        nuclear = np.where(radii > 0, -charge / np.where(
            radii > 0, radii, 1.0), 0.0)
        total, kinetic = fit.energy(hydrogen_1s(radii, charge), 0,
                                    nuclear, mesh)
        # The five-point derivative is good to about 4 parts in 1e7.
        assert kinetic == pytest.approx(charge**2 / 2.0, rel=1e-6)
        assert total == pytest.approx(-charge**2 / 2.0, rel=1e-6)

    def test_hydrogen_2p_has_its_centrifugal_term(self):
        mesh = make_mesh()
        radii = mesh["r"]
        nuclear = np.where(radii > 0, -1.0 / np.where(
            radii > 0, radii, 1.0), 0.0)
        total, kinetic = fit.energy(hydrogen_2p(radii), 1, nuclear,
                                    mesh)
        assert kinetic == pytest.approx(0.125, rel=5e-6)
        assert total == pytest.approx(-0.125, rel=5e-6)

    def test_derivative_of_a_fitted_function(self):
        mesh = make_mesh()
        radii = mesh["r"]
        exponents = np.array([0.2, 1.0, 5.0])
        coefficients = np.array([0.4, 0.5, 0.2])
        function = fit.evaluate_fit(radii, exponents, 1, coefficients)
        gaussians = np.exp(-np.outer(radii**2, exponents))
        exact = gaussians @ coefficients - 2.0 * radii**2 * (
            gaussians @ (coefficients * exponents))
        numerical = fit.derivative(function, mesh)
        assert np.max(np.abs(numerical - exact)) < 5e-5

    def test_potential_of_one_hydrogen_electron(self, tmp_path):
        radii = make_grid()
        run_dir = make_run(
            tmp_path / 'H' / 'q0_ground',
            [(1, -1, 0.5, hydrogen_1s(radii), np.zeros_like(radii),
              radii)])
        run = orw.read_run(run_dir, 1e-8)
        # Zero nuclear charge leaves the electrons' own potential.
        values = fit.potential(run, 0.0)
        inside = (radii > 1e-3) & (radii < 20.0)
        r = radii[inside]
        hartree = 1.0 / r - np.exp(-2.0 * r) * (1.0 + 1.0 / r)
        exchange = -np.cbrt(3.0 * np.exp(-2.0 * r) / np.pi**2)
        assert np.max(np.abs(values[inside] - hartree - exchange)) < 1e-6
        nuclear_only = fit.potential(run, 2.0) - values
        assert np.allclose(nuclear_only[inside], -2.0 / r)


# -- 12. compression -----------------------------------------------------

class TestCompression:
    def test_cutoff(self):
        mesh = make_mesh()
        radii, weights = mesh["r"], mesh["weights"]
        original = hydrogen_2p(radii)
        rule = {"multiple": 2.0, "power": 4.0}
        changed = fit.compress_cutoff(radii, weights, original, rule,
                                      5.0)
        assert np.sum(weights * changed**2) == pytest.approx(1.0)
        assert (np.sum(weights * changed**2 * radii)
                < np.sum(weights * original**2 * radii))
        # Far inside the cutoff radius the shape is untouched.
        near = (radii > 0.01) & (radii < 0.2)
        ratio = changed[near] / original[near]
        assert np.allclose(ratio, ratio[0], rtol=1e-6)
        assert ratio[0] > 1.0

    def test_none(self):
        function = np.arange(5.0)
        assert fit.compress_none(None, None, function, {}, 1.0) is function

    def test_which_orbitals_are_compressed(self, boron_runs, defaults):
        for applies_to, expected in (("valence", [False, True, True]),
                                     ("added", [False, False, True]),
                                     ("none", [False, False, False])):
            definition = fit.validate(boron_data(
                boron_runs, compression={"applies_to": applies_to}),
                defaults)
            _, items, radius = fit.load_functions(definition)
            assert [item["compressed"] for item in items] == expected
            assert [item["class"] for item in items] == [
                "core", "valence", "added"]
            # The valence radius is that of the occupied 2p: 5 / 3.
            assert radius == pytest.approx(5.0 / 3.0, abs=1e-6)

    def test_an_orbital_can_have_its_own_compression(self, boron_runs,
                                                     defaults):
        data = boron_data(boron_runs)
        data["orbital"][2]["compression"] = {"multiple": 1.0}
        definition = fit.validate(data, defaults)
        own = definition["orbitals"][2]["compression"]
        assert own["multiple"] == 1.0
        assert own["power"] == definition["compression"]["power"]
        _, items, _ = fit.load_functions(definition)
        tighter = orw.mean_radius(make_mesh(), items[2]["target"])
        definition = fit.validate(boron_data(boron_runs), defaults)
        _, items, _ = fit.load_functions(definition)
        assert tighter < orw.mean_radius(make_mesh(), items[2]["target"])


# -- 13. judging ----------------------------------------------------------

class TestJudge:
    record = {"fit_error": 0.01, "energy_error": -0.002,
              "signs_target": 1, "signs_fitted": 1}

    def test_each_limit_alone(self):
        assert fit.judge(self.record, {"fit_error": 0.02,
                                       "energy_error": None}) == (
            True, 0.5)
        assert fit.judge(self.record, {"fit_error": 0.005,
                                       "energy_error": None})[0] is False
        passed, ratio = fit.judge(self.record, {
            "fit_error": None, "energy_error": 0.004})
        assert passed and ratio == pytest.approx(0.5)

    def test_both_limits(self):
        passed, ratio = fit.judge(self.record, {
            "fit_error": 0.02, "energy_error": 0.001})
        assert not passed and ratio == pytest.approx(2.0)

    def test_no_limit(self):
        assert fit.judge(self.record, {"fit_error": None,
                                       "energy_error": None}) == (
            True, 0.0)

    def test_sign_changes_must_match(self):
        record = dict(self.record, signs_fitted=3)
        assert fit.judge(record, {"fit_error": None,
                                  "energy_error": None})[0] is False

    def test_a_measure_that_is_not_a_number_fails(self):
        record = dict(self.record, energy_error=float('nan'))
        assert fit.judge(record, {"fit_error": 0.02,
                                  "energy_error": 0.01})[0] is False

    def test_sign_changes(self):
        function = np.array([0.0, 1.0, 0.5, -1e-6, 0.5, -1.0, -0.5])
        assert fit.sign_changes(function, 1e-3) == 1
        assert fit.sign_changes(function, 1e-9) == 3


# -- 14. the search -------------------------------------------------------

class TestSearch:
    def run_search(self, definition):
        runs, items, _ = fit.load_functions(definition)
        mesh = make_mesh()
        potentials = {name: fit.potential(run, 5.0)
                      for name, run in runs.items()}
        return fit.search(items, definition, mesh, potentials), items

    def test_smallest_passing_count(self, boron_runs, defaults):
        data = boron_data(boron_runs, exponents={
            "terms": [4, 20], "largest": [1.0e2, 1.0e4],
            "largest_trials": 5})
        best, _ = self.run_search(fit.validate(data, defaults))
        assert best["passed"]
        count = best["terms_by_l"][0]
        assert 4 <= count < 20
        # One term fewer does not pass at any trial largest exponent.
        data["exponents"]["terms"] = count - 1
        fewer = [self.run_search(fit.validate(dict(
            data, exponents=dict(data["exponents"], largest=value)),
            defaults))[0]["passed"]
            for value in np.logspace(2, 4, 5)]
        assert not any(fewer)
        # The counts never increase from s to f.
        counts = best["terms_by_l"]
        assert counts[0] >= counts[1] >= counts[2] >= counts[3] == 0
        assert counts[2] < counts[0]

    def test_fixed_basis_is_fitted_once(self, boron_runs, defaults):
        best, _ = self.run_search(fit.validate(boron_data(boron_runs),
                                               defaults))
        assert best["terms_by_l"] == [16, 16, 16, 0]
        assert best["exponents"][-1] == 1.0e3

    def test_explicit_series(self, boron_runs, defaults):
        values = fit.geometric_series(0.12, 1.0e3, 14)
        data = boron_data(boron_runs, exponents={
            "series": "explicit", "values": values,
            "terms_by_l": [14, 12, 8, 0]})
        best, _ = self.run_search(fit.validate(data, defaults))
        assert best["exponents"] == values
        assert best["terms_by_l"] == [14, 12, 8, 0]
        assert len(best["results"][2]["coefficients"]) == 8

    def test_widening_series_is_searched(self, boron_runs, defaults):
        data = boron_data(boron_runs, exponents={
            "series": "widening", "terms": [4, 20], "largest": 1.0e3,
            "growth": [1.0, 4.0], "growth_trials": 3})
        best, _ = self.run_search(fit.validate(data, defaults))
        assert best["passed"]
        assert best["largest_used"] == 1.0e3
        assert any(best["growth_used"] == pytest.approx(value)
                   for value in (1.0, 2.0, 4.0))
        assert best["exponents"] == fit.widening_series(
            0.12, 1.0e3, best["terms_by_l"][0], best["growth_used"])
        # It needs no more exponents than the geometric series, which
        #   is among its trials (growth 1).
        data["exponents"] = {"series": "geometric", "terms": [4, 20],
                             "largest": 1.0e3}
        geometric, _ = self.run_search(fit.validate(data, defaults))
        assert geometric["growth_used"] is None
        assert best["terms_by_l"][0] <= geometric["terms_by_l"][0]

    def test_growth_is_checked(self, boron_runs, defaults):
        for growth in (0.5, [0.5, 2.0], [3.0, 2.0], "wide"):
            with pytest.raises(ValueError):
                fit.validate(boron_data(boron_runs, exponents={
                    "series": "widening", "growth": growth}), defaults)
        geometric = fit.validate(boron_data(boron_runs, exponents={
            "series": "geometric"}), defaults)
        assert "growth" not in geometric["exponents"]

    def test_limits_that_cannot_be_met(self, boron_runs, defaults):
        data = boron_data(boron_runs, tolerance={
            "core": {"fit_error": 1e-14}})
        best, _ = self.run_search(fit.validate(data, defaults))
        assert not best["passed"]
        assert "1s" in best["failing"]


# -- 15. the definition ---------------------------------------------------

class TestDefinition:
    def test_unknown_key(self, boron_runs, defaults):
        with pytest.raises(ValueError, match='not a field'):
            fit.validate(boron_data(boron_runs, smalest=0.1), defaults)
        data = boron_data(boron_runs)
        data["exponents"]["smalest"] = 0.1
        with pytest.raises(ValueError, match='not a field'):
            fit.validate(data, defaults)

    def test_unknown_method(self, boron_runs, defaults):
        with pytest.raises(ValueError, match='not one of'):
            fit.validate(boron_data(
                boron_runs, compression={"method": "squeeze"}), defaults)

    def test_core_orbital_must_be_in_the_minimal_basis(self, boron_runs,
                                                       defaults):
        data = boron_data(boron_runs)
        data["orbital"][0]["basis"] = 2
        with pytest.raises(ValueError, match='basis 1'):
            fit.validate(data, defaults)

    @pytest.mark.parametrize('bad', ['../escape', 'a/b', '..', 'a b',
                                     ''])
    def test_names_cannot_hold_a_path(self, boron_runs, defaults, bad):
        with pytest.raises(ValueError):
            fit.validate(boron_data(boron_runs, name=bad), defaults)
        data = boron_data(boron_runs)
        data["orbital"][1]["run"] = bad
        with pytest.raises(ValueError):
            fit.validate(data, defaults)

    def test_unknown_element(self, boron_runs, defaults):
        with pytest.raises(ValueError, match='not an element'):
            fit.validate(boron_data(boron_runs, element="Xx"), defaults)

    def test_repeated_orbital(self, boron_runs, defaults):
        data = boron_data(boron_runs)
        data["orbital"].append(dict(data["orbital"][1]))
        with pytest.raises(ValueError, match='twice'):
            fit.validate(data, defaults)

    def test_explicit_series_is_checked(self, boron_runs, defaults):
        for values, counts in (([1.0, 0.5], [2, 2, 0, 0]),
                               ([0.5, 1.0], [3, 2, 0, 0]),
                               ([0.5, 1.0], [2, 1, 2, 0])):
            with pytest.raises(ValueError):
                fit.validate(boron_data(boron_runs, exponents={
                    "series": "explicit", "values": values,
                    "terms_by_l": counts}), defaults)

    def test_written_and_read_again_is_unchanged(self, boron_runs,
                                                 defaults, tmp_path):
        data = boron_data(boron_runs, rcond=1e-12)
        data["orbital"][2]["compression"] = {"multiple": 1.5}
        data["tolerance"] = {"core": {"energy_error": 0.002}}
        definition = fit.validate(data, defaults)
        path = tmp_path / 'written.toml'
        fit.write_definition(definition, str(path))
        # Different defaults must not matter: the file is complete.
        other = dict(defaults, kind="two_component", norm_limit=1.0)
        other["tolerance"] = {}
        assert fit.load_definition(str(path), other) == definition

    def test_rule_definition(self, boron_runs, defaults):
        isotopes = os.path.join(REPO_ROOT, 'src', 'data',
                                'isotopes.dat')
        definition = fit.rule_definition(
            'B', 'FB', 1, dict(defaults, runs=boron_runs, name=None),
            isotopes)
        chosen = {orbital["label"]: (orbital["run"], orbital["role"],
                                     orbital["basis"])
                  for orbital in definition["orbitals"]}
        # With no name given the basis is named after its element, in
        #   lower case: the file name a basis set directory needs.
        assert definition["name"] == "b"
        assert chosen["1s"] == ("q0_ground", "core", 1)
        assert chosen["2p"] == ("q0_ground", "valence", 1)
        # 2s holds no electron in the made-up neutral atom.
        assert chosen["2s"] == ("q1_2s", "valence", 1)
        assert chosen["3p"] == ("q1_3p", "valence", 2)
        labels = [orbital["label"] for orbital in definition["orbitals"]]
        assert labels == sorted(
            labels, key=lambda label: orw.parse_label(label)[::-1])


# -- 16. to 19. what is written -------------------------------------------

class TestOutput:
    @pytest.fixture
    def written(self, boron_runs, defaults, tmp_path, monkeypatch):
        """Run the fitter on the made-up atom in an empty directory."""
        out_dir = tmp_path / 'out'
        out_dir.mkdir()
        monkeypatch.chdir(out_dir)
        definition_path = tmp_path / 'boron.toml'
        definition = fit.validate(boron_data(boron_runs, exponents={
            "terms": [8, 20], "largest": 1.0e3}), defaults)
        fit.write_definition(definition, str(definition_path))
        status = fit.main(['--definition', str(definition_path)],
                          defaults=defaults)
        return status, out_dir

    def test_files_and_status(self, written):
        status, out_dir = written
        assert status == 0
        assert sorted(path.name for path in out_dir.iterdir()) == [
            'trial.definition.toml', 'trial.fit.toml', 'trial.wf',
            'trial_nocore.wf']

    def test_wf_layout(self, written):
        lines = (written[1] / 'trial.wf').read_text().splitlines()
        assert lines[0] == 'NUM_ALPHA_S_P_D_F'
        counts = [int(field) for field in lines[1].split()]
        assert len(lines[1]) == 32 and counts[3] == 0
        assert counts[0] >= counts[1] >= counts[2] > 0
        assert lines[2] == 'ALPHAS'
        alpha_lines = -(-counts[0] // 4)
        alphas = [float(field) for line in lines[3:3 + alpha_lines]
                  for field in line.split()]
        assert len(alphas) == counts[0] and alphas == sorted(alphas)
        assert all(len(line) == 72 for line in lines[3:2 + alpha_lines])
        at = 3 + alpha_lines
        assert lines[at] == 'NUM_CORE_RADIAL_FNS'
        assert lines[at + 1].split() == ['1', '1', '1']
        assert lines[at + 2] == 'NL_RADIAL_FUNCTIONS'
        assert lines[at + 3].split() == ['1', '1']
        assert lines[at + 4].split() == ['1', '0', '0', '2', '1']
        at += 5 + alpha_lines
        assert lines[at] == 'NUM_VALE_RADIAL_FNS'
        assert lines[at + 1].split() == ['1', '2', '2']
        assert lines[at + 2] == 'NL_RADIAL_FUNCTIONS'
        assert lines[at + 3].split() == ['1', '1']
        assert lines[at + 4].split() == ['2', '1', '2', '6', '1']
        at += 5 + -(-counts[1] // 4)
        assert lines[at].split() == ['1', '2']
        assert lines[at + 1].split() == ['3', '2', '4', '10', '1']
        assert len(lines) == at + 2 + -(-counts[2] // 4)

    def test_makeinput_counts_the_states(self, written):
        makeinput = pytest.importorskip('makeinput')
        lines = (written[1] / 'trial.wf').read_text().splitlines(True)
        counts = [int(field) for field in lines[1].split()]
        term_lines = [-(-count // 4) for count in counts]
        core_at = 3 + term_lines[0]
        assert makeinput._get_orbital_states(
            lines, core_at + 2, 1, term_lines) == [0, 1, 1, 1]
        skip = makeinput._count_orbital_lines(lines, core_at + 2, 1,
                                              term_lines)
        vale_at = core_at + 2 + skip
        assert lines[vale_at].strip() == 'NUM_VALE_RADIAL_FNS'
        assert makeinput._get_orbital_states(
            lines, vale_at + 2, 2, term_lines) == [0, 3, 8, 8]

    def test_nocore_file(self, written):
        lines = (written[1] / 'trial_nocore.wf').read_text().splitlines()
        at = lines.index('NUM_CORE_RADIAL_FNS')
        assert lines[at + 1].split() == ['0', '0', '0']
        assert lines[at + 2] == 'NUM_VALE_RADIAL_FNS'
        assert lines[at + 3].split() == ['2', '3', '3']
        assert lines.count('NL_RADIAL_FUNCTIONS') == 1
        assert lines[at + 6].split() == ['1', '0', '0', '2', '1']

    def test_coefficients_give_unit_norm(self, written):
        record = tomllib.loads((written[1] / 'trial.fit.toml').read_text())
        exponents = record["exponents"]["values"]
        for orbital in record["orbital"]:
            _, ang_mom = orw.parse_label(orbital["label"])
            coefficients = np.array(orbital["coefficients"])
            used = exponents[:len(coefficients)]
            assert fit.exact_norm(used, ang_mom + 1, coefficients) == (
                pytest.approx(1.0, abs=1e-6))
            assert orbital["grid_norm"] == pytest.approx(1.0, abs=1e-6)
            # The factor is recorded for every orbital, and cannot be
            #   below 1: a sum is never larger than its magnitudes.
            assert orbital["cancellation"] >= 1.0

    def test_fit_record(self, written):
        record = tomllib.loads((written[1] / 'trial.fit.toml').read_text())
        assert record["fit"]["passed"] is True
        assert record["fit"]["failing"] == []
        # The code is identified by its git version, a text that is
        #   "unknown" where git cannot answer.
        assert record["fit"]["fitter_version"] == fit.source_version()
        assert record["fit"]["fitter_version"] != ""
        assert [run["name"] for run in record["run"]] == [
            'q0_ground', 'q1_3d']
        assert all(run["converged"] for run in record["run"])
        assert record["definition"]["name"] == "trial"
        assert [o["class"] for o in record["orbital"]] == [
            'core', 'valence', 'added']
        assert record["compression"]["valence_radius"] == pytest.approx(
            5.0 / 3.0, abs=1e-6)
        added = record["orbital"][2]
        assert added["compressed"] is True
        assert added["radius_target"] < added["radius_original"]
        assert added["energy_error"] == pytest.approx(
            added["energy_fitted"] - added["energy_target"])
        # No two functions of the made-up atom share an angular
        #   momentum, so there is no overlap to report.
        assert record.get("overlap", []) == []

    def test_written_definition_repeats_the_fit(self, written, defaults,
                                                tmp_path, monkeypatch):
        first = (written[1] / 'trial.wf').read_text()
        again = tmp_path / 'again'
        again.mkdir()
        monkeypatch.chdir(again)
        status = fit.main(
            ['--definition', str(written[1] / 'trial.definition.toml')],
            defaults=dict(defaults, tolerance={}))
        assert status == 0
        assert (again / 'trial.wf').read_text() == first

    def test_tolerance_not_met_gives_status_one(self, boron_runs,
                                                defaults, tmp_path,
                                                monkeypatch):
        monkeypatch.chdir(tmp_path)
        path = tmp_path / 'strict.toml'
        fit.write_definition(fit.validate(boron_data(
            boron_runs, tolerance={"core": {"fit_error": 1e-14}}),
            defaults), str(path))
        assert fit.main(['--definition', str(path)],
                        defaults=defaults) == 1
        record = tomllib.loads((tmp_path / 'trial.fit.toml').read_text())
        assert record["fit"]["passed"] is False
        assert "1s" in record["fit"]["failing"]
        assert (tmp_path / 'trial.wf').is_file()

    def test_name_defaults_to_the_element_in_lower_case(
            self, boron_runs, defaults):
        """A definition that states no name is named after its
        element, in the table's own lower-case spelling, whatever
        letter case the definition used; a stated name is kept."""
        unnamed = boron_data(boron_runs)
        del unnamed["name"]
        unnamed["element"] = "B"
        unnamed_defaults = dict(defaults, name=None)
        assert fit.validate(unnamed, unnamed_defaults)["name"] == "b"
        assert fit.validate(boron_data(boron_runs),
                            unnamed_defaults)["name"] == "trial"

    def test_options_override_the_definition(self, boron_runs, defaults,
                                             tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        path = tmp_path / 'base.toml'
        fit.write_definition(fit.validate(boron_data(boron_runs),
                                          defaults), str(path))
        status = fit.main(
            ['--definition', str(path), '--name', 'other',
             '--smallest', '0.2', '--terms', '12', '--multiple', '3',
             '--applies-to', 'added', '--write-definition'],
            defaults=defaults)
        assert status == 0
        assert not (tmp_path / 'other.wf').exists()
        read = tomllib.loads(
            (tmp_path / 'other.definition.toml').read_text())
        assert read["exponents"]["smallest"] == 0.2
        assert read["exponents"]["terms"] == 12
        assert read["compression"]["multiple"] == 3.0
        assert read["compression"]["applies_to"] == "added"

    def test_requests_that_cannot_be_carried_out(self, boron_runs,
                                                 defaults, tmp_path,
                                                 monkeypatch, capsys):
        monkeypatch.chdir(tmp_path)
        assert fit.main(['B', 'FB'], defaults=defaults) == 2
        assert 'no default charge' in capsys.readouterr().err
        assert fit.main([], defaults=defaults) == 2
        assert fit.main(['--definition', 'absent.toml'],
                        defaults=defaults) == 2

    def test_no_basis_file_for_other_kinds(self, boron_runs, defaults,
                                           tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        path = tmp_path / 'two.toml'
        fit.write_definition(fit.validate(boron_data(
            boron_runs, kind="two_component"), defaults), str(path))
        assert fit.main(['--definition', str(path)],
                        defaults=defaults) in (0, 1)
        assert not (tmp_path / 'trial.wf').exists()
        record = tomllib.loads((tmp_path / 'trial.fit.toml').read_text())
        assert [o["label"] for o in record["orbital"]] == [
            '1s', '2p-', '2p', '3d-', '3d']


class TestUnconvergedRuns:
    def make(self, tmp_path):
        radii = make_grid()
        make_run(tmp_path / 'H' / 'q0_ground',
                 [(1, -1, 0.5, hydrogen_1s(radii), np.zeros_like(radii),
                   radii)], converged=False)
        return {"name": "h", "element": "H", "runs": str(tmp_path),
                "orbital": [{"label": "1s", "run": "q0_ground",
                             "role": "valence", "basis": 1}]}

    def test_refused(self, tmp_path, defaults):
        definition = fit.validate(self.make(tmp_path), defaults)
        with pytest.raises(ValueError, match='did not converge'):
            fit.load_functions(definition)

    def test_accepted_by_name(self, tmp_path, defaults):
        data = self.make(tmp_path)
        data["orbital"][0]["accept_unconverged"] = True
        _, items, _ = fit.load_functions(fit.validate(data, defaults))
        assert len(items) == 1

    def test_missing_run(self, tmp_path, defaults):
        data = self.make(tmp_path)
        data["orbital"][0]["run"] = "q1_ground"
        with pytest.raises(ValueError, match='no finished run'):
            fit.load_functions(fit.validate(data, defaults))
