## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for basisQuality.py, the report on the radial functions of a
basis (DESIGN 26; PSEUDOCODE 52.14).

What is being tested
--------------------
The report reads a basis and states, for each radial function, where
its nodes are, where the electron is most likely and where it is on
average, how far the function reaches, and how many bends it has; it
compares a function with a reference; and it lists the measures that
crossed a limit.  Each test below gives the program a function for
which the answer is known in advance and can be written down:

  - one Gaussian, r^(l+1) exp(-a r^2), whose peak, mean radius and
    inflections are closed formulas;
  - the difference of two Gaussians, which has one node at a radius
    that follows from setting the two terms equal;
  - a wide Gaussian with a much narrower one added, which has a
    shoulder near the nucleus and therefore two bends more than a
    single Gaussian;
  - a function compared with itself, for which the overlap is 1, the
    distance 0, and the share "left outside" exactly the 1% that its
    own 99% radius leaves outside.

The functions here are P(r) = r R(r), as in the program: P(r)^2 dr is
the probability of finding the electron between r and r + dr.

No compiled program is needed, and nothing is read from an
installation: the made-up Grasp2K runs come from the helpers of
test_org_radwavefn.py, and the default limits from the tracked
resource file.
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

import basisQuality as bq  # noqa: E402
import basisQualityrc  # noqa: E402
import interFit as fit  # noqa: E402
import interFitrc  # noqa: E402
import org_radwavefn as orw  # noqa: E402
from test_org_radwavefn import (  # noqa: E402
    H, HP, RNT, hydrogen_1s, make_grid, make_run)

pytestmark = pytest.mark.unit


# Limits on the accuracy of the program itself, set from the first
#   run of these tests (2026-12-21).  A radius found by a search (a
#   node, a peak, an inflection) is refined on the closed form of the
#   function and is good to rounding.  A radius that encloses a share
#   of the electron is taken from the integral on the search grid,
#   interpolated by a straight line between two of its points, and is
#   good to about one part in 100,000 (the largest departure measured
#   was 6e-6, for the 99% radius of a p function).
SEARCH_TOLERANCE = 1.0e-9
ENCLOSING_TOLERANCE = 2.0e-5
GRID_NORM_LIMIT = 1.0e-11


@pytest.fixture(autouse=True)
def element_database(monkeypatch):
    """Let ElementData read the tracked source copy of elements.dat."""
    monkeypatch.setenv('IMAGO_DATA', os.path.join(REPO_ROOT, 'src',
                                                  'data'))


@pytest.fixture
def limits():
    """The default limits, as the program would use them."""
    return dict(basisQualityrc.parameters_and_defaults())


def make_function(principal, ang_mom, exponents, coefficients, **more):
    """Build a function as the program holds one, scaled to unit norm.

    The function is r^(l+1) * sum_k c_k exp(-a_k r^2).
    """
    exponents = np.array(exponents, dtype=float)
    coefficients = np.array(coefficients, dtype=float)
    norm = fit.exact_norm(exponents, ang_mom + 1, coefficients)
    function = {"n": principal, "l": ang_mom, "two_j": 0,
                "role": "valence", "basis": 1, "exponents": exponents,
                "coefficients": coefficients / math.sqrt(norm),
                "energy": None, "small_weight": None}
    function.update(more)
    return function


def single_gaussian(ang_mom, exponent):
    """The lowest function of an angular momentum: one Gaussian."""
    return make_function(ang_mom + 1, ang_mom, [exponent], [1.0])


def enclosing_radius_by_plain_sum(function, share):
    """The radius enclosing a share of the electron, found without
    the program's grid or its integration rule: P^2 summed on a fine
    grid evenly spaced in r, with the trapezoid rule."""
    last = 12.0 / math.sqrt(function["exponents"][0])
    radii = np.linspace(0.0, last, 400001)
    density = fit.evaluate_fit(radii, function["exponents"],
                               function["l"] + 1,
                               function["coefficients"]) ** 2
    step = radii[1] - radii[0]
    running = np.concatenate(([0.0], np.cumsum(
        0.5 * step * (density[:-1] + density[1:]))))
    return float(np.interp(share * running[-1], running, radii))


# ---------------------------------------------------------------------
# Closed forms.
# ---------------------------------------------------------------------

class TestClosedForms:
    def test_moment_of_known_cases(self):
        """integral of exp(-s r^2) is sqrt(pi/s)/2; of r exp(-s r^2)
        is 1/(2s)."""
        assert bq.moment(0, 2.0) == pytest.approx(
            0.5 * math.sqrt(math.pi / 2.0), rel=1e-14)
        assert bq.moment(1, 2.0) == pytest.approx(0.25, rel=1e-14)

    @pytest.mark.parametrize("ang_mom", [0, 1, 2, 3])
    def test_pair_integral_is_the_fitters_norm(self, ang_mom):
        """The program's own double sum and the fitter's routine must
        give the same norm, or the two programs would disagree."""
        function = make_function(ang_mom + 2, ang_mom,
                                 [0.3, 1.1, 4.0, 15.0],
                                 [1.0, -2.0, 1.5, 0.4])
        assert bq.pair_integral(function, function, 0) == pytest.approx(
            bq.exact_norm(function), rel=1e-14)
        assert bq.exact_norm(function) == pytest.approx(1.0, rel=1e-13)

    def test_derivatives_against_differences(self):
        """dP/dr of the closed form against a central difference."""
        function = make_function(3, 1, [0.2, 0.9, 5.0], [1.0, -1.3, 0.7])
        radii = np.array([0.05, 0.4, 1.3, 2.9])
        step = 1.0e-6
        slope = (bq.evaluate(function, radii + step)["P"]
                 - bq.evaluate(function, radii - step)["P"]) / (2 * step)
        assert bq.evaluate(function, radii)["P1"] == pytest.approx(
            slope, rel=1e-7)
        # The curvature: P'' = r^(l-1) * B2, checked the same way.
        curve = (bq.evaluate(function, radii + step)["P1"]
                 - bq.evaluate(function, radii - step)["P1"]) / (2 * step)
        b_2 = bq.evaluate(function, radii)["B2"]
        assert radii ** (function["l"] - 1) * b_2 == pytest.approx(
            curve, rel=1e-6)


# ---------------------------------------------------------------------
# One Gaussian: every measure is a formula.
# ---------------------------------------------------------------------

@pytest.mark.parametrize("ang_mom", [0, 1, 2, 3])
@pytest.mark.parametrize("exponent", [0.12, 7.5])
class TestSingleGaussian:
    def test_no_node_one_peak_at_the_known_radius(self, ang_mom,
                                                  exponent, limits):
        """P = r^m exp(-a r^2) with m = l + 1 has no node, and dP/dr
        vanishes at r = sqrt(m / (2a))."""
        record, _ = bq.analyse_function(
            single_gaussian(ang_mom, exponent), limits)
        assert record["nodes"] == []
        assert record["significant_nodes"] == []
        assert record["expected_nodes"] == 0
        assert record["lobe_weights"] == pytest.approx([1.0], abs=1e-12)
        assert len(record["peaks"]) == 1
        assert record["peak_radius"] == pytest.approx(
            math.sqrt((ang_mom + 1) / (2.0 * exponent)),
            rel=SEARCH_TOLERANCE)

    def test_mean_radius(self, ang_mom, exponent, limits):
        """The integral of P^2 r, over the integral of P^2, is
        Gamma(l + 2) / (Gamma(l + 3/2) sqrt(2a))."""
        record, _ = bq.analyse_function(
            single_gaussian(ang_mom, exponent), limits)
        expected = math.gamma(ang_mom + 2) / (
            math.gamma(ang_mom + 1.5) * math.sqrt(2.0 * exponent))
        assert record["mean_radius"] == pytest.approx(expected, rel=1e-13)
        assert record["norm"] == pytest.approx(1.0, rel=1e-13)

    def test_inflections(self, ang_mom, exponent, limits):
        """The curvature of r^m exp(-a r^2) vanishes where

            m (m - 1)  -  (4m + 2) a r^2  +  4 a^2 r^4  =  0 .

        For l = 0 (m = 1) one root is r = 0, which is not counted, and
        the other is sqrt(3 / (2a)).  For l > 0 both roots count: an
        inner turning point and an outer one."""
        power = ang_mom + 1
        record, _ = bq.analyse_function(
            single_gaussian(ang_mom, exponent), limits)
        middle = 4 * power + 2
        root = math.sqrt(middle**2 - 16.0 * power * (power - 1))
        expected = [math.sqrt((middle + sign * root) / (8.0 * exponent))
                    for sign in (-1.0, 1.0)]
        expected = [radius for radius in expected if radius > 0.0]
        assert record["expected_inflections"] == len(expected)
        assert record["inflections"] == pytest.approx(
            expected, rel=SEARCH_TOLERANCE)

    def test_enclosing_radii_and_grid_accuracy(self, ang_mom, exponent,
                                               limits):
        """r50, r90 and r99 against a plain sum on a grid in r that
        shares nothing with the program's grid or rule."""
        function = single_gaussian(ang_mom, exponent)
        record, _ = bq.analyse_function(function, limits)
        assert record["grid_norm_error"] < GRID_NORM_LIMIT
        for key, share in (("r50", 0.50), ("r90", 0.90), ("r99", 0.99)):
            assert record[key] == pytest.approx(
                enclosing_radius_by_plain_sum(function, share),
                rel=ENCLOSING_TOLERANCE)
        assert record["r50"] < record["r90"] < record["r99"]

    def test_a_single_gaussian_is_its_own_widest(self, ang_mom,
                                                 exponent, limits):
        """The reach is stated against the widest Gaussian of the
        function's list; for one Gaussian that is the function."""
        record, _ = bq.analyse_function(
            single_gaussian(ang_mom, exponent), limits)
        assert record["reach_mean"] == pytest.approx(1.0, rel=1e-12)
        assert record["reach_r99"] == pytest.approx(1.0, rel=1e-12)
        assert record["cancellation"] == pytest.approx(1.0, rel=1e-12)

    def test_tail_falls_ever_faster(self, ang_mom, exponent, limits):
        """-(dP/dr)/P of r^m exp(-a r^2) is 2 a r - m / r, which
        grows with r: the mark of a Gaussian tail."""
        record, _ = bq.analyse_function(
            single_gaussian(ang_mom, exponent), limits)
        for key, radius in (("fall_at_r90", record["r90"]),
                            ("fall_at_r99", record["r99"])):
            assert record[key] == pytest.approx(
                2.0 * exponent * radius - (ang_mom + 1) / radius,
                rel=1e-10)
        assert record["fall_at_r99"] > record["fall_at_r90"]


# ---------------------------------------------------------------------
# Nodes and lobes.
# ---------------------------------------------------------------------

class TestNodes:
    def test_difference_of_two_gaussians_has_one_known_node(self,
                                                            limits):
        """r (exp(-a r^2) - b exp(-c r^2)) with b > 1 and c > a is
        zero where exp((c - a) r^2) = b, at r = sqrt(ln b / (c - a)).
        This is the shape of a 2s orbital: negative near the nucleus,
        positive outside."""
        function = make_function(2, 0, [0.4, 3.0], [1.0, -4.0])
        record, _ = bq.analyse_function(function, limits)
        assert record["nodes"] == pytest.approx(
            [math.sqrt(math.log(4.0) / 2.6)], rel=SEARCH_TOLERANCE)
        assert record["significant_nodes"] == record["nodes"]
        assert record["expected_nodes"] == 1
        assert sum(record["lobe_weights"]) == pytest.approx(1.0,
                                                            abs=1e-12)
        assert all(weight > 1.0e-3 for weight in record["lobe_weights"])
        # Two lobes, so two peaks; the node lies between them.
        assert len(record["peaks"]) == 2
        assert record["peaks"][0] < record["nodes"][0] < record["peaks"][1]

    def test_a_node_in_the_far_tail_is_found_but_not_counted(self,
                                                             limits):
        """r (exp(-r^2) - 1e-8 exp(-r^2 / 2)) changes sign where the
        second term, which falls more slowly, overtakes the first: at
        r = sqrt(2 ln 1e8), about 6.07 Bohr.  The lobe beyond it holds
        about 1e-16 of the electron, so the node is real and
        meaningless."""
        function = make_function(1, 0, [0.5, 1.0], [-1.0e-8, 1.0])
        record, _ = bq.analyse_function(function, limits)
        assert record["nodes"] == pytest.approx(
            [math.sqrt(2.0 * math.log(1.0e8))], rel=1e-7)
        assert record["lobe_weights"][1] < limits["lobe_weight"]
        assert record["significant_nodes"] == []
        assert all(finding["kind"] != "nodes" for finding in
                   bq.collect_findings({"records": [record], "order": []},
                                       limits))

    def test_a_far_tail_node_beside_a_real_one(self, limits):
        """The 2s-like function above with a third, very wide and
        very small term of opposite sign.  That term outlasts the
        others and makes a second node, at about 8.5 Bohr, beyond
        which almost nothing of the electron lies.  Two nodes are
        reported; one is significant; and one is what a 2s should
        have, so there is no finding."""
        function = make_function(2, 0, [0.2, 0.4, 3.0],
                                 [-1.0e-7, 1.0, -4.0])
        record, _ = bq.analyse_function(function, limits)
        assert len(record["nodes"]) == 2
        assert record["nodes"][1] > 8.0
        assert record["lobe_weights"][2] < limits["lobe_weight"]
        assert record["significant_nodes"] == record["nodes"][:1]
        assert all(finding["kind"] != "nodes" for finding in
                   bq.collect_findings({"records": [record], "order": []},
                                       limits))

    def test_a_missing_node_is_a_finding(self, limits):
        """A function labelled 2s that has no node."""
        function = make_function(2, 0, [0.4], [1.0])
        record, _ = bq.analyse_function(function, limits)
        kinds = [finding["kind"] for finding in bq.collect_findings(
            {"records": [record], "order": []}, limits)]
        assert "nodes" in kinds


# ---------------------------------------------------------------------
# Bends.
# ---------------------------------------------------------------------

def count_curvature_sign_changes(function, threshold):
    """Count the sign changes of the curvature of P independently of
    the program: second differences of P on a fine grid in r, looked
    at only where |P| is above the threshold times its largest."""
    last = 10.0 / math.sqrt(function["exponents"][0])
    radii = np.linspace(1.0e-4, last, 400001)
    values = fit.evaluate_fit(radii, function["exponents"],
                              function["l"] + 1, function["coefficients"])
    second = values[:-2] - 2.0 * values[1:-1] + values[2:]
    kept = second[np.abs(values[1:-1]) > threshold * np.max(np.abs(values))]
    signs = np.sign(kept)
    return int(np.sum(signs[1:] != signs[:-1]))


class TestBends:
    def test_a_shoulder_adds_two_inflections(self, limits):
        """One wide Gaussian of l = 0 has one inflection.  Adding a
        much narrower one of the same sign puts a second hump next to
        the nucleus; between the two humps the curve must bend down,
        up and down again, which is two inflections more."""
        smooth = make_function(1, 0, [0.1], [1.0])
        shouldered = make_function(1, 0, [0.1, 5.0], [1.0, 3.0])
        smooth_record, _ = bq.analyse_function(smooth, limits)
        record, _ = bq.analyse_function(shouldered, limits)
        assert len(smooth_record["inflections"]) == 1
        assert len(record["inflections"]) == 3
        assert len(record["inflections"]) == count_curvature_sign_changes(
            shouldered, limits["bend_threshold"])
        # No node was added, so the function still claims to be a 1s.
        assert record["nodes"] == []
        assert record["expected_inflections"] == 1
        findings = bq.collect_findings({"records": [record], "order": []},
                                       limits)
        assert [finding["kind"] for finding in findings
                if finding["kind"] == "bends"] == ["bends"]

    def test_the_inflection_at_a_node_is_counted(self, limits):
        """The 2s-like function above has one node, so two inflections
        are expected: one that goes with the node and one at the outer
        turning point.  Only in a true orbital does the first lie
        exactly at the node (there P'' is a multiple of P); in an
        arbitrary sum of Gaussians it lies nearby, between the two
        peaks.  Here the node is at 0.730 Bohr and the inflection at
        0.673."""
        function = make_function(2, 0, [0.4, 3.0], [1.0, -4.0])
        record, _ = bq.analyse_function(function, limits)
        assert record["expected_inflections"] == 2
        assert len(record["inflections"]) == 2
        inner, outer = record["inflections"]
        assert record["peaks"][0] < inner < record["peaks"][1] < outer
        assert abs(inner / record["nodes"][0] - 1.0) < 0.1
        assert len(record["inflections"]) == count_curvature_sign_changes(
            function, limits["bend_threshold"])
        assert all(finding["kind"] != "bends" for finding in
                   bq.collect_findings({"records": [record], "order": []},
                                       limits))


# ---------------------------------------------------------------------
# The basis as a whole.
# ---------------------------------------------------------------------

class TestBasis:
    def two_s_functions(self, inner_exponent, outer_exponent):
        """A basis of two s functions; the first is labelled 1s and
        the second 2s, whatever their sizes."""
        return {"path": "made up", "alphas": None, "counts": None,
                "equation": None,
                "functions": [
                    make_function(1, 0, [inner_exponent], [1.0]),
                    make_function(2, 0, [outer_exponent], [1.0])]}

    def test_higher_function_inside_the_lower_is_a_finding(self, limits):
        analysis = bq.analyse_basis(self.two_s_functions(0.2, 2.0),
                                    limits)
        assert analysis["order"][0]["mean_falls"]
        assert analysis["order"][0]["peak_falls"]
        findings = bq.collect_findings(analysis, limits)
        order = [finding for finding in findings
                 if finding["kind"] == "order"]
        assert len(order) == 1
        assert order[0]["function"] == "2s/1s"
        assert "2s lies inside 1s" in order[0]["text"]

    def test_the_right_order_gives_no_such_finding(self, limits):
        analysis = bq.analyse_basis(self.two_s_functions(2.0, 0.2),
                                    limits)
        assert not analysis["order"][0]["mean_falls"]
        assert all(finding["kind"] != "order" for finding in
                   bq.collect_findings(analysis, limits))

    def test_overlap_table(self, limits):
        """For two Gaussians of l = 0 the overlap of the unit-norm
        functions is (2 sqrt(a b) / (a + b))^(3/2)."""
        analysis = bq.analyse_basis(self.two_s_functions(2.0, 0.2),
                                    limits)
        table = analysis["overlaps"][0]["table"]
        expected = (2.0 * math.sqrt(0.4) / 2.2) ** 1.5
        assert table[0][0] == pytest.approx(1.0, rel=1e-13)
        assert table[0][1] == pytest.approx(expected, rel=1e-13)
        assert table[1][0] == pytest.approx(expected, rel=1e-13)

    def test_unbound_valence_function_is_a_finding(self, limits):
        basis = self.two_s_functions(2.0, 0.2)
        basis["functions"][0]["role"] = "core"
        basis["functions"][0]["energy"] = -3.0
        basis["functions"][1]["energy"] = 0.25
        analysis = bq.analyse_basis(basis, limits)
        unbound = [finding for finding in
                   bq.collect_findings(analysis, limits)
                   if finding["kind"] == "unbound"]
        assert [finding["function"] for finding in unbound] == ["2s"]
        assert analysis["records"][0]["bound"] is True
        assert analysis["records"][0]["orbital_fall"] == pytest.approx(
            math.sqrt(6.0))
        assert analysis["records"][1]["orbital_fall"] is None


# ---------------------------------------------------------------------
# Reading a basis file.
# ---------------------------------------------------------------------

def basis_file_text(counts, alphas, core, vale, per_line=4):
    """The text of a basis file in the layout contract writes.

    ``core`` and ``vale`` are lists of (basis number, n, l,
    coefficients)."""
    def numbers(values):
        values = list(values)
        rows = [values[start:start + per_line]
                for start in range(0, len(values), per_line)]
        return "\n".join("".join(f"{value:18.8E}" for value in row)
                         for row in rows)

    def functions(entries):
        lines = ["NL_RADIAL_FUNCTIONS"]
        for basis, principal, ang_mom, coefficients in entries:
            lines.append(f"{1:8d}{basis:8d}")
            lines.append(f"{principal:8d}{ang_mom:8d}{2 * ang_mom:8d}"
                         f"{2 * (2 * ang_mom + 1):8d}{1:8d}")
            lines.append(numbers(coefficients))
        return lines

    lines = ["NUM_ALPHA_S_P_D_F",
             "".join(f"{count:8d}" for count in counts),
             "ALPHAS", numbers(alphas),
             "NUM_CORE_RADIAL_FNS", f"{len(core):8d}" * 3]
    if core:
        lines += functions(core)
    lines += ["NUM_VALE_RADIAL_FNS", f"{len(vale):8d}" * 3]
    if vale:
        lines += functions(vale)
    return "\n".join(lines) + "\n"


ALPHAS = [0.15, 0.6, 2.4, 9.6, 38.4]
ONE_S = [0.1, 0.4, 1.2, 2.0, 0.9]
TWO_S = [0.5, -0.2, -1.1, -0.7, -0.3]
TWO_P = [0.3, 0.9, 1.4]


@pytest.fixture
def basis_path(tmp_path):
    """A small basis file: five exponents, of which p uses three."""
    path = tmp_path / "waveFn.dat"
    path.write_text(basis_file_text(
        [5, 3, 0, 0], ALPHAS, [(1, 1, 0, ONE_S)],
        [(1, 2, 0, TWO_S), (2, 2, 1, TWO_P)]))
    return str(path)


class TestReader:
    def test_reads_back_what_was_written(self, basis_path):
        basis = bq.read_basis_file(basis_path)
        assert basis["counts"] == [5, 3, 0, 0]
        assert list(basis["alphas"]) == pytest.approx(ALPHAS)
        labels = [(f["n"], f["l"], f["role"], f["basis"])
                  for f in basis["functions"]]
        assert labels == [(1, 0, "core", 1), (2, 0, "valence", 1),
                          (2, 1, "valence", 2)]
        assert list(basis["functions"][1]["coefficients"]) == (
            pytest.approx(TWO_S))
        # A p function has three coefficients, and they belong to the
        #   FIRST three exponents, the smallest ones.
        assert list(basis["functions"][2]["exponents"]) == pytest.approx(
            ALPHAS[:3])
        assert all(f["two_j"] == 0 and f["energy"] is None
                   for f in basis["functions"])

    def test_reads_a_file_the_fitter_writes(self, tmp_path):
        """The fitter's own writer, with no core."""
        best = {"terms_by_l": [5, 3, 0, 0], "exponents": ALPHAS,
                "results": [{"coefficients": TWO_S},
                            {"coefficients": TWO_P}]}
        items = [{"orbital": {"label": "2s", "role": "valence",
                              "basis": 1}},
                 {"orbital": {"label": "2p", "role": "valence",
                              "basis": 3}}]
        path = str(tmp_path / "b.wf")
        fit.write_wf(path, best, items, with_core=True)
        basis = bq.read_basis_file(path)
        assert [(f["n"], f["l"], f["basis"])
                for f in basis["functions"]] == [(2, 0, 1), (2, 1, 3)]
        assert list(basis["functions"][1]["coefficients"]) == (
            pytest.approx(TWO_P))

    def refused(self, tmp_path, text, words):
        path = tmp_path / "bad.dat"
        path.write_text(text)
        with pytest.raises(ValueError) as error:
            bq.read_basis_file(str(path))
        for word in words:
            assert word in str(error.value)

    def test_counts_must_not_rise(self, tmp_path):
        self.refused(tmp_path, basis_file_text(
            [3, 5, 0, 0], ALPHAS[:3], [], [(1, 1, 0, ONE_S[:3])]),
            ["must not rise"])

    def test_exponents_must_ascend(self, tmp_path):
        self.refused(tmp_path, basis_file_text(
            [5, 3, 0, 0], ALPHAS[::-1], [], [(1, 1, 0, ONE_S)]),
            ["ascending"])

    def test_number_of_exponents_must_match_the_header(self, tmp_path):
        self.refused(tmp_path, basis_file_text(
            [4, 3, 0, 0], ALPHAS, [], [(1, 1, 0, ONE_S[:4])]),
            ["5 exponents", "gives s 4"])

    def test_one_coefficient_too_many(self, tmp_path):
        """What contract would write for a list with a gap: more
        coefficients for p than the header gives it."""
        self.refused(tmp_path, basis_file_text(
            [5, 3, 0, 0], ALPHAS, [],
            [(1, 2, 1, TWO_P + [0.2]), (1, 1, 0, ONE_S)]),
            ["more coefficients", "line"])

    def test_one_coefficient_too_few(self, tmp_path):
        self.refused(tmp_path, basis_file_text(
            [5, 3, 0, 0], ALPHAS, [],
            [(1, 2, 1, TWO_P[:2]), (1, 1, 0, ONE_S)]),
            ["a real number (a coefficient)", "line"])

    def test_two_components_are_refused(self, tmp_path):
        text = basis_file_text([5, 3, 0, 0], ALPHAS, [],
                               [(1, 1, 0, ONE_S)])
        text = text.replace("       1       1\n       1       0",
                            "       2       1\n       1       0")
        self.refused(tmp_path, text, ["2 components"])

    def test_words_left_over(self, tmp_path):
        self.refused(tmp_path, basis_file_text(
            [5, 3, 0, 0], ALPHAS, [], [(1, 1, 0, ONE_S)]) + "EXTRA\n",
            ["the end of the file", "EXTRA"])

    def test_a_repeated_function(self, tmp_path):
        self.refused(tmp_path, basis_file_text(
            [5, 3, 0, 0], ALPHAS, [],
            [(1, 1, 0, ONE_S), (2, 1, 0, TWO_S)]),
            ["two functions", "n = 1"])

    def test_a_missing_label(self, tmp_path):
        self.refused(tmp_path, "ALPHAS\n 1.0\n",
                     ["line 1", "NUM_ALPHA_S_P_D_F"])


# ---------------------------------------------------------------------
# Reading a record.
# ---------------------------------------------------------------------

def record_text(equation, solutions, factor=1.0, alphas=ALPHAS):
    """The text of a basisContract.toml, with the keys the report
    reads.  ``solutions`` is a list of dicts."""
    lines = ['program = "basisContract"', f'equation = "{equation}"',
             f"light_speed_factor = {factor!r}",
             f"alphas = {list(alphas)!r}"]
    for solution in solutions:
        lines += ["", "[[solution]]"]
        for key, value in solution.items():
            if isinstance(value, str):
                lines.append(f'{key} = "{value}"')
            else:
                lines.append(f"{key} = {value!r}")
    return "\n".join(lines) + "\n"


def plain_solution(principal, ang_mom, energy, role, two_j=0, **more):
    solution = {"n": principal, "l": ang_mom, "two_j": two_j,
                "role": role, "energy": energy, "small_weight": 0.0}
    solution.update(more)
    return solution


class TestRecord:
    def test_energies_attach_by_n_and_l(self, basis_path, tmp_path):
        path = tmp_path / "basisContract.toml"
        # Deliberately not in the order of the basis file.
        path.write_text(record_text("schroedinger", [
            plain_solution(2, 1, -0.4, "full"),
            plain_solution(1, 0, -9.0, "core"),
            plain_solution(2, 0, -0.7, "minimal")]))
        basis = bq.read_basis_file(basis_path)
        bq.attach_energies(basis, bq.read_record(str(path)), str(path))
        assert [f["energy"] for f in basis["functions"]] == [
            -9.0, -0.7, -0.4]
        assert basis["equation"] == "schroedinger"

    def test_a_record_of_another_basis_is_refused(self, basis_path,
                                                  tmp_path):
        path = tmp_path / "basisContract.toml"
        path.write_text(record_text("schroedinger", [
            plain_solution(1, 0, -9.0, "core"),
            plain_solution(2, 0, -0.7, "minimal")]))
        basis = bq.read_basis_file(basis_path)
        with pytest.raises(ValueError, match="no solution n = 2, l = 1"):
            bq.attach_energies(basis, bq.read_record(str(path)),
                               str(path))

    def test_a_changed_speed_of_light_is_refused(self, tmp_path):
        path = tmp_path / "basisContract.toml"
        path.write_text(record_text(
            "scalar", [plain_solution(1, 0, -9.0, "core")], factor=4.0))
        with pytest.raises(ValueError, match="speed of light"):
            bq.read_record(str(path))

    def test_a_dirac_record_cannot_go_with_a_basis_file(self, basis_path,
                                                        tmp_path):
        path = tmp_path / "basisContract.toml"
        path.write_text(record_text("dirac", [
            plain_solution(1, 0, -9.0, "core", two_j=1,
                           large_coeffs=ONE_S)]))
        basis = bq.read_basis_file(basis_path)
        with pytest.raises(ValueError, match="'dirac' run"):
            bq.attach_energies(basis, bq.read_record(str(path)),
                               str(path))

    def test_a_dirac_record_gives_a_function_for_each_j(self, tmp_path):
        """The large components, scaled to unit norm.  A p function
        that uses three exponents is listed with zeros for the other
        two, and those are dropped."""
        path = tmp_path / "basisContract.toml"
        padded = [2.0 * value for value in TWO_P] + [0.0, 0.0]
        path.write_text(record_text("dirac", [
            plain_solution(1, 0, -9.0, "core", two_j=1,
                           large_coeffs=ONE_S),
            plain_solution(2, 1, -0.5, "minimal", two_j=1,
                           large_coeffs=padded),
            plain_solution(2, 1, -0.4, "minimal", two_j=3,
                           large_coeffs=padded)]))
        basis = bq.functions_of_dirac_record(bq.read_record(str(path)),
                                             str(path))
        assert [bq.function_label(f) for f in basis["functions"]] == [
            "1s", "2p-", "2p"]
        assert [f["role"] for f in basis["functions"]] == [
            "core", "valence", "valence"]
        for function in basis["functions"]:
            assert bq.exact_norm(function) == pytest.approx(1.0,
                                                            rel=1e-13)
        assert len(basis["functions"][1]["exponents"]) == 3


# ---------------------------------------------------------------------
# Comparison with a reference.
# ---------------------------------------------------------------------

def grasp_like_grid():
    """Radii and integration weights that follow Grasp2K's grid law."""
    radii = make_grid()
    return radii, orw.grid_weights(radii, RNT, H, HP)


class TestComparison:
    def test_a_function_against_itself_on_a_grasp_grid(self, limits):
        function = make_function(2, 0, [0.4, 3.0], [1.0, -4.0])
        record, _ = bq.analyse_function(function, limits)
        radii, weights = grasp_like_grid()
        on_grid = fit.evaluate_fit(radii, function["exponents"], 1,
                                   function["coefficients"])
        # The reference is given the opposite sign, as a reference
        #   whose sign was fixed by another rule might have.
        result = bq.compare_on_grid(on_grid, -on_grid, radii, weights,
                                    record, 1.0e-4)
        assert result["overlap"] == pytest.approx(1.0, abs=1e-9)
        assert result["distance"] == pytest.approx(0.0, abs=1e-12)
        assert result["d50"] is None
        # The grid has a point every 5% in r, so quantities placed
        #   between its points are good to a few parts in a thousand.
        assert result["outside_share"] == pytest.approx(0.01, abs=2e-3)
        assert result["ref_mean"] == pytest.approx(record["mean_radius"],
                                                   rel=1e-8)
        assert result["ref_peak"] == pytest.approx(record["peak_radius"],
                                                   rel=2e-3)
        # A plain cumulative sum of the weights would put this radius
        #   2.4% too far in; the running total leaves 0.5%.
        assert result["ref_r99"] == pytest.approx(record["r99"], rel=1e-2)
        assert result["ref_nodes_count"] == 1
        assert result["ref_nodes"] == pytest.approx(record["nodes"],
                                                    rel=2e-3)
        assert result["nodes_difference"] == 0

    def test_a_tighter_function_against_a_wider_reference(self, limits):
        """The differences are basis minus reference, so a basis
        function that is too tight gives negative ones, and much of
        the reference is left outside it."""
        tight = single_gaussian(0, 1.0)
        wide = single_gaussian(0, 0.25)
        record, _ = bq.analyse_function(tight, limits)
        radii, weights = grasp_like_grid()
        result = bq.compare_on_grid(
            fit.evaluate_fit(radii, tight["exponents"], 1,
                             tight["coefficients"]),
            fit.evaluate_fit(radii, wide["exponents"], 1,
                             wide["coefficients"]),
            radii, weights, record, 1.0e-4)
        assert result["mean_difference"] < 0.0
        assert result["peak_difference"] < 0.0
        assert result["r99_difference"] < 0.0
        assert result["outside_share"] > 0.2
        assert 0.0 < result["overlap"] < 1.0
        # For unit-norm functions distance^2 = 2 - 2 * overlap.
        assert result["distance"] ** 2 == pytest.approx(
            2.0 - 2.0 * result["overlap"], rel=1e-6)
        assert result["d10"] < result["d50"] < result["d90"]

    def test_a_basis_against_itself(self, basis_path, limits):
        basis = bq.read_basis_file(basis_path)
        analysis = bq.analyse_basis(basis, limits)
        for function, record in zip(basis["functions"],
                                    analysis["records"]):
            result = bq.compare_with_basis(function, record, basis,
                                           analysis, limits)
            assert result["overlap"] == pytest.approx(1.0, abs=1e-12)
            assert result["distance"] == pytest.approx(0.0, abs=1e-6)
            assert result["outside_share"] == pytest.approx(0.01,
                                                            abs=1e-9)
            assert result["mean_difference"] == 0.0

    def test_a_function_the_other_basis_lacks(self, basis_path, limits):
        basis = bq.read_basis_file(basis_path)
        analysis = bq.analyse_basis(basis, limits)
        other = dict(basis, functions=basis["functions"][:1])
        other_analysis = {"records": analysis["records"][:1],
                          "works": analysis["works"][:1]}
        result = bq.compare_with_basis(basis["functions"][2],
                                       analysis["records"][2], other,
                                       other_analysis, limits)
        assert result == {"reference": "none"}


# ---------------------------------------------------------------------
# The whole program.
# ---------------------------------------------------------------------

def gaussian_fit_of(target, radii, weights, exponents, power):
    """Least-squares coefficients of a sum of Gaussians for a function
    on a grid: only a way for these tests to obtain a basis function
    that resembles a given orbital."""
    columns = radii[:, None] ** power * np.exp(
        -np.outer(radii**2, exponents))
    root_weights = np.sqrt(weights)[:, None]
    solution, *_ = np.linalg.lstsq(columns * root_weights,
                                   target * root_weights[:, 0],
                                   rcond=None)
    return solution


class TestProgram:
    def defaults(self):
        return dict(basisQualityrc.parameters_and_defaults())

    def test_files_are_written_and_read_back(self, basis_path, tmp_path,
                                             monkeypatch, capsys):
        monkeypatch.chdir(tmp_path)
        status = bq.main([basis_path, "--plot"], defaults=self.defaults())
        assert status == 0
        assert "Basis-quality report" in capsys.readouterr().out
        with open("basisQuality.toml", "rb") as handle:
            written = tomllib.load(handle)
        assert written["program"] == "basisQuality"
        assert written["reference_kind"] == "none"
        assert written["limits"]["reach_limit"] == 0.9
        assert written["list"]["p"]["count"] == 3
        assert [f["label"] for f in written["function"]] == [
            "1s", "2s", "2p"]
        for key in ("norm", "grid_norm_error", "nodes", "lobe_weights",
                    "significant_nodes", "expected_nodes", "peak_radius",
                    "peaks", "peak_heights", "mean_radius", "rms_radius",
                    "r50", "r90", "r99", "widest_mean", "widest_r99",
                    "reach_mean", "reach_r99", "fall_at_r90",
                    "fall_at_r99", "inflections", "expected_inflections",
                    "largest_coefficient", "cancellation"):
            assert key in written["function"][0], key
        assert "energy" not in written["function"][0]
        assert written["order"][0]["lower"] == "1s"
        assert written["overlaps"][0]["labels"] == ["1s", "2s"]
        # The plot: a header and one row for each grid point, with r
        #   and one column for each function.
        with open("basisQuality.plot") as handle:
            rows = handle.read().splitlines()
        assert len(rows) == 1 + 4000
        assert rows[0].split() == ["r", "1s", "2s", "2p"]
        assert len(rows[1].split()) == 4
        assert os.path.isfile("basisQuality.txt")
        # A test calling main() leaves no record of a command line.
        assert not os.path.exists("command")

    def test_a_second_run_does_not_replace_the_files(self, basis_path,
                                                     tmp_path,
                                                     monkeypatch, capsys):
        monkeypatch.chdir(tmp_path)
        assert bq.main([basis_path], defaults=self.defaults()) == 0
        with open("basisQuality.toml", "rb") as handle:
            before = handle.read()
        assert bq.main([basis_path], defaults=self.defaults()) == 1
        assert "it is not replaced" in capsys.readouterr().err
        with open("basisQuality.toml", "rb") as handle:
            assert handle.read() == before
        # Another name is another report.
        assert bq.main([basis_path, "--name", "second"],
                       defaults=self.defaults()) == 0
        assert os.path.isfile("second.toml")

    def test_findings_do_not_change_the_return_code(self, tmp_path,
                                                    monkeypatch, capsys):
        """A basis whose 2s lies inside its 1s: the report is made,
        says so, and returns 0."""
        path = tmp_path / "waveFn.dat"
        path.write_text(basis_file_text(
            [2, 0, 0, 0], [0.2, 2.0], [],
            [(1, 1, 0, [1.0, 0.0]), (1, 2, 0, [0.0, 1.0])]))
        monkeypatch.chdir(tmp_path)
        assert bq.main([str(path)], defaults=self.defaults()) == 0
        assert "2s lies inside 1s" in capsys.readouterr().out
        with open("basisQuality.toml", "rb") as handle:
            kinds = [finding["kind"]
                     for finding in tomllib.load(handle)["finding"]]
        assert "order" in kinds and "norm" in kinds

    def test_the_record_beside_the_basis_is_used(self, basis_path,
                                                 tmp_path, monkeypatch,
                                                 capsys):
        (tmp_path / "basisContract.toml").write_text(record_text(
            "scalar", [plain_solution(1, 0, -9.0, "core"),
                       plain_solution(2, 0, -0.7, "minimal"),
                       plain_solution(2, 1, 0.3, "full")]))
        work = tmp_path / "work"
        work.mkdir()
        monkeypatch.chdir(work)
        assert bq.main([basis_path], defaults=self.defaults()) == 0
        output = capsys.readouterr().out
        assert "equation scalar" in output
        assert "2p has positive energy" in output

    def test_both_references_at_once_are_refused(self, basis_path,
                                                 tmp_path, monkeypatch,
                                                 capsys):
        monkeypatch.chdir(tmp_path)
        assert bq.main([basis_path, "--definition", "a.toml",
                        "--other-basis", basis_path],
                       defaults=self.defaults()) == 1
        assert "not both" in capsys.readouterr().err
        assert not os.path.exists("basisQuality.toml")

    def test_comparison_with_grasp_through_a_definition(
            self, tmp_path, monkeypatch, capsys):
        """The whole path: a made-up run of hydrogen holding its 1s
        orbital, a fitter definition that names the run, and a basis
        whose 1s is a sum of Gaussians fitted to that orbital here.
        The report must find the run through the definition and show
        the two functions to be nearly the same."""
        radii = make_grid()
        orbital = hydrogen_1s(radii)
        make_run(tmp_path / 'runs' / 'H' / 'q0_ground',
                 [(1, -1, 0.5, orbital, np.zeros_like(radii), radii)])
        definition = tmp_path / "h.definition.toml"
        definition.write_text(
            'element = "H"\n'
            f'runs = "{tmp_path / "runs"}"\n'
            'reference_run = "q0_ground"\n'
            '[compression]\nmethod = "none"\n'
            '[[orbital]]\nlabel = "1s"\nrun = "q0_ground"\n'
            'role = "valence"\nbasis = 1\n'
            '[[orbital]]\nlabel = "2s"\nrun = "q0_ground"\n'
            'role = "valence"\nbasis = 2\n')
        exponents = 0.05 * 2.2 ** np.arange(12)
        weights = orw.grid_weights(radii, RNT, H, HP)
        coefficients = gaussian_fit_of(orbital, radii, weights,
                                       exponents, 1)
        path = tmp_path / "h.wf"
        path.write_text(basis_file_text(
            [12, 0, 0, 0], exponents, [], [(1, 1, 0, coefficients)]))
        monkeypatch.chdir(tmp_path)

        # The made-up run holds no 2s, and the fitter refuses a
        #   definition that names an orbital its run lacks.
        status = bq.main([str(path), "--definition", str(definition)],
                         defaults=self.defaults(),
                         fit_defaults=interFitrc.parameters_and_defaults())
        assert status == 1
        assert "n = 2" in capsys.readouterr().err

        # Without the 2s entry the comparison is made.
        text = definition.read_text()
        definition.write_text(text[:text.index('[[orbital]]\nlabel = "2s"')])
        status = bq.main([str(path), "--definition", str(definition),
                          "--plot"], defaults=self.defaults(),
                         fit_defaults=interFitrc.parameters_and_defaults())
        assert status == 0, capsys.readouterr().err
        with open("basisQuality.toml", "rb") as handle:
            written = tomllib.load(handle)
        assert written["reference_kind"] == "definition"
        reference = written["function"][0]["reference"]
        assert reference["run"] == "q0_ground"
        assert reference["compressed"] is False
        assert reference["overlap"] > 0.99999
        assert reference["distance"] < 3.0e-3
        # The 1s orbital of hydrogen: mean radius 1.5 Bohr, most
        #   probable radius 1 Bohr, no node.
        assert reference["ref_mean"] == pytest.approx(1.5, rel=1e-6)
        assert reference["ref_peak"] == pytest.approx(1.0, rel=2e-3)
        assert reference["ref_nodes_count"] == 0
        assert abs(reference["mean_difference"]) < 1.0e-2
        with open("basisQuality.reference.plot") as handle:
            rows = handle.read().splitlines()
        # One name for each column and nothing else on the line: the
        #   plotting script takes its column names from it.
        assert rows[0].split() == ["r", "1s", "1s_ref"]
        assert len(rows[1].split()) == 3
        assert len(rows) == 1 + len(radii)
