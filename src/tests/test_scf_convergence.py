## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the module that measures the convergence of the
self-consistent cycle, O_SCFConvergence (DESIGN 35.8; PSEUDOCODE 60.5).

What is being tested
--------------------
One iteration of the self-consistent cycle starts from a potential and
ends with the potential that the resulting electrons produce.  The
difference between the two, the "change of the potential", is zero
when the calculation is self-consistent.  The module
src/imago/scfConvergence.F90 turns that difference into one number and
compares the number with a limit.

The change of the potential is held as coefficients c(k) of Gaussian
functions.  To look at it in real space, each potential site has a
mesh of points; the site's "mesh operator" O(k,p) holds the value of
Gaussian k at mesh point p, and each point has a weight w(p).  For one
site and one spin direction ("channel"):

    d(p)        = sum over k of O(k,p) c(k)
    site change = sqrt( sum_p w(p) d(p)^2 / sum_p w(p) )

The measure is the LARGEST site change over all sites and channels.
The cycle has converged when the measure is BELOW the limit.

The auxiliary program scfConvergenceTest reads the coefficients and
the meshes from standard input, calls the module, and prints the
measure and the verdict against each of a list of limits.  This file
supplies the numbers and judges the answers.

What each test can catch
------------------------
  * The formula above, written a second time here with numpy, must
    give the module's number.  This catches a slip in either coding; a
    mistake made the same way in both passes.
  * A function that has the same value at every mesh point must give
    exactly that value as its site change, whatever the weights are.
    This needs no second coding of the formula, and it fails if the
    weights are left out of one of the two sums, or the square root is
    forgotten.
  * With several sites, the largest must be returned wherever it
    stands in the order; with two channels, the largest over both.
  * The arrays of a mesh are sized for the site with the most points,
    so a site may use fewer points than its arrays hold.  The places
    beyond the last point in use are filled here with large numbers,
    which must not show in the answer.
  * A measure below the limit is converged; a measure equal to the
    limit, or above it, is not.
  * A second measurement in the same run of the program must start
    from nothing, not from the largest value of the first.

The program is started the one way ARCHITECTURE 13 allows: a list
argument vector, shell=False written out, a program name that is a
constant of this module, and the data for the program written to a
file and passed as its standard input.  If the program has not been
built and installed, the tests are SKIPPED with a reason that says so.
"""

import os
import subprocess

import numpy as np
import pytest

pytestmark = pytest.mark.unit


# The one program this module is allowed to start.
CONVERGENCE_TEST_PROGRAM = "scfConvergenceTest"

# Agreement required between the module and the formula as numpy
#   evaluates it, as a fraction of the measure.  The two add the same
#   terms in different orders, so they agree to rounding and not to the
#   last bit.  If a correct module misses this, the tolerance is
#   examined and changed with the reason written here; it is not
#   loosened to make a failure pass.
FORMULA_TOLERANCE = 1.0e-13

# A number put in the places of a mesh that are held but not in use.
#   It is large enough to swamp any answer it leaked into.
UNUSED_PLACE = 1.0e6

# The change of the potential used by most tests: four coefficients
#   for each of two channels.  Nothing about the numbers is special.
POT_CHANGE_FIRST = (0.30, -0.20, 0.10, 0.05)
POT_CHANGE_SECOND = (-0.10, 0.40, 0.25, -0.15)


def make_site(seed, num_points, vector_length=4, num_held=None):
    """Make up one site's mesh: weights and operator.

    The numbers come from a fixed formula in seed so that every run of
    the tests uses the same ones.  Returns (weights, operator,
    num_points) with the arrays sized num_held (default: num_points);
    places beyond num_points are filled with UNUSED_PLACE.  The
    operator is indexed (coefficient, mesh point), as in the module.
    """
    if num_held is None:
        num_held = num_points
    points = np.arange(1, num_held + 1, dtype=float)
    terms = np.arange(1, vector_length + 1, dtype=float)
    weights = 0.5 + 0.1 * points + 0.01 * seed
    operator = np.cos(0.7 * seed + 0.3 * np.outer(terms, points)) \
        / (1.0 + 0.2 * np.outer(terms, np.ones(num_held)))
    weights[num_points:] = UNUSED_PLACE
    operator[:, num_points:] = UNUSED_PLACE
    return weights, operator, num_points


# ------------------------------------------------------------------ #
#                 Running the program and reading it                  #
# ------------------------------------------------------------------ #

def _program_path():
    """Return the full path of the installed convergence test program,
    or None if it cannot be found.  The directory of installed programs
    is $IMAGO_BIN when set and $IMAGO_DIR/bin otherwise."""
    bin_directory = os.environ.get("IMAGO_BIN")
    if not bin_directory:
        imago_directory = os.environ.get("IMAGO_DIR")
        if not imago_directory:
            return None
        bin_directory = os.path.join(imago_directory, "bin")
    program_path = os.path.join(bin_directory, CONVERGENCE_TEST_PROGRAM)
    if os.path.isfile(program_path) and os.access(program_path, os.X_OK):
        return program_path
    return None


@pytest.fixture(scope="module")
def convergence_program():
    """The path of the convergence test program; skips the module's
    tests, visibly, when the program is not installed."""
    program_path = _program_path()
    if program_path is None:
        pytest.skip(
            f"{CONVERGENCE_TEST_PROGRAM} is not installed in $IMAGO_BIN "
            "or $IMAGO_DIR/bin; build and install the auxiliary "
            "programs to run the convergence module tests.")
    return program_path


def _number_line(values):
    """One line of input: numbers written with 17 significant digits,
    each rebuilt from a float so that only numbers can appear."""
    return " ".join(repr(float(value)) for value in values) + "\n"


def _whole_number_line(values):
    """One line of input holding whole numbers, each rebuilt from an
    int so that only whole numbers can appear."""
    return " ".join(str(int(value)) for value in values) + "\n"


def block_lines(channels, sites, limits):
    """The input lines of one block: the change of the potential (one
    sequence of coefficients for each channel), the sites (each as
    make_site returns it), and the limits to try the measure against."""
    lines = [_whole_number_line(
        [len(channels[0]), len(channels), len(sites)])]
    for channel in channels:
        lines.append(_number_line(channel))
    for weights, operator, num_points in sites:
        lines.append(_whole_number_line([len(weights), num_points]))
        lines.append(_number_line(weights))
        for point in range(len(weights)):
            lines.append(_number_line(operator[:, point]))
    lines.append(_whole_number_line([len(limits)]))
    lines.append(_number_line(limits))
    return lines


def run_blocks(program_path, work_directory, blocks):
    """Run the program on a list of blocks.  Returns one entry for
    each block: (measure, verdicts), with verdicts a list of
    (limit, converged) in the order the limits were given."""
    input_path = os.path.join(work_directory, "scf_convergence_input.dat")
    with open(input_path, "w") as input_file:
        input_file.write(_whole_number_line([len(blocks)]))
        for block in blocks:
            input_file.writelines(block)
    with open(input_path, "r") as input_file:
        completed = subprocess.run(
            [program_path], shell=False, stdin=input_file,
            capture_output=True, text=True, check=False,
            cwd=work_directory)
    assert completed.returncode == 0, completed.stdout + completed.stderr

    results = []
    for line in completed.stdout.splitlines():
        words = line.split()
        if not words:
            continue
        if words[0] == "measure":
            results.append((float(words[1]), []))
        elif words[0] == "limit":
            results[-1][1].append((float(words[1]), words[2] == "T"))
    assert len(results) == len(blocks), completed.stdout
    return results


def measure_of(program_path, work_directory, channels, sites):
    """The measure the module gives for one block."""
    block = block_lines(channels, sites, [1.0])
    return run_blocks(program_path, work_directory, [block])[0][0]


# ------------------------------------------------------------------ #
#               The formula, written a second time here               #
# ------------------------------------------------------------------ #

def site_change(channel, site):
    """The weighted root-mean-square, over the mesh points in use at
    one site, of the function whose coefficients are channel."""
    weights, operator, num_points = site
    coefficients = np.asarray(channel, dtype=float)
    mesh_change = coefficients @ operator[:, :num_points]
    in_use = weights[:num_points]
    return np.sqrt(np.sum(in_use * mesh_change ** 2) / np.sum(in_use))


def expected_measure(channels, sites):
    """The largest site change over all sites and all channels."""
    return max(site_change(channel, site)
               for site in sites for channel in channels)


def assert_same_measure(found, expected):
    """Require agreement to FORMULA_TOLERANCE of the measure."""
    assert abs(found - expected) <= FORMULA_TOLERANCE * abs(expected), \
        f"found {found!r}, expected {expected!r}"


# ------------------------------------------------------------------ #
#                             The tests                               #
# ------------------------------------------------------------------ #

class TestMeasure:
    """The number the module makes of a change of the potential."""

    def test_one_site_one_channel(self, convergence_program, tmp_path):
        """One site and one channel, against the formula."""
        site = make_site(seed=1, num_points=6)
        found = measure_of(convergence_program, str(tmp_path),
                           [POT_CHANGE_FIRST], [site])
        assert_same_measure(found, site_change(POT_CHANGE_FIRST, site))

    def test_constant_function_gives_the_constant(self,
                                                  convergence_program,
                                                  tmp_path):
        """A function with the same value at every mesh point has that
        value as its root-mean-square, whatever the weights.  The
        operator is all ones, so the function's value at every point is
        the sum of the coefficients; the weights are far from equal."""
        num_points = 5
        weights = np.array([0.1, 3.0, 0.7, 12.0, 0.02])
        operator = np.ones((len(POT_CHANGE_FIRST), num_points))
        found = measure_of(convergence_program, str(tmp_path),
                           [POT_CHANGE_FIRST],
                           [(weights, operator, num_points)])
        constant = abs(sum(POT_CHANGE_FIRST))
        assert abs(found - constant) <= 1.0e-14 * constant

    @pytest.mark.parametrize("largest_place", [0, 1, 2])
    def test_largest_site_is_returned(self, convergence_program,
                                      tmp_path, largest_place):
        """With three sites, the answer is the largest site change,
        whether that site comes first, in the middle or last.  One
        site's operator is made ten times the others' so that there is
        no doubt which is largest."""
        sites = [make_site(seed=seed, num_points=5 + seed)
                 for seed in (1, 2, 3)]
        weights, operator, num_points = sites[largest_place]
        sites[largest_place] = (weights, 10.0 * operator, num_points)
        found = measure_of(convergence_program, str(tmp_path),
                           [POT_CHANGE_FIRST], sites)
        assert_same_measure(
            found, site_change(POT_CHANGE_FIRST, sites[largest_place]))
        assert_same_measure(
            found, expected_measure([POT_CHANGE_FIRST], sites))

    @pytest.mark.parametrize("larger_channel", [0, 1])
    def test_largest_channel_is_returned(self, convergence_program,
                                         tmp_path, larger_channel):
        """With two channels, the answer is the larger of the two,
        whichever of them it is.  One channel is made ten times the
        other."""
        site = make_site(seed=2, num_points=7)
        channels = [np.array(POT_CHANGE_FIRST),
                    np.array(POT_CHANGE_SECOND)]
        other_channel = 1 - larger_channel
        scale = site_change(channels[other_channel], site) \
            / site_change(channels[larger_channel], site)
        channels[larger_channel] = 10.0 * scale * channels[larger_channel]
        found = measure_of(convergence_program, str(tmp_path),
                           channels, [site])
        assert_same_measure(
            found, site_change(channels[larger_channel], site))

    def test_points_not_in_use_are_left_alone(self, convergence_program,
                                              tmp_path):
        """A site whose arrays hold nine points but which uses six
        gives the answer of the six.  The other three places hold
        large numbers."""
        site = make_site(seed=3, num_points=6, num_held=9)
        assert site[0][8] == UNUSED_PLACE
        found = measure_of(convergence_program, str(tmp_path),
                           [POT_CHANGE_FIRST, POT_CHANGE_SECOND], [site])
        expected = expected_measure(
            [POT_CHANGE_FIRST, POT_CHANGE_SECOND], [site])
        assert expected < 10.0
        assert_same_measure(found, expected)

    def test_second_measurement_starts_from_nothing(self,
                                                    convergence_program,
                                                    tmp_path):
        """Two measurements in one run of the program: a large one,
        then a small one.  The second must give its own small answer
        and not remember the first."""
        large_site = make_site(seed=1, num_points=6)
        large_site = (large_site[0], 100.0 * large_site[1], large_site[2])
        small_site = make_site(seed=2, num_points=6)
        results = run_blocks(
            convergence_program, str(tmp_path),
            [block_lines([POT_CHANGE_FIRST], [large_site], [1.0]),
             block_lines([POT_CHANGE_FIRST], [small_site], [1.0])])
        small = site_change(POT_CHANGE_FIRST, small_site)
        assert results[0][0] > 10.0 * small
        assert_same_measure(results[1][0], small)


class TestDecision:
    """The comparison of the measure with the limit."""

    def test_below_equal_and_above_the_limit(self, convergence_program,
                                             tmp_path):
        """A limit above the measure: converged.  A limit exactly
        equal to the measure, or below it: not converged.  The measure
        is found first, and the exact number the program printed is
        then given back to it as the middle limit."""
        site = make_site(seed=1, num_points=6)
        measure = measure_of(convergence_program, str(tmp_path),
                             [POT_CHANGE_FIRST], [site])
        limits = [2.0 * measure, measure, 0.5 * measure]
        results = run_blocks(
            convergence_program, str(tmp_path),
            [block_lines([POT_CHANGE_FIRST], [site], limits)])
        found_measure, verdicts = results[0]
        assert found_measure == measure
        assert [limit for limit, _ in verdicts] == limits
        assert [converged for _, converged in verdicts] \
            == [True, False, False]
