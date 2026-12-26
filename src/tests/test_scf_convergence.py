## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the module that measures the convergence of the
self-consistent cycle, O_SCFConvergence (DESIGN 35.8; PSEUDOCODE 60.5
and 61.9).

What is being tested
--------------------
One iteration of the self-consistent cycle starts from a potential and
ends with the potential that the resulting electrons produce.  The
difference between the two, the "change of the potential", is zero
when the calculation is self-consistent.  The module
src/imago/scfConvergence.F90 turns that difference into one number,
forms five more numbers that say how much the calculation still
changes from one iteration to the next, and compares them with limits.

The change of the potential is held as coefficients c(k) of Gaussian
functions.  To look at it in real space, each potential site has a
mesh of points; the site's "mesh operator" O(k,p) holds the value of
Gaussian k at mesh point p, and each point has a weight w(p).  For one
site and one spin direction ("channel"):

    d(p)        = sum over k of O(k,p) c(k)
    site change = sqrt( sum_p w(p) d(p)^2 / sum_p w(p) )

The six measures of an iteration (the "record"), in the order in which
the test program prints them:

    0  potential     the LARGEST site change over all sites and
                     channels, with c the change of the potential
    1  energy        | total energy - previous total energy |
    2  density       the largest site change over all sites, with c
                     the change of the valence charge coefficients
                     since the previous iteration
    3  site charge   the largest, over the types, of the change of
                     the valence charge of one site of the type
    4  cell moment   | magnetic moment of the cell - previous |
    5  type moment   the largest, over the types, of the change of
                     the magnetic moment of one site of the type

"Previous" is the iteration before.  The first iteration has none, and
measures 1 to 5 are then -1, a value no real measure can have.  In a
calculation that is not spin polarized measures 4 and 5 are zero.

The limits are four numbers: potential, energy, density, spin (the
last holds both measures of the moment).  An iteration has converged
when every measure whose limit is above zero is BELOW its limit.  A
limit of zero means "reported, not required".  The site charge has no
limit.

The auxiliary program scfConvergenceTest reads meshes and a sequence
of iterations from standard input, calls the module as the engine
does, and prints each record and the verdict against each set of
limits.  This file supplies the numbers and judges the answers.

What each test can catch
------------------------
  * The formulas above, written a second time here with numpy, must
    give the module's numbers.  This catches a slip in either coding;
    a mistake made the same way in both passes.
  * A function that has the same value at every mesh point must give
    exactly that value as its site change, whatever the weights are.
    This needs no second coding of the formula.
  * With several sites, or types, the largest must be returned
    wherever it stands in the order; with two channels, the largest
    over both.
  * Mesh points that the arrays hold but the site does not use are
    filled with large numbers, which must not show in the answer.
  * A change of the valence charge that moves charge between the
    Gaussians of a site without changing the site's total is seen by
    the density measure and not by the site charge: the reason the
    density's limit applies to the former.
  * The decision: a zero limit never blocks; every limit above zero
    must be met; a measure that was not made never passes; a measure
    equal to its limit does not pass.
  * After the module's clean-up the next measurement is a first
    iteration again; without it, it is not.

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

# Agreement required between the module and a formula as numpy
#   evaluates it, as a fraction of the measure.  The two add the same
#   terms in different orders, so they agree to rounding and not to the
#   last bit.  If a correct module misses this, the tolerance is
#   examined and changed with the reason written here; it is not
#   loosened to make a failure pass.
FORMULA_TOLERANCE = 1.0e-13

# A number put in the places of a mesh that are held but not in use.
#   It is large enough to swamp any answer it leaked into.
UNUSED_PLACE = 1.0e6

# The value the module gives a measure that could not be made.
NOT_MEASURED = -1.0

# The places of the six measures in a record.
POTENTIAL, ENERGY, DENSITY, SITE_CHARGE, CELL_MOMENT, TYPE_MOMENT = range(6)

# The change of the potential used by most tests: four coefficients
#   for each of two channels.  Nothing about the numbers is special.
POT_CHANGE_FIRST = (0.30, -0.20, 0.10, 0.05)
POT_CHANGE_SECOND = (-0.10, 0.40, 0.25, -0.15)

# Limits under which only the potential is required, with a limit so
#   large that it always passes: used where the verdict is not the
#   point of the test.
ONLY_POTENTIAL = (1.0e9, 0.0, 0.0, 0.0)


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


def make_iteration(channels, valence_rho=None, energy=0.0,
                   type_charges=(0.0,), type_moments=None,
                   cell_moment=None, limits=(ONLY_POTENTIAL,)):
    """Describe what one iteration produced, as the test program reads
    it.  channels is the change of the potential (one sequence of
    coefficients for each channel).  valence_rho defaults to zeros of
    the same length.  type_moments and cell_moment are given together,
    and only for a block that is spin polarized.  limits is a sequence
    of sets of four limits to try the record against."""
    if valence_rho is None:
        valence_rho = [0.0] * len(channels[0])
    return {"channels": channels, "valence_rho": valence_rho,
            "energy": energy, "type_charges": type_charges,
            "type_moments": type_moments, "cell_moment": cell_moment,
            "limits": limits}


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


def block_lines(sites, iterations, clean_up=True):
    """The input lines of one block: the sites (each as make_site
    returns it), then the iterations (each as make_iteration returns
    it), then whether the module's clean-up is called afterwards.  The
    block is spin polarized if its first iteration carries moments."""
    first = iterations[0]
    spin_polarized = first["type_moments"] is not None
    lines = [_whole_number_line(
        [len(first["channels"][0]), len(first["channels"]), len(sites),
         len(first["type_charges"]), 1 if spin_polarized else 0])]
    lines.append(_whole_number_line([len(iterations)]))
    for weights, operator, num_points in sites:
        lines.append(_whole_number_line([len(weights), num_points]))
        lines.append(_number_line(weights))
        for point in range(len(weights)):
            lines.append(_number_line(operator[:, point]))
    for iteration in iterations:
        for channel in iteration["channels"]:
            lines.append(_number_line(channel))
        lines.append(_number_line(iteration["valence_rho"]))
        lines.append(_number_line([iteration["energy"]]))
        lines.append(_number_line(iteration["type_charges"]))
        if spin_polarized:
            lines.append(_number_line(iteration["type_moments"]))
            lines.append(_number_line([iteration["cell_moment"]]))
        lines.append(_whole_number_line([len(iteration["limits"])]))
        for limit_set in iteration["limits"]:
            lines.append(_number_line(limit_set))
    lines.append(_whole_number_line([1 if clean_up else 0]))
    return lines


def run_blocks(program_path, work_directory, blocks):
    """Run the program on a list of blocks (each from block_lines).
    Returns one flat list over all the iterations of all the blocks,
    in order; each entry is (record, verdicts), with record a list of
    the six measures and verdicts a list of True/False in the order
    the sets of limits were given."""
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
        if words[0] == "record":
            results.append(([float(word) for word in words[1:]], []))
        elif words[0] == "verdict":
            results[-1][1].append(words[1] == "T")
    return results


def records_of(program_path, work_directory, sites, iterations):
    """The records of one block's iterations, in order."""
    results = run_blocks(program_path, work_directory,
                         [block_lines(sites, iterations)])
    assert len(results) == len(iterations)
    return [record for record, _ in results]


def potential_measure_of(program_path, work_directory, channels, sites):
    """The potential's measure for one iteration."""
    return records_of(program_path, work_directory, sites,
                      [make_iteration(channels)])[0][POTENTIAL]


# ------------------------------------------------------------------ #
#              The formulas, written a second time here               #
# ------------------------------------------------------------------ #

def site_change(coefficients, site):
    """The weighted root-mean-square, over the mesh points in use at
    one site, of the function whose coefficients are given."""
    weights, operator, num_points = site
    mesh_change = np.asarray(coefficients, dtype=float) \
        @ operator[:, :num_points]
    in_use = weights[:num_points]
    return np.sqrt(np.sum(in_use * mesh_change ** 2) / np.sum(in_use))


def largest_site_change(channels, sites):
    """The largest site change over all sites and all channels."""
    return max(site_change(channel, site)
               for site in sites for channel in channels)


def assert_same(found, expected):
    """Require agreement to FORMULA_TOLERANCE of the expected value."""
    assert abs(found - expected) <= FORMULA_TOLERANCE * abs(expected), \
        f"found {found!r}, expected {expected!r}"


# ------------------------------------------------------------------ #
#                  The measure of the potential                       #
# ------------------------------------------------------------------ #

class TestPotentialMeasure:
    """The number the module makes of a change of the potential."""

    def test_one_site_one_channel(self, convergence_program, tmp_path):
        """One site and one channel, against the formula."""
        site = make_site(seed=1, num_points=6)
        found = potential_measure_of(convergence_program, str(tmp_path),
                                     [POT_CHANGE_FIRST], [site])
        assert_same(found, site_change(POT_CHANGE_FIRST, site))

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
        found = potential_measure_of(
            convergence_program, str(tmp_path), [POT_CHANGE_FIRST],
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
        found = potential_measure_of(convergence_program, str(tmp_path),
                                     [POT_CHANGE_FIRST], sites)
        assert_same(
            found, site_change(POT_CHANGE_FIRST, sites[largest_place]))
        assert_same(
            found, largest_site_change([POT_CHANGE_FIRST], sites))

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
        found = potential_measure_of(convergence_program, str(tmp_path),
                                     channels, [site])
        assert_same(found, site_change(channels[larger_channel], site))

    def test_points_not_in_use_are_left_alone(self, convergence_program,
                                              tmp_path):
        """A site whose arrays hold nine points but which uses six
        gives the answer of the six.  The other three places hold
        large numbers."""
        site = make_site(seed=3, num_points=6, num_held=9)
        assert site[0][8] == UNUSED_PLACE
        channels = [POT_CHANGE_FIRST, POT_CHANGE_SECOND]
        found = potential_measure_of(convergence_program, str(tmp_path),
                                     channels, [site])
        expected = largest_site_change(channels, [site])
        assert expected < 10.0
        assert_same(found, expected)

    def test_second_measurement_starts_from_nothing(self,
                                                    convergence_program,
                                                    tmp_path):
        """Two iterations: a large change of the potential, then a
        small one.  The second must give its own small answer and not
        remember the largest value of the first."""
        site = make_site(seed=1, num_points=6)
        large = 100.0 * np.array(POT_CHANGE_FIRST)
        records = records_of(
            convergence_program, str(tmp_path), [site],
            [make_iteration([large]), make_iteration([POT_CHANGE_FIRST])])
        small = site_change(POT_CHANGE_FIRST, site)
        assert records[0][POTENTIAL] > 10.0 * small
        assert_same(records[1][POTENTIAL], small)


# ------------------------------------------------------------------ #
#        The measures that compare with the previous iteration        #
# ------------------------------------------------------------------ #

class TestFirstIteration:
    """What the module says when there is nothing to compare with."""

    def test_not_measured_without_spin(self, convergence_program,
                                       tmp_path):
        """Energy, density and site charge are -1; the two measures of
        the moment are zero because there is no moment."""
        site = make_site(seed=1, num_points=6)
        record = records_of(
            convergence_program, str(tmp_path), [site],
            [make_iteration([POT_CHANGE_FIRST], energy=-3.0,
                            valence_rho=[1.0, 2.0, 3.0, 4.0],
                            type_charges=(2.0, 5.0))])[0]
        assert record[ENERGY] == NOT_MEASURED
        assert record[DENSITY] == NOT_MEASURED
        assert record[SITE_CHARGE] == NOT_MEASURED
        assert record[CELL_MOMENT] == 0.0
        assert record[TYPE_MOMENT] == 0.0
        assert record[POTENTIAL] > 0.0

    def test_not_measured_with_spin(self, convergence_program, tmp_path):
        """With moments handed in, all five are -1."""
        site = make_site(seed=1, num_points=6)
        record = records_of(
            convergence_program, str(tmp_path), [site],
            [make_iteration([POT_CHANGE_FIRST, POT_CHANGE_SECOND],
                            type_charges=(2.0, 5.0),
                            type_moments=(0.5, -0.25),
                            cell_moment=0.75)])[0]
        assert record[ENERGY:] == [NOT_MEASURED] * 5


class TestChangesBetweenIterations:
    """Energy, density, site charge and moments over a sequence."""

    def test_energy_change_is_an_absolute_value(self, convergence_program,
                                                tmp_path):
        """Four iterations whose energy falls, rises, and stays.  The
        numbers are exact in binary, so the answers are exact."""
        site = make_site(seed=1, num_points=6)
        energies = [-10.0, -10.5, -10.25, -10.25]
        records = records_of(
            convergence_program, str(tmp_path), [site],
            [make_iteration([POT_CHANGE_FIRST], energy=energy)
             for energy in energies])
        assert [record[ENERGY] for record in records] \
            == [NOT_MEASURED, 0.5, 0.25, 0.0]

    def test_density_change_on_the_meshes(self, convergence_program,
                                          tmp_path):
        """Three sites and three iterations.  The density measure of
        each later iteration is the largest site change of (this
        valence charge less the previous one).  The change of the
        potential is made a hundred times larger than any change of
        the charge, so that an answer formed from it by mistake would
        be far off."""
        sites = [make_site(seed=seed, num_points=5 + seed)
                 for seed in (1, 2, 3)]
        charges = [np.array([1.0, 0.5, 0.25, 0.125]),
                   np.array([1.1, 0.4, 0.30, 0.100]),
                   np.array([1.05, 0.45, 0.27, 0.115])]
        potential = 100.0 * np.array(POT_CHANGE_FIRST)
        records = records_of(
            convergence_program, str(tmp_path), sites,
            [make_iteration([potential], valence_rho=charge)
             for charge in charges])
        for later in (1, 2):
            change = charges[later] - charges[later - 1]
            assert_same(records[later][DENSITY],
                        largest_site_change([change], sites))
        # The second step is the smaller: the measure is not a running
        #   largest value carried over from the iteration before.
        assert records[2][DENSITY] < records[1][DENSITY]

    def test_density_sees_what_site_charge_cannot(self,
                                                  convergence_program,
                                                  tmp_path):
        """One type whose four Gaussians have the integrals given
        below.  The valence charge is changed by a vector whose sum of
        (coefficient times integral) is zero, so the charge of the
        site is the same before and after, while the density at the
        mesh points is not."""
        site = make_site(seed=2, num_points=8)
        integrals = np.array([4.0, 2.0, 1.0, 0.5])
        before = np.array([1.0, 0.5, 0.25, 0.125])
        moved = np.array([0.25, -0.5, 0.0, 0.0])
        assert float(moved @ integrals) == 0.0
        after = before + moved
        records = records_of(
            convergence_program, str(tmp_path), [site],
            [make_iteration([POT_CHANGE_FIRST], valence_rho=charge,
                            type_charges=(float(charge @ integrals),))
             for charge in (before, after)])
        assert records[1][SITE_CHARGE] == 0.0
        assert_same(records[1][DENSITY], site_change(moved, site))
        assert records[1][DENSITY] > 1.0e-3

    @pytest.mark.parametrize("largest_place", [0, 1, 2])
    def test_site_charge_and_moment_changes(self, convergence_program,
                                            tmp_path, largest_place):
        """Three types.  The charge and the moment of one of them
        change by much more than the others', one upward and one
        downward; the answers are the largest sizes of change,
        wherever that type stands.  The cell's moment is handed in and
        its change is reported as it is given, not formed again from
        the types'."""
        site = make_site(seed=1, num_points=6)
        charge_steps = [0.0625, -0.03125, 0.015625]
        moment_steps = [-0.03125, 0.0625, 0.015625]
        charge_steps[largest_place] = 0.5
        moment_steps[largest_place] = -0.75
        charges_before = np.array([2.0, 5.0, 8.0])
        moments_before = np.array([0.5, -0.25, 1.0])
        records = records_of(
            convergence_program, str(tmp_path), [site],
            [make_iteration([POT_CHANGE_FIRST, POT_CHANGE_SECOND],
                            type_charges=charges_before,
                            type_moments=moments_before,
                            cell_moment=3.0),
             make_iteration([POT_CHANGE_FIRST, POT_CHANGE_SECOND],
                            type_charges=charges_before + charge_steps,
                            type_moments=moments_before + moment_steps,
                            cell_moment=2.875)])
        assert records[1][SITE_CHARGE] == 0.5
        assert records[1][TYPE_MOMENT] == 0.75
        assert records[1][CELL_MOMENT] == 0.125


# ------------------------------------------------------------------ #
#                           The decision                              #
# ------------------------------------------------------------------ #

def _decision_iterations(limits):
    """Two iterations for the tests of the decision, each tried
    against the given sets of limits.  The record of the second is
    known exactly for four of its measures: energy change 0.5,
    site-charge change 0.25, cell moment change 0.125, type moment
    change 0.0625.  Its measures of the potential and the density are
    whatever the mesh gives and are read back from the program."""
    channels = [POT_CHANGE_FIRST, POT_CHANGE_SECOND]
    return [
        make_iteration(channels, valence_rho=[1.0, 0.5, 0.25, 0.125],
                       energy=-10.0, type_charges=(2.0,),
                       type_moments=(0.5,), cell_moment=1.0,
                       limits=limits),
        make_iteration(channels, valence_rho=[1.5, 0.25, 0.25, 0.25],
                       energy=-10.5, type_charges=(2.25,),
                       type_moments=(0.5625,), cell_moment=1.125,
                       limits=limits)]


class TestDecision:
    """The comparison of the record with the limits."""

    def _second_record(self, program, work_directory):
        """The exact record of the second decision iteration."""
        site = make_site(seed=1, num_points=6)
        record = records_of(program, work_directory, [site],
                            _decision_iterations((ONLY_POTENTIAL,)))[1]
        assert record[ENERGY] == 0.5
        assert record[SITE_CHARGE] == 0.25
        assert record[CELL_MOMENT] == 0.125
        assert record[TYPE_MOMENT] == 0.0625
        return record

    def _verdicts(self, program, work_directory, limits, iteration=1):
        """The verdicts of one decision iteration (default: the
        second) against the given sets of limits."""
        site = make_site(seed=1, num_points=6)
        results = run_blocks(
            program, work_directory,
            [block_lines([site], _decision_iterations(limits))])
        return results[iteration][1]

    def test_each_limit_alone(self, convergence_program, tmp_path):
        """With one limit above zero and the others zero, the verdict
        is whether that one measure is below its limit: twice the
        measure passes, the measure itself does not (equality), half
        of it does not.  For spin the governing measure is the larger
        of the two, the cell's 0.125."""
        record = self._second_record(convergence_program, str(tmp_path))
        governing = [record[POTENTIAL], record[ENERGY], record[DENSITY],
                     record[CELL_MOMENT]]
        limits = []
        for place, measure in enumerate(governing):
            for factor in (2.0, 1.0, 0.5):
                limit_set = [0.0, 0.0, 0.0, 0.0]
                limit_set[place] = factor * measure
                limits.append(limit_set)
        verdicts = self._verdicts(convergence_program, str(tmp_path),
                                  limits)
        assert verdicts == [True, False, False] * 4

    def test_spin_limit_holds_both_moment_measures(self,
                                                   convergence_program,
                                                   tmp_path):
        """A spin limit between the type's change (0.0625) and the
        cell's (0.125) does not pass: the cell's is not below it.
        Then the same on a record where the roles are the other way
        round: two types whose moments change by +0.5 and -0.5, so
        that the cell's moment does not change at all."""
        verdicts = self._verdicts(
            convergence_program, str(tmp_path),
            [(0.0, 0.0, 0.0, 0.1), (0.0, 0.0, 0.0, 0.2)])
        assert verdicts == [False, True]

        site = make_site(seed=1, num_points=6)
        channels = [POT_CHANGE_FIRST, POT_CHANGE_SECOND]
        limits = [(0.0, 0.0, 0.0, 0.1), (0.0, 0.0, 0.0, 0.6)]
        results = run_blocks(
            convergence_program, str(tmp_path),
            [block_lines([site], [
                make_iteration(channels, type_charges=(2.0, 2.0),
                               type_moments=(0.5, -0.5),
                               cell_moment=0.0, limits=limits),
                make_iteration(channels, type_charges=(2.0, 2.0),
                               type_moments=(1.0, -1.0),
                               cell_moment=0.0, limits=limits)])])
        record, verdicts = results[1]
        assert record[CELL_MOMENT] == 0.0
        assert record[TYPE_MOMENT] == 0.5
        assert verdicts == [False, True]

    def test_every_required_limit_must_be_met(self, convergence_program,
                                              tmp_path):
        """All four limits generous: converged.  Then each in turn is
        made too tight while the others stay generous: not
        converged."""
        record = self._second_record(convergence_program, str(tmp_path))
        generous = [2.0 * record[POTENTIAL], 1.0, 2.0 * record[DENSITY],
                    1.0]
        tight = [0.5 * record[POTENTIAL], 0.25, 0.5 * record[DENSITY],
                 0.03125]
        limits = [list(generous)]
        for place in range(4):
            limit_set = list(generous)
            limit_set[place] = tight[place]
            limits.append(limit_set)
        verdicts = self._verdicts(convergence_program, str(tmp_path),
                                  limits)
        assert verdicts == [True, False, False, False, False]

    def test_site_charge_blocks_nothing(self, convergence_program,
                                        tmp_path):
        """The site-charge change (0.25) has no limit: with the
        density's limit just above the density measure, and so far
        below 0.25, the iteration still passes."""
        record = self._second_record(convergence_program, str(tmp_path))
        density_limit = 1.25 * record[DENSITY]
        assert density_limit < 0.25
        verdicts = self._verdicts(
            convergence_program, str(tmp_path),
            [(0.0, 0.0, density_limit, 0.0)])
        assert verdicts == [True]

    def test_not_measured_never_passes(self, convergence_program,
                                       tmp_path):
        """In the first iteration the measures of energy, density and
        spin are -1.  Against a limit above zero each fails, however
        large the limit; against a zero limit it does not block."""
        verdicts = self._verdicts(
            convergence_program, str(tmp_path),
            [(1.0e9, 0.0, 0.0, 0.0),
             (1.0e9, 1.0e9, 0.0, 0.0),
             (1.0e9, 0.0, 1.0e9, 0.0),
             (1.0e9, 0.0, 0.0, 1.0e9)],
            iteration=0)
        assert verdicts == [True, False, False, False]

    def test_potential_alone_is_the_old_comparison(self,
                                                   convergence_program,
                                                   tmp_path):
        """With only the potential's limit above zero the verdict is
        'the potential's measure is below the limit' in every
        iteration, whatever the other measures do, the first iteration
        included.  The potential's change shrinks by half each
        iteration and the limit lies between the third and the fourth
        value."""
        site = make_site(seed=1, num_points=6)
        base = site_change(POT_CHANGE_FIRST, site)
        limit = 0.1875 * base
        iterations = [
            make_iteration([0.5 ** step * np.array(POT_CHANGE_FIRST)],
                           energy=-10.0 - step,
                           valence_rho=[1.0 + step, 0.5, 0.25, 0.125],
                           type_charges=(2.0 + step,),
                           limits=((limit, 0.0, 0.0, 0.0),))
            for step in range(5)]
        results = run_blocks(convergence_program, str(tmp_path),
                             [block_lines([site], iterations)])
        assert [verdicts[0] for _, verdicts in results] \
            == [False, False, False, True, True]
        assert [record[POTENTIAL] < limit for record, _ in results] \
            == [False, False, False, True, True]


# ------------------------------------------------------------------ #
#                            The clean-up                             #
# ------------------------------------------------------------------ #

class TestCleanUp:
    """Forgetting the previous iteration."""

    def _two_blocks(self, program, work_directory, clean_up,
                    second_length=4):
        """Run two blocks of one iteration each, with or without the
        clean-up between them, and return the second block's record."""
        first_site = make_site(seed=1, num_points=6)
        second_site = make_site(seed=2, num_points=6,
                                vector_length=second_length)
        first = make_iteration(
            [POT_CHANGE_FIRST], valence_rho=[1.0, 0.5, 0.25, 0.125],
            energy=-10.0, type_charges=(2.0,))
        second = make_iteration(
            [[0.1] * second_length],
            valence_rho=[1.5] + [0.25] * (second_length - 1),
            energy=-10.5, type_charges=(2.25,))
        results = run_blocks(
            program, work_directory,
            [block_lines([first_site], [first], clean_up=clean_up),
             block_lines([second_site], [second])])
        assert len(results) == 2
        return results[1][0]

    def test_after_clean_up_it_is_a_first_iteration(self,
                                                    convergence_program,
                                                    tmp_path):
        """With the clean-up between the blocks, the second block has
        nothing to compare with."""
        record = self._two_blocks(convergence_program, str(tmp_path),
                                  clean_up=True)
        assert record[ENERGY] == NOT_MEASURED
        assert record[DENSITY] == NOT_MEASURED
        assert record[SITE_CHARGE] == NOT_MEASURED

    def test_without_clean_up_it_is_not(self, convergence_program,
                                        tmp_path):
        """The control: without the clean-up the second block is
        compared with the first, so the test above can fail."""
        record = self._two_blocks(convergence_program, str(tmp_path),
                                  clean_up=False)
        assert record[ENERGY] == 0.5
        assert record[SITE_CHARGE] == 0.25
        assert record[DENSITY] > 0.0

    def test_a_different_size_after_clean_up(self, convergence_program,
                                             tmp_path):
        """After the clean-up a calculation with a different number of
        coefficients can be measured: what was remembered is sized
        afresh."""
        record = self._two_blocks(convergence_program, str(tmp_path),
                                  clean_up=True, second_length=7)
        assert record[ENERGY] == NOT_MEASURED
        assert record[POTENTIAL] > 0.0
