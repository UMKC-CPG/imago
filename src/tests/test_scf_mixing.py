## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the module that mixes potentials in the self-consistent
cycle, O_SCFMixing (DESIGN 34.8; PSEUDOCODE 59.6).

What is being tested
--------------------
One iteration of the self-consistent cycle starts from a potential and
ends with the potential that the resulting electrons produce.  Taking
what came out as the next starting point makes the cycle oscillate or
diverge, so the next starting potential is a blend of what went in and
what came out, in this iteration and in earlier ones.  The module
src/imago/scfMixing.F90 makes the blend, by the method of D. G.
Anderson, J. Assoc. Comput. Mach. 12, 547 (1965), and keeps the earlier
iterations itself.  It knows no physics: it works on lists of numbers.

The words used below are the module's:

    used      the vector an iteration started from          (x)
    output    the vector that iteration produced            (y)
    residual  output - used; zero at self-consistency       (r)
    next      the vector the next iteration starts from
    metric    a symmetric matrix S; a^T S b compares two vectors
    channel   one vector mixed as a whole (one spin direction)
    depth     how many earlier iterations may be used (the engine's
              feedbackLevel): 0, 1 or 2
    relax     the fraction of the residual taken in simple mixing
              (the engine's relaxFactor)

With r0, r1, r2 the residuals of the current iteration and of the two
before it, d1 = r0 - r1 and d2 = r0 - r2, the method solves

    s11 theta1 + s12 theta2 = t1      s11 = d1^T S d1   t1 = d1^T S r0
    s12 theta1 + s22 theta2 = t2      s12 = d1^T S d2   t2 = d2^T S r0
                                      s22 = d2^T S d2

and returns

    u    = (1 - theta1 - theta2) x0 + theta1 x1 + theta2 x2
    v    = (1 - theta1 - theta2) y0 + theta1 y1 + theta2 y2
    next = u + relax (v - u)

At depth 0 both thetas are zero.  At depth 1, from the second
iteration, theta1 = t1 / s11 and theta2 = 0.  At depth 2, from the
third iteration, both equations are solved unless
(s11 s22 - s12^2) / (s11 s22) is below 0.01, in which case the answer
for depth 1 is kept ("the fall-back") and the module counts it.

The auxiliary program scfMixingTest reads vectors from standard input,
calls the module, and prints what came back.  This file supplies the
vectors and judges the answers.

What each test can catch
------------------------
  * Depth 0 must be simple mixing whatever the history holds.
  * The formulas above, written a second time here with numpy, must
    give the module's numbers at depth 1 and at depth 2.  This catches
    a slip in either coding; a mistake made the same way in both passes.
  * On a small linear problem the cycle must converge, and the deeper
    the history the nearer it must be to the answer after the same
    number of iterations.  This is the test that the method does what
    it is for.  It uses no second coding of the method.
  * Two nearly parallel d1 and d2 must give the depth 1 answer and a
    count of one; the same vectors turned apart must give the depth 2
    answer and a count of zero.
  * A metric other than the unit matrix must change the answer, and
    change it to what the formulas give with that metric.
  * A second channel must not disturb the first.
  * A depth above 2 must act as 2.
  * After a clean-up the module must start again from nothing; without
    one, it must remember (the control that makes the first half mean
    something).
  * A method or a treatment of spin that does not exist must be
    refused, with the message and with nothing mixed.

One thing these tests do NOT do is hand the module two successive
iterations with exactly the same residual.  Then d1 is exactly zero,
s11 is zero, and theta1 = t1 / s11 is 0/0.  The engine has always
behaved so; no real calculation reproduces a residual to the last bit.
The tests leave it alone because this step moves the method without
changing it.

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
MIXING_TEST_PROGRAM = "scfMixingTest"

# The numbers by which a caller names the method of mixing and the
#   treatment of spin.  They repeat the public constants mixingAnderson
#   and spinSeparate of src/imago/scfMixing.F90, the only ones there are.
MIXING_ANDERSON = 1
SPIN_SEPARATE = 1

# Numbers that name no method and no treatment, for the tests of
#   refusal.
NO_SUCH_METHOD = 7
NO_SUCH_SPIN_TREATMENT = 9

# The module's limit on (s11 s22 - s12^2) / (s11 s22), below which the
#   answer for depth 1 is kept (determinantLimit of the module).
DETERMINANT_LIMIT = 0.01

# Agreement required between the module and the formulas as numpy
#   evaluates them, as a fraction of the size of the vector.  The two
#   add the same terms in different orders, so they agree to rounding
#   and not to the last bit; every vector here is of order one and the
#   equations are well conditioned.  If a correct module misses this,
#   the tolerance is examined and changed with the reason written here;
#   it is not loosened to make a failure pass.
FORMULA_TOLERANCE = 1.0e-12

# The fraction of the residual taken in simple mixing in most tests.
RELAX = 0.3

# A symmetric, positive definite metric that is not the unit matrix, of
#   size three.  It is diagonally dominant, which is what makes it
#   positive definite.
METRIC = np.array([[2.0, 0.5, 0.1],
                   [0.5, 1.5, 0.3],
                   [0.1, 0.3, 1.0]])
UNIT_METRIC = np.eye(3)

# Three iterations of made-up vectors of length three: for each, the
#   iteration number, the used vector and the output vector.  Nothing
#   about them is special; they are chosen so that the three residuals
#   point in clearly different directions, which keeps the two equations
#   of depth 2 well apart from the fall-back.
THREE_ITERATIONS = (
    (1, (1.00, -0.50, 0.25), (1.30, -0.10, 0.05)),
    (2, (1.10, -0.35, 0.20), (1.15, -0.45, 0.40)),
    (3, (1.20, -0.40, 0.30), (1.05, -0.38, 0.33)),
)

# The same for a second channel, different from the first throughout.
THREE_ITERATIONS_SECOND = (
    (1, (-0.20, 0.70, 1.10), (0.10, 0.60, 0.80)),
    (2, (-0.05, 0.62, 0.95), (-0.15, 0.80, 0.90)),
    (3, (-0.10, 0.75, 0.90), (-0.02, 0.71, 1.00)),
)


# ------------------------------------------------------------------ #
#                 Running the program and reading it                  #
# ------------------------------------------------------------------ #

def _program_path():
    """Return the full path of the installed mixing test program, or
    None if it cannot be found.  The directory of installed programs is
    $IMAGO_BIN when set and $IMAGO_DIR/bin otherwise."""
    bin_directory = os.environ.get("IMAGO_BIN")
    if not bin_directory:
        imago_directory = os.environ.get("IMAGO_DIR")
        if not imago_directory:
            return None
        bin_directory = os.path.join(imago_directory, "bin")
    program_path = os.path.join(bin_directory, MIXING_TEST_PROGRAM)
    if os.path.isfile(program_path) and os.access(program_path, os.X_OK):
        return program_path
    return None


@pytest.fixture(scope="module")
def mixing_program():
    """The path of the mixing test program; skips the module's tests,
    visibly, when the program is not installed."""
    program_path = _program_path()
    if program_path is None:
        pytest.skip(
            f"{MIXING_TEST_PROGRAM} is not installed in $IMAGO_BIN or "
            "$IMAGO_DIR/bin; build and install the auxiliary programs "
            "to run the mixing module tests.")
    return program_path


def _number_line(values):
    """One line of input: numbers written with 17 significant digits,
    each rebuilt from a float so that only numbers can appear."""
    return " ".join(repr(float(value)) for value in values) + "\n"


def _whole_number_line(values):
    """One line of input holding whole numbers, each rebuilt from an
    int so that only whole numbers can appear."""
    return " ".join(str(int(value)) for value in values) + "\n"


def _settings_line(depth, relax, method, spin_treatment):
    """The line of a block that holds the method, the treatment of
    spin, the depth and the relaxation fraction."""
    return (f"{int(method)} {int(spin_treatment)} {int(depth)} "
            f"{float(relax)!r}\n")


def _matrix_lines(matrix):
    """A square matrix, one row on each line."""
    return [_number_line(row) for row in np.asarray(matrix)]


def sequence_block(channels, metric, depth, relax=RELAX,
                   method=MIXING_ANDERSON, spin_treatment=SPIN_SEPARATE):
    """The input lines of a "sequence" block: the program calls the
    module once for each iteration with exactly the vectors given.

    channels is a list with one entry for each channel; each entry is a
    sequence of (iteration, used, output) like THREE_ITERATIONS.  All
    channels must hold the same number of iterations.
    """
    num_calls = len(channels[0])
    vector_length = len(channels[0][0][1])
    lines = ["sequence\n",
             _whole_number_line([vector_length, len(channels), num_calls]),
             _settings_line(depth, relax, method, spin_treatment)]
    lines += _matrix_lines(metric)
    for call in range(num_calls):
        lines.append(_whole_number_line([channels[0][call][0]]))
        for channel in channels:
            lines.append(_number_line(channel[call][1]))
            lines.append(_number_line(channel[call][2]))
    return lines


def linear_block(metric, matrix, shift, start, num_iterations, depth,
                 relax=RELAX):
    """The input lines of a "linear" block: the program closes the loop
    itself, with output = matrix . used + shift standing in for the
    cycle, for num_iterations iterations from the vector start."""
    lines = ["linear\n",
             _whole_number_line([len(start), num_iterations]),
             _settings_line(depth, relax, MIXING_ANDERSON, SPIN_SEPARATE)]
    lines += _matrix_lines(metric)
    lines += _matrix_lines(matrix)
    lines.append(_number_line(shift))
    lines.append(_number_line(start))
    return lines


# The block that makes the module forget its history.
CLEANUP_BLOCK = ["cleanup\n"]


def run_blocks(program_path, work_directory, blocks):
    """Run the program on a list of blocks and return the completed
    process.  The input is written to a file in work_directory and
    passed as the program's standard input."""
    input_path = os.path.join(work_directory, "scf_mixing_input.dat")
    with open(input_path, "w") as input_file:
        input_file.write(_whole_number_line([len(blocks)]))
        for block in blocks:
            input_file.writelines(block)
    with open(input_path, "r") as input_file:
        return subprocess.run(
            [program_path], shell=False, stdin=input_file,
            capture_output=True, text=True, check=False,
            cwd=work_directory)


def read_results(completed):
    """Read the program's output.  Returns (vectors, fallbacks, text):

    vectors    a list, in the order printed, of (call, channel, vector)
    fallbacks  a list of the counts printed, one for each block
    text       the "next" lines exactly as printed, for the tests that
               ask whether two runs agree to the last figure
    """
    vectors = []
    fallbacks = []
    text = []
    for line in completed.stdout.splitlines():
        words = line.split()
        if not words:
            continue
        if words[0] == "next":
            vectors.append((int(words[1]), int(words[2]),
                            np.array([float(word) for word in words[3:]])))
            text.append(line)
        elif words[0] == "fallbacks":
            fallbacks.append(int(words[1]))
    return vectors, fallbacks, text


def run_sequence(program_path, work_directory, channels, metric, depth,
                 relax=RELAX):
    """Run one sequence block from a fresh start and return what
    read_results makes of it, having checked that the program ended
    normally and printed a vector for every call and channel."""
    completed = run_blocks(
        program_path, work_directory,
        [sequence_block(channels, metric, depth, relax)])
    assert completed.returncode == 0, completed.stdout + completed.stderr
    vectors, fallbacks, text = read_results(completed)
    assert len(vectors) == len(channels) * len(channels[0])
    assert len(fallbacks) == 1
    return vectors, fallbacks, text


# ------------------------------------------------------------------ #
#              The formulas, written a second time here               #
# ------------------------------------------------------------------ #

def simple_mix(used, output, relax):
    """Simple mixing of one iteration: used + relax (output - used)."""
    used = np.asarray(used, dtype=float)
    output = np.asarray(output, dtype=float)
    return used + relax * (output - used)


def anderson_numbers(iterations, metric):
    """The numbers s11, s12, s22, t1, t2 of the module's head comment,
    for the last three entries of iterations (oldest first, as in
    THREE_ITERATIONS) and the given metric."""
    used = [np.asarray(entry[1], dtype=float) for entry in iterations]
    output = [np.asarray(entry[2], dtype=float) for entry in iterations]
    residual_0 = output[-1] - used[-1]
    residual_1 = output[-2] - used[-2]
    residual_2 = output[-3] - used[-3]
    change_1 = residual_0 - residual_1
    change_2 = residual_0 - residual_2
    return {
        "s11": change_1 @ metric @ change_1,
        "s12": change_1 @ metric @ change_2,
        "s22": change_2 @ metric @ change_2,
        "t1": change_1 @ metric @ residual_0,
        "t2": change_2 @ metric @ residual_0,
    }


def anderson_next(iterations, metric, relax, theta_1, theta_2):
    """The next vector from the last three entries of iterations and
    the two shares theta_1 (one iteration back) and theta_2 (two)."""
    used = [np.asarray(entry[1], dtype=float) for entry in iterations]
    output = [np.asarray(entry[2], dtype=float) for entry in iterations]
    share_0 = 1.0 - theta_1 - theta_2
    mixed_used = share_0 * used[-1] + theta_1 * used[-2] \
        + theta_2 * used[-3]
    mixed_output = share_0 * output[-1] + theta_1 * output[-2] \
        + theta_2 * output[-3]
    return (1.0 - relax) * mixed_used + relax * mixed_output


def next_at_depth_one(iterations, metric, relax):
    """What the formulas give at depth 1 for the last of iterations."""
    numbers = anderson_numbers(iterations, metric)
    return anderson_next(iterations, metric, relax,
                         numbers["t1"] / numbers["s11"], 0.0)


def next_at_depth_two(iterations, metric, relax):
    """What the formulas give at depth 2 for the last of iterations,
    with both equations solved."""
    numbers = anderson_numbers(iterations, metric)
    determinant = numbers["s11"] * numbers["s22"] - numbers["s12"] ** 2
    theta_1 = (numbers["s22"] * numbers["t1"]
               - numbers["s12"] * numbers["t2"]) / determinant
    theta_2 = (-numbers["s12"] * numbers["t1"]
               + numbers["s11"] * numbers["t2"]) / determinant
    return anderson_next(iterations, metric, relax, theta_1, theta_2)


def independence(iterations, metric):
    """The quantity the module tests against its limit:
    (s11 s22 - s12^2) / (s11 s22).  One when d1 and d2 are at right
    angles in the metric, zero when they are parallel."""
    numbers = anderson_numbers(iterations, metric)
    product = numbers["s11"] * numbers["s22"]
    return (product - numbers["s12"] ** 2) / product


def assert_same_vector(found, expected):
    """Require agreement to FORMULA_TOLERANCE of the vector's size."""
    scale = np.max(np.abs(expected))
    assert np.max(np.abs(found - expected)) <= FORMULA_TOLERANCE * scale, \
        f"found {found}, expected {expected}"


def first_two_as_first(iterations):
    """The history as the module holds it at the SECOND iteration:
    there is no iteration two back yet, and the module has filled that
    place with the first iteration.  Returned oldest first."""
    return (iterations[0], iterations[0], iterations[1])


# ------------------------------------------------------------------ #
#                             The tests                               #
# ------------------------------------------------------------------ #

class TestSimpleMixing:
    """Depth 0, and the iterations too early for anything deeper."""

    def test_depth_zero_is_simple_mixing(self, mixing_program, tmp_path):
        """At depth 0 every iteration is simple mixing of that
        iteration alone, whatever came before it."""
        vectors, fallbacks, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 0)
        for (_, _, found), entry in zip(vectors, THREE_ITERATIONS):
            assert_same_vector(found, simple_mix(entry[1], entry[2], RELAX))
        assert fallbacks == [0]

    @pytest.mark.parametrize("depth", [1, 2])
    def test_first_iteration_is_simple_mixing(self, mixing_program,
                                              tmp_path, depth):
        """There is no earlier iteration at the first, so the first is
        simple mixing at any depth."""
        vectors, _, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC,
            depth)
        entry = THREE_ITERATIONS[0]
        assert_same_vector(vectors[0][2],
                           simple_mix(entry[1], entry[2], RELAX))

    @pytest.mark.parametrize("depth", [1, 2])
    def test_arriving_at_the_answer_stays_there(self, mixing_program,
                                                tmp_path, depth):
        """If the third iteration's output equals what it started from,
        the cycle has arrived, and the next vector must be that same
        vector: t1 and t2 are zero, so both shares are zero."""
        arrived = (1.20, -0.40, 0.30)
        iterations = THREE_ITERATIONS[:2] + ((3, arrived, arrived),)
        vectors, _, _ = run_sequence(
            mixing_program, str(tmp_path), [iterations], METRIC, depth)
        assert_same_vector(vectors[2][2], np.array(arrived))


class TestFormulas:
    """The module against the formulas written a second time."""

    def test_depth_one_second_iteration(self, mixing_program, tmp_path):
        """Depth 1 takes effect at the second iteration."""
        vectors, _, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 1)
        expected = next_at_depth_one(
            first_two_as_first(THREE_ITERATIONS), METRIC, RELAX)
        assert_same_vector(vectors[1][2], expected)

    def test_depth_one_third_iteration(self, mixing_program, tmp_path):
        """At depth 1 the third iteration uses the second and takes no
        notice of the first."""
        vectors, fallbacks, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 1)
        expected = next_at_depth_one(THREE_ITERATIONS, METRIC, RELAX)
        assert_same_vector(vectors[2][2], expected)
        assert fallbacks == [0]

    def test_depth_two_second_iteration_acts_as_depth_one(
            self, mixing_program, tmp_path):
        """Depth 2 needs two earlier iterations; at the second
        iteration there is one, and the answer is that of depth 1."""
        vectors, _, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 2)
        expected = next_at_depth_one(
            first_two_as_first(THREE_ITERATIONS), METRIC, RELAX)
        assert_same_vector(vectors[1][2], expected)

    def test_depth_two_third_iteration(self, mixing_program, tmp_path):
        """Depth 2 takes effect at the third iteration, with both
        equations solved.  The vectors are far from the fall-back, and
        the test says so before it relies on it."""
        assert independence(THREE_ITERATIONS, METRIC) > 10 * DETERMINANT_LIMIT
        vectors, fallbacks, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 2)
        expected = next_at_depth_two(THREE_ITERATIONS, METRIC, RELAX)
        assert_same_vector(vectors[2][2], expected)
        assert fallbacks == [0]

        # The answers for depth 1 and depth 2 must be far enough apart
        #   for this test to tell them from one another.
        depth_one = next_at_depth_one(THREE_ITERATIONS, METRIC, RELAX)
        assert np.max(np.abs(expected - depth_one)) > 1.0e-3

    def test_the_metric_matters(self, mixing_program, tmp_path):
        """The same vectors with the unit matrix for the metric give a
        different answer, and each answer is what the formulas give
        with its own metric."""
        with_metric, _, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 2)
        with_unit, _, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], UNIT_METRIC,
            2)
        assert_same_vector(
            with_unit[2][2],
            next_at_depth_two(THREE_ITERATIONS, UNIT_METRIC, RELAX))
        assert np.max(np.abs(with_metric[2][2] - with_unit[2][2])) > 1.0e-3


class TestFallBack:
    """Two earlier iterations that say nearly the same thing."""

    # The residuals of the three iterations are built so that d1 and d2
    #   are known exactly.  With the used vectors all zero, the residual
    #   of an iteration is its output vector.  r0 is fixed; r1 = r0 - d1
    #   and r2 = r0 - d2.
    RESIDUAL_0 = np.array([0.30, -0.20, 0.10])
    CHANGE_1 = np.array([1.00, 0.40, -0.30])

    def _iterations(self, change_2):
        """Three iterations with zero used vectors whose residual
        changes are CHANGE_1 and change_2."""
        zero = (0.0, 0.0, 0.0)
        return ((1, zero, tuple(self.RESIDUAL_0 - change_2)),
                (2, zero, tuple(self.RESIDUAL_0 - self.CHANGE_1)),
                (3, zero, tuple(self.RESIDUAL_0)))

    def test_nearly_parallel_changes_fall_back(self, mixing_program,
                                               tmp_path):
        """d2 is twice d1 with a small turn.  The equations are below
        the limit, the answer must be that of depth 1, and the module
        must have counted one fall-back."""
        change_2 = 2.0 * self.CHANGE_1 + np.array([0.0, 0.02, 0.0])
        iterations = self._iterations(change_2)
        assert 0.0 < independence(iterations, METRIC) < DETERMINANT_LIMIT

        vectors, fallbacks, _ = run_sequence(
            mixing_program, str(tmp_path), [iterations], METRIC, 2)
        assert_same_vector(vectors[2][2],
                           next_at_depth_one(iterations, METRIC, RELAX))
        assert fallbacks == [1]

        # Solving the two equations here would have given a clearly
        #   different vector, so the comparison above can tell which
        #   answer the module returned.
        solved = next_at_depth_two(iterations, METRIC, RELAX)
        assert np.max(np.abs(solved - vectors[2][2])) > 1.0e-3

    def test_changes_turned_apart_do_not_fall_back(self, mixing_program,
                                                   tmp_path):
        """The control: the same r0 and d1 with d2 turned well away
        from d1 are above the limit, both equations are solved, and
        nothing is counted."""
        change_2 = 2.0 * self.CHANGE_1 + np.array([0.0, 0.9, 0.5])
        iterations = self._iterations(change_2)
        assert independence(iterations, METRIC) > DETERMINANT_LIMIT

        vectors, fallbacks, _ = run_sequence(
            mixing_program, str(tmp_path), [iterations], METRIC, 2)
        assert_same_vector(vectors[2][2],
                           next_at_depth_two(iterations, METRIC, RELAX))
        assert fallbacks == [0]


class TestLinearProblem:
    """The method doing what it is for: reaching self-consistency."""

    # The stand-in for the cycle is output = MATRIX . used + SHIFT.  Its
    #   self-consistent vector solves (1 - MATRIX) x = SHIFT.  MATRIX is
    #   symmetric with all its eigenvalues negative (it is minus a
    #   diagonally dominant matrix), which is the behaviour of a real
    #   cycle: pushing the potential one way makes the electrons push it
    #   back, and too hard.  Taking the output as the next input would
    #   diverge, since one eigenvalue is below -1.
    MATRIX = -np.array([[3.0, 0.4, 0.2],
                        [0.4, 1.0, 0.3],
                        [0.2, 0.3, 0.5]])
    SHIFT = np.array([1.0, -2.0, 0.5])
    START = np.array([0.0, 0.0, 0.0])
    NUM_ITERATIONS = 12
    LINEAR_RELAX = 0.2

    def _distances(self, mixing_program, work_directory, depth):
        """Run the closed loop at one depth and return, for each
        iteration, how far the vector is from the self-consistent one
        (the largest difference in any term)."""
        completed = run_blocks(
            mixing_program, work_directory,
            [linear_block(METRIC, self.MATRIX, self.SHIFT, self.START,
                          self.NUM_ITERATIONS, depth, self.LINEAR_RELAX)])
        assert completed.returncode == 0, completed.stderr
        vectors, _, _ = read_results(completed)
        assert len(vectors) == self.NUM_ITERATIONS
        answer = np.linalg.solve(np.eye(3) - self.MATRIX, self.SHIFT)
        return [np.max(np.abs(vector - answer)) for _, _, vector in vectors]

    def test_unmixed_cycle_would_diverge(self):
        """The premise of the test: without mixing, this cycle does not
        converge.  (No program is run.)"""
        assert np.max(np.abs(np.linalg.eigvalsh(self.MATRIX))) > 1.0

    @pytest.mark.parametrize("depth", [0, 1, 2])
    def test_cycle_converges(self, mixing_program, tmp_path, depth):
        """At every depth the last vector is much nearer the answer
        than the first, and no number has gone bad."""
        distances = self._distances(mixing_program, str(tmp_path), depth)
        assert all(np.isfinite(distances))
        assert distances[-1] < 0.2 * distances[0]

    def test_deeper_history_converges_faster(self, mixing_program,
                                             tmp_path):
        """After the same number of iterations, depth 1 is nearer the
        answer than depth 0, and depth 2 nearer than depth 1, each by
        at least a factor of ten.  Measured when the test was written
        (2026-12-26), the distances after twelve iterations were
        1.8e-2, 3.5e-4 and 1.6e-6 for depths 0, 1 and 2: factors of
        about 50 and 200, so the factor of ten asked leaves room for a
        different compiler's rounding and none for a method that has
        stopped using its history.  (The run at depth 2 takes the
        fall-back once on the way.)"""
        last = [self._distances(mixing_program, str(tmp_path), depth)[-1]
                for depth in (0, 1, 2)]
        assert last[1] < 0.1 * last[0], last
        assert last[2] < 0.1 * last[1], last


class TestChannelsAndHistory:
    """What the module keeps, and for whom."""

    def test_channels_are_independent(self, mixing_program, tmp_path):
        """Two channels mixed in one call give, each, exactly the
        figures it gives when mixed alone."""
        together, _, _ = run_sequence(
            mixing_program, str(tmp_path),
            [THREE_ITERATIONS, THREE_ITERATIONS_SECOND], METRIC, 2)
        first_alone, _, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 2)
        second_alone, _, _ = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS_SECOND],
            METRIC, 2)
        for call in range(3):
            assert np.array_equal(together[2 * call][2],
                                  first_alone[call][2])
            assert np.array_equal(together[2 * call + 1][2],
                                  second_alone[call][2])

        # The two channels must differ, or the test above could not
        #   tell one channel's history from the other's.
        assert not np.array_equal(first_alone[2][2], second_alone[2][2])

    def test_depth_above_two_acts_as_two(self, mixing_program, tmp_path):
        """Only two earlier iterations are kept, so a depth of 5 gives
        the figures of a depth of 2 exactly."""
        _, _, depth_two = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 2)
        _, _, depth_five = run_sequence(
            mixing_program, str(tmp_path), [THREE_ITERATIONS], METRIC, 5)
        assert depth_five == depth_two

    def test_cleanup_starts_again(self, mixing_program, tmp_path):
        """The same three iterations twice in one run of the program,
        with a clean-up between, give the same figures twice."""
        block = sequence_block([THREE_ITERATIONS], METRIC, 2)
        completed = run_blocks(mixing_program, str(tmp_path),
                               [block, CLEANUP_BLOCK, block])
        assert completed.returncode == 0, completed.stderr
        _, fallbacks, text = read_results(completed)
        assert len(text) == 6
        assert text[3:] == text[:3]
        assert fallbacks == [0, 0]

    # The test above cannot show by itself that the clean-up discards
    #   anything: a cycle that begins again at iteration 1 refills both
    #   earlier places of the history within two calls whether or not the
    #   old history was thrown away.  The two tests below can.  After the
    #   three iterations of THREE_ITERATIONS they make two more calls,
    #   numbered 1 and 3.  The call numbered 3 looks two iterations back,
    #   and what it finds there depends on the clean-up:
    #
    ##   with a clean-up     the first of the two new iterations, put in
    ##                       every earlier place when the history was made
    ##                       again.  Then d1 = d2 exactly, the equations
    ##                       are dependent, and the module falls back.
    ##   without a clean-up  the third iteration of THREE_ITERATIONS,
    ##                       still remembered.  Both equations are solved.
    LATER_ITERATIONS = (
        (1,) + THREE_ITERATIONS_SECOND[0][1:],
        (3,) + THREE_ITERATIONS_SECOND[1][1:],
    )

    def test_cleanup_discards_the_history(self, mixing_program, tmp_path):
        """With a clean-up, the later call numbered 3 finds only the
        new iterations: the answer is that of depth 1 from the two of
        them, and the count of fall-backs, which starts again with the
        history, is one."""
        completed = run_blocks(
            mixing_program, str(tmp_path),
            [sequence_block([THREE_ITERATIONS], METRIC, 2),
             CLEANUP_BLOCK,
             sequence_block([self.LATER_ITERATIONS], METRIC, 2)])
        assert completed.returncode == 0, completed.stderr
        vectors, fallbacks, _ = read_results(completed)
        assert len(vectors) == 5
        remembered = (self.LATER_ITERATIONS[0],) + self.LATER_ITERATIONS
        assert_same_vector(vectors[4][2],
                           next_at_depth_one(remembered, METRIC, RELAX))
        assert fallbacks == [0, 1]

    def test_without_cleanup_the_history_carries_over(self, mixing_program,
                                                      tmp_path):
        """The control: with no clean-up, the later call numbered 3
        finds the last iteration of the first pass two places back, and
        the answer is that of depth 2 with it."""
        remembered = (THREE_ITERATIONS[2],) + self.LATER_ITERATIONS
        assert independence(remembered, METRIC) > DETERMINANT_LIMIT
        completed = run_blocks(
            mixing_program, str(tmp_path),
            [sequence_block([THREE_ITERATIONS], METRIC, 2),
             sequence_block([self.LATER_ITERATIONS], METRIC, 2)])
        assert completed.returncode == 0, completed.stderr
        vectors, fallbacks, _ = read_results(completed)
        assert len(vectors) == 5
        assert_same_vector(vectors[4][2],
                           next_at_depth_two(remembered, METRIC, RELAX))
        assert fallbacks == [0, 0]

        # The two answers must be far enough apart for these two tests
        #   to tell a discarded history from a kept one.
        discarded = (self.LATER_ITERATIONS[0],) + self.LATER_ITERATIONS
        assert np.max(np.abs(
            vectors[4][2]
            - next_at_depth_one(discarded, METRIC, RELAX))) > 1.0e-3


class TestRefusal:
    """A method or a treatment of spin that does not exist."""

    def test_unknown_method_is_refused(self, mixing_program, tmp_path):
        """The program stops with the message and mixes nothing."""
        block = sequence_block([THREE_ITERATIONS], METRIC, 2,
                               method=NO_SUCH_METHOD)
        completed = run_blocks(mixing_program, str(tmp_path), [block])
        output = completed.stdout + completed.stderr
        assert "unknown mixing method" in output
        assert str(NO_SUCH_METHOD) in output
        vectors, _, _ = read_results(completed)
        assert vectors == []

    def test_unknown_spin_treatment_is_refused(self, mixing_program,
                                               tmp_path):
        """The program stops with the message and mixes nothing."""
        block = sequence_block([THREE_ITERATIONS], METRIC, 2,
                               spin_treatment=NO_SUCH_SPIN_TREATMENT)
        completed = run_blocks(mixing_program, str(tmp_path), [block])
        output = completed.stdout + completed.stderr
        assert "unknown spin treatment" in output
        assert str(NO_SUCH_SPIN_TREATMENT) in output
        vectors, _, _ = read_results(completed)
        assert vectors == []
