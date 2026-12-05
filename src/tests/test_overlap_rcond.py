## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the measure of the conditioning of the overlap matrix
(DESIGN 21.7 tests 1 and 2; PSEUDOCODE 47.9).

What is being tested
--------------------
The engine solves H c = E S c, where S is the overlap matrix of the
valence basis functions.  A basis whose functions are nearly linearly
dependent gives an S that is nearly singular, and the solution loses
accuracy long before the solver fails.  So that a calculation can say
how near it was to that, the two eigensolver wrappers of
src/imago/interfaces.F90 (solveZHEGV for complex matrices, solveDSYGV
for real ones) return, with every solve,

    norm    the 1-norm of S (its largest column sum of magnitudes)
    rcond   LAPACK's estimate of 1 / (norm * the 1-norm of S^-1)

rcond is 1 for a perfect basis and falls toward 1e-16 as S becomes
singular.  A third routine, estimateOverlapRcond, gives the same two
numbers for a matrix that has not been through a solver.

The auxiliary program overlapRcondTest builds a matrix whose answers
are known in closed form, calls those routines, and prints what came
back.  This file supplies the inputs and compares.

The matrix with known answers
-----------------------------
S = (1 - a) I + a J, with J the N by N matrix of all ones.  It is the
overlap matrix of N identical functions, any two of which overlap by
a.  As a approaches 1 the functions become one function and S becomes
singular.  For 0 <= a < 1:

    1-norm of S          = 1 + (N - 1) a
    smallest eigenvalue  = 1 - a            (N - 1 times)
    largest eigenvalue   = 1 + (N - 1) a
    S^-1                 = ( I - c J ) / (1 - a),
                           c = a / (1 + (N - 1) a)
    1-norm of S^-1       = ( 1 + (2 N - 3) a )
                           / ( (1 - a) (1 + (N - 1) a) )

How exact the comparison can be
-------------------------------
The norm is a sum and must agree to rounding.  rcond is an ESTIMATE:
LAPACK finds a lower bound on the norm of the inverse without forming
the inverse, so the rcond it returns is never smaller than the true
one and is in practice within a small factor of it.  The tests hold
it between the true value and three times the true value.

What the engine relies on is the pair of bounds that follow from it,

    rcond * norm  <=  smallest eigenvalue  <=  sqrt(N) * rcond * norm

and those are tested too, with the same allowance of three on the
left.

The failure
-----------
With a >= 1 the matrix is not positive definite, which is what a
linearly dependent basis produces.  The solver must stop the program
and say so in words, naming the k-point it was told it was solving.

The program is started the one way ARCHITECTURE 13 allows: a list
argument vector, shell=False written out, a program name that is a
constant of this module, and the data for the program written to a
file and passed as its standard input.  If the program has not been
built and installed, the tests are SKIPPED with a reason that says so.
"""

import math
import os
import subprocess

import pytest

pytestmark = pytest.mark.unit


# The one program this module is allowed to start.
OVERLAP_RCOND_TEST_PROGRAM = "overlapRcondTest"

# The two arithmetics the program can be asked for.
COMPLEX_ARITHMETIC = 1
REAL_ARITHMETIC = 2

# How far above the true reciprocal condition number LAPACK's estimate
#   is allowed to be.  The estimate is a bound from one side, so it is
#   never below the truth by more than rounding.
ESTIMATE_ALLOWANCE = 3.0

# Agreement required of quantities that are sums or copies.
ROUNDING_TOLERANCE = 1.0e-12

# The dimension used throughout, and the pair overlaps: a well
#   conditioned matrix, a poor one, and one near the engine's warning
#   limit of 1e-8.
MATRIX_DIM = 12
PAIR_OVERLAPS = (0.9, 0.999, 0.999999)

# The k-point index handed to the solver, chosen to be recognizable in
#   the message of a failure.
K_POINT_INDEX = 7


# ------------------------------------------------------------------ #
#                 Running the program and reading it                  #
# ------------------------------------------------------------------ #

def _program_path():
    """Return the full path of the installed test program, or None if
    it cannot be found.  The directory of installed programs is
    $IMAGO_BIN when set and $IMAGO_DIR/bin otherwise."""
    bin_directory = os.environ.get("IMAGO_BIN")
    if not bin_directory:
        imago_directory = os.environ.get("IMAGO_DIR")
        if not imago_directory:
            return None
        bin_directory = os.path.join(imago_directory, "bin")
    program_path = os.path.join(bin_directory, OVERLAP_RCOND_TEST_PROGRAM)
    if os.path.isfile(program_path) and os.access(program_path, os.X_OK):
        return program_path
    return None


@pytest.fixture(scope="module")
def rcond_program():
    """The path of the test program; skips the module's tests, visibly,
    when the program is not installed."""
    program_path = _program_path()
    if program_path is None:
        pytest.skip(
            f"{OVERLAP_RCOND_TEST_PROGRAM} is not installed in $IMAGO_BIN "
            "or $IMAGO_DIR/bin; build and install the auxiliary programs "
            "to run the overlap conditioning tests.")
    return program_path


def run_program(program_path, work_directory, arithmetic, matrix_dim,
                pair_overlap):
    """Run overlapRcondTest once.  Return the completed process and a
    dictionary of the blocks it printed, each a list of two floats
    keyed by the block's label."""
    input_path = os.path.join(work_directory, "overlap_rcond_input.dat")
    with open(input_path, "w") as input_file:
        # Every field is rebuilt from a number, so only numbers can
        #   reach the program.
        input_file.write(
            f"{int(arithmetic)} {int(matrix_dim)} "
            f"{float(pair_overlap)!r} {int(K_POINT_INDEX)}\n")

    with open(input_path, "r") as input_file:
        completed = subprocess.run(
            [program_path], stdin=input_file, capture_output=True,
            text=True, shell=False, cwd=work_directory, check=False)

    blocks = {}
    lines = completed.stdout.split("\n")
    line_index = 0
    while line_index + 2 < len(lines):
        label = lines[line_index].strip()
        if label in ("estimate", "solve", "eigenvalues"):
            blocks[label] = [float(lines[line_index + 1]),
                             float(lines[line_index + 2])]
            line_index += 3
        else:
            line_index += 1
    return completed, blocks


# ------------------------------------------------------------------ #
#                          The closed forms                           #
# ------------------------------------------------------------------ #

def true_norm(matrix_dim, pair_overlap):
    """The 1-norm of S = (1 - a) I + a J."""
    return 1.0 + (matrix_dim - 1) * pair_overlap


def true_inverse_norm(matrix_dim, pair_overlap):
    """The 1-norm of the inverse of S, from its closed form."""
    return ((1.0 + (2 * matrix_dim - 3) * pair_overlap)
            / ((1.0 - pair_overlap)
               * (1.0 + (matrix_dim - 1) * pair_overlap)))


def true_rcond(matrix_dim, pair_overlap):
    """The exact reciprocal condition number of S in the 1-norm."""
    return 1.0 / (true_norm(matrix_dim, pair_overlap)
                  * true_inverse_norm(matrix_dim, pair_overlap))


# ------------------------------------------------------------------ #
#                              The tests                              #
# ------------------------------------------------------------------ #

ARITHMETICS = pytest.mark.parametrize(
    "arithmetic", [COMPLEX_ARITHMETIC, REAL_ARITHMETIC],
    ids=["complex", "real"])
OVERLAPS = pytest.mark.parametrize("pair_overlap", PAIR_OVERLAPS)


@ARITHMETICS
@OVERLAPS
def test_norm_agrees_with_the_closed_form(rcond_program, tmp_path,
                                          arithmetic, pair_overlap):
    """Both routines return the 1-norm of S to rounding."""
    completed, blocks = run_program(
        rcond_program, str(tmp_path), arithmetic, MATRIX_DIM, pair_overlap)
    assert completed.returncode == 0, completed.stderr
    expected = true_norm(MATRIX_DIM, pair_overlap)
    for label in ("estimate", "solve"):
        assert blocks[label][0] == pytest.approx(
            expected, rel=ROUNDING_TOLERANCE)


@ARITHMETICS
@OVERLAPS
def test_rcond_is_within_the_allowance_of_the_truth(
        rcond_program, tmp_path, arithmetic, pair_overlap):
    """The estimate is not below the true reciprocal condition number
    and not more than the allowance above it."""
    completed, blocks = run_program(
        rcond_program, str(tmp_path), arithmetic, MATRIX_DIM, pair_overlap)
    assert completed.returncode == 0, completed.stderr
    expected = true_rcond(MATRIX_DIM, pair_overlap)
    for label in ("estimate", "solve"):
        measured = blocks[label][1]
        assert measured >= expected * (1.0 - 1.0e-6)
        assert measured <= expected * ESTIMATE_ALLOWANCE


@ARITHMETICS
@OVERLAPS
def test_solver_and_separate_estimate_agree(rcond_program, tmp_path,
                                            arithmetic, pair_overlap):
    """The number the solver gets from its own factor is the number
    the separate routine gets by factoring the matrix itself."""
    completed, blocks = run_program(
        rcond_program, str(tmp_path), arithmetic, MATRIX_DIM, pair_overlap)
    assert completed.returncode == 0, completed.stderr
    assert blocks["solve"][1] == pytest.approx(
        blocks["estimate"][1], rel=1.0e-9)


@ARITHMETICS
@OVERLAPS
def test_smallest_eigenvalue_lies_within_the_bounds(
        rcond_program, tmp_path, arithmetic, pair_overlap):
    """rcond * norm <= smallest eigenvalue <= sqrt(N) * rcond * norm,
    the relation DESIGN 21.2 gives a reader of the report."""
    completed, blocks = run_program(
        rcond_program, str(tmp_path), arithmetic, MATRIX_DIM, pair_overlap)
    assert completed.returncode == 0, completed.stderr
    norm, rcond = blocks["solve"]
    smallest_eigenvalue = 1.0 - pair_overlap
    assert rcond * norm <= smallest_eigenvalue * ESTIMATE_ALLOWANCE
    assert smallest_eigenvalue <= math.sqrt(MATRIX_DIM) * rcond * norm


@ARITHMETICS
@OVERLAPS
def test_measuring_does_not_disturb_the_solution(
        rcond_program, tmp_path, arithmetic, pair_overlap):
    """The Hamiltonian is 2 S, so every eigenvalue is 2.  The error
    allowed grows as the matrix worsens, which is the very effect the
    measure exists to report: about rounding divided by rcond."""
    completed, blocks = run_program(
        rcond_program, str(tmp_path), arithmetic, MATRIX_DIM, pair_overlap)
    assert completed.returncode == 0, completed.stderr
    rcond = blocks["solve"][1]
    tolerance = 100.0 * 2.2e-16 / rcond
    for eigenvalue in blocks["eigenvalues"]:
        assert eigenvalue == pytest.approx(2.0, abs=tolerance)


@ARITHMETICS
def test_indefinite_overlap_stops_and_names_the_k_point(
        rcond_program, tmp_path, arithmetic):
    """With a = 1.5 the smallest eigenvalue of S is -0.5.  The solver
    must stop, say that the overlap is not positive definite, and name
    the k-point; the separate estimate reports the matrix as singular
    without stopping."""
    completed, blocks = run_program(
        rcond_program, str(tmp_path), arithmetic, MATRIX_DIM, 1.5)
    assert completed.returncode != 0
    assert "not positive definite" in completed.stderr
    assert f"k-point {K_POINT_INDEX} " in completed.stderr
    assert "linearly dependent" in completed.stderr
    assert blocks["estimate"][1] == 0.0
    assert "solve" not in blocks


def test_exactly_singular_real_overlap_stops(rcond_program, tmp_path):
    """With a = 1 every function is the same function and S is exactly
    singular.  In real arithmetic the second pivot of the factoring is
    exactly zero, so the failure is certain and not a matter of
    rounding."""
    completed, blocks = run_program(
        rcond_program, str(tmp_path), REAL_ARITHMETIC, MATRIX_DIM, 1.0)
    assert completed.returncode != 0
    assert "not positive definite" in completed.stderr
    assert f"k-point {K_POINT_INDEX} " in completed.stderr
    assert blocks["estimate"][1] == 0.0
